// inspector-rust: a simple Rust re-implementation of Inspector, a reference-free
// long-read assembly evaluator (original: https://github.com/Maggi-Chen/Inspector).


use std::path::PathBuf;
use std::time::Instant;

use clap::Parser;

use inspector_rust::{base_error, contig, mapping, pyfmt, structural};

/// Command-line arguments, kept close to the original `inspector.py` flags.
#[derive(Parser)]
#[command(name = "inspector-rust", version, about = "Reference-free assembly evaluator (Rust)")]
struct Args {
    /// Assembly contigs in FASTA/FASTQ format (1 file, or 2 for haplotypes).
    #[arg(short = 'c', long = "contig", required = true, num_args = 1..=2)]
    contig: Vec<String>,

    /// Sequencing reads in FASTA/FASTQ format (one or more files).
    #[arg(short = 'r', long = "read", num_args = 1..)]
    read: Vec<String>,

    /// Input read type (clr, hifi, nanopore). Kept for CLI compatibility.
    #[arg(short = 'd', long = "datatype", default_value = "clr")]
    datatype: String,

    /// Number of threads for mapping.
    #[arg(short = 't', long = "thread", default_value_t = 8)]
    thread: usize,

    /// Skip read-to-contig mapping (reuse an existing read_to_contig.bam).
    #[arg(long = "skip_read_mapping", default_value_t = false)]
    skip_read_mapping: bool,

    /// Skip small-scale (base-level) error detection.
    #[arg(long = "skip_base_error", default_value_t = false)]
    skip_base_error: bool,

    /// Output directory.
    #[arg(short = 'o', long = "outpath", default_value = "./inspector_out/")]
    outpath: PathBuf,

    /// Minimal length for a contig to be evaluated.
    #[arg(long = "min_contig_length", default_value_t = 10000)]
    min_contig_length: u64,

    /// Minimal contig length for assembly-error detection.
    #[arg(long = "min_contig_length_assemblyerror", default_value_t = 1000000)]
    min_contig_length_assemblyerror: u64,
}

fn main() {
    let args = Args::parse();

    if let Err(e) = std::fs::create_dir_all(&args.outpath) {
        eprintln!("Error: cannot create output directory: {e}");
        std::process::exit(1);
    }

    // Size the global rayon thread pool to the CLI thread count so the
    // per-contig parallelism in the structural and base-error stages honours
    // `-t` (bounds both concurrent BAM readers and concurrent samtools mpileup
    // subprocesses). Ignore the error if a pool is somehow already configured.
    let _ = rayon::ThreadPoolBuilder::new().num_threads(args.thread).build_global();

    // Wall-clock timing per stage, printed to stderr (does not affect output
    // files), so a benchmark harness can attribute time to each pipeline stage.
    let t_start = Instant::now();
    macro_rules! stage_time {
        ($label:expr, $t:expr) => {
            eprintln!("[timing] {:<22} {:.3}s", $label, $t.elapsed().as_secs_f64());
        };
    }

    // Stage 1: contig continuity statistics.
    let t_contig = Instant::now();
    let info = match contig::simple(
        &args.contig,
        &args.outpath,
        args.min_contig_length,
        args.min_contig_length_assemblyerror,
    ) {
        Ok(info) => info,
        Err(e) => {
            eprintln!("Error: {e}");
            std::process::exit(1);
        }
    };
    eprintln!(
        "Contig statistics done: {} contigs, {} evaluated (>= {} bp), total {} bp.",
        info.all_contigs.len(),
        info.map_contigs.len(),
        args.min_contig_length,
        info.total_length,
    );
    stage_time!("contig_stats", t_contig);

    // Stage 2: read-to-contig mapping + alignment summary.
    if !args.read.is_empty() {
        if !args.skip_read_mapping {
            let t_map = Instant::now();
            if let Err(e) = mapping::run_mapping(&args.outpath, &args.read, args.thread) {
                eprintln!("Error during read mapping: {e}");
                std::process::exit(1);
            }
            stage_time!("mapping_minimap2", t_map);
        }
        let t_mapinfo = Instant::now();
        let cov = match mapping::mapping_info(&args.outpath, &info, args.min_contig_length_assemblyerror) {
            Ok(cov) => {
                eprintln!("Read mapping summary done: mean depth {:.4}.", cov);
                cov
            }
            Err(e) => {
                eprintln!("Error computing mapping summary: {e}");
                std::process::exit(1);
            }
        };
        stage_time!("mapping_summary", t_mapinfo);

        // Stage 4: structural (large) error detection. Returns affected bases.
        let t_struct = Instant::now();
        let struct_bp = match structural::detect(&args.outpath, &info, cov, &args.datatype) {
            Ok(bp) => {
                eprintln!("Structural errors detected (affected bases {bp}).");
                bp
            }
            Err(e) => {
                eprintln!("Error during structural error detection: {e}");
                std::process::exit(1);
            }
        };
        stage_time!("structural_error", t_struct);

        // Stage 5: small-scale (base-level) error detection.
        let mut base_count = 0u64;
        let mut validbase = info.total_length;
        if !args.skip_base_error {
            let t_base = Instant::now();
            match base_error::detect(&args.outpath, &info, cov, &args.datatype) {
                Ok((nerr, vb)) => {
                    eprintln!("Small-scale errors: {nerr} (valid bases {vb}).");
                    base_count = nerr;
                    if vb > 0 {
                        validbase = vb;
                    }
                }
                Err(e) => {
                    eprintln!("Error during base-error detection: {e}");
                    std::process::exit(1);
                }
            }
            stage_time!("base_error", t_base);
        }

        // Stage 6: QV. Combines small-scale error count and structural bases over
        // the valid contig bases (matches inspector.py's formula exactly).
        if base_count + struct_bp > 0 && validbase > 0 {
            let qv = -10.0 * ((base_count + struct_bp) as f64 / validbase as f64).log10();
            if let Err(e) = append_qv(&args.outpath, qv) {
                eprintln!("Error writing QV: {e}");
            } else {
                eprintln!("QV: {}", pyfmt::repr(qv));
            }
        }
    }
    stage_time!("TOTAL", t_start);
}

/// Append the QV line to summary_statistics (matches Python's "\nQV\t<v>\n").
fn append_qv(outpath: &std::path::Path, qv: f64) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = std::fs::OpenOptions::new().append(true).open(outpath.join("summary_statistics"))?;
    write!(f, "\nQV\t{}\n", pyfmt::repr(qv))
}
