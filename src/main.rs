//! # `rustyspector` — long-read genome assembly evaluator (main entry point)
//!
//! A fast, parallel Rust port of Inspector (<https://github.com/Maggi-Chen/Inspector>),
//! supporting reference-free read-based evaluation, optional `--ref`
//! contig-to-reference evaluation, and presets for small/fragmented genomes.

use std::path::PathBuf;
use std::time::Instant;

use clap::{Parser, ValueEnum};

use rustyspector::{base_error, contig, mapping, pyfmt, reference, structural, tools};

#[derive(ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
#[value(rename_all = "lowercase")]
enum DataType {
    Clr,
    Hifi,
    Nanopore,
}

impl DataType {
    fn as_str(self) -> &'static str {
        match self {
            DataType::Clr => "clr",
            DataType::Hifi => "hifi",
            DataType::Nanopore => "nanopore",
        }
    }
}

/// Command-line arguments, compatible with `inspector.py` plus presets for
/// small/fragmented genomes and tool path overrides.
#[derive(Parser)]
#[command(
    name = "rustyspector",
    version,
    about = "Fast, parallel long-read genome assembly evaluator (Rust port of Inspector)"
)]
struct Args {
    /// Assembly contigs in FASTA/FASTA.gz format (1 file, or 2 for haplotypes).
    #[arg(short = 'c', long = "contig", required = true, num_args = 1..=2)]
    contig: Vec<String>,

    /// Sequencing reads in FASTA/FASTQ(.gz) format (optional when --ref is provided).
    #[arg(short = 'r', long = "read", num_args = 0..)]
    read: Vec<String>,

    /// Input read type.
    #[arg(short = 'd', long = "datatype", value_enum, default_value_t = DataType::Clr)]
    datatype: DataType,

    /// Optional reference genome in FASTA(.gz) format for reference-based evaluation.
    #[arg(long = "ref")]
    ref_genome: Option<PathBuf>,

    /// Number of threads for mapping and parallel contig analysis.
    #[arg(short = 't', long = "thread", default_value_t = 8)]
    thread: usize,

    /// Output directory.
    #[arg(short = 'o', long = "outpath", default_value = "./rustyspector_out/")]
    outpath: PathBuf,

    /// Preset for small or fragmented genomes (sets --min_contig_length=1000 and
    /// --min_contig_length_assemblyerror=10000 unless explicitly overridden).
    #[arg(long = "small_genome", alias = "fragmented", default_value_t = false)]
    small_genome: bool,

    /// Minimal length for a contig to be evaluated [default: 10000, or 1000 with --small_genome].
    #[arg(long = "min_contig_length")]
    min_contig_length: Option<u64>,

    /// Minimal contig length for structural assembly-error detection [default: 1000000, or 10000 with --small_genome].
    #[arg(long = "min_contig_length_assemblyerror")]
    min_contig_length_assemblyerror: Option<u64>,

    /// Minimal size (bp) for structural assembly errors.
    #[arg(long = "min_assembly_error_size", default_value_t = 50)]
    min_assembly_error_size: i64,

    /// Maximal size (bp) for structural assembly errors.
    #[arg(long = "max_assembly_error_size", default_value_t = 4_000_000)]
    max_assembly_error_size: i64,

    /// Minimal read-alignment depth for a contig base to be counted as valid in QV calculation [default: 20% of average depth].
    #[arg(long = "min_depth")]
    min_depth: Option<f64>,

    /// Maximal p-value for small-scale error identification [default: 0.01 for HiFi, 0.05 for others, depth-adjusted].
    #[arg(long = "pvalue")]
    pvalue: Option<f64>,

    /// Skip read-to-contig mapping (reuse an existing read_to_contig.bam).
    #[arg(long = "skip_read_mapping", default_value_t = false)]
    skip_read_mapping: bool,

    /// Skip large structural assembly-error detection.
    #[arg(long = "skip_structural_error", default_value_t = false)]
    skip_structural_error: bool,

    /// Skip small-scale (base-level) error detection.
    #[arg(long = "skip_base_error", default_value_t = false)]
    skip_base_error: bool,

    /// Path to minimap2 binary (overrides INSPECTOR_MINIMAP2 and PATH).
    #[arg(long = "minimap2")]
    minimap2: Option<String>,

    /// Use stock minimap2 from PATH instead of the default mm2-fast build.
    #[arg(long = "stock-minimap2", default_value_t = false)]
    stock_minimap2: bool,

    /// Path to samtools binary (overrides INSPECTOR_SAMTOOLS and PATH).
    #[arg(long = "samtools")]
    samtools: Option<String>,
}

fn main() {
    let args = Args::parse();

    if args.read.is_empty() && args.ref_genome.is_none() {
        eprintln!(
            "Error: provide at least one read file (-r/--read) or a reference genome (--ref)."
        );
        std::process::exit(1);
    }

    let min_contig_len =
        args.min_contig_length
            .unwrap_or(if args.small_genome { 1_000 } else { 10_000 });
    let min_contig_len_ae = args
        .min_contig_length_assemblyerror
        .unwrap_or(if args.small_genome { 10_000 } else { 1_000_000 });

    let minimap2_bin = tools::resolve_minimap2(args.minimap2.as_deref(), args.stock_minimap2);
    eprintln!("[rustyspector] minimap2: {minimap2_bin}");
    let samtools_bin =
        tools::resolve_tool(args.samtools.as_deref(), "INSPECTOR_SAMTOOLS", "samtools");

    let needs_minimap2 =
        (!args.read.is_empty() && !args.skip_read_mapping) || args.ref_genome.is_some();
    let needs_samtools = (!args.read.is_empty()
        && (!args.skip_read_mapping || !args.skip_base_error))
        || args.ref_genome.is_some();

    if needs_minimap2
        && let Err(e) = tools::check_tool(
            &minimap2_bin,
            "--version",
            "INSPECTOR_MINIMAP2 or --minimap2",
            "sequence alignment",
        )
    {
        eprintln!("Error: {e}");
        std::process::exit(1);
    }
    if needs_samtools
        && let Err(e) = tools::check_tool(
            &samtools_bin,
            "--version",
            "INSPECTOR_SAMTOOLS or --samtools",
            "BAM sorting/indexing/mpileup",
        )
    {
        eprintln!("Error: {e}");
        std::process::exit(1);
    }

    if let Err(e) = std::fs::create_dir_all(&args.outpath) {
        eprintln!("Error: cannot create output directory: {e}");
        std::process::exit(1);
    }

    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(args.thread.max(1))
        .build_global();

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
        min_contig_len,
        min_contig_len_ae,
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
        min_contig_len,
        info.total_length,
    );
    if info.map_contigs.is_empty() {
        eprintln!(
            "Warning: 0 contigs >= {} bp; try --small_genome or lower --min_contig_length.",
            min_contig_len
        );
    }
    if !args.read.is_empty() && !args.skip_structural_error && info.large_contigs.is_empty() {
        eprintln!(
            "Warning: 0 contigs >= {} bp; no structural errors will be detected \
             (use --small_genome or lower --min_contig_length_assemblyerror for small/fragmented genomes).",
            min_contig_len_ae
        );
    }
    stage_time!("contig_stats", t_contig);

    // Stage 2-6: read-based reference-free evaluation.
    if !args.read.is_empty() {
        if !args.skip_read_mapping {
            let t_map = Instant::now();
            if let Err(e) = mapping::run_mapping(
                &args.outpath,
                &args.read,
                args.thread.max(1),
                &minimap2_bin,
                &samtools_bin,
            ) {
                eprintln!("Error during read mapping: {e}");
                std::process::exit(1);
            }
            stage_time!("mapping_minimap2", t_map);
        }
        let t_mapinfo = Instant::now();
        let cov = match mapping::mapping_info(&args.outpath, &info, min_contig_len_ae) {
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

        let dt = args.datatype.as_str();
        let mut struct_bp = 0u64;
        if !args.skip_structural_error {
            let t_struct = Instant::now();
            struct_bp = match structural::detect(
                &args.outpath,
                &info,
                cov,
                dt,
                args.min_assembly_error_size,
                args.max_assembly_error_size,
            ) {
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
        }

        let mut base_count = 0u64;
        let mut validbase = info.total_length;
        if !args.skip_base_error {
            let t_base = Instant::now();
            match base_error::detect(
                &args.outpath,
                &info,
                cov,
                dt,
                &samtools_bin,
                args.min_depth,
                args.pvalue,
            ) {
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

        if base_count + struct_bp > 0 && validbase > 0 {
            let qv = -10.0 * ((base_count + struct_bp) as f64 / validbase as f64).log10();
            if let Err(e) = append_qv(&args.outpath, qv) {
                eprintln!("Error writing QV: {e}");
            } else {
                eprintln!("QV: {}", pyfmt::repr(qv));
            }
        }
    }

    // Optional reference-based evaluation (--ref).
    if let Some(ref_path) = &args.ref_genome {
        let t_ref = Instant::now();
        if let Err(e) = reference::run_reference_eval(
            &args.outpath,
            ref_path,
            &info,
            args.thread.max(1),
            args.min_assembly_error_size,
            args.max_assembly_error_size,
            &minimap2_bin,
            &samtools_bin,
        ) {
            eprintln!("Error during reference-based evaluation: {e}");
            std::process::exit(1);
        }
        eprintln!("Reference-based evaluation done.");
        stage_time!("reference_eval", t_ref);
    }

    stage_time!("TOTAL", t_start);
}

/// Append the QV line to summary_statistics (matches Python's "\nQV\t<v>\n").
fn append_qv(outpath: &std::path::Path, qv: f64) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = std::fs::OpenOptions::new()
        .append(true)
        .open(outpath.join("summary_statistics"))?;
    write!(f, "\nQV\t{}\n", pyfmt::repr(qv))
}
