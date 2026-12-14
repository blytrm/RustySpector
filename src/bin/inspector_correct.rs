//! # `inspector_correct` — correction binary
//!
//! Assembly-error correction based on an Inspector evaluation (Rust port of
//! `inspector-correct.py`). Reads the eval directory, corrects every contig in
//! parallel (base + structural errors), and writes `contig_corrected.fa` in the
//! original `valid_contig.fa` order.
//!
//! This is the second binary in the package (see `src/main.rs` for the first).
//! It reuses the library's `correct` module — the binary just does I/O,
//! grouping, and parallel scheduling.
//!
//! ## The headline design point: parallel work, deterministic output
//! Contigs are corrected concurrently with `rayon`, but the output file must be
//! byte-identical run-to-run. We reconcile the two by tagging each result with
//! its input index, collecting all results, then sorting by that index before
//! writing — so thread scheduling never affects the file. This is exactly what
//! makes the Rust port *more robust* than the original Python, whose
//! `multiprocessing` pool could silently drop or reorder work (see docs/results).

use std::collections::HashMap;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};

use clap::Parser;

/// Command-line arguments, mirroring `inspector-correct.py`.
#[derive(Parser)]
#[command(
    name = "rustyspector-correct",
    version,
    about = "Assembly error correction based on RustySpector/Inspector evaluation"
)]
struct CorrectArgs {
    /// Inspector/RustySpector evaluation directory (original file names required).
    #[arg(short = 'i', long = "inspector", required = true)]
    inspector: PathBuf,

    /// Read type used for evaluation (pacbio-raw, pacbio-hifi, pacbio-corr, nano-raw, nano-corr).
    #[arg(long = "datatype", required = true)]
    datatype: String,

    /// Output directory. Defaults to the inspector directory.
    #[arg(short = 'o', long = "outpath")]
    outpath: Option<PathBuf>,

    /// Maximal runtime for local assembly with Flye, in seconds.
    #[arg(long = "flyetimeout", default_value_t = 1200)]
    flyetimeout: u64,

    /// Do not correct structural errors.
    #[arg(long = "skip_structural", default_value_t = false)]
    skip_structural: bool,

    /// Do not correct base errors.
    #[arg(long = "skip_baseerror", default_value_t = false)]
    skip_baseerror: bool,

    /// Number of threads.
    #[arg(short = 't', long = "thread", default_value_t = 8)]
    thread: usize,

    /// Path to flye binary (overrides INSPECTOR_FLYE and PATH).
    #[arg(long = "flye")]
    flye: Option<String>,

    /// Path to minimap2 binary (overrides INSPECTOR_MINIMAP2 and PATH).
    #[arg(long = "minimap2")]
    minimap2: Option<String>,

    /// Use stock minimap2 from PATH instead of the default mm2-fast build.
    #[arg(long = "stock-minimap2", default_value_t = false)]
    stock_minimap2: bool,
}

/// Read `valid_contig.fa`, preserving order. Name is the whole header line
/// (trimmed of `\r`), sequence is the single line that follows it, matching
/// how Inspector writes this file (inspector-correct.py:58-64).
fn read_valid_contigs(inspector: &Path) -> std::io::Result<Vec<(String, String)>> {
    let text = fs::read_to_string(inspector.join("valid_contig.fa"))?;
    let mut contigs = Vec::new();
    for chunk in text.split('>').skip(1) {
        let mut lines = chunk.split('\n');
        let name = lines
            .next()
            .unwrap_or("")
            .trim_end_matches('\r')
            .to_string();
        let seq = lines
            .next()
            .unwrap_or("")
            .trim_end_matches('\r')
            .to_string();
        contigs.push((name, seq));
    }
    Ok(contigs)
}

/// `content.split('\n')[1:-1]` — drop the header line and the trailing
/// (post-final-newline) empty element.
fn drop_header_and_trailing(text: &str) -> Vec<String> {
    let parts: Vec<&str> = text.split('\n').collect();
    if parts.len() < 2 {
        return Vec::new();
    }
    parts[1..parts.len() - 1]
        .iter()
        .map(|s| s.to_string())
        .collect()
}

/// Read an error bed file's data lines, or an empty list if skipped/missing.
fn read_bed_lines(inspector: &Path, filename: &str, skip: bool) -> Vec<String> {
    if skip {
        return Vec::new();
    }
    match fs::read_to_string(inspector.join(filename)) {
        Ok(text) => drop_header_and_trailing(&text),
        Err(_) => {
            eprintln!("Warning: {filename} not found. Continuing without it.");
            Vec::new()
        }
    }
}

/// Group bed lines by contig name (column 0), seeded with every contig.
fn group_by_contig(contigs: &[(String, String)], lines: &[String]) -> HashMap<String, Vec<String>> {
    let mut grouped: HashMap<String, Vec<String>> = contigs
        .iter()
        .map(|(name, _)| (name.clone(), Vec::new()))
        .collect();
    for line in lines {
        let key = line.split('\t').next().unwrap_or("").to_string();
        // `.entry(key).or_default()` is the canonical "get-or-insert" for a
        // HashMap: it returns a mutable ref to the value for `key`, inserting a
        // default (empty Vec) first if absent — one lookup instead of a
        // contains/get/insert dance. Here the map is pre-seeded with every
        // contig, so a key outside that set (shouldn't happen) is tolerated.
        grouped.entry(key).or_default().push(line.clone());
    }
    grouped
}

/// Correct every contig in parallel, then write `contig_corrected.fa` in
/// `valid_contig.fa` order (inspector-correct.py:111-128).
#[allow(clippy::too_many_arguments)]
fn correct_all(
    outpath: &Path,
    contigs: &[(String, String)],
    snpctg: &HashMap<String, Vec<String>>,
    aectg: &HashMap<String, Vec<String>>,
    bam: &Path,
    datatype: &str,
    thread: usize,
    flyetimeout: u64,
    flye_bin: &str,
    minimap2_bin: &str,
) -> std::io::Result<()> {
    // Two-level parallelism with a fixed total Flye budget of `thread/4`
    // concurrent Flye jobs (each uses 4 internal threads). Contigs run across a
    // pool of that size; each contig's findpos runs `flye_conc` Flye jobs at
    // once. For many-contig assemblies (e.g. hmaj, 1717 contigs) flye_conc=1 and
    // the across-contig pool saturates the budget. For few-contig assemblies it
    // rises so the budget is still used (I1: avoids serializing all of a single
    // contig's structural loci onto one core).
    let total_flye = (thread / 4).max(1);
    let ae_contigs = contigs
        .iter()
        .filter(|(n, _)| aectg.get(n).is_some_and(|v| !v.is_empty()))
        .count()
        .max(1);
    let pool_size = total_flye;
    let flye_conc = (total_flye / ae_contigs.min(total_flye)).max(1);

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(pool_size)
        .build()
        .expect("failed to build contig thread pool");

    // `pool.install(closure)` runs the closure so that any rayon calls inside it
    // use THIS pool (sized `pool_size`) rather than the global one — that's how
    // we cap the number of concurrent Flye jobs.
    let mut results: Vec<Option<String>> = pool.install(|| {
        use rayon::prelude::*;
        // `.par_iter()` turns the sequential contig slice into a parallel
        // iterator: rayon splits the work across the pool's threads. `.enumerate()`
        // pairs each contig with its position `i` so we can restore order later.
        let mut out: Vec<(usize, String)> = contigs
            .par_iter()
            .enumerate()
            .map(|(i, (name, seq))| {
                // `.cloned()` copies the `Vec<String>` out of the shared map so
                // this thread owns its inputs (the maps are borrowed read-only
                // and shared across threads); `unwrap_or_default()` yields an
                // empty Vec for a contig with no errors of that kind.
                let aeset = aectg.get(name).cloned().unwrap_or_default();
                let snpset = snpctg.get(name).cloned().unwrap_or_default();
                let corrected = rustyspector::correct::error_correction_large_with_tools(
                    name,
                    seq,
                    &aeset,
                    snpset,
                    bam,
                    outpath,
                    datatype,
                    flye_conc,
                    flyetimeout,
                    flye_bin,
                    minimap2_bin,
                );
                (i, corrected)
            })
            .collect(); // rayon gathers the per-thread results into one Vec.
        out.sort_by_key(|(i, _)| *i); // restore valid_contig.fa order (determinism)
        out.into_iter().map(|(_, s)| Some(s)).collect()
    });

    let mut f = fs::File::create(outpath.join("contig_corrected.fa"))?;
    for (i, (name, _)) in contigs.iter().enumerate() {
        // `.take()` moves the `String` OUT of the `Option`, leaving `None`
        // behind. This lets us hand ownership to `writeln!` without cloning the
        // (possibly multi-megabyte) corrected contig — a zero-copy handoff.
        let corrected = results[i].take().unwrap_or_default();
        writeln!(f, ">{name}\n{corrected}")?;
    }
    Ok(())
}

/// Flye read types accepted for structural correction (inspector-correct.py:49).
const VALID_DATATYPES: [&str; 5] = [
    "pacbio-raw",
    "pacbio-hifi",
    "pacbio-corr",
    "nano-raw",
    "nano-corr",
];

fn main() {
    let args = CorrectArgs::parse();

    // Reject bad --datatype up front (inspector-correct.py:49-51): otherwise it
    // reaches `flye --<bad>` and every structural correction fails silently.
    if !VALID_DATATYPES.contains(&args.datatype.as_str()) {
        eprintln!(
            "Error: --datatype '{}' not valid. Supported: {}.",
            args.datatype,
            VALID_DATATYPES.join(", ")
        );
        std::process::exit(1);
    }

    let flye_bin =
        rustyspector::tools::resolve_tool(args.flye.as_deref(), "INSPECTOR_FLYE", "flye");
    let minimap2_bin =
        rustyspector::tools::resolve_minimap2(args.minimap2.as_deref(), args.stock_minimap2);
    eprintln!("[rustyspector-correct] minimap2: {minimap2_bin}");

    if !args.skip_structural {
        if let Err(e) = rustyspector::tools::check_tool(
            &flye_bin,
            "--version",
            "INSPECTOR_FLYE or --flye",
            "structural local reassembly",
        ) {
            eprintln!("Error: {e}");
            std::process::exit(1);
        }
        if let Err(e) = rustyspector::tools::check_tool(
            &minimap2_bin,
            "--version",
            "INSPECTOR_MINIMAP2 or --minimap2",
            "structural contig realignment",
        ) {
            eprintln!("Error: {e}");
            std::process::exit(1);
        }
    }

    let outpath = args
        .outpath
        .clone()
        .unwrap_or_else(|| args.inspector.clone());

    if let Err(e) = fs::create_dir_all(&outpath) {
        eprintln!("Error: cannot create output directory: {e}");
        std::process::exit(1);
    }

    let contigs = match read_valid_contigs(&args.inspector) {
        Ok(c) => c,
        Err(e) => {
            eprintln!(
                "Error: Contig file not valid. Please keep original file name in the inspector output directory.\n\
                 Check if file is valid: {} ({e})",
                args.inspector.join("valid_contig.fa").display()
            );
            std::process::exit(1);
        }
    };

    let snp_lines = read_bed_lines(
        &args.inspector,
        "small_scale_error.bed",
        args.skip_baseerror,
    );
    let ae_lines = read_bed_lines(
        &args.inspector,
        "structural_error.bed",
        args.skip_structural,
    );
    let snpctg = group_by_contig(&contigs, &snp_lines);
    let aectg = group_by_contig(&contigs, &ae_lines);

    let bam = args.inspector.join("read_to_contig.bam"); // inspector-correct.py:105
    if let Err(e) = correct_all(
        &outpath,
        &contigs,
        &snpctg,
        &aectg,
        &bam,
        &args.datatype,
        args.thread,
        args.flyetimeout,
        &flye_bin,
        &minimap2_bin,
    ) {
        eprintln!("Error writing contig_corrected.fa: {e}");
        std::process::exit(1);
    }
}
