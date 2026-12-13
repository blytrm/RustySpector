//! Structural error **correction**: for each structural error, gather the reads
//! that support it, locally re-assemble that region with **Flye**, align the
//! new sequence back with **minimap2**, and splice the fix into the contig.
//! Rust port of denovo_correct.py:55-152 (`call_flye_timeout`, `call_flye`,
//! `findpos`) plus the splice logic.
//!
//! This is the "shell out to real bioinformatics tools" half of correction: the
//! heavy lifting is done by Flye/minimap2 child processes, and our job is to
//! prepare their inputs, run them with a timeout, and stitch the results in.
//! Because Flye's local assembly is non-deterministic, this stage is verified
//! *functionally* (errors must drop), not byte-for-byte — see the unit tests.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use noodles_core::{Position, Region};
use noodles_sam::alignment::record::cigar::op::Kind as SamKind;

use crate::structural::{IdxReader, open_indexed};

fn col(s: &str, i: usize) -> &str {
    s.split('\t').nth(i).unwrap_or("")
}

/// One structural-error record's assembly-relevant fields, as parsed from a
/// `structural_error.bed` line (denovo_correct.py:80-104).
///
/// `#[derive(Debug, PartialEq)]` auto-generates two traits: `Debug` enables
/// `{:?}` printing (and thus `assert_eq!`'s failure messages), and `PartialEq`
/// enables `==`. Both exist purely so the unit tests can compare a parsed
/// `AeFields` against an expected one — a common "derive it for testability" move.
#[derive(Debug, PartialEq)]
struct AeFields {
    readgroup: Vec<String>,
    aestart: i64,
    aeend: i64,
    aesize: String,
    aeinfo: String,
}

/// Parse one `aeset` line into its assembly fields, or `None` to skip it
/// (Inversion; denovo_correct.py:81-82). `ctg` is the fixed contig for the
/// whole `aeset` (Python's `ctg = aeset[0].split('\t')[0]`).
fn parse_ae_line(ctg: &str, c: &str) -> Option<AeFields> {
    if c.contains("Inversion") {
        return None;
    }
    if c.contains("HaplotypeSwitch") {
        // denovo_correct.py:84-97: pick the higher-support haplotype side.
        let mut counts = col(c, 11).split(';');
        let a: i64 = counts.next().unwrap_or("0").parse().unwrap_or(0);
        let b: i64 = counts.next().unwrap_or("0").parse().unwrap_or(0);
        let side = if a >= b { 0 } else { 1 }; // 0 = exp, 1 = col
        let tag = if side == 0 { "exp" } else { "col" };
        let readgroup = col(c, 10)
            .split(':')
            .nth(side)
            .unwrap_or("")
            .split(';')
            .map(str::to_string)
            .collect();
        let aestart: i64 = col(c, 1)
            .split(';')
            .nth(side)
            .unwrap_or("0")
            .parse()
            .unwrap_or(0);
        let aeend: i64 = col(c, 2)
            .split(';')
            .nth(side)
            .unwrap_or("0")
            .parse()
            .unwrap_or(0);
        let aesize = col(c, 5)
            .split('=')
            .nth(1)
            .unwrap_or("")
            .split(';')
            .nth(side)
            .unwrap_or("")
            .to_string();
        let aeinfo = format!("{ctg}__{aestart}__{aeend}__{aesize}__{tag}");
        Some(AeFields {
            readgroup,
            aestart,
            aeend,
            aesize,
            aeinfo,
        })
    } else {
        // denovo_correct.py:99-104: plain Expansion/Collapse.
        let readgroup = col(c, 10).split(';').map(str::to_string).collect();
        let aestart: i64 = col(c, 1).parse().unwrap_or(0);
        let aeend: i64 = col(c, 2).parse().unwrap_or(0);
        let aesize = col(c, 5)
            .split('=')
            .nth(1)
            .unwrap_or("")
            .split(';')
            .next()
            .unwrap_or("")
            .to_string();
        let tag = if c.contains("Exp") { "exp" } else { "col" };
        let aeinfo = format!("{ctg}__{aestart}__{aeend}__{aesize}__{tag}");
        Some(AeFields {
            readgroup,
            aestart,
            aeend,
            aesize,
            aeinfo,
        })
    }
}

/// `snpsetshift`: base-corrected snpset rows containing 'Small', sorted by
/// `int(col1)` (denovo_correct.py:74-75, `sort_snp` at 9-10).
fn snpset_shift(snpset: &[String]) -> Vec<String> {
    let mut v: Vec<String> = snpset
        .iter()
        .filter(|c| c.contains("Small"))
        .cloned()
        .collect();
    v.sort_by_key(|c| col(c, 1).parse::<i64>().unwrap_or(0));
    v
}

/// Cumulative base-correction shift to apply to a structural-error position,
/// from the small-error edits upstream of `aestart` (denovo_correct.py:141-149).
fn shiftpos(snpsetshift: &[String], aestart: i64) -> i64 {
    let mut shift = 0i64;
    for d in snpsetshift {
        if col(d, 2).parse::<i64>().unwrap_or(0) <= aestart {
            if d.contains("SmallCollapse") {
                shift += col(d, 4).len() as i64;
            } else {
                shift -= col(d, 3).len() as i64;
            }
        } else {
            break;
        }
    }
    shift
}

/// `''.join(text.split('>')[1:][k].split('\n')[1:-1])` for a single-contig
/// FASTA body: drop the header line and the trailing (post-final-newline)
/// empty element, concatenate the rest.
fn fasta_body(contig_text: &str) -> String {
    let lines: Vec<&str> = contig_text.split('\n').collect();
    if lines.len() <= 2 {
        return String::new();
    }
    lines[1..lines.len() - 1].concat()
}

/// Fetch supporting reads for one error from the BAM and write the Flye
/// input FASTA (denovo_correct.py:106-114).
fn write_read_fasta(
    reader: &mut IdxReader,
    header: &noodles_sam::Header,
    ctg: &str,
    f: &AeFields,
    ws: &Path,
) -> std::io::Result<()> {
    let start0 = (f.aestart - 2000).max(0);
    let end0 = (f.aeend + 2000).max(1);
    let region = Region::new(
        ctg,
        Position::try_from((start0 + 1) as usize).unwrap()
            ..=Position::try_from(end0 as usize).unwrap(),
    );
    let readgroup: HashSet<&str> = f.readgroup.iter().map(String::as_str).collect();

    let mut out = BufWriter::new(fs::File::create(
        ws.join(format!("read_ass_{}.fa", f.aeinfo)),
    )?);
    for result in reader.query(header, &region)?.records() {
        let record = result?;
        let name =
            String::from_utf8_lossy(record.name().map(|n| n.as_ref()).unwrap_or(b"")).into_owned();
        if !readgroup.contains(name.as_str()) || record.flags().bits() > 16 {
            continue;
        }
        let seq: String = record.sequence().iter().map(|b| b as char).collect();
        writeln!(out, ">{name}\n{seq}")?;
    }
    Ok(())
}

/// Run Flye on one error's read FASTA, killing it if it runs past `timeout`.
/// Port of `call_flye`/`call_flye_timeout` (denovo_correct.py:55-70): on
/// timeout the Python raises inside a worker whose result is never
/// `.get()`-ed, so the exception is silently swallowed and the assembly
/// simply never completes; here we kill the child so it doesn't linger.
fn run_flye(flye_bin: &str, datatype: &str, ws: &Path, aeinfo: &str, timeout: Duration) {
    let infa = ws.join(format!("read_ass_{aeinfo}.fa"));
    let outdir = ws.join(format!("flye_out_{aeinfo}"));
    let mut child = match Command::new(flye_bin)
        .arg(format!("--{datatype}"))
        .arg(&infa)
        .arg("-o")
        .arg(&outdir)
        .arg("-t")
        .arg("4")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
    {
        Ok(c) => c,
        Err(e) => {
            eprintln!("Warning: failed to spawn flye for {aeinfo}: {e}");
            return;
        }
    };
    // Poll-with-timeout loop. `spawn()` returned immediately (the child runs
    // concurrently in its own OS process); we now wait for it WITHOUT blocking
    // forever. `try_wait()` is the non-blocking check of the child's status:
    //   - `Ok(Some(status))` — it exited; we're done.
    //   - `Ok(None)`         — still running; if we're past the deadline, `kill`
    //                          it (send SIGKILL) then `wait` to reap the zombie
    //                          (a killed child must be waited on or it lingers in
    //                          the process table); otherwise sleep 200 ms and
    //                          re-poll so we don't spin the CPU.
    // Match guards (`if start.elapsed() >= timeout`) let one arm branch on both
    // the pattern AND a runtime condition.
    let start = Instant::now();
    loop {
        match child.try_wait() {
            Ok(Some(_)) => return,
            Ok(None) if start.elapsed() >= timeout => {
                println!("Flye assembly time out for {aeinfo}"); // py:62
                let _ = child.kill();
                let _ = child.wait();
                return;
            }
            Ok(None) => std::thread::sleep(Duration::from_millis(200)),
            Err(_) => return,
        }
    }
}

/// Collect one error's Flye output: append its single contig (if unique) to
/// `new_contig_<ctg>.fa`, then remove the flye_out dir (denovo_correct.py:
/// 123-139). Returns `false` if `assembly.fasta` couldn't be read at all
/// (Python's `except: ... continue`, which drops the error from `new`).
fn collect_assembly(ws: &Path, ctg: &str, aeinfo: &str) -> bool {
    let flye_out = ws.join(format!("flye_out_{aeinfo}"));
    let ok = match fs::read_to_string(flye_out.join("assembly.fasta")) {
        Ok(text) => {
            let contigs: Vec<&str> = text.split('>').skip(1).collect();
            if contigs.len() == 1 {
                let seq = fasta_body(contigs[0]);
                if let Ok(mut f) = fs::OpenOptions::new()
                    .create(true)
                    .append(true)
                    .open(ws.join(format!("new_contig_{ctg}.fa")))
                {
                    let _ = writeln!(f, ">{aeinfo}__newctg\n{seq}");
                }
            } else {
                println!("Inspector Multi/No Alignment {aeinfo}");
            }
            true
        }
        Err(_) => {
            println!("Inspector Assembly Fail {aeinfo}");
            false
        }
    };
    let _ = fs::remove_dir_all(&flye_out);
    ok
}

/// For each structural error in `aeset`, fetch its supporting reads, run a
/// Flye local assembly, and collect the results into shifted structural
/// records. Port of `findpos` (denovo_correct.py:73-152).
pub fn findpos(
    aeset: &[String],
    snpset: &[String],
    bam_path: &Path,
    out: &Path,
    datatype: &str,
    thread: usize,
    flyetimeout: u64,
) -> Vec<String> {
    let flye_bin = crate::tools::resolve_tool(None, "INSPECTOR_FLYE", "flye");
    findpos_with_flye(
        aeset,
        snpset,
        bam_path,
        out,
        datatype,
        thread,
        flyetimeout,
        &flye_bin,
    )
}

#[allow(clippy::too_many_arguments)]
pub fn findpos_with_flye(
    aeset: &[String],
    snpset: &[String],
    bam_path: &Path,
    out: &Path,
    datatype: &str,
    thread: usize,
    flyetimeout: u64,
    flye_bin: &str,
) -> Vec<String> {
    let Some(first) = aeset.first() else {
        return Vec::new();
    };
    let ctg = col(first, 0).to_string();

    let ws = out.join("assemble_workspace");
    if let Err(e) = fs::create_dir_all(&ws) {
        eprintln!("Error: cannot create assemble_workspace: {e}");
        return Vec::new();
    }

    // Parse every non-Inversion record, preserving aeset order — Python's
    // aeinfolist dict preserves insertion order (denovo_correct.py:79-104).
    let aeinfolist: Vec<(&String, AeFields)> = aeset
        .iter()
        .filter_map(|c| parse_ae_line(&ctg, c).map(|f| (c, f)))
        .collect();

    // Fetch supporting reads per error (denovo_correct.py:106-114). One BAM
    // handle reused sequentially across errors, mirroring the single
    // `pysam.AlignmentFile` opened once at the top of findpos.
    match open_indexed(bam_path) {
        Ok((mut reader, header)) => {
            for (_, f) in &aeinfolist {
                if let Err(e) = write_read_fasta(&mut reader, &header, &ctg, f, &ws) {
                    eprintln!("Warning: read fetch failed for {}: {e}", f.aeinfo);
                }
            }
        }
        Err(e) => {
            eprintln!("Error: cannot open BAM {}: {e}", bam_path.display());
            return Vec::new();
        }
    }

    // Run Flye per error, concurrently capped at `thread` (denovo_correct.py:
    // 116-121: `multiprocessing.Pool(thread)`). Each Flye invocation itself
    // uses 4 threads (-t 4 above).
    let timeout = Duration::from_secs(flyetimeout);
    let run_all = || {
        for (_, f) in &aeinfolist {
            run_flye(flye_bin, datatype, &ws, &f.aeinfo, timeout);
        }
    };
    match rayon::ThreadPoolBuilder::new()
        .num_threads(thread.max(1))
        .build()
    {
        Ok(pool) => pool.install(|| {
            use rayon::prelude::*;
            aeinfolist
                .par_iter()
                .for_each(|(_, f)| run_flye(flye_bin, datatype, &ws, &f.aeinfo, timeout));
        }),
        Err(_) => run_all(),
    }

    // Collect assemblies + shiftpos, in aeinfolist (== aeset) order for
    // stable output (denovo_correct.py:123-152).
    let snpsetshift = snpset_shift(snpset);
    let mut new: Vec<String> = Vec::new();
    for (c, f) in &aeinfolist {
        if !collect_assembly(&ws, &ctg, &f.aeinfo) {
            continue; // Assembly Fail -> record dropped, matching Python's `continue`.
        }
        let shift = shiftpos(&snpsetshift, f.aestart);
        new.push(format!(
            "{}\t{}\t{}\t{}\t{}\t{}",
            ctg,
            f.aestart + shift,
            f.aeend + shift,
            col(c, 4),
            f.aesize,
            f.aeinfo
        ));
    }
    new
}

// ---- ae_correction: minimap2 realign + splice (denovo_correct.py:155-310) ----

/// Python negative-aware slice: negative indices count from the end (as in
/// `s[start:end]`), then clamp into `[0, len]`. Needed for `newpart[-100:]` /
/// `oldpart[-110:-10]` in substitute_seq; base.rs's `py_slice` only covers the
/// forward (non-negative) case.
fn py_nslice(s: &[u8], start: i64, end: i64) -> &[u8] {
    let len = s.len() as i64;
    let norm = |i: i64| (if i < 0 { i + len } else { i }).clamp(0, len);
    let (start, end) = (norm(start), norm(end));
    if start >= end {
        &[]
    } else {
        &s[start as usize..end as usize]
    }
}

/// check_same (denovo_correct.py:236-243): count matching bytes over len(a).
/// Python raises IndexError if `b` is shorter than `a`; a short `b` here just
/// contributes no match for the missing positions (never hit with the
/// 100-byte slices substitute_seq uses).
fn check_same(a: &[u8], b: &[u8]) -> usize {
    (0..a.len()).filter(|&i| b.get(i) == Some(&a[i])).count()
}

/// substitute_seq (denovo_correct.py:155-180): splice `newseq[newstart:newend]`
/// into `ctgseq`'s `[ctgstart-1000, ctgend+1000]` window, snapping the splice
/// boundary by up to +-5bp per side if that improves the 100bp flank match.
fn substitute_seq(
    ctgseq: &str,
    newseq: &str,
    ctgstart: i64,
    ctgend: i64,
    newstart: i64,
    newend: i64,
    diffsize: i64,
) -> (String, bool) {
    let cbytes = ctgseq.as_bytes();
    let newpart = py_nslice(newseq.as_bytes(), newstart, newend);
    let oldpart = py_nslice(cbytes, ctgstart - 1000 - 10, ctgend + 1000 + 10);

    let realdiff = newpart.len() as i64 - oldpart.len() as i64;
    // Rust's f64 division never panics on diffsize==0 (unlike Python's
    // ZeroDivisionError), so no extra guard is needed for the ratio itself.
    let ratio = realdiff as f64 / diffsize as f64;
    if !(0.5..=2.0).contains(&ratio) && (diffsize - realdiff).abs() > 300 && realdiff * diffsize > 0
    {
        return (ctgseq.to_string(), false);
    }

    let np_len = newpart.len() as i64;
    let mut shift1 = 0i64;
    let mut leftside = check_same(py_nslice(newpart, 0, 100), py_nslice(oldpart, 10, 110));
    if leftside < 90 {
        for s in -5..5 {
            shift1 = s;
            leftside = check_same(
                py_nslice(newpart, 0, 100),
                py_nslice(oldpart, 10 + s, 110 + s),
            );
            if leftside >= 90 {
                break;
            }
        }
    }
    let mut shift2 = 0i64;
    let mut rightside = check_same(
        py_nslice(newpart, -100, np_len),
        py_nslice(oldpart, -110, -10),
    );
    if rightside < 90 {
        for s in -5..5 {
            shift2 = s;
            rightside = check_same(
                py_nslice(newpart, -100, np_len),
                py_nslice(oldpart, -110 + s, -10 + s),
            );
            if rightside >= 90 {
                break;
            }
        }
    }

    let mut out = Vec::with_capacity(cbytes.len());
    if leftside >= 90 && rightside >= 90 {
        out.extend_from_slice(py_nslice(cbytes, 0, ctgstart - 1000 + shift1));
        out.extend_from_slice(newpart);
        out.extend_from_slice(py_nslice(
            cbytes,
            ctgend + 1000 + shift2,
            cbytes.len() as i64,
        ));
    } else {
        out.extend_from_slice(py_nslice(cbytes, 0, ctgstart - 1000));
        out.extend_from_slice(newpart);
        out.extend_from_slice(py_nslice(cbytes, ctgend + 1000, cbytes.len() as i64));
    }
    (String::from_utf8(out).unwrap(), true)
}

/// One SAM alignment record's fields needed by ae_correct_*/aligned-pairs.
struct SamAln {
    query_name: String,
    ref_start: i64, // 0-based, pysam reference_start
    ref_end: i64,   // 0-based exclusive, pysam reference_end
    cigar: Vec<(char, i64)>,
    query_seq: String,
}

fn cigar_kind_char(k: SamKind) -> char {
    match k {
        SamKind::Match => 'M',
        SamKind::Insertion => 'I',
        SamKind::Deletion => 'D',
        SamKind::Skip => 'N',
        SamKind::SoftClip => 'S',
        SamKind::HardClip => 'H',
        SamKind::Pad => 'P',
        SamKind::SequenceMatch => '=',
        SamKind::SequenceMismatch => 'X',
    }
}

/// Parse one text-SAM record into a `SamAln`, or `None` if it can't be (bad
/// CIGAR / missing position). Callers already skip flag==4 (unmapped) first.
fn parse_sam_aln(record: &noodles_sam::Record) -> Option<SamAln> {
    let query_name =
        String::from_utf8_lossy(record.name().map(|n| n.as_ref()).unwrap_or(b"")).into_owned();
    let ref_start = match record.alignment_start() {
        Some(Ok(p)) => usize::from(p) as i64 - 1,
        _ => return None,
    };
    let mut cigar = Vec::new();
    for op in record.cigar().iter() {
        let op = op.ok()?;
        cigar.push((cigar_kind_char(op.kind()), op.len() as i64));
    }
    let reflen: i64 = cigar
        .iter()
        .filter(|(c, _)| matches!(c, 'M' | 'D' | 'N' | '=' | 'X'))
        .map(|(_, n)| *n)
        .sum();
    let query_seq = String::from_utf8_lossy(record.sequence().as_ref()).into_owned();
    Some(SamAln {
        query_name,
        ref_start,
        ref_end: ref_start + reflen,
        cigar,
        query_seq,
    })
}

/// `read.get_aligned_pairs()`-equivalent, narrowed to what ae_correct_* needs:
/// the read position whose reference position equals `target`. M/=/X advance
/// both and can match; I/S advance the read only; D/N advance the reference
/// only (never yield a usable read position -- Python's `c[0]` would be
/// `None` there, which the `!=0`-guarded callers below then use as an
/// implicit slice-start of 0; we fold that into "not found" since it can't
/// produce a valid splice coordinate here); H/P advance neither
/// (denovo_correct.py:182-190, 198-210).
fn read_pos_at_ref(cigar: &[(char, i64)], ref_start: i64, target: i64) -> Option<i64> {
    let mut read = 0i64;
    let mut refp = ref_start;
    for &(op, len) in cigar {
        match op {
            'M' | '=' | 'X' => {
                if (refp..refp + len).contains(&target) {
                    return Some(read + (target - refp));
                }
                read += len;
                refp += len;
            }
            'I' | 'S' => read += len,
            'D' | 'N' => refp += len,
            _ => {} // H, P: no advance
        }
    }
    None
}

/// ae_correct_within (denovo_correct.py:182-195).
fn ae_correct_within(seq: &str, read: &SamAln, start: i64, end: i64, size: i64) -> (String, bool) {
    // readstart/readend default to 0 ("not found"), the same falsy sentinel
    // Python's `readstart=0` init uses -- including its quirk that an actual
    // match at read position 0 also reads as "not found".
    let readstart = read_pos_at_ref(&read.cigar, read.ref_start, start - 1000).unwrap_or(0);
    let readend = read_pos_at_ref(&read.cigar, read.ref_start, end + 1000).unwrap_or(0);
    if readstart != 0 && readend != 0 {
        substitute_seq(seq, &read.query_seq, start, end, readstart, readend, size)
    } else {
        (seq.to_string(), false)
    }
}

/// ae_correct_between (denovo_correct.py:198-215).
fn ae_correct_between(
    seq: &str,
    align: &[SamAln],
    start: i64,
    end: i64,
    size: i64,
) -> (String, bool) {
    let mut readstart = 0i64;
    let mut readend = 0i64;
    for c in align {
        if c.ref_start < start - 1000
            && c.ref_end > start - 100
            && let Some(rp) = read_pos_at_ref(&c.cigar, c.ref_start, start - 1000)
        {
            readstart = rp;
        }
        if c.ref_start < end + 100
            && c.ref_end > end + 1000
            && let Some(rp) = read_pos_at_ref(&c.cigar, c.ref_start, end + 1000)
        {
            readend = rp;
        }
    }
    if readstart != 0 && readend != 0 {
        substitute_seq(
            seq,
            &align[0].query_seq,
            start,
            end,
            readstart,
            readend,
            size,
        )
    } else {
        (seq.to_string(), false)
    }
}

/// ae_correct_expcol (denovo_correct.py:218-234).
fn ae_correct_expcol(seq: &str, align: &[SamAln], aetype: &str) -> (String, bool) {
    let aeinfo = &align[0].query_name;
    let parts: Vec<&str> = aeinfo.split("__").collect();
    let start: i64 = parts.get(1).and_then(|s| s.parse().ok()).unwrap_or(0);
    let end: i64 = parts.get(2).and_then(|s| s.parse().ok()).unwrap_or(0);
    let raw: i64 = parts.get(3).and_then(|s| s.parse().ok()).unwrap_or(0);
    let size = if aetype == "exp" { -raw } else { raw };

    for read in align {
        if read.ref_start < start - 1000 && end + 1000 < read.ref_end {
            return ae_correct_within(seq, read, start, end, size);
        }
    }
    if align.len() < 2 {
        return (seq.to_string(), false);
    }
    ae_correct_between(seq, align, start, end, size)
}

/// sortctg (denovo_correct.py:245-246).
fn sortctg(name: &str) -> i64 {
    name.split("__")
        .nth(1)
        .and_then(|s| s.parse().ok())
        .unwrap_or(0)
}

fn shell_quote(s: &str) -> String {
    format!("'{}'", s.replace('\'', "'\\''"))
}

/// Apply ae_correct_expcol for the 'exp' and/or 'col' groups sharing this
/// query name -- both checks run independently, matching Python's two
/// separate `if`s (denovo_correct.py:288-295 / 299-306) rather than an
/// if/else, so a query name that (pathologically) contains both substrings
/// gets corrected twice, same as Python would.
fn flush_group(ctgseq: &mut String, lastreadname: &str, samectg: &[SamAln], numcorr: &mut usize) {
    if samectg.is_empty() {
        return;
    }
    if lastreadname.contains("exp") {
        let (s, corr) = ae_correct_expcol(ctgseq, samectg, "exp");
        *ctgseq = s;
        if corr {
            *numcorr += 1;
        }
    }
    if lastreadname.contains("col") {
        let (s, corr) = ae_correct_expcol(ctgseq, samectg, "col");
        *ctgseq = s;
        if corr {
            *numcorr += 1;
        }
    }
}

/// Align the Flye-assembled new contigs (from `findpos`) back to the old
/// contig with minimap2, then splice each accepted correction into `ctgseq`.
/// Port of `ae_correction` (denovo_correct.py:249-310) -- reachable path
/// only; the function's Python body ends at its `return` on line 310, so
/// lines 312+ (dead code) are not ported.
pub fn ae_correction(ctgseq: String, aeset: &[String], out: &Path) -> (String, usize) {
    let minimap2 = crate::tools::resolve_tool(None, "INSPECTOR_MINIMAP2", "minimap2");
    ae_correction_with_minimap2(ctgseq, aeset, out, &minimap2)
}

pub fn ae_correction_with_minimap2(
    mut ctgseq: String,
    aeset: &[String],
    out: &Path,
    minimap2: &str,
) -> (String, usize) {
    let Some(first) = aeset.first() else {
        return (ctgseq, 0);
    };
    let ctg = col(first, 0).to_string();
    let ws = out.join("assemble_workspace");

    // py:252-254
    let old_fa = ws.join(format!("old_contig_{ctg}.fa"));
    if let Err(e) = fs::write(&old_fa, format!(">old_ctg_{ctg}\n{ctgseq}\n")) {
        eprintln!("Error: cannot write {}: {e}", old_fa.display());
        return (ctgseq, 0);
    }

    // py:256-258: missing new_contig file -> (ctgseq, 0), no Flye output.
    let new_fa = ws.join(format!("new_contig_{ctg}.fa"));
    let text = match fs::read_to_string(&new_fa) {
        Ok(t) => t,
        Err(_) => return (ctgseq, 0),
    };

    // py:259-263
    let mut newcontig: HashMap<String, String> = HashMap::new();
    let mut ctgname: Vec<String> = Vec::new();
    for c in text.split('>').skip(1) {
        let mut lines = c.split('\n');
        let name = lines.next().unwrap_or("").to_string();
        let cseq = lines.next().unwrap_or("").to_string();
        ctgname.push(name.clone());
        newcontig.insert(name, cseq);
    }

    // py:264-268: sort DESC by int(name.split('__')[1]), rewrite the file in
    // that order.
    ctgname.sort_by_key(|n| std::cmp::Reverse(sortctg(n)));
    match fs::File::create(&new_fa) {
        Ok(mut f) => {
            for n in &ctgname {
                let cseq = newcontig.get(n).map(String::as_str).unwrap_or("");
                if writeln!(f, ">{n}\n{cseq}").is_err() {
                    return (ctgseq, 0);
                }
            }
        }
        Err(e) => {
            eprintln!("Error: cannot rewrite {}: {e}", new_fa.display());
            return (ctgseq, 0);
        }
    }

    // py:270
    let sam_path = ws.join(format!("ctgalignment_{ctg}.sam"));
    let cmd = format!(
        "{m} -a {old} {new} --MD --eqx -t 6 --secondary=no -Y > {sam}",
        m = shell_quote(minimap2),
        old = shell_quote(old_fa.to_str().unwrap()),
        new = shell_quote(new_fa.to_str().unwrap()),
        sam = shell_quote(sam_path.to_str().unwrap()),
    );
    match Command::new("sh").arg("-c").arg(&cmd).status() {
        Ok(s) if s.success() => {}
        Ok(s) => {
            eprintln!("Error: minimap2 exited with {s}");
            return (ctgseq, 0);
        }
        Err(e) => {
            eprintln!("Error: cannot run minimap2: {e}");
            return (ctgseq, 0);
        }
    }

    // py:274: sorting aeset has no effect on the reachable-path output below
    // (only its length feeds the log line), but is kept here for fidelity.
    let mut aeset_sorted = aeset.to_vec();
    aeset_sorted.sort_by_key(|c| std::cmp::Reverse(col(c, 1).parse::<i64>().unwrap_or(0)));

    // py:276-306: stream the SAM, batching consecutive same-query_name
    // records, correcting each batch when the query name changes.
    let mut reader = match noodles_sam::io::reader::Builder::default().build_from_path(&sam_path) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("Error: cannot open {}: {e}", sam_path.display());
            return (ctgseq, 0);
        }
    };
    if reader.read_header().is_err() {
        eprintln!("Error: cannot read SAM header {}", sam_path.display());
        return (ctgseq, 0);
    }

    let mut lastreadname = String::new();
    let mut samectg: Vec<SamAln> = Vec::new();
    let mut numcorr = 0usize;

    for result in reader.records() {
        let record = match result {
            Ok(r) => r,
            Err(e) => {
                eprintln!("Warning: SAM parse error: {e}");
                continue;
            }
        };
        let flag = match record.flags() {
            Ok(f) => f.bits(),
            Err(_) => continue,
        };
        let qname =
            String::from_utf8_lossy(record.name().map(|n| n.as_ref()).unwrap_or(b"")).into_owned();
        if flag == 4 {
            println!("{qname}  contig not aligned."); // py:282
            continue;
        }
        if qname == lastreadname {
            if let Some(aln) = parse_sam_aln(&record) {
                samectg.push(aln);
            }
            continue;
        }
        flush_group(&mut ctgseq, &lastreadname, &samectg, &mut numcorr); // py:287-295
        lastreadname = qname;
        samectg.clear();
        if let Some(aln) = parse_sam_aln(&record) {
            samectg.push(aln);
        }
    }
    flush_group(&mut ctgseq, &lastreadname, &samectg, &mut numcorr); // py:298-306

    // py:307-309. One atomic write_all under O_APPEND (single line < PIPE_BUF)
    // so parallel per-contig workers can't interleave this log line.
    if let Ok(mut logf) = fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(out.join("Inspector_correct.log"))
    {
        let line = format!(
            "total ae{}, corrected error {}\n",
            aeset_sorted.len(),
            numcorr
        );
        let _ = logf.write_all(line.as_bytes());
    }

    (ctgseq, numcorr)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_plain_expansion() {
        let line = "ctgA\t100\t150\t5\tExpansion\tSize=50\t-/-\t10\t12\t9\treadA;readB;readC";
        let f = parse_ae_line("ctgA", line).unwrap();
        assert_eq!(f.readgroup, vec!["readA", "readB", "readC"]);
        assert_eq!(f.aestart, 100);
        assert_eq!(f.aeend, 150);
        assert_eq!(f.aesize, "50");
        assert_eq!(f.aeinfo, "ctgA__100__150__50__exp");
    }

    #[test]
    fn parse_plain_collapse() {
        let line = "ctgA\t200\t205\t8\tCollapse\tSize=12\t-/-\t20\t22\t18\treadX;readY";
        let f = parse_ae_line("ctgA", line).unwrap();
        assert_eq!(f.readgroup, vec!["readX", "readY"]);
        assert_eq!(f.aestart, 200);
        assert_eq!(f.aeend, 205);
        assert_eq!(f.aesize, "12");
        assert_eq!(f.aeinfo, "ctgA__200__205__12__col");
    }

    #[test]
    fn parse_haplotype_switch_exp_side() {
        // col11 "9;5": exp support (9) >= col support (5) -> exp side.
        let line = "ctgA\t300;310\t350;360\t15\tHaplotypeSwitch\tSize=40;30\t-/-\t20\t22\t18\treadE1;readE2:readC1\t9;5";
        let f = parse_ae_line("ctgA", line).unwrap();
        assert_eq!(f.readgroup, vec!["readE1", "readE2"]);
        assert_eq!(f.aestart, 300);
        assert_eq!(f.aeend, 350);
        assert_eq!(f.aesize, "40");
        assert_eq!(f.aeinfo, "ctgA__300__350__40__exp");
    }

    #[test]
    fn parse_haplotype_switch_col_side() {
        // col11 "5;9": exp support (5) < col support (9) -> col side.
        let line = "ctgA\t400;410\t450;460\t15\tHaplotypeSwitch\tSize=40;30\t-/-\t20\t22\t18\treadE1:readC1;readC2\t5;9";
        let f = parse_ae_line("ctgA", line).unwrap();
        assert_eq!(f.readgroup, vec!["readC1", "readC2"]);
        assert_eq!(f.aestart, 410);
        assert_eq!(f.aeend, 460);
        assert_eq!(f.aesize, "30");
        assert_eq!(f.aeinfo, "ctgA__410__460__30__col");
    }

    #[test]
    fn parse_skips_inversion() {
        let line = "ctgA\t10\t20\t5\tInversion\t20\t-/-\t10\t12\t9\treadA";
        assert!(parse_ae_line("ctgA", line).is_none());
    }

    #[test]
    fn shiftpos_accumulates_before_aestart_and_stops_after() {
        let snpsetshift = vec![
            "ctg1\t10\t11\tG\t-\t5\t10\tSmallExpansion".to_string(), // col2=11<=30: shift -= len("G")=1
            "ctg1\t20\t21\t-\tTT\t5\t10\tSmallCollapse".to_string(), // col2=21<=30: shift += len("TT")=2
            "ctg1\t50\t52\tAB\t-\t5\t10\tSmallExpansion".to_string(), // col2=52>30: stop, not applied
        ];
        assert_eq!(shiftpos(&snpsetshift, 30), 1);
    }

    #[test]
    fn snpset_shift_filters_and_sorts() {
        let snpset = vec![
            "ctg1\t20\t21\t-\tTT\t5\t10\tSmallCollapse".to_string(),
            "ctg1\t5\t6\tA\tX\t10\t10\tBaseSubstitution".to_string(), // filtered out: no 'Small'
            "ctg1\t10\t11\tG\t-\t5\t10\tSmallExpansion".to_string(),
        ];
        let shifted = snpset_shift(&snpset);
        assert_eq!(
            shifted,
            vec![
                "ctg1\t10\t11\tG\t-\t5\t10\tSmallExpansion".to_string(),
                "ctg1\t20\t21\t-\tTT\t5\t10\tSmallCollapse".to_string(),
            ]
        );
    }

    #[test]
    fn fasta_body_drops_header_and_trailing_empty() {
        // A flye assembly.fasta contig body after split('>')[1:][0].
        assert_eq!(fasta_body("contig_1\nACGT\nACGT\n"), "ACGTACGT");
        assert_eq!(fasta_body("contig_1\n"), "");
        assert_eq!(fasta_body(""), "");
    }

    // ---- ae_correction: negative-slice, check_same, substitute_seq, splice ----

    #[test]
    fn py_nslice_matches_python_negative_indexing() {
        let s = b"0123456789";
        assert_eq!(py_nslice(s, -100, s.len() as i64), s); // [-100:] clamps into range
        assert_eq!(py_nslice(s, -5, 10), b"56789");
        assert_eq!(py_nslice(s, -5, -2), b"567");
        assert_eq!(py_nslice(s, 2, 5), b"234");
        assert_eq!(py_nslice(s, 5, 2), b""); // start >= end -> empty, like Python
    }

    #[test]
    fn check_same_counts_matching_bytes() {
        assert_eq!(check_same(b"AAAA", b"AAAA"), 4);
        assert_eq!(check_same(b"AAAA", b"AAAT"), 3);
        assert_eq!(check_same(b"", b""), 0);
    }

    /// Deterministic, low-repeat ACGT sequence (xorshift64), used to build
    /// synthetic contigs that minimap2 can align unambiguously.
    fn synth_seq(n: usize, seed: u64) -> Vec<u8> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut x = seed | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                bases[(x % 4) as usize]
            })
            .collect()
    }

    #[test]
    fn substitute_seq_accepts_clean_splice() {
        let old = String::from_utf8(synth_seq(4000, 42)).unwrap();
        let (ctgstart, ctgend) = (2000i64, 2010i64);
        // newseq == ctgseq exactly, so the spliced-in window is a byte-identical
        // no-op; realdiff = -20 == diffsize, ratio = 1 -> accepted immediately.
        let (out, ok) = substitute_seq(
            &old,
            &old,
            ctgstart,
            ctgend,
            ctgstart - 1000,
            ctgend + 1000,
            -20,
        );
        assert!(ok);
        assert_eq!(out, old);
    }

    #[test]
    fn substitute_seq_rejects_wildly_mismatched_size() {
        let old = String::from_utf8(synth_seq(4000, 7)).unwrap();
        let (ctgstart, ctgend) = (2000i64, 2010i64); // oldpart len = 2030
        let newseq: String = "G".repeat(50); // newpart len = 50
        // realdiff = 50-2030 = -1980, diffsize = -20 -> ratio = 99 (>2), abs
        // diff = 1960 (>300), realdiff*diffsize > 0 -> rejected.
        let (out, ok) = substitute_seq(&old, &newseq, ctgstart, ctgend, 0, 50, -20);
        assert!(!ok);
        assert_eq!(out, old);
    }

    #[test]
    fn splice_given_fixed_flye() {
        // Real minimap2 via INSPECTOR_MINIMAP2 or PATH: exercises the actual realign step end-to-end.
        let mm2_candidate = crate::tools::resolve_tool(None, "INSPECTOR_MINIMAP2", "minimap2");
        let Some(minimap2) = crate::tools::find_executable(&mm2_candidate) else {
            eprintln!("skipping splice_given_fixed_flye: minimap2 not found ({mm2_candidate})");
            return;
        };

        let ctg = "ctgX";
        let old = synth_seq(5000, 123);
        let old_str = String::from_utf8(old.clone()).unwrap();
        let ins20 = b"GATTACAGATTACAGATTAC".to_vec();
        assert_eq!(ins20.len(), 20);

        // Fixture new_contig, as findpos/Flye would have written it: the old
        // contig's [500,4500) span with a 20bp collapse-fix inserted at 2005.
        let mut newctg = Vec::new();
        newctg.extend_from_slice(&old[500..2005]);
        newctg.extend_from_slice(&ins20);
        newctg.extend_from_slice(&old[2005..4500]);
        let newctg_str = String::from_utf8(newctg).unwrap();

        let dir = std::env::temp_dir().join(format!("inspector_ae_test_{}", std::process::id()));
        let ws = dir.join("assemble_workspace");
        fs::create_dir_all(&ws).unwrap();
        // aeinfo = ctg__start__end__size__col ; collect_assembly appends __newctg.
        let header = format!("{ctg}__2000__2010__20__col__newctg");
        fs::write(
            ws.join(format!("new_contig_{ctg}.fa")),
            format!(">{header}\n{newctg_str}\n"),
        )
        .unwrap();

        let aeset = vec![format!("{ctg}\t2000\t2010")];
        let (corrected, numcorr) = ae_correction_with_minimap2(old_str, &aeset, &dir, &minimap2);

        // Hand-derived splice: readstart/readend (at ref 1000 and 3010) land
        // deep inside the two clean-match blocks flanking the inserted 20bp,
        // so the result is exactly the old contig with INS20 spliced in at
        // 2005, independent of exactly where minimap2's CIGAR places the I op.
        let mut expected = Vec::new();
        expected.extend_from_slice(&old[..2005]);
        expected.extend_from_slice(&ins20);
        expected.extend_from_slice(&old[2005..]);
        let expected = String::from_utf8(expected).unwrap();

        assert_eq!(numcorr, 1);
        assert_eq!(corrected, expected);

        let _ = fs::remove_dir_all(&dir);
    }
}
