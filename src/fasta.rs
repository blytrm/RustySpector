//! Minimal FASTA reader that transparently decompresses `.gz` inputs.
//!
//! FASTA is the ubiquitous text format for biological sequences: a `>` header
//! line names a record, and the (possibly wrapped) lines beneath it are the
//! sequence until the next `>`. Assemblies here are often gzip-compressed, so
//! we detect `.gz` by extension and wrap the file in a decompressor.

use std::fs::File;
use std::io::{BufRead, BufReader, Read};

use flate2::read::MultiGzDecoder;

/// One FASTA record: its name and its full (unwrapped) sequence.
///
/// Both fields own their data (`String`, not `&str`). Owning here is the simple
/// choice: the file's bytes are gone once we finish reading, so a borrow would
/// have nothing to point at. `pub` on the fields lets other modules read them
/// directly instead of going through getters.
pub struct Record {
    pub name: String,
    pub seq: String,
}

/// Read every record from a FASTA file, gunzipping transparently if it ends
/// in `.gz`.
///
/// Returns `std::io::Result<Vec<Record>>` — i.e. `Result<Vec<Record>, io::Error>`.
/// The `?` operator below propagates any I/O error to the caller instead of
/// panicking, which is the idiomatic way to write fallible functions in Rust.
pub fn read_fasta(path: &str) -> std::io::Result<Vec<Record>> {
    let file = File::open(path)?; // `?`: on Err, return it from this fn immediately.

    // `Box<dyn Read>` is a *trait object*: a heap pointer to "some type that
    // implements the `Read` trait", chosen at run time. We need it because the
    // two branches produce DIFFERENT concrete types (`MultiGzDecoder<File>` vs
    // `File`); a variable can only hold one type, so we erase the difference
    // behind the `Read` trait. This is dynamic dispatch — a vtable lookup per
    // read call — which is negligible next to buffered disk I/O.
    let reader: Box<dyn Read> = if path.ends_with(".gz") {
        Box::new(MultiGzDecoder::new(file)) // Multi*: handles multi-member gzips.
    } else {
        Box::new(file)
    };
    // BufReader adds an in-memory buffer so we do one big syscall per ~8 KiB
    // instead of one per line — the difference between fast and unusably slow.
    let reader = BufReader::new(reader);

    let mut records: Vec<Record> = Vec::new();
    // `.lines()` yields `Result<String, io::Error>` items, splitting on '\n'
    // and stripping the newline. Each iteration allocates one owned `String`.
    for line in reader.lines() {
        let line = line?;
        // `strip_prefix` returns `Some(rest)` if the line starts with '>',
        // else `None` — a borrow-free way to both test and slice at once.
        if let Some(header) = line.strip_prefix('>') {
            // Record name = first whitespace-delimited token of the header.
            // `unwrap_or("")` gives an empty name for a bare ">" line rather
            // than panicking on an empty iterator.
            let name = header.split_whitespace().next().unwrap_or("").to_string();
            records.push(Record {
                name,
                seq: String::new(),
            });
        } else if let Some(rec) = records.last_mut() {
            // A sequence line: append it to the most recent record. `last_mut`
            // hands out a *mutable* borrow of the last element (or `None` if the
            // file had sequence before any header, which we simply ignore).
            // `trim_end` drops trailing '\r'/whitespace so CRLF files behave.
            rec.seq.push_str(line.trim_end());
        }
    }
    Ok(records)
}
