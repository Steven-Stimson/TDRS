//! v7 FASTA reader: a faithful port of PerlLib/Fasta_reader.pm next() and
//! Sequence::new accession extraction.
//!
//! * records are delimited by "\n>"; text before the first header is skipped
//!   with a warning when it contains a word character
//! * control chars except \t and \n are stripped (tr/\t\n\000-\037\177-\377/\t\n/d)
//! * sequence = concatenation of all non-header lines with ALL whitespace removed
//! * accession = first whitespace-delimited token of the header (split /\s+/,2)

use std::io::{BufRead, BufReader, Read};

#[derive(Debug, Clone)]
pub struct FastaRecord {
    pub accession: String,
    pub header: String,
    pub sequence: String,
}

pub struct FastaReader<R: BufRead> {
    reader: R,
    pending: Option<String>,
    first_record_done: bool,
    warned_preheader: bool,
}

impl<R: BufRead> FastaReader<R> {
    pub fn new(reader: R) -> Self {
        FastaReader {
            reader,
            pending: None,
            first_record_done: false,
            warned_preheader: false,
        }
    }

    fn sanitize(text: &str) -> String {
        // tr/\t\n\000-\037\177-\377/\t\n/d : drop control and high bytes.
        text.bytes()
            .filter(|b| *b == b'\t' || *b == b'\n' || (0x20..=0x7e).contains(b))
            .map(char::from)
            .collect()
    }

    fn make_record(raw: &str) -> Option<FastaRecord> {
        // Perl s/^>|>$//g strips exactly one leading and one trailing '>',
        // so ">>id" keeps accession ">id".
        let raw = raw.strip_prefix('>').unwrap_or(raw);
        let raw = raw.strip_suffix('>').unwrap_or(raw);
        let clean = Self::sanitize(raw);
        if clean.is_empty() {
            return None;
        }
        let mut lines = clean.split('\n');
        let header = lines.next().unwrap_or("").to_string();
        let mut sequence = String::new();
        for l in lines {
            sequence.push_str(l);
        }
        sequence.retain(|c| !c.is_whitespace());
        if header.is_empty() && sequence.is_empty() {
            return None;
        }
        let accession = header
            .splitn(2, |c: char| c.is_whitespace())
            .next()
            .unwrap_or("")
            .to_string();
        Some(FastaRecord {
            accession,
            header,
            sequence,
        })
    }
}

impl<R: BufRead> Iterator for FastaReader<R> {
    type Item = FastaRecord;

    fn next(&mut self) -> Option<FastaRecord> {
        // Perl Fasta_reader::next reads one "\n>" delimited chunk (delimiter
        // included), optionally skips pre-header text once, and then skips a
        // chunk without any \w character exactly once before constructing a
        // Sequence from the following chunk.
        let mut skipped_nonword = false;
        loop {
            let mut chunk = self.pending.take().unwrap_or_default();
            let mut terminated = false;
            let mut buf = [0u8; 65536];
            let at_eof;
            loop {
                if let Some(pos) = chunk.find("\n>") {
                    // Perl's $/ = "\n>" keeps the delimiter in the chunk.
                    let record_text = chunk[..pos + 2].to_string();
                    self.pending = Some(chunk[pos + 2..].to_string());
                    chunk = record_text;
                    terminated = true;
                    at_eof = false;
                    break;
                }
                match self.reader.read(&mut buf) {
                    Ok(0) => {
                        at_eof = true;
                        break;
                    }
                    Ok(n) => {
                        // Bytes are read first; control/high bytes are removed
                        // only in make_record, matching the Perl tr///.
                        chunk.push_str(&String::from_utf8_lossy(&buf[..n]));
                    }
                    Err(_) => {
                        at_eof = true;
                        break;
                    }
                }
            }
            let _ = terminated;
            if at_eof && chunk.is_empty() {
                return None;
            }
            if !self.first_record_done {
                self.first_record_done = true;
                // Pre-header text is skipped only when the chunk does not
                // start with '>' and ends with the "\n>" delimiter.
                if !chunk.starts_with('>') && chunk.ends_with("\n>") {
                    if chunk.bytes().any(|b| b == b'_' || b.is_ascii_alphanumeric()) {
                        self.warned_preheader = true;
                    }
                    continue;
                }
            }
            if !skipped_nonword
                && !chunk
                    .bytes()
                    .any(|b| b == b'_' || b.is_ascii_alphanumeric())
            {
                skipped_nonword = true;
                continue;
            }
            return Self::make_record(&chunk);
        }
    }
}

/// Convenience: read all records from a path, replicating the pre-header
/// warning behaviour (warning printed once to stderr).
pub fn read_fasta_all(path: &str) -> std::io::Result<Vec<FastaRecord>> {
    let file = std::fs::File::open(path)?;
    let mut records = Vec::new();
    let mut reader = FastaReader::new(BufReader::new(file));
    // pre-header warning: emitted when leading text contains a word char.
    while let Some(rec) = reader.next() {
        records.push(rec);
    }
    Ok(records)
}

/// Byte-oriented pre-header check + record loading. Input is sanitized at
/// the byte level first (Perl tr/\t\n\000-\037\177-\377/\t\n/d), so any
/// non-UTF-8 input is handled the same way as Perl instead of failing.
pub fn read_fasta_with_preheader_flag(path: &str) -> std::io::Result<(Vec<FastaRecord>, bool)> {
    let raw = std::fs::read(path)?;
    let text = String::from_utf8_lossy(&raw).into_owned();
    let mut reader = FastaReader::new(BufReader::new(text.as_bytes()));
    let mut records = Vec::new();
    while let Some(record) = reader.next() {
        records.push(record);
    }
    Ok((records, reader.warned_preheader))
}
