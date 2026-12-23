// Port of the pure-logic parts of TD2/LongOrfs.py (TD2 v1.1.0).
// Byte-level formatting contract: docs/SEMANTIC_FREEZE.md A4-A8.
use crate::tables::ncbi_table_name;
use crate::translator::{Orf, OrfType, Td2Error, Translator};
use std::collections::BTreeMap;
use std::fmt;

/// complement(): TD2 complement_table (str.translate semantics: unmapped bytes
/// are passed through unchanged, case preserved).
#[inline]
pub fn complement_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'T' => b'A',
        b'G' => b'C',
        b'N' => b'N',
        b'a' => b't',
        b'c' => b'g',
        b't' => b'a',
        b'g' => b'c',
        b'n' => b'n',
        b'Y' => b'R',
        b'R' => b'Y',
        b'W' => b'W',
        b'S' => b'S',
        b'K' => b'M',
        b'M' => b'K',
        b'D' => b'H',
        b'V' => b'B',
        b'H' => b'D',
        b'B' => b'V',
        b'X' => b'X',
        b'y' => b'r',
        b'r' => b'y',
        b'w' => b'w',
        b's' => b's',
        b'k' => b'm',
        b'm' => b'k',
        b'd' => b'h',
        b'v' => b'b',
        b'h' => b'd',
        b'b' => b'v',
        b'x' => b'x',
        other => other,
    }
}

pub fn complement(seq: &str) -> String {
    if seq.is_ascii() {
        return seq.bytes().map(complement_base).map(char::from).collect();
    }
    // Python str.translate is char-wise; non-ASCII chars pass through unchanged.
    seq.chars()
        .map(|c| {
            if c.is_ascii() {
                complement_base(c as u8) as char
            } else {
                c
            }
        })
        .collect()
}

pub fn reverse_complement(seq: &str) -> String {
    if seq.is_ascii() {
        return seq
            .bytes()
            .rev()
            .map(complement_base)
            .map(char::from)
            .collect();
    }
    seq.chars()
        .rev()
        .map(|c| {
            if c.is_ascii() {
                complement_base(c as u8) as char
            } else {
                c
            }
        })
        .collect()
}

/// filter_len(): dual thresholds with scaling.
/// Python operand order is preserved: `scale * seq_len / 3` (left-assoc f64).
pub fn filter_len(seq_len: i64, orf_len: i64, high: i64, low: i64, scale: f64) -> bool {
    if orf_len < low {
        false
    } else if orf_len >= high {
        true
    } else {
        (orf_len as f64) >= scale * (seq_len as f64) / 3.0
    }
}

/// calculate_start_end(): codon-pair + 1-based frame -> 1-based transcript coords.
/// On '-' strand start > end (callers re-order or slice accordingly).
pub fn calculate_start_end(orf: &Orf, length: i64, strand: char, frame: i64) -> (i64, i64) {
    let start = orf.start as i64 * 3 + frame;
    let end = orf.end as i64 * 3 + frame - 1;
    if strand == '-' {
        // Python: start, end = length - start + 1, length - end + 1 (original values)
        (length - start + 1, length - end + 1)
    } else {
        (start, end)
    }
}

/// get_genetic_code(): lowercased NCBI table name, with "_alt" suffix under alt_start.
pub fn get_genetic_code(table_num: u16, alt_start: bool) -> String {
    let name = ncbi_table_name(table_num).unwrap_or("");
    if alt_start {
        format!("{name}_alt").to_lowercase()
    } else {
        name.to_lowercase()
    }
}

pub struct FrameOrfs {
    pub protein: String,
    pub orfs: Vec<Orf>, // length-filtered
    pub strand: char,
    pub frame: i64, // 1-based
}

/// find_ORFs(): +1/+2/+3 then -1/-2/-3 (unless strand_specific).
/// reverse_complement is computed once per transcript (TD2 recomputes it per
/// frame; results are identical because rc is a pure function).
pub fn find_orfs_6frames(
    seq: &str,
    translator: &Translator,
    min_len_aa: i64,
    abs_min_len_aa: i64,
    len_scale: f64,
    strand_specific: bool,
    complete_orfs_only: bool,
    all_stopless: bool,
) -> Result<Vec<FrameOrfs>, Td2Error> {
    let (five_prime_partial, three_prime_partial) = if complete_orfs_only {
        (false, false)
    } else {
        (true, true)
    };
    let seq_len = seq.len() as i64;
    let mut all = Vec::with_capacity(if strand_specific { 3 } else { 6 });

    // FASTA produced by readfq is normally ASCII without edge whitespace.
    // Normalize once instead of repeating uppercase/U->T/allocation six times.
    // Edge whitespace and non-ASCII retain the original branch-for-branch path
    // because per-frame strip() and Unicode length semantics can differ.
    if seq.is_ascii() && seq.len() == seq.trim().len() {
        let mut normalized = String::with_capacity(seq.len());
        for b in seq.bytes() {
            normalized.push(match b {
                b'u' | b'U' => 'T',
                _ => b.to_ascii_uppercase() as char,
            });
        }
        let rc = (!strand_specific).then(|| {
            if seq.bytes().any(|b| matches!(b, b'u' | b'U')) {
                // TD2 complement does not map U/u: reverse-complement the raw
                // sequence first, then standardize U->T on the minus strand.
                let raw_rc = reverse_complement(seq);
                let mut normalized_rc = String::with_capacity(raw_rc.len());
                for b in raw_rc.bytes() {
                    normalized_rc.push(match b {
                        b'u' | b'U' => 'T',
                        _ => b.to_ascii_uppercase() as char,
                    });
                }
                normalized_rc
            } else {
                reverse_complement(&normalized)
            }
        });
        for strand in if strand_specific { "+" } else { "+-" }.chars() {
            let s = if strand == '+' {
                &normalized
            } else {
                rc.as_ref().unwrap()
            };
            for i in 0..3usize {
                let frame_seq = s.get(i..).unwrap_or("");
                let (protein, orfs) = translator.find_orfs_normalized_ascii(
                    frame_seq,
                    seq.len().saturating_sub(i),
                    five_prime_partial,
                    three_prime_partial,
                    true,
                    all_stopless,
                )?;
                let filtered = orfs
                    .into_iter()
                    .filter(|orf| {
                        filter_len(
                            seq_len,
                            (orf.end - orf.start) as i64,
                            min_len_aa,
                            abs_min_len_aa,
                            len_scale,
                        )
                    })
                    .collect();
                all.push(FrameOrfs {
                    protein,
                    orfs: filtered,
                    strand,
                    frame: i as i64 + 1,
                });
            }
        }
        return Ok(all);
    }

    let run_frames = |s: &str, strand: char, all: &mut Vec<FrameOrfs>| -> Result<(), Td2Error> {
        for i in 0..3usize {
            // Python slicing semantics: s[i:] on a short string yields "" (never panics).
            let frame_seq = s.get(i..).unwrap_or("");
            let (protein, orfs) = translator.find_orfs(
                frame_seq,
                five_prime_partial,
                three_prime_partial,
                true, // complete_first (TD2 default)
                all_stopless,
            )?;
            let filtered = orfs
                .into_iter()
                .filter(|orf| {
                    filter_len(
                        seq_len,
                        (orf.end - orf.start) as i64,
                        min_len_aa,
                        abs_min_len_aa,
                        len_scale,
                    )
                })
                .collect();
            all.push(FrameOrfs {
                protein,
                orfs: filtered,
                strand,
                frame: i as i64 + 1,
            });
        }
        Ok(())
    };

    run_frames(seq, '+', &mut all)?;
    if !strand_specific {
        let rc = reverse_complement(seq);
        run_frames(&rc, '-', &mut all)?;
    }
    Ok(all)
}

/// alt_start M replacement: complete/3prime_partial with first AA != 'M' -> 'M'+rest.
pub fn apply_alt_start_m(prot: &str, orf_type: OrfType, alt_start: bool) -> String {
    if alt_start
        && matches!(orf_type, OrfType::Complete | OrfType::ThreePrimePartial)
        && !prot.starts_with('M')
    {
        let mut out = String::with_capacity(prot.len());
        out.push('M');
        out.push_str(prot.get(1..).unwrap_or("")); // python prot[1:] semantics
        out
    } else {
        prot.to_string()
    }
}

pub fn format_pep_header(
    name: &str,
    count: usize,
    orf_type: OrfType,
    prot_len: usize,
    gc: &str,
    start: i64,
    end: i64,
    strand: char,
) -> String {
    format!(
        ">{name}.p{count} type:{} len:{prot_len} gc:{gc} {name}:{start}-{end}({strand})",
        orf_type.as_str()
    )
}

pub fn format_cds_header(
    name: &str,
    count: usize,
    orf_type: OrfType,
    prot_len: usize,
    start: i64,
    end: i64,
    strand: char,
) -> String {
    format!(
        ">{name}.p{count} type:{} len:{prot_len} {name}:{start}-{end}({strand})",
        orf_type.as_str()
    )
}

/// create_gff_block(): exact port including line order, conditional UTR lines,
/// partial flags, minus-strand coordinate swap, and the trailing blank line.
pub fn create_gff_block(
    gene_id: &str,
    gene_length: i64,
    prot_length: usize,
    start: i64,
    end: i64,
    strand: char,
    count: usize,
    orf_type: OrfType,
    transcript_gene_map: Option<&BTreeMap<String, String>>,
) -> Result<String, Td2Error> {
    let gene_acc = match transcript_gene_map {
        Some(map) => map
            .get(gene_id)
            .cloned()
            .unwrap_or_else(|| format!("GENE.{gene_id}")),
        None => format!("GENE.{gene_id}"),
    };
    let t = orf_type.as_str();
    let gene_line = format!("{gene_id}\tTD2\tgene\t1\t{gene_length}\t.\t{strand}\t.\tID={gene_acc}~~{gene_id}.p{count};Name={gene_id} type:{t} len:{prot_length} ({strand})");
    let mrna_line = format!("{gene_id}\tTD2\tmRNA\t1\t{gene_length}\t.\t{strand}\t.\tID={gene_id}.p{count};Parent={gene_acc}~~{gene_id}.p{count};Name={gene_id} type:{t} len:{prot_length} ({strand})");
    let exon_line = format!("{gene_id}\tTD2\texon\t1\t{gene_length}\t.\t{strand}\t.\tID={gene_id}.p{count}.exon1;Parent={gene_id}.p{count}");

    let block = match orf_type {
        OrfType::Complete => {
            let (cds_line, five_utr, three_utr);
            if strand == '+' {
                cds_line = format!("{gene_id}\tTD2\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID=cds.{gene_id}.p{count};Parent={gene_id}.p{count}");
                five_utr = if start > 1 {
                    format!("{gene_id}\tTD2\tfive_prime_UTR\t1\t{}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr5p1;Parent={gene_id}.p{count}", start - 1)
                } else {
                    String::new()
                };
                three_utr = if end < gene_length {
                    format!("{gene_id}\tTD2\tthree_prime_UTR\t{}\t{gene_length}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr3p1;Parent={gene_id}.p{count}", end + 1)
                } else {
                    String::new()
                };
            } else {
                let (start, end) = (end, start);
                cds_line = format!("{gene_id}\tTD2\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID=cds.{gene_id}.p{count};Parent={gene_id}.p{count}");
                three_utr = if start > 1 {
                    format!("{gene_id}\tTD2\tthree_prime_UTR\t1\t{}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr3p1;Parent={gene_id}.p{count}", start - 1)
                } else {
                    String::new()
                };
                five_utr = if end < gene_length {
                    format!("{gene_id}\tTD2\tfive_prime_UTR\t{}\t{gene_length}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr5p1;Parent={gene_id}.p{count}", end + 1)
                } else {
                    String::new()
                };
            }
            let lines = [
                gene_line, mrna_line, five_utr, exon_line, cds_line, three_utr,
            ];
            let joined = lines
                .iter()
                .filter(|l| !l.is_empty())
                .cloned()
                .collect::<Vec<_>>()
                .join("\n");
            joined + "\n\n"
        }
        OrfType::FivePrimePartial => {
            let (cds_line, three_utr);
            if strand == '+' {
                cds_line = format!("{gene_id}\tTD2\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID=cds.{gene_id}.p{count};Parent={gene_id}.p{count};5_prime_partial=true");
                three_utr = if end < gene_length {
                    format!("{gene_id}\tTD2\tthree_prime_UTR\t{}\t{gene_length}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr3p1;Parent={gene_id}.p{count}", end + 1)
                } else {
                    String::new()
                };
            } else {
                let (start, end) = (end, start);
                cds_line = format!("{gene_id}\tTD2\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID=cds.{gene_id}.p{count};Parent={gene_id}.p{count};5_prime_partial=true");
                three_utr = if start > 1 {
                    format!("{gene_id}\tTD2\tthree_prime_UTR\t1\t{}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr3p1;Parent={gene_id}.p{count}", start - 1)
                } else {
                    String::new()
                };
            }
            let lines = [gene_line, mrna_line, exon_line, cds_line, three_utr];
            let joined = lines
                .iter()
                .filter(|l| !l.is_empty())
                .cloned()
                .collect::<Vec<_>>()
                .join("\n");
            joined + "\n\n"
        }
        OrfType::ThreePrimePartial => {
            let (cds_line, five_utr);
            if strand == '+' {
                cds_line = format!("{gene_id}\tTD2\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID=cds.{gene_id}.p{count};Parent={gene_id}.p{count};3_prime_partial=true");
                five_utr = if start > 1 {
                    format!("{gene_id}\tTD2\tfive_prime_UTR\t1\t{}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr5p1;Parent={gene_id}.p{count}", start - 1)
                } else {
                    String::new()
                };
            } else {
                let (start, end) = (end, start);
                cds_line = format!("{gene_id}\tTD2\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID=cds.{gene_id}.p{count};Parent={gene_id}.p{count};3_prime_partial=true");
                five_utr = if end < gene_length {
                    format!("{gene_id}\tTD2\tfive_prime_UTR\t{}\t{gene_length}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr5p1;Parent={gene_id}.p{count}", end + 1)
                } else {
                    String::new()
                };
            }
            let lines = [gene_line, mrna_line, five_utr, exon_line, cds_line];
            let joined = lines
                .iter()
                .filter(|l| !l.is_empty())
                .cloned()
                .collect::<Vec<_>>()
                .join("\n");
            joined + "\n\n"
        }
        OrfType::Internal => {
            let (start, end) = if strand == '+' {
                (start, end)
            } else {
                (end, start)
            };
            let cds_line = format!("{gene_id}\tTD2\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID=cds.{gene_id}.p{count};Parent={gene_id}.p{count};5_prime_partial=true;3_prime_partial=true");
            [gene_line, mrna_line, exon_line, cds_line].join("\n") + "\n\n"
        }
    };
    Ok(block)
}

/// Allocation-light equivalent of create_gff_block, used by M2 workers.
/// The original allocating function remains as the parity reference in tests.
pub fn write_gff_block<W: fmt::Write>(
    out: &mut W,
    gene_id: &str,
    gene_length: i64,
    prot_length: usize,
    start: i64,
    end: i64,
    strand: char,
    count: usize,
    orf_type: OrfType,
    transcript_gene_map: Option<&BTreeMap<String, String>>,
) -> fmt::Result {
    let gene_acc = match transcript_gene_map.and_then(|m| m.get(gene_id)) {
        Some(gene) => std::borrow::Cow::Borrowed(gene.as_str()),
        None => std::borrow::Cow::Owned(format!("GENE.{gene_id}")),
    };
    write_gff_block_with_gene_acc(
        out,
        gene_id,
        gene_length,
        prot_length,
        start,
        end,
        strand,
        count,
        orf_type,
        gene_acc.as_ref(),
    )
}

/// Hot-path variant: the accession is invariant for all ORFs in a transcript,
/// so the caller computes it once instead of allocating/querying per ORF.
pub fn write_gff_block_with_gene_acc<W: fmt::Write>(
    out: &mut W,
    gene_id: &str,
    gene_length: i64,
    prot_length: usize,
    start: i64,
    end: i64,
    strand: char,
    count: usize,
    orf_type: OrfType,
    gene_acc: &str,
) -> fmt::Result {
    let t = orf_type.as_str();
    writeln!(out, "{gene_id}\tTD2\tgene\t1\t{gene_length}\t.\t{strand}\t.\tID={gene_acc}~~{gene_id}.p{count};Name={gene_id} type:{t} len:{prot_length} ({strand})")?;
    writeln!(out, "{gene_id}\tTD2\tmRNA\t1\t{gene_length}\t.\t{strand}\t.\tID={gene_id}.p{count};Parent={gene_acc}~~{gene_id}.p{count};Name={gene_id} type:{t} len:{prot_length} ({strand})")?;

    let (cds_start, cds_end) = if strand == '+' {
        (start, end)
    } else {
        (end, start)
    };
    let five_utr = if strand == '+' {
        (cds_start > 1).then_some((1, cds_start - 1))
    } else {
        (cds_end < gene_length).then_some((cds_end + 1, gene_length))
    };
    let three_utr = if strand == '+' {
        (cds_end < gene_length).then_some((cds_end + 1, gene_length))
    } else {
        (cds_start > 1).then_some((1, cds_start - 1))
    };

    if matches!(orf_type, OrfType::Complete | OrfType::ThreePrimePartial) {
        if let Some((s, e)) = five_utr {
            writeln!(out, "{gene_id}\tTD2\tfive_prime_UTR\t{s}\t{e}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr5p1;Parent={gene_id}.p{count}")?;
        }
    }
    writeln!(out, "{gene_id}\tTD2\texon\t1\t{gene_length}\t.\t{strand}\t.\tID={gene_id}.p{count}.exon1;Parent={gene_id}.p{count}")?;
    let partial = match orf_type {
        OrfType::Complete => "",
        OrfType::FivePrimePartial => ";5_prime_partial=true",
        OrfType::ThreePrimePartial => ";3_prime_partial=true",
        OrfType::Internal => ";5_prime_partial=true;3_prime_partial=true",
    };
    writeln!(out, "{gene_id}\tTD2\tCDS\t{cds_start}\t{cds_end}\t.\t{strand}\t0\tID=cds.{gene_id}.p{count};Parent={gene_id}.p{count}{partial}")?;
    if matches!(orf_type, OrfType::Complete | OrfType::FivePrimePartial) {
        if let Some((s, e)) = three_utr {
            writeln!(out, "{gene_id}\tTD2\tthree_prime_UTR\t{s}\t{e}\t.\t{strand}\t.\tID={gene_id}.p{count}.utr3p1;Parent={gene_id}.p{count}")?;
        }
    }
    writeln!(out)
}
