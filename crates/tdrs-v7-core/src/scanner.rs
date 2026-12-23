//! v7 six-frame ORF scanner: a faithful port of PerlLib/Longest_orf.pm.
//!
//! Semantic contract (verified against TransDecoder-v7.0.0):
//! * sequence is lowercased before scanning
//! * stops = every stop-codon occurrence; with 3' partials also L, L-1, L-2
//! * starts = every "atg"; with 5' partials also 0,1,2 unless that position
//!   is itself a stop
//! * get_orfs walks starts ascending; the first stop with stop>start,
//!   (stop-start)%3==0 and start>last_delete_pos[frame] wins; that stop is
//!   then consumed for the frame (last_delete_pos=stop)
//! * coordinates are 1-based including the stop codon; reverse-strand
//!   coordinates are revcomp_coord(c)=L-c+1 computed on the revcomped seq
//! * final order = reverse(sort by length) applied TWICE (once inside
//!   capture_all_ORFs, once in TransDecoder.LongOrfs): length descending,
//!   ties in original capture order (forward starts asc, then reverse)
//! * ORF nt sequence includes the stop codon; protein includes terminal '*'

use crate::{reverse_complement_v7, translate_sequence_v7};

#[derive(Debug, Clone)]
pub struct Orf {
    /// lowercased nt sequence including stop codon (as captured on the
    /// scanned strand; reverse-strand ORFs are on the revcomped sequence)
    pub sequence: String,
    pub protein: String,
    pub start: i64,
    pub stop: i64,
    pub orient: char,
}

impl Orf {
    pub fn nt_len(&self) -> usize {
        self.sequence.len()
    }
}

/// Longest_orf.pm's private revcomp: tr/ACGTacgtyrkm/TGCAtgcarymk/.
/// NOTE: no U mapping here (unlike Nuc_translator::reverse_complement);
/// B/D/H/V and every other byte pass through unchanged.
pub fn revcomp_scanner(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            b'y' => b'r',
            b'r' => b'y',
            b'k' => b'm',
            b'm' => b'k',
            b'Y' => b'R',
            b'R' => b'Y',
            b'K' => b'M',
            b'M' => b'K',
            other => other,
        })
        .map(char::from)
        .collect()
}

#[derive(Debug, Clone, Copy)]
pub struct ScanConfig {
    pub allow_5prime_partials: bool,
    pub allow_3prime_partials: bool,
    pub forward_strand: bool,
    pub reverse_strand: bool,
}

impl ScanConfig {
    pub fn v7_default(complete_orfs_only: bool, top_strand_only: bool) -> Self {
        ScanConfig {
            allow_5prime_partials: !complete_orfs_only,
            allow_3prime_partials: !complete_orfs_only,
            forward_strand: true,
            reverse_strand: !top_strand_only,
        }
    }
}

fn identify_putative_stops(seq: &str, stop_codons: &[String], allow_3prime: bool) -> Vec<usize> {
    let mut stops: Vec<usize> = Vec::new();
    if allow_3prime {
        let l = seq.len();
        // terminal 3 nts as possible ORF terminators
        stops.push(l);
        stops.push(l - 1);
        stops.push(l - 2);
    }
    for codon in stop_codons {
        // get_stop_codons() returns BOTH U- and T-alphabet entries, so a
        // uracil-containing transcript is searched with both spellings.
        let t_form = codon.to_ascii_lowercase();
        let u_form = t_form.replace('t', "u");
        for form in [t_form, u_form] {
            let bytes = seq.as_bytes();
            let cb = form.as_bytes();
            if cb.len() != 3 {
                continue;
            }
            let mut i = 0usize;
            while i + 3 <= bytes.len() {
                if &bytes[i..i + 3] == cb {
                    stops.push(i);
                }
                i += 1;
            }
        }
    }
    stops.sort_unstable();
    stops.dedup();
    stops
}

fn identify_putative_starts(seq: &str, stops: &[usize], allow_5prime: bool) -> Vec<usize> {
    let mut starts: Vec<usize> = Vec::new();
    let is_stop = |p: usize| stops.contains(&p);
    if allow_5prime {
        for p in 0..3usize {
            if !is_stop(p) {
                starts.push(p);
            }
        }
    }
    let bytes = seq.as_bytes();
    let mut i = 0usize;
    while i + 3 <= bytes.len() {
        if &bytes[i..i + 3] == b"atg" {
            starts.push(i);
        }
        i += 1;
    }
    starts.sort_unstable();
    starts.dedup();
    starts
}

fn get_orfs(
    starts: &[usize],
    stops: &[usize],
    seq: &str,
    direction: char,
    table_num: u16,
) -> Vec<Orf> {
    let mut last_delete_pos: [i64; 3] = [-1, -1, -1];
    let mut orfs = Vec::new();
    let seq_length = seq.len() as i64;
    let bytes = seq.as_bytes();
    for &start_pos in starts {
        let frame = start_pos % 3;
        for &stop_pos in stops {
            if stop_pos > start_pos
                && (stop_pos - start_pos) % 3 == 0
                && (start_pos as i64) > last_delete_pos[frame]
            {
                last_delete_pos[frame] = stop_pos as i64;
                let start_pos_adj = start_pos as i64 + 1;
                let stop_pos_adj = stop_pos as i64 + 1 + 2;
                let (start, stop) = if direction == '+' {
                    (start_pos_adj, stop_pos_adj)
                } else {
                    (
                        seq_length - start_pos_adj + 1,
                        seq_length - stop_pos_adj + 1,
                    )
                };
                // Perl substr() clamps at end-of-string when a terminal
                // partial stop (L, L-1, L-2) runs past the sequence end.
                let end = (stop_pos + 3).min(seq.len());
                let orf_seq = &seq[start_pos..end];
                let protein = translate_sequence_v7(table_num, orf_seq, 1);
                // Perl confesses on intervening stops; the scanner logic
                // guarantees none, so debug_assert only.
                debug_assert!(!protein[..protein.len().saturating_sub(1)].contains('*'));
                orfs.push(Orf {
                    sequence: orf_seq.to_string(),
                    protein,
                    start,
                    stop,
                    orient: direction,
                });
                break;
            }
        }
    }
    let _ = bytes;
    orfs
}

/// capture_all_ORFs + the caller's second reverse-sort, folded into one
/// stable length-descending sort that preserves capture order for ties.
/// Returns an empty vec for sequences shorter than 3 nt (Perl warns only).
pub fn capture_all_orfs_v7(sequence: &str, config: ScanConfig, table_num: u16) -> Vec<Orf> {
    let mut orfs = capture_all_orfs_unsorted(sequence, config, table_num);
    // Net effect of Perl's two reverse-sorts: length descending with ties in
    // original capture order. Rust's sort_by is stable, so a single stable
    // descending sort reproduces it exactly.
    orfs.sort_by(|a, b| b.nt_len().cmp(&a.nt_len()));
    orfs
}

/// Raw capture without any sorting, for callers that need Longest_orf.pm's
/// own single reverse-sort (e.g. Gene_obj::_get_cds_start_pos).
pub fn capture_all_orfs_unsorted(sequence: &str, config: ScanConfig, table_num: u16) -> Vec<Orf> {
    if sequence.len() < 3 {
        return Vec::new();
    }
    let seq = sequence.to_ascii_lowercase();
    let stop_codons: Vec<String> = crate::stop_codons_t(table_num);
    let mut orfs: Vec<Orf> = Vec::new();
    if config.forward_strand {
        let stops = identify_putative_stops(&seq, &stop_codons, config.allow_3prime_partials);
        let starts = identify_putative_starts(&seq, &stops, config.allow_5prime_partials);
        orfs.extend(get_orfs(&starts, &stops, &seq, '+', table_num));
    }
    if config.reverse_strand {
        let rc = revcomp_scanner(&seq);
        let stops = identify_putative_stops(&rc, &stop_codons, config.allow_3prime_partials);
        let starts = identify_putative_starts(&rc, &stops, config.allow_5prime_partials);
        orfs.extend(get_orfs(&starts, &stops, &rc, '-', table_num));
    }
    orfs
}

/// Gene_obj::_get_cds_start_pos + set_CDS_phases for the single-exon case.
///
/// Runs Longest_orf (allow_partials, forward only) on the CDS sequence,
/// takes the longest ORF's start, then prefers among the first 3 ORFs one
/// spanning nearly the whole CDS (len > cds_len-3, start<=3, protein ends
/// with '*'). start_pos 0/1/2 maps to GFF phase 0/2/1.
/// Returns None when no ORF can be found (Perl dies in that case).
pub fn cds_start_phase(cds_sequence: &str, table_num: u16) -> Option<u8> {
    let config = ScanConfig {
        allow_5prime_partials: true,
        allow_3prime_partials: true,
        forward_strand: true,
        reverse_strand: false,
    };
    let mut orfs = capture_all_orfs_unsorted(cds_sequence, config, table_num);
    if orfs.is_empty() {
        return None;
    }
    // Longest_orf.pm's internal single reverse-sort = sort ASC then reverse:
    // length DESCENDING with ties in REVERSE capture order (unlike the
    // caller's double-reverse, which preserves capture order for ties).
    orfs.sort_by(|a, b| a.nt_len().cmp(&b.nt_len()));
    orfs.reverse();
    let cds_length = cds_sequence.len() as i64;
    let mut orf_pos = orfs[0].start;
    for orf in orfs.iter().take(3) {
        if (orf.sequence.len() as i64) > cds_length - 3
            && orf.start <= 3
            && orf.protein.ends_with('*')
        {
            if orf.start != orf_pos {
                orf_pos = orf.start;
            }
            break;
        }
    }
    let start_pos = orf_pos - 1;
    // set_CDS_phases: start_pos -> first_phase = [0,2,1]; to_GFF3_format
    // then swaps 1<->2 for the GFF3 spec. Net effect: GFF3 phase = orfPos-1.
    match start_pos {
        0..=2 => Some(start_pos as u8),
        _ => None, // Perl confesses for orfPos > 3
    }
}

/// Boundary adjustment applied by TransDecoder.LongOrfs after scanning:
/// coordinates running off either end are pulled back by one codon.
pub fn adjust_boundaries(start: i64, stop: i64, seq_len: i64) -> (i64, i64) {
    let (mut start, mut stop) = (start, stop);
    if stop > seq_len {
        stop -= 3;
    }
    if start > seq_len {
        start -= 3;
    }
    if stop < 1 {
        stop += 3;
    }
    if start < 1 {
        start += 3;
    }
    (start, stop)
}

/// Nuc_translator::reverse_complement is re-exported for CDS sequence
/// generation (Gene_obj uses the Nuc_translator flavour, which maps U).
pub use crate::reverse_complement_v7 as revcomp_for_cds;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp_scanner_leaves_bdhv_and_u() {
        assert_eq!(revcomp_scanner("atgbdhvu"), "uvhdbcat");
        assert_eq!(reverse_complement_v7("atgbdhvu"), "avhdbcat");
    }
}
