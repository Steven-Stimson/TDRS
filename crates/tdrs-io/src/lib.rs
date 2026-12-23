//! tdrs-io: v7 output writers (GFF3 single-exon ORF blocks, base_freqs.dat,
//! longorfs.params.json). Byte layout verified against MANE oracle output.

use std::collections::HashMap;
use std::fmt::Write as _;
use tdrs_v7_core::scanner::revcomp_for_cds;

/// One single-exon ORF gene model ready for GFF3 serialization.
pub struct OrfModel<'a> {
    pub acc: &'a str,
    pub model_id: &'a str,
    /// gene id already suffixed with ~~model_id
    pub gene_id: &'a str,
    pub prot_type: &'a str,
    pub orient: char,
    pub start: i64,
    pub stop: i64,
    pub seq_len: i64,
    /// GFF phase from Gene_obj::set_CDS_phases (0 for normal ATG starts).
    pub phase: u8,
}

/// Gene_obj::to_GFF3_format: IDs containing ';' are wrapped in double quotes.
fn quote_id(id: &str) -> String {
    if id.contains(';') {
        format!("\"{id}\"")
    } else {
        id.to_string()
    }
}

fn utr_and_cds_lines(m: &OrfModel, out: &mut String) {
    let name = format!("ORF type:{} ({})", m.prot_type, m.orient);
    let gene_id = quote_id(m.gene_id);
    let model_id = quote_id(m.model_id);
    // gene + mRNA share the full transcript span.
    for (feature, id_part) in [
        ("gene", format!("ID={}", gene_id)),
        ("mRNA", format!("ID={};Parent={}", model_id, gene_id)),
    ] {
        writeln!(
            out,
            "{}\ttransdecoder\t{}\t1\t{}\t.\t{}\t.\t{};Name=\"{}\"",
            m.acc, feature, m.seq_len, m.orient, id_part, name
        )
        .unwrap();
    }
    // UTRs are only written when their length exceeds 2 nt
    // (has_5prime_UTR/has_3prime_UTR in Gene_obj.pm).
    let (utr5, utr3) = if m.orient == '+' {
        (
            (m.start - 1 > 2).then_some((1i64, m.start - 1)),
            (m.seq_len - m.stop > 2).then_some((m.stop + 1, m.seq_len)),
        )
    } else {
        (
            (m.seq_len - m.start > 2).then_some((m.start + 1, m.seq_len)),
            (m.stop - 1 > 2).then_some((1i64, m.stop - 1)),
        )
    };
    if let Some((s, e)) = utr5 {
        writeln!(
            out,
            "{}\ttransdecoder\tfive_prime_UTR\t{}\t{}\t.\t{}\t.\tID={}.utr5p1;Parent={}",
            m.acc, s, e, m.orient, model_id, model_id
        )
        .unwrap();
    }
    writeln!(
        out,
        "{}\ttransdecoder\texon\t1\t{}\t.\t{}\t.\tID={}.exon1;Parent={}",
        m.acc, m.seq_len, m.orient, model_id, model_id
    )
    .unwrap();
    let (cds_s, cds_e) = if m.orient == '+' {
        (m.start, m.stop)
    } else {
        (m.stop, m.start)
    };
    // set_CDS_phases: protein lacking ^M => 5' partial; lacking *$ => 3'.
    // Single-exon CDS is both first_cds and last_cds.
    let prime5_partial = matches!(m.prot_type, "5prime_partial" | "internal");
    let prime3_partial = matches!(m.prot_type, "3prime_partial" | "internal");
    let mut partial_text = String::new();
    if prime5_partial {
        partial_text.push_str(";5_prime_partial=true");
    }
    if prime3_partial {
        partial_text.push_str(";3_prime_partial=true");
    }
    writeln!(
        out,
        "{}\ttransdecoder\tCDS\t{}\t{}\t.\t{}\t{}\tID=cds.{};Parent={}{}",
        m.acc, cds_s, cds_e, m.orient, m.phase, model_id, model_id, partial_text
    )
    .unwrap();
    if let Some((s, e)) = utr3 {
        writeln!(
            out,
            "{}\ttransdecoder\tthree_prime_UTR\t{}\t{}\t.\t{}\t.\tID={}.utr3p1;Parent={}",
            m.acc, s, e, m.orient, model_id, model_id
        )
        .unwrap();
    }
}

/// Gene_obj::to_GFF3_format(source => "transdecoder") for single-exon ORFs.
pub fn orf_model_to_gff3(m: &OrfModel) -> String {
    let mut out = String::new();
    utr_and_cds_lines(m, &mut out);
    out
}

/// Gene_obj::create_CDS_sequence for the single-exon case, preserving the
/// original sequence's letter case.
pub fn create_cds_sequence(sequence: &str, start: i64, stop: i64, orient: char) -> String {
    let (lo, hi) = if orient == '+' {
        (start, stop)
    } else {
        (stop, start)
    };
    let sub = &sequence[(lo - 1) as usize..hi as usize];
    if orient == '+' {
        sub.to_string()
    } else {
        revcomp_for_cds(sub)
    }
}

/// compute_base_probs.pl: per-base counts over uppercased sequences; in
/// two-strand mode each base also absorbs its complement's count.
/// Output rows A/C/G/T with ratio formatted %.3f.
pub fn base_freqs_dat<'a, I: Iterator<Item = &'a str>>(
    sequences: I,
    top_strand_only: bool,
) -> Option<String> {
    let mut counts: HashMap<u8, u64> = HashMap::new();
    for seq in sequences {
        for b in seq.bytes() {
            *counts.entry(b.to_ascii_uppercase()).or_insert(0) += 1;
        }
    }
    let get = |b: u8| counts.get(&b).copied().unwrap_or(0);
    let complement = |b: u8| match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        other => other,
    };
    let mut merged = [0u64; 4];
    for (i, b) in b"ACGT".iter().enumerate() {
        merged[i] = get(*b)
            + if top_strand_only {
                0
            } else {
                get(complement(*b))
            };
    }
    let sum: u64 = merged.iter().sum();
    if sum == 0 {
        // compute_base_probs.pl dies on 0/0 instead of writing NaN ratios.
        return None;
    }
    let mut out = String::new();
    for (i, b) in b"ACGT".iter().enumerate() {
        let ratio = merged[i] as f64 / sum as f64;
        writeln!(out, "{}\t{}\t{:.3}", *b as char, merged[i], ratio).unwrap();
    }
    Some(out)
}

/// longorfs.params.json: fixed printf layout, no trailing newline.
pub fn longorfs_params_json(
    min_protein_length: i64,
    genetic_code: &str,
    strand_specific: bool,
    complete_orfs_only: bool,
) -> String {
    format!(
        "{{\n \"min_protein_length\": {},\n \"genetic_code\": \"{}\",\n \"strand_specific\": {},\n \"complete_orfs_only\": {}\n}}",
        min_protein_length,
        genetic_code,
        if strand_specific { "true" } else { "false" },
        if complete_orfs_only { "true" } else { "false" }
    )
}
