//! Gene model representation shared by LongOrfs output, selection, start
//! refinement and final writers. Mirrors Gene_obj behaviour for the
//! single-exon ORF case, including com_name-driven Name attributes.

use std::fmt::Write as _;
use tdrs_v7_core::scanner::revcomp_for_cds;

#[derive(Debug, Clone)]
pub struct GeneModel {
    pub acc: String,
    /// gene id including ~~model_id
    pub gene_id: String,
    pub model_id: String,
    /// "ORF type:<type> (<orient>)" initially; selection appends ",score=.."
    pub com_name: String,
    pub orient: char,
    /// CDS coordinates in 5'->3' orientation (end5 > end3 on minus strand)
    pub cds_end5: i64,
    pub cds_end3: i64,
    pub seq_len: i64,
    pub phase: u8,
}

impl GeneModel {
    pub fn prot_type(&self) -> &str {
        self.com_name
            .strip_prefix("ORF type:")
            .and_then(|s| s.split(' ').next())
            .unwrap_or("internal")
    }

    pub fn cds_len(&self) -> i64 {
        (self.cds_end5 - self.cds_end3).abs() + 1
    }

    pub fn model_span(&self) -> (i64, i64) {
        (self.cds_end5, self.cds_end3)
    }

    pub fn sorted_span(&self) -> (i64, i64) {
        if self.cds_end5 <= self.cds_end3 {
            (self.cds_end5, self.cds_end3)
        } else {
            (self.cds_end3, self.cds_end5)
        }
    }

    fn utr5(&self) -> Option<(i64, i64)> {
        if self.orient == '+' {
            (self.cds_end5 - 1 > 2).then_some((1, self.cds_end5 - 1))
        } else {
            (self.seq_len - self.cds_end5 > 2).then_some((self.cds_end5 + 1, self.seq_len))
        }
    }
    fn utr3(&self) -> Option<(i64, i64)> {
        if self.orient == '+' {
            (self.seq_len - self.cds_end3 > 2).then_some((self.cds_end3 + 1, self.seq_len))
        } else {
            (self.cds_end3 - 1 > 2).then_some((1, self.cds_end3 - 1))
        }
    }

    /// Gene_obj::create_CDS_sequence (original letter case preserved).
    pub fn cds_sequence(&self, sequence: &str) -> String {
        let (lo, hi) = self.sorted_span();
        let sub = &sequence[(lo - 1) as usize..hi as usize];
        if self.orient == '+' {
            sub.to_string()
        } else {
            revcomp_for_cds(sub)
        }
    }

    /// Gene_obj::to_GFF3_format(source => "transdecoder"), with com_name as
    /// the Name attribute (selection appends ",score=..").
    pub fn to_gff3(&self) -> String {
        fn quote(id: &str) -> String {
            if id.contains(';') {
                format!("\"{id}\"")
            } else {
                id.to_string()
            }
        }
        let gene_id = quote(&self.gene_id);
        let model_id = quote(&self.model_id);
        let name = &self.com_name;
        let mut out = String::new();
        for (feature, id_part) in [
            ("gene", format!("ID={gene_id}")),
            ("mRNA", format!("ID={model_id};Parent={gene_id}")),
        ] {
            writeln!(
                out,
                "{}\ttransdecoder\t{}\t1\t{}\t.\t{}\t.\t{};Name=\"{}\"",
                self.acc, feature, self.seq_len, self.orient, id_part, name
            )
            .unwrap();
        }
        if let Some((s, e)) = self.utr5() {
            writeln!(
                out,
                "{}\ttransdecoder\tfive_prime_UTR\t{}\t{}\t.\t{}\t.\tID={}.utr5p1;Parent={}",
                self.acc, s, e, self.orient, model_id, model_id
            )
            .unwrap();
        }
        writeln!(
            out,
            "{}\ttransdecoder\texon\t1\t{}\t.\t{}\t.\tID={}.exon1;Parent={}",
            self.acc, self.seq_len, self.orient, model_id, model_id
        )
        .unwrap();
        let (cds_s, cds_e) = self.sorted_span();
        // LongOrfs records ORF type only in com_name; it never sets
        // Gene_obj::{is_5prime_partial,is_3prime_partial}. Consequently the
        // v7 no-homology Predict chain emits no partial=true CDS attributes.
        writeln!(
            out,
            "{}\ttransdecoder\tCDS\t{}\t{}\t.\t{}\t{}\tID=cds.{};Parent={}",
            self.acc, cds_s, cds_e, self.orient, self.phase, model_id, model_id
        )
        .unwrap();
        if let Some((s, e)) = self.utr3() {
            writeln!(
                out,
                "{}\ttransdecoder\tthree_prime_UTR\t{}\t{}\t.\t{}\t.\tID={}.utr3p1;Parent={}",
                self.acc, s, e, self.orient, model_id, model_id
            )
            .unwrap();
        }
        out
    }

    /// Gene_obj::to_BED_format: 12 columns, com_name with spaces -> '_'.
    pub fn to_bed(&self) -> String {
        let (lend, rend) = self.sorted_span();
        let name = format!(
            "ID={};{};{}",
            self.model_id,
            self.gene_id,
            self.com_name.replace(' ', "_")
        );
        format!(
            "{}\t0\t{}\t{}\t0\t{}\t{}\t{}\t0\t1\t{}\t0\n",
            self.acc,
            self.seq_len,
            name,
            self.orient,
            lend - 1,
            rend,
            self.seq_len
        )
    }

    /// Start-codon refinement: move CDS end5 to a downstream ATG and update
    /// com_name (internal->3prime_partial, 5prime_partial->complete).
    pub fn revise_start(&mut self, new_end5: i64) {
        self.cds_end5 = new_end5;
        if self.com_name.contains("internal") {
            self.com_name = self.com_name.replace("internal", "3prime_partial");
        } else if self.com_name.contains("5prime_partial") {
            self.com_name = self.com_name.replace("5prime_partial", "complete");
        }
    }
}

/// Parse a longest_orfs.gff3 file back into gene models (index_GFF3_gene_objs
/// for the single-exon case).
pub fn parse_gff3(text: &str) -> Vec<GeneModel> {
    let mut models: Vec<GeneModel> = Vec::new();
    let mut current: Option<GeneModel> = None;
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 9 {
            continue;
        }
        let (feature, strand, attrs) = (cols[2], cols[6], cols[8]);
        match feature {
            "gene" => {
                let id = attr_value(attrs, "ID").unwrap_or_default();
                let name = attr_value(attrs, "Name").unwrap_or_default();
                let (acc, start, end) = (
                    cols[0].to_string(),
                    cols[3].parse::<i64>().unwrap_or(1),
                    cols[4].parse::<i64>().unwrap_or(1),
                );
                let model_id = id.split("~~").nth(1).unwrap_or("").to_string();
                current = Some(GeneModel {
                    acc,
                    gene_id: id,
                    model_id,
                    com_name: name,
                    orient: strand.chars().next().unwrap_or('+'),
                    cds_end5: start,
                    cds_end3: end,
                    seq_len: end,
                    phase: 0,
                });
            }
            "CDS" => {
                if let Some(m) = current.as_mut() {
                    let (s, e) = (
                        cols[3].parse::<i64>().unwrap(),
                        cols[4].parse::<i64>().unwrap(),
                    );
                    if m.orient == '+' {
                        m.cds_end5 = s;
                        m.cds_end3 = e;
                    } else {
                        m.cds_end5 = e;
                        m.cds_end3 = s;
                    }
                    m.phase = cols[7].parse::<u8>().unwrap_or(0);
                    let acc = m.acc.clone();
                    let model = m.clone();
                    models.push(model);
                    let _ = acc;
                    current = None;
                }
            }
            _ => {}
        }
    }
    models
}

fn attr_value<'a>(attrs: &'a str, key: &str) -> Option<String> {
    fn hex(byte: u8) -> Option<u8> {
        match byte {
            b'0'..=b'9' => Some(byte - b'0'),
            b'a'..=b'f' => Some(byte - b'a' + 10),
            b'A'..=b'F' => Some(byte - b'A' + 10),
            _ => None,
        }
    }
    fn uri_unescape(value: &str) -> String {
        let input = value.as_bytes();
        let mut out = Vec::with_capacity(input.len());
        let mut index = 0;
        while index < input.len() {
            if input[index] == b'%' && index + 2 < input.len() {
                if let (Some(high), Some(low)) = (hex(input[index + 1]), hex(input[index + 2])) {
                    out.push(high * 16 + low);
                    index += 3;
                    continue;
                }
            }
            out.push(input[index]);
            index += 1;
        }
        String::from_utf8_lossy(&out).into_owned()
    }
    for part in attrs.split(';') {
        if let Some((k, v)) = part.split_once('=') {
            if k == key {
                // GFF3_utils2::index_GFF3_gene_objs applies uri_unescape to
                // the attribute field before extracting ID and Name.
                return Some(uri_unescape(v.trim_matches('"')));
            }
        }
    }
    None
}

/// gff3_file_to_proteins.pl output record (pep or CDS fasta with 60-col wrap).
pub fn protein_fasta_record(
    model: &GeneModel,
    sequence: &str,
    seq_type: &str,
    table_num: u16,
) -> Option<String> {
    let cds = model.cds_sequence(sequence);
    let (seq, seqlen) = match seq_type {
        "prot" => {
            let mut p = tdrs_v7_core::translate_sequence_v7(table_num, &cds, 1);
            let mut len = p.len();
            if p.ends_with('*') {
                len -= 1;
            }
            (std::mem::take(&mut p), len)
        }
        "CDS" => (cds.clone(), cds.len()),
        _ => return None,
    };
    if seq.is_empty() {
        return None;
    }
    let (lend, rend) = model.sorted_span();
    let header = format!(
        ">{} {}  {} len:{} {}:{}-{}({})",
        model.model_id, model.gene_id, model.com_name, seqlen, model.acc, lend, rend, model.orient
    );
    let mut out = header;
    out.push('\n');
    for chunk in seq.as_bytes().chunks(60) {
        out.push_str(std::str::from_utf8(chunk).unwrap());
        out.push('\n');
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model() -> GeneModel {
        GeneModel {
            acc: "tx".to_string(),
            gene_id: "GENE.tx~~tx.p1".to_string(),
            model_id: "tx.p1".to_string(),
            com_name: "ORF type:5prime_partial (+),score=251.56".to_string(),
            orient: '+',
            cds_end5: 2,
            cds_end3: 943,
            seq_len: 1285,
            phase: 0,
        }
    }

    #[test]
    fn gff_and_bed_match_v7_single_exon_format() {
        let model = model();
        let gff = model.to_gff3();
        assert!(gff.contains("tx\ttransdecoder\tCDS\t2\t943\t.\t+\t0\tID=cds.tx.p1;Parent=tx.p1\n"));
        assert!(!gff.contains("partial=true"));
        assert!(gff.contains("five_prime_UTR") == false); // one-base 5' UTR is omitted
        assert!(gff.contains("three_prime_UTR\t944\t1285"));
        let bed = model.to_bed();
        assert_eq!(bed.trim_end().split('\t').count(), 12);
        assert_eq!(
            bed,
            "tx\t0\t1285\tID=tx.p1;GENE.tx~~tx.p1;ORF_type:5prime_partial_(+),score=251.56\t0\t+\t1\t943\t0\t1\t1285\t0\n"
        );
        let parsed = parse_gff3(&gff);
        assert_eq!(parsed.len(), 1);
        assert_eq!(parsed[0].model_id, "tx.p1");
        assert_eq!(parsed[0].sorted_span(), (2, 943));
    }

    #[test]
    fn fasta_writer_preserves_stop_but_excludes_it_from_length() {
        let mut model = model();
        model.com_name = "ORF type:complete (+)".to_string();
        model.cds_end5 = 1;
        model.cds_end3 = 9;
        model.seq_len = 9;
        let pep = protein_fasta_record(&model, "ATGAAATAA", "prot", 1).unwrap();
        assert_eq!(
            pep,
            ">tx.p1 GENE.tx~~tx.p1  ORF type:complete (+) len:2 tx:1-9(+)\nMK*\n"
        );
        let cds = protein_fasta_record(&model, "ATGAAATAA", "CDS", 1).unwrap();
        assert!(cds.contains("len:9 tx:1-9(+)\nATGAAATAA\n"));
    }
}
