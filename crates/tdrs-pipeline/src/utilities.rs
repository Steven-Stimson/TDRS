//! Standalone GTF/GFF3/FASTA utilities built on the validated wrapper types.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;

use crate::wrapper::{alignment_gff3, extract_cdna, parse_gtf};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Span {
    start: usize,
    end: usize,
}

impl Span {
    fn new(start: usize, end: usize) -> Result<Self, String> {
        if start == 0 || end == 0 || start > end {
            return Err(format!("Error, invalid coordinates {start}-{end}"));
        }
        Ok(Self { start, end })
    }

    fn len(self) -> usize {
        self.end - self.start + 1
    }
}

#[derive(Clone, Debug)]
struct Model {
    contig: String,
    gene_id: String,
    model_id: String,
    com_name: String,
    strand: char,
    exons: Vec<Span>,
    cds: Vec<Span>,
    gene_line: Option<String>,
    feature_lines: Vec<String>,
}

impl Model {
    fn span(&self) -> Result<Span, String> {
        let spans = if self.cds.is_empty() {
            &self.exons
        } else {
            &self.cds
        };
        let start = spans.iter().map(|s| s.start).min();
        let end = spans.iter().map(|s| s.end).max();
        match (start, end) {
            (Some(start), Some(end)) => Ok(Span { start, end }),
            _ => Err(format!(
                "Error, missing coding/exon span for {}",
                self.model_id
            )),
        }
    }

    fn to_gff3(&self) -> Result<String, String> {
        let span = self.span()?;
        let mut out = String::new();
        if let Some(line) = &self.gene_line {
            out.push_str(&with_transdecoder_source(line));
            out.push('\n');
        } else {
            writeln!(
                out,
                "{}\ttransdecoder\tgene\t{}\t{}\t.\t{}\t.\tID={};Name=\"{}\"",
                self.contig, span.start, span.end, self.strand, self.gene_id, self.com_name
            )
            .unwrap();
        }
        for line in &self.feature_lines {
            out.push_str(&with_transdecoder_source(line));
            out.push('\n');
        }
        out.push('\n');
        Ok(out)
    }
}

fn with_transdecoder_source(line: &str) -> String {
    let mut fields: Vec<&str> = line.split('\t').collect();
    if fields.len() >= 9 {
        fields[1] = "transdecoder";
        fields.join("\t")
    } else {
        line.to_string()
    }
}

fn unquote(value: &str) -> String {
    value
        .strip_prefix('"')
        .and_then(|v| v.strip_suffix('"'))
        .unwrap_or(value)
        .to_string()
}

fn attrs(text: &str) -> HashMap<String, String> {
    text.split(';')
        .filter_map(|part| part.split_once('='))
        .map(|(key, value)| (key.to_string(), unquote(value)))
        .collect()
}

fn parent_ids(attributes: &HashMap<String, String>) -> Vec<&str> {
    attributes
        .get("Parent")
        .map(|value| value.split(',').collect())
        .unwrap_or_default()
}

fn parse_models(text: &str) -> Result<Vec<Model>, String> {
    let mut models: Vec<Model> = Vec::new();
    let mut by_id: HashMap<String, usize> = HashMap::new();
    let mut genes: HashMap<String, (String, Option<String>)> = HashMap::new();
    for raw in text.lines() {
        if raw.trim().is_empty() || raw.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = raw.split('\t').collect();
        if fields.len() < 9 {
            return Err(format!("Error, invalid GFF3 line: {raw}"));
        }
        let attributes = attrs(fields[8]);
        match fields[2] {
            "gene" => {
                if let Some(id) = attributes.get("ID") {
                    genes.insert(
                        id.clone(),
                        (
                            attributes.get("Name").cloned().unwrap_or_default(),
                            Some(raw.to_string()),
                        ),
                    );
                }
            }
            "mRNA" | "transcript" => {
                let model_id = attributes
                    .get("ID")
                    .ok_or_else(|| format!("Error, mRNA without ID: {raw}"))?
                    .clone();
                let gene_id = attributes.get("Parent").cloned().unwrap_or_default();
                let (gene_name, gene_line) = genes
                    .get(&gene_id)
                    .cloned()
                    .unwrap_or_else(|| (String::new(), None))
                    .clone();
                let com_name = attributes
                    .get("Name")
                    .cloned()
                    .filter(|name| !name.is_empty())
                    .unwrap_or(gene_name);
                by_id.insert(model_id.clone(), models.len());
                models.push(Model {
                    contig: fields[0].to_string(),
                    gene_id,
                    model_id,
                    com_name,
                    strand: fields[6].chars().next().unwrap_or('.'),
                    exons: Vec::new(),
                    cds: Vec::new(),
                    gene_line,
                    feature_lines: vec![raw.to_string()],
                });
            }
            "exon" | "CDS" => {
                let span = Span::new(
                    fields[3]
                        .parse()
                        .map_err(|_| format!("Error, invalid feature start: {raw}"))?,
                    fields[4]
                        .parse()
                        .map_err(|_| format!("Error, invalid feature end: {raw}"))?,
                )?;
                for parent in parent_ids(&attributes) {
                    if let Some(index) = by_id.get(parent).copied() {
                        let model = &mut models[index];
                        if fields[2] == "exon" {
                            model.exons.push(span);
                        } else {
                            model.cds.push(span);
                        }
                        model.feature_lines.push(raw.to_string());
                    }
                }
            }
            _ => {
                for parent in parent_ids(&attributes) {
                    if let Some(index) = by_id.get(parent).copied() {
                        models[index].feature_lines.push(raw.to_string());
                    }
                }
            }
        }
    }
    for model in &mut models {
        model.exons.sort_by_key(|span| span.start);
        model.cds.sort_by_key(|span| span.start);
    }
    Ok(models)
}

fn checked_subsequence<'a>(sequence: &'a str, span: Span, contig: &str) -> Result<&'a str, String> {
    if span.end > sequence.len() {
        return Err(format!(
            "Error, coordinates {}-{} exceed sequence {} length {}",
            span.start,
            span.end,
            contig,
            sequence.len()
        ));
    }
    Ok(&sequence[span.start - 1..span.end])
}

fn joined_sequence(
    model: &Model,
    spans: &[Span],
    genome: &str,
    spliced: bool,
) -> Result<String, String> {
    let mut spans = spans.to_vec();
    spans.sort_by_key(|span| span.start);
    let mut out = String::new();
    if spliced {
        for span in spans {
            out.push_str(checked_subsequence(genome, span, &model.contig)?);
        }
    } else {
        let start = spans.iter().map(|span| span.start).min();
        let end = spans.iter().map(|span| span.end).max();
        let span = match (start, end) {
            (Some(start), Some(end)) => Span { start, end },
            _ => model.span()?,
        };
        out.push_str(checked_subsequence(genome, span, &model.contig)?);
    }
    if model.strand == '-' {
        Ok(tdrs_v7_core::reverse_complement_v7(&out))
    } else if model.strand == '+' {
        Ok(out)
    } else {
        Err(format!(
            "Error, invalid strand {} for {}",
            model.strand, model.model_id
        ))
    }
}

fn fasta_record(
    model: &Model,
    genome: &HashMap<String, String>,
    seq_type: &str,
    table: u16,
) -> Result<Option<String>, String> {
    let sequence = genome
        .get(&model.contig)
        .ok_or_else(|| format!("Error, no sequence for {}", model.contig))?;
    let (mut seq, model_span) = match seq_type {
        "prot" | "CDS" => {
            if model.cds.is_empty() {
                return Ok(None);
            }
            (
                joined_sequence(model, &model.cds, sequence, true)?,
                model.span()?,
            )
        }
        "cDNA" => (
            joined_sequence(model, &model.exons, sequence, true)?,
            model.span()?,
        ),
        "gene" => (
            joined_sequence(model, &model.exons, sequence, false)?,
            model.span()?,
        ),
        _ => {
            return Err(format!(
                "Error, don't understand sequence type [{seq_type}]"
            ))
        }
    };
    if seq_type == "prot" {
        seq = tdrs_v7_core::translate_sequence_v7(table, &seq, 1);
    }
    if seq.is_empty() {
        return Ok(None);
    }
    let mut seq_len = seq.len();
    if seq.ends_with('*') {
        seq_len -= 1;
    }
    let com_name = if model.com_name == model.model_id {
        ""
    } else {
        model.com_name.as_str()
    };
    let mut out = format!(
        ">{} {}  {} len:{} {}:{}-{}({})\n",
        model.model_id,
        model.gene_id,
        com_name,
        seq_len,
        model.contig,
        model_span.start,
        model_span.end,
        model.strand
    );
    for chunk in seq.as_bytes().chunks(60) {
        out.push_str(std::str::from_utf8(chunk).unwrap());
        out.push('\n');
    }
    Ok(Some(out))
}

pub fn gff3_file_to_proteins(
    gff3_text: &str,
    genome: &HashMap<String, String>,
    seq_type: &str,
    genetic_code: u16,
) -> Result<String, String> {
    if !matches!(seq_type, "prot" | "CDS" | "cDNA" | "gene") {
        return Err(format!(
            "Error, don't understand sequence type [{seq_type}]"
        ));
    }
    let models = parse_models(gff3_text)?;
    let mut by_contig: BTreeMap<&str, Vec<&Model>> = BTreeMap::new();
    for model in &models {
        by_contig.entry(&model.contig).or_default().push(model);
    }
    let mut out = String::new();
    let mut genes_written = HashSet::new();
    for group in by_contig.into_values() {
        for model in group {
            if seq_type == "gene" && !genes_written.insert(&model.gene_id) {
                continue;
            }
            if let Some(record) = fasta_record(model, genome, seq_type, genetic_code)? {
                out.push_str(&record);
            } else {
                eprintln!("-warning, no {seq_type} sequence for {}", model.model_id);
            }
        }
    }
    Ok(out)
}

pub fn remove_eclipsed_orfs(gff3_text: &str) -> Result<String, String> {
    let models = parse_models(gff3_text)?;
    let mut by_contig: BTreeMap<&str, Vec<&Model>> = BTreeMap::new();
    for model in &models {
        by_contig.entry(&model.contig).or_default().push(model);
    }
    let mut out = String::new();
    for group in by_contig.into_values() {
        let mut entries = group;
        entries.sort_by_key(|model| model.span().map(|span| span.len()).unwrap_or(0));
        entries.reverse();
        let mut kept: Vec<&Model> = Vec::new();
        for model in entries {
            let span = model.span()?;
            let eclipsed = kept.iter().any(|larger| {
                !model.cds.is_empty()
                    && !larger.cds.is_empty()
                    && model.strand == larger.strand
                    && larger
                        .span()
                        .map(|other| span.start > other.start && span.end < other.end)
                        .unwrap_or(false)
            });
            if eclipsed {
                eprintln!(
                    "\tECLIPSE: {} is eclipsed by longer ORF, removing it.",
                    model.model_id
                );
            } else {
                kept.push(model);
            }
        }
        for model in kept {
            out.push_str(&model.to_gff3()?);
        }
    }
    Ok(out)
}

pub fn gff3_file_to_bed(gff3_text: &str) -> Result<String, String> {
    let models = parse_models(gff3_text)?;
    let mut entries = models;
    entries.sort_by(|a, b| {
        a.contig
            .cmp(&b.contig)
            .then_with(|| {
                a.exons
                    .iter()
                    .map(|s| s.start)
                    .min()
                    .cmp(&b.exons.iter().map(|s| s.start).min())
            })
            .then_with(|| {
                a.exons
                    .iter()
                    .map(|s| s.end)
                    .max()
                    .cmp(&b.exons.iter().map(|s| s.end).max())
            })
            .then_with(|| a.model_id.cmp(&b.model_id))
    });
    let mut out = String::new();
    for model in entries {
        let exon_start = model.exons.iter().map(|s| s.start).min().unwrap();
        let exon_end = model.exons.iter().map(|s| s.end).max().unwrap();
        let cds_span = model.span()?;
        let sizes: Vec<String> = model
            .exons
            .iter()
            .map(|exon| exon.len().to_string())
            .collect();
        let starts: Vec<String> = model
            .exons
            .iter()
            .map(|exon| (exon.start - exon_start).to_string())
            .collect();
        writeln!(
            out,
            "{}\t{}\t{}\tID={};{};{}\t0\t{}\t{}\t{}\t0\t{}\t{}\t{}",
            model.contig,
            exon_start - 1,
            exon_end,
            model.model_id,
            model.gene_id,
            model.com_name.replace(' ', "_"),
            model.strand,
            cds_span.start - 1,
            cds_span.end,
            model.exons.len(),
            sizes.join(","),
            starts.join(",")
        )
        .unwrap();
    }
    Ok(out)
}

pub fn gtf_to_alignment(gtf_text: &str) -> Result<String, String> {
    Ok(alignment_gff3(&parse_gtf(gtf_text)?))
}

pub fn gtf_genome_to_cdna(
    gtf_text: &str,
    genome: &HashMap<String, String>,
) -> Result<String, String> {
    let chains = parse_gtf(gtf_text)?;
    let mut out = String::new();
    for chain in chains {
        let sequence = genome
            .get(&chain.contig)
            .ok_or_else(|| format!("Error, no seq for {}", chain.contig))?;
        writeln!(
            out,
            ">{} {}\n{}",
            chain.transcript_id,
            chain.gene_id,
            extract_cdna(&chain, sequence)?
        )
        .unwrap();
    }
    Ok(out)
}

pub fn gtf_to_bed(gtf_text: &str) -> Result<String, String> {
    let chains = parse_gtf(gtf_text)?;
    let mut out = String::new();
    for chain in chains {
        let start = chain.exons.first().unwrap().start;
        let end = chain.exons.last().unwrap().end;
        let sizes: Vec<String> = chain
            .exons
            .iter()
            .map(|exon| (exon.end - exon.start + 1).to_string())
            .collect();
        let starts: Vec<String> = chain
            .exons
            .iter()
            .map(|exon| (exon.start - start).to_string())
            .collect();
        writeln!(
            out,
            "{}\t{}\t{}\tID={};{};{}_{}\t0\t{}\t{}\t{}\t0\t{}\t{}\t{}",
            chain.contig,
            start - 1,
            end,
            chain.transcript_id,
            chain.gene_id,
            chain.gene_id,
            chain.transcript_id,
            chain.strand,
            start - 1,
            end,
            chain.exons.len(),
            sizes.join(","),
            starts.join(",")
        )
        .unwrap();
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn genome() -> HashMap<String, String> {
        HashMap::from([(
            "tx".to_string(),
            "CCCATGGGGTAAATGCCCCATGAAATAAT".to_string(),
        )])
    }

    #[test]
    fn proteins_single_exon_stop_and_sixty_wrap() {
        let gff = "tx\ts\tgene\t1\t27\t.\t+\t.\tID=G~~m;Name=\"x\"\ntx\ts\tmRNA\t1\t27\t.\t+\t.\tID=m;Parent=G~~m;Name=\"x\"\ntx\ts\texon\t1\t27\t.\t+\t.\tID=e;Parent=m\ntx\ts\tCDS\t4\t12\t.\t+\t0\tID=c;Parent=m\n";
        let prot = gff3_file_to_proteins(gff, &genome(), "prot", 1).unwrap();
        assert!(prot.contains(">m G~~m  x len:2 tx:4-12(+)"));
        assert!(prot.ends_with("MG*\n"));
        let cds = gff3_file_to_proteins(gff, &genome(), "CDS", 1).unwrap();
        assert!(cds.ends_with("ATGGGGTAA\n"));
    }

    #[test]
    fn proteins_reverse_multi_exon_cds() {
        let gff = "tx\ts\tgene\t1\t27\t.\t-\t.\tID=G~~m;Name=\"x\"\ntx\ts\tmRNA\t1\t27\t.\t-\t.\tID=m;Parent=G~~m;Name=\"x\"\ntx\ts\texon\t1\t9\t.\t-\t.\tID=e1;Parent=m\ntx\ts\texon\t16\t24\t.\t-\t.\tID=e2;Parent=m\ntx\ts\tCDS\t1\t9\t.\t-\t0\tID=c1;Parent=m\ntx\ts\tCDS\t16\t24\t.\t-\t0\tID=c2;Parent=m\n";
        let cds = gff3_file_to_proteins(gff, &genome(), "CDS", 1).unwrap();
        assert!(cds.contains("len:18"));
        assert!(!cds.is_empty());
    }

    #[test]
    fn eclipsed_requires_strict_containment() {
        let text = "tx\ts\tgene\t1\t30\t.\t+\t.\tID=G~~big;Name=\"b\"\ntx\ts\tmRNA\t1\t30\t.\t+\t.\tID=big;Parent=G~~big;Name=\"b\"\ntx\ts\texon\t1\t30\t.\t+\t.\tID=e;Parent=big\ntx\ts\tCDS\t1\t30\t.\t+\t0\tID=c;Parent=big\n\ntx\ts\tgene\t5\t20\t.\t+\t.\tID=G~~small;Name=\"s\"\ntx\ts\tmRNA\t5\t20\t.\t+\t.\tID=small;Parent=G~~small;Name=\"s\"\ntx\ts\texon\t5\t20\t.\t+\t.\tID=e;Parent=small\ntx\ts\tCDS\t5\t20\t.\t+\t0\tID=c;Parent=small\n\ntx\ts\tgene\t1\t30\t.\t+\t.\tID=G~~equal;Name=\"e\"\ntx\ts\tmRNA\t1\t30\t.\t+\t.\tID=equal;Parent=G~~equal;Name=\"e\"\ntx\ts\texon\t1\t30\t.\t+\t.\tID=e;Parent=equal\ntx\ts\tCDS\t1\t30\t.\t+\t0\tID=c;Parent=equal\n";
        let out = remove_eclipsed_orfs(text).unwrap();
        assert!(out.contains("ID=big"));
        assert!(!out.contains("ID=small;"));
        assert!(out.contains("ID=equal"));
    }

    #[test]
    fn opposite_strand_is_not_eclipsed() {
        let text = "tx\ts\tgene\t1\t30\t.\t+\t.\tID=G~~big;Name=\"b\"\ntx\ts\tmRNA\t1\t30\t.\t+\t.\tID=big;Parent=G~~big;Name=\"b\"\ntx\ts\texon\t1\t30\t.\t+\t.\tID=e;Parent=big\ntx\ts\tCDS\t1\t30\t.\t+\t0\tID=c;Parent=big\n\ntx\ts\tgene\t5\t20\t.\t-\t.\tID=G~~small;Name=\"s\"\ntx\ts\tmRNA\t5\t20\t.\t-\t.\tID=small;Parent=G~~small;Name=\"s\"\ntx\ts\texon\t5\t20\t.\t-\t.\tID=e;Parent=small\ntx\ts\tCDS\t5\t20\t.\t-\t0\tID=c;Parent=small\n";
        assert!(remove_eclipsed_orfs(text).unwrap().contains("ID=small"));
    }

    #[test]
    fn gtf_bed_has_twelve_columns_and_reverse_chain() {
        let gtf = "chr1\ts\texon\t10\t20\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\";\nchr1\ts\texon\t30\t40\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\";\n";
        let bed = gtf_to_bed(gtf).unwrap();
        let fields: Vec<&str> = bed.trim_end().split('\t').collect();
        assert_eq!(fields.len(), 12);
        assert_eq!(fields[0..3], ["chr1", "9", "40"]);
        assert_eq!(fields[5], "-");
        assert_eq!(fields[9], "2");
        assert_eq!(fields[10], "11,11");
        assert_eq!(fields[11], "0,20");
    }

    #[test]
    fn invalid_sequence_type_is_an_error() {
        assert!(gff3_file_to_proteins("", &genome(), "dna", 1).is_err());
    }
}
