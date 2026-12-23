//! Full TDRS wrapper orchestration and genome+GTF coordinate propagation.
//!
//! Coordinates are 1-based inclusive internally. GTF chains always store exons
//! in ascending genomic order; transcription order is applied only when
//! extracting sequence or writing features.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use crate::predict::PredictOptions;
use crate::{basename, read_fasta_records, LongOrfsOptions};

#[derive(Clone, Debug)]
pub struct WrapperOptions {
    pub transcripts_file: Option<String>,
    pub genome_file: Option<String>,
    pub gtf_file: Option<String>,
    pub min_protein_length: i64,
    pub strand_specific: bool,
    pub genetic_code: String,
    pub gene_trans_map: Option<String>,
    pub complete_orfs_only: bool,
    pub blast_search_pep: Option<String>,
    pub blast_tool: String,
    pub blast_evalue: f64,
    pub blast_threads: i64,
    pub threads: usize,
    pub top_orfs_train: usize,
    pub retain_long_orfs_mode: String,
    pub retain_long_orfs_length: i64,
    pub pfam_search_db: Option<String>,
    pub single_best_only: bool,
    pub retain_multiple_orfs: bool,
    pub no_refine_starts: bool,
    pub max_qvalue: Option<f64>,
    pub precise: bool,
    pub sensitive: bool,
    pub preset: Option<String>,
    pub output_dir: String,
    pub verbose: bool,
}

impl Default for WrapperOptions {
    fn default() -> Self {
        Self {
            transcripts_file: None,
            genome_file: None,
            gtf_file: None,
            min_protein_length: 50,
            strand_specific: false,
            genetic_code: "universal".to_string(),
            gene_trans_map: None,
            complete_orfs_only: false,
            blast_search_pep: None,
            blast_tool: "diamond".to_string(),
            blast_evalue: 1e-5,
            blast_threads: 1,
            threads: 1,
            top_orfs_train: 500,
            retain_long_orfs_mode: "dynamic".to_string(),
            retain_long_orfs_length: 1_000_000,
            pfam_search_db: None,
            single_best_only: false,
            retain_multiple_orfs: false,
            no_refine_starts: false,
            max_qvalue: None,
            precise: false,
            sensitive: false,
            preset: None,
            output_dir: ".".to_string(),
            verbose: false,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ResolvedWrapper {
    pub transcripts_file: String,
    pub output_dir: String,
    pub stage_basename: String,
    pub genome_mode: bool,
    pub gtf_stem: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WrapperOutputs {
    pub transcripts_file: String,
    pub final_prefix: PathBuf,
    pub alignment_gff3: Option<PathBuf>,
    pub genome_gff3: Option<PathBuf>,
    pub genome_bed: Option<PathBuf>,
}

// Stage-entry helper, not the wrapper naming rule.
pub fn decompressed_basename(path: &str) -> String {
    let base = basename(path);
    base.strip_suffix(".gz").unwrap_or(&base).to_string()
}

fn nonempty_file(path: &str) -> bool {
    std::fs::metadata(path)
        .map(|metadata| metadata.is_file() && metadata.len() > 0)
        .unwrap_or(false)
}

pub fn resolve_wrapper(opts: &WrapperOptions) -> Result<ResolvedWrapper, String> {
    if opts.threads == 0 {
        return Err("Error, --threads must be at least 1".to_string());
    }
    if opts.blast_tool != "diamond" && opts.blast_tool != "blastp" {
        return Err(format!(
            "Error: --blast_tool must be 'diamond' or 'blastp' (got: {})",
            opts.blast_tool
        ));
    }
    let genome_mode = opts.genome_file.is_some() || opts.gtf_file.is_some();
    let transcripts_file = if genome_mode {
        let genome = opts
            .genome_file
            .as_deref()
            .ok_or_else(|| "Error: --genome and --gtf must be provided together.".to_string())?;
        let gtf = opts
            .gtf_file
            .as_deref()
            .ok_or_else(|| "Error: --genome and --gtf must be provided together.".to_string())?;
        if !nonempty_file(genome) {
            return Err(format!("Error: genome file not found: {genome}"));
        }
        if !nonempty_file(gtf) {
            return Err(format!("Error: GTF file not found: {gtf}"));
        }
        if let Some(transcripts) = &opts.transcripts_file {
            transcripts.clone()
        } else {
            let stem = gtf_stem(gtf);
            Path::new(&opts.output_dir)
                .join(format!("{stem}.cDNA.fasta"))
                .to_string_lossy()
                .into_owned()
        }
    } else {
        let transcripts = opts.transcripts_file.as_deref().unwrap_or("");
        if transcripts.is_empty() || !nonempty_file(transcripts) {
            return Err("Error: provide -t/--transcripts or both --genome and --gtf.".to_string());
        }
        transcripts.to_string()
    };
    if let Some(path) = &opts.blast_search_pep {
        if !nonempty_file(path) {
            return Err(format!("Error: --blast_search_pep file not found: {path}"));
        }
    }
    if let Some(path) = &opts.pfam_search_db {
        if !nonempty_file(path) {
            return Err(format!("Error: --pfam-search-db file not found: {path}"));
        }
    }
    Ok(ResolvedWrapper {
        // The wrapper keeps the ORIGINAL basename (including .gz) for its
        // homology workdir and genome phase-3 paths (contract cli_wrapper 6.3).
        stage_basename: basename(&transcripts_file),
        transcripts_file,
        output_dir: opts.output_dir.clone(),
        genome_mode,
        gtf_stem: opts.gtf_file.as_deref().map(gtf_stem),
    })
}

pub fn gtf_stem(path: &str) -> String {
    let base = basename(path);
    if base.len() >= 4 && base[base.len() - 4..].eq_ignore_ascii_case(".gtf") {
        base[..base.len() - 4].to_string()
    } else {
        base
    }
}

pub fn longorfs_argv(opts: &WrapperOptions, resolved: &ResolvedWrapper) -> Vec<String> {
    let mut argv = vec![
        "-t".to_string(),
        resolved.transcripts_file.clone(),
        "-m".to_string(),
        opts.min_protein_length.to_string(),
        "-G".to_string(),
        opts.genetic_code.clone(),
        "-O".to_string(),
        resolved.output_dir.clone(),
    ];
    if opts.strand_specific {
        argv.push("-S".to_string());
    }
    if let Some(map) = &opts.gene_trans_map {
        argv.extend(["--gene_trans_map".to_string(), map.clone()]);
    }
    if opts.complete_orfs_only {
        argv.push("--complete_orfs_only".to_string());
    }
    if opts.threads != 1 {
        argv.extend(["-@".to_string(), opts.threads.to_string()]);
    }
    argv
}

pub fn predict_argv(opts: &WrapperOptions, resolved: &ResolvedWrapper) -> Vec<String> {
    let workdir = Path::new(&resolved.output_dir)
        .join(format!("{}.transdecoder_dir", resolved.stage_basename));
    let mut argv = vec![
        "-t".to_string(),
        resolved.transcripts_file.clone(),
        "-T".to_string(),
        opts.top_orfs_train.to_string(),
        "--retain_long_orfs_mode".to_string(),
        opts.retain_long_orfs_mode.clone(),
        "--retain_long_orfs_length".to_string(),
        opts.retain_long_orfs_length.to_string(),
        "-O".to_string(),
        resolved.output_dir.clone(),
    ];
    if !opts.genetic_code.eq_ignore_ascii_case("universal") {
        argv.extend(["-G".to_string(), opts.genetic_code.clone()]);
    }
    if opts.blast_search_pep.is_some() {
        argv.extend([
            "--retain_blastp_hits".to_string(),
            workdir
                .join("blastp.outfmt6")
                .to_string_lossy()
                .into_owned(),
        ]);
    }
    if opts.pfam_search_db.is_some() {
        argv.extend([
            "--retain_pfam_hits".to_string(),
            workdir
                .join("pfam.domtblout")
                .to_string_lossy()
                .into_owned(),
        ]);
    }
    if opts.retain_multiple_orfs {
        argv.push("--retain_multiple_orfs".to_string());
    }
    if opts.no_refine_starts {
        argv.push("--no_refine_starts".to_string());
    }
    if let Some(q) = opts.max_qvalue {
        argv.extend(["--max_qvalue".to_string(), q.to_string()]);
    }
    if opts.precise {
        argv.push("--precise".to_string());
    }
    if opts.sensitive {
        argv.push("--sensitive".to_string());
    }
    if let Some(preset) = &opts.preset {
        argv.extend(["--preset".to_string(), preset.clone()]);
    }
    if opts.verbose {
        argv.push("-v".to_string());
    }
    if opts.threads != 1 {
        argv.extend(["-@".to_string(), opts.threads.to_string()]);
    }
    argv
}

fn longorfs_options(opts: &WrapperOptions, resolved: &ResolvedWrapper) -> LongOrfsOptions {
    LongOrfsOptions {
        transcripts_file: resolved.transcripts_file.clone(),
        min_protein_length: opts.min_protein_length,
        genetic_code: opts.genetic_code.clone(),
        top_strand_only: opts.strand_specific,
        gene_trans_map_file: opts.gene_trans_map.clone(),
        output_dir: resolved.output_dir.clone(),
        complete_orfs_only: opts.complete_orfs_only,
        verbose: opts.verbose,
    }
}

fn predict_options(opts: &WrapperOptions, resolved: &ResolvedWrapper) -> PredictOptions {
    let workdir = Path::new(&resolved.output_dir)
        .join(format!("{}.transdecoder_dir", resolved.stage_basename));
    PredictOptions {
        transcripts_file: resolved.transcripts_file.clone(),
        output_dir: resolved.output_dir.clone(),
        top_orfs_train: opts.top_orfs_train,
        max_prot_length_for_training: 5000,
        genetic_code: if opts.genetic_code.eq_ignore_ascii_case("universal") {
            "Universal".to_string()
        } else {
            opts.genetic_code.clone()
        },
        retain_long_orfs_mode: opts.retain_long_orfs_mode.clone(),
        retain_long_orfs_length: opts.retain_long_orfs_length,
        max_qvalue: if opts.precise {
            0.01
        } else if opts.sensitive {
            0.2
        } else {
            opts.max_qvalue.unwrap_or(0.05)
        },
        decoy_shuffles: 0,
        decoy_seed: 42,
        start_contrast_alpha: 0.4,
        start_kozak_weight: 17.0,
        no_refine_starts: opts.no_refine_starts,
        retain_multiple_orfs: opts.retain_multiple_orfs,
        preset: opts.preset.clone(),
        retain_pfam_hits: opts.pfam_search_db.as_ref().map(|_| {
            workdir
                .join("pfam.domtblout")
                .to_string_lossy()
                .into_owned()
        }),
        retain_blastp_hits: opts.blast_search_pep.as_ref().map(|_| {
            workdir
                .join("blastp.outfmt6")
                .to_string_lossy()
                .into_owned()
        }),
    }
}

pub fn run_wrapper(opts: &WrapperOptions) -> Result<WrapperOutputs, String> {
    let resolved = resolve_wrapper(opts)?;
    std::fs::create_dir_all(&resolved.output_dir)
        .map_err(|e| format!("Error, cannot create {}: {e}", resolved.output_dir))?;

    let mut chains = None;
    let mut alignment_path = None;
    if resolved.genome_mode {
        eprintln!("\n-- Converting GTF to alignment GFF3 --\n-- Extracting cDNA sequences --");
        let gtf_path = opts.gtf_file.as_deref().unwrap();
        let genome_path = opts.genome_file.as_deref().unwrap();
        let gtf_text = std::fs::read_to_string(gtf_path)
            .map_err(|e| format!("Error, cannot open file {gtf_path}: {e}"))?;
        let parsed = parse_gtf(&gtf_text)?;
        let genome_records = read_fasta_records(Path::new(genome_path))?;
        let genomes: HashMap<String, String> = genome_records
            .into_iter()
            .map(|record| (record.accession, record.sequence))
            .collect();
        let mut fasta = String::new();
        for chain in &parsed {
            let genome = genomes
                .get(&chain.contig)
                .ok_or_else(|| format!("Error, no seq for {} in {genome_path}", chain.contig))?;
            let sequence = extract_cdna(chain, genome)?;
            writeln!(
                fasta,
                ">{} {}\n{}",
                chain.transcript_id, chain.gene_id, sequence
            )
            .unwrap();
        }
        std::fs::write(&resolved.transcripts_file, fasta)
            .map_err(|e| format!("Error, cannot write {}: {e}", resolved.transcripts_file))?;
        let stem = resolved.gtf_stem.as_deref().unwrap();
        let path = Path::new(&resolved.output_dir).join(format!("{stem}.gff3"));
        std::fs::write(&path, alignment_gff3(&parsed))
            .map_err(|e| format!("Error, cannot write {}: {e}", path.display()))?;
        chains = Some(parsed);
        alignment_path = Some(path);
    }

    eprintln!("\n-- Running TransDecoder.LongOrfs --");
    crate::run_longorfs_with_threads(&longorfs_options(opts, &resolved), opts.threads)?;

    if opts.blast_search_pep.is_some() || opts.pfam_search_db.is_some() {
        eprintln!("\n-- Running homology search --");
        let workdir = Path::new(&resolved.output_dir)
            .join(format!("{}.transdecoder_dir", resolved.stage_basename));
        let backend = crate::homology_runner::BlastBackend::parse(&opts.blast_tool)?;
        let blast_threads = u32::try_from(opts.blast_threads)
            .map_err(|_| "Error, --blast_threads must be positive".to_string())?;
        crate::homology_runner::run_homology(&crate::homology_runner::HomologyOptions {
            workdir: workdir.clone(),
            pep_file: workdir.join("longest_orfs.pep"),
            blast_search_pep: opts.blast_search_pep.as_ref().map(PathBuf::from),
            blast_backend: backend,
            blast_evalue: opts.blast_evalue.to_string(),
            blast_threads,
            pfam_search_db: opts.pfam_search_db.as_ref().map(PathBuf::from),
            timeout: None,
            tool_dir: None,
        })?;
    }
    if (opts.max_qvalue.is_some() as u8) + (opts.precise as u8) + (opts.sensitive as u8) > 1 {
        // The wrapper forwards every flag; Predict diagnoses the conflict.
        return Err("Error, use only one of --max_qvalue, --precise and --sensitive".to_string());
    }
    eprintln!("\n-- Running TransDecoder.Predict --");
    crate::predict::run_predict_with_threads(&predict_options(opts, &resolved), opts.threads)?;

    let final_prefix =
        Path::new(&resolved.output_dir).join(format!("{}.transdecoder", resolved.stage_basename));
    let mut genome_gff3 = None;
    let mut genome_bed = None;
    if let Some(chains) = chains {
        eprintln!("\n-- Propagating ORFs to genome coordinates --\n-- Converting genome-coordinate ORFs to BED --");
        let transcript_gff_path = PathBuf::from(format!("{}.gff3", final_prefix.display()));
        let transcript_gff = std::fs::read_to_string(&transcript_gff_path).map_err(|e| {
            format!(
                "Error, cannot open file {}: {e}",
                transcript_gff_path.display()
            )
        })?;
        let cdna_records = read_fasta_records(Path::new(&resolved.transcripts_file))?;
        let lengths: HashMap<String, usize> = cdna_records
            .into_iter()
            .map(|record| (record.accession, record.sequence.len()))
            .collect();
        let propagated = propagate_orfs_to_genome(&transcript_gff, &chains, &lengths)?;
        let gff_path = Path::new(&resolved.output_dir).join(format!(
            "{}.transdecoder.genome.gff3",
            resolved.stage_basename
        ));
        let bed_path = Path::new(&resolved.output_dir).join(format!(
            "{}.transdecoder.genome.bed",
            resolved.stage_basename
        ));
        std::fs::write(&gff_path, propagated.gff3)
            .map_err(|e| format!("Error, cannot write {}: {e}", gff_path.display()))?;
        std::fs::write(&bed_path, propagated.bed)
            .map_err(|e| format!("Error, cannot write {}: {e}", bed_path.display()))?;
        genome_gff3 = Some(gff_path);
        genome_bed = Some(bed_path);
    }

    eprintln!("\nTransDecoder finished.\n");
    Ok(WrapperOutputs {
        transcripts_file: resolved.transcripts_file,
        final_prefix,
        alignment_gff3: alignment_path,
        genome_gff3,
        genome_bed,
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Span {
    pub start: usize,
    pub end: usize,
}

impl Span {
    fn new(start: usize, end: usize) -> Result<Self, String> {
        if start == 0 || end == 0 || start > end {
            return Err(format!(
                "Error, invalid 1-based inclusive coordinates: {start}-{end}"
            ));
        }
        Ok(Self { start, end })
    }

    fn len(self) -> usize {
        self.end - self.start + 1
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GenomeChain {
    pub gene_id: String,
    pub transcript_id: String,
    pub contig: String,
    pub strand: char,
    pub exons: Vec<Span>,
}

impl GenomeChain {
    fn transcript_len(&self) -> usize {
        self.exons.iter().map(|exon| exon.len()).sum()
    }
}

fn parse_gtf_attributes(text: &str, line: &str) -> Result<HashMap<String, String>, String> {
    let mut attributes = HashMap::new();
    for part in text.split(';') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        let unquoted = part.replace('"', "");
        let mut fields = unquoted.split_whitespace();
        let key = fields.next().unwrap_or("");
        let value = fields.next().unwrap_or("");
        if key.is_empty() {
            continue;
        }
        if attributes
            .insert(key.to_string(), value.to_string())
            .is_some()
        {
            return Err(format!("Error, already defined attribute {key} in {line}"));
        }
    }
    Ok(attributes)
}

pub fn parse_gtf(text: &str) -> Result<Vec<GenomeChain>, String> {
    let mut chains: BTreeMap<(String, String, String), GenomeChain> = BTreeMap::new();
    for raw_line in text.split_terminator('\n') {
        let line = raw_line.strip_suffix('\r').unwrap_or(raw_line);
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            return Err(format!("Error, invalid GTF line: {line}"));
        }
        if fields[2] != "exon" {
            continue;
        }
        let start = fields[3]
            .parse::<usize>()
            .map_err(|_| format!("Error, invalid GTF start in {line}"))?;
        let end = fields[4]
            .parse::<usize>()
            .map_err(|_| format!("Error, invalid GTF end in {line}"))?;
        let exon = Span::new(start, end)?;
        let strand = fields[6]
            .chars()
            .next()
            .filter(|strand| matches!(strand, '+' | '-'))
            .ok_or_else(|| format!("Error, invalid GTF strand in {line}"))?;
        let attributes = parse_gtf_attributes(fields[8], line)?;
        let gene_id = attributes
            .get("gene_id")
            .filter(|value| !value.is_empty())
            .ok_or_else(|| format!("Error, no gene_id at {line}"))?;
        let transcript_id = attributes
            .get("transcript_id")
            .filter(|value| !value.is_empty())
            .ok_or_else(|| format!("Error, no trans_id at {line}"))?;
        let key = (
            fields[0].to_string(),
            gene_id.clone(),
            transcript_id.clone(),
        );
        let chain = chains.entry(key).or_insert_with(|| GenomeChain {
            gene_id: gene_id.clone(),
            transcript_id: transcript_id.clone(),
            contig: fields[0].to_string(),
            strand,
            exons: Vec::new(),
        });
        if chain.strand != strand {
            return Err(format!(
                "Error, inconsistent strand for transcript {}",
                chain.transcript_id
            ));
        }
        if chain
            .exons
            .iter()
            .any(|other| exon.start <= other.end && other.start <= exon.end)
        {
            return Err(format!(
                "Error, overlapping or duplicate exon for transcript {}",
                chain.transcript_id
            ));
        }
        chain.exons.push(exon);
    }
    for chain in chains.values_mut() {
        chain.exons.sort();
    }
    Ok(chains.into_values().collect())
}

pub fn alignment_gff3(chains: &[GenomeChain]) -> String {
    let mut output = String::new();
    for chain in chains {
        let exons: Vec<Span> = if chain.strand == '-' {
            chain.exons.iter().rev().copied().collect()
        } else {
            chain.exons.clone()
        };
        let mut transcript_offset = 0;
        for exon in exons {
            let target_start = transcript_offset + 1;
            let target_end = transcript_offset + exon.len();
            writeln!(
                output,
                "{}\tCufflinks\tmatch\t{}\t{}\t100\t{}\t.\tID=GENE^{},TRANS^{};Target=GENE^{},TRANS^{} {} {} +",
                chain.contig,
                exon.start,
                exon.end,
                chain.strand,
                chain.gene_id,
                chain.transcript_id,
                chain.gene_id,
                chain.transcript_id,
                target_start,
                target_end
            )
            .unwrap();
            transcript_offset = target_end;
        }
        output.push('\n');
    }
    output
}

pub fn extract_cdna(chain: &GenomeChain, genome: &str) -> Result<String, String> {
    let mut cdna = String::new();
    for exon in &chain.exons {
        if exon.end > genome.len() {
            return Err(format!(
                "Error, exon {}-{} exceeds genome {} length {} for {}",
                exon.start,
                exon.end,
                chain.contig,
                genome.len(),
                chain.transcript_id
            ));
        }
        cdna.push_str(&genome[exon.start - 1..exon.end]);
    }
    Ok(if chain.strand == '-' {
        tdrs_v7_core::reverse_complement_v7(&cdna)
    } else {
        cdna
    })
}

#[derive(Clone, Debug)]
struct InputOrf {
    transcript_id: String,
    input_gene_id: String,
    model_id: String,
    com_name: String,
    strand: char,
    cds: Vec<Span>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct GenomeCds {
    span: Span,
    phase: u8,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct GenomeOrf {
    contig: String,
    model_id: String,
    com_name: String,
    strand: char,
    exons: Vec<Span>,
    cds: Vec<GenomeCds>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GenomePropagation {
    pub gff3: String,
    pub bed: String,
    pub propagated: usize,
    pub total: usize,
}

fn gff_attributes(text: &str) -> HashMap<String, String> {
    text.split(';')
        .filter_map(|part| part.split_once('='))
        .map(|(key, value)| (key.to_string(), value.to_string()))
        .collect()
}

fn unquote(value: &str) -> String {
    value
        .strip_prefix('"')
        .and_then(|value| value.strip_suffix('"'))
        .unwrap_or(value)
        .to_string()
}

fn parse_input_orfs(text: &str) -> Result<Vec<InputOrf>, String> {
    #[derive(Default)]
    struct Partial {
        contig: String,
        gene_id: String,
        name: String,
        strand: char,
        cds: Vec<Span>,
    }
    let mut partials: HashMap<String, Partial> = HashMap::new();
    let mut order = Vec::new();
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 {
            return Err(format!("Error, invalid ORF GFF3 line: {line}"));
        }
        let attributes = gff_attributes(fields[8]);
        match fields[2] {
            "gene" => {
                if let Some(id) = attributes.get("ID") {
                    partials.entry(id.clone()).or_default().gene_id = id.clone();
                }
            }
            "mRNA" => {
                let id = attributes
                    .get("ID")
                    .ok_or_else(|| format!("Error, mRNA without ID: {line}"))?;
                let partial = partials.entry(id.clone()).or_default();
                if !order.contains(id) {
                    order.push(id.clone());
                }
                partial.name = attributes
                    .get("Name")
                    .map(|name| unquote(name))
                    .unwrap_or_default();
                partial.contig = fields[0].to_string();
                if let Some(parent) = attributes.get("Parent") {
                    partial.gene_id = parent.clone();
                }
                partial.strand = fields[6].chars().next().unwrap_or('.');
            }
            "CDS" => {
                let parent = attributes
                    .get("Parent")
                    .ok_or_else(|| format!("Error, CDS without Parent: {line}"))?;
                let span = Span::new(
                    fields[3]
                        .parse()
                        .map_err(|_| format!("Error, invalid CDS start: {line}"))?,
                    fields[4]
                        .parse()
                        .map_err(|_| format!("Error, invalid CDS end: {line}"))?,
                )?;
                partials.entry(parent.clone()).or_default().cds.push(span);
            }
            _ => {}
        }
    }
    let mut orfs = Vec::new();
    for model_id in order {
        let partial = partials.remove(&model_id).unwrap_or_default();
        if partial.cds.is_empty() {
            return Err(format!("Error, missing cds span for gene: {model_id}"));
        }
        let transcript_id = if partial.contig.is_empty() {
            return Err(format!(
                "Error, missing transcript contig for gene: {model_id}"
            ));
        } else {
            partial.contig
        };
        orfs.push(InputOrf {
            transcript_id,
            input_gene_id: partial.gene_id,
            model_id,
            com_name: partial.name,
            strand: partial.strand,
            cds: partial.cds,
        });
    }
    Ok(orfs)
}

fn map_transcript_position(position: usize, exons: &[Span]) -> Result<usize, String> {
    let mut offset = 0;
    for exon in exons {
        let next = offset + exon.len();
        if position > offset && position <= next {
            return Ok(exon.start + position - offset - 1);
        }
        offset = next;
    }
    Err(format!(
        "Error, couldn't localize transcript position [{position}] within exon chain"
    ))
}

fn subtract_cds(exon: Span, cds_start: usize, cds_end: usize) -> (Option<Span>, Option<Span>) {
    let left = if exon.start < cds_start {
        Some(Span {
            start: exon.start,
            end: exon.end.min(cds_start - 1),
        })
    } else {
        None
    };
    let right = if exon.end > cds_end {
        Some(Span {
            start: exon.start.max(cds_end + 1),
            end: exon.end,
        })
    } else {
        None
    };
    (left, right)
}

fn genome_gff3(groups: &BTreeMap<String, Vec<GenomeOrf>>) -> String {
    let mut output = String::new();
    for (gene_id, models) in groups {
        let first = &models[0];
        let gene_start = models
            .iter()
            .flat_map(|model| model.exons.iter().map(|exon| exon.start))
            .min()
            .unwrap();
        let gene_end = models
            .iter()
            .flat_map(|model| model.exons.iter().map(|exon| exon.end))
            .max()
            .unwrap();
        let name = if first.com_name.is_empty() {
            String::new()
        } else {
            format!("\"{}\"", first.com_name)
        };
        writeln!(
            output,
            "{}\ttransdecoder\tgene\t{}\t{}\t.\t{}\t.\tID={};Name={}",
            first.contig, gene_start, gene_end, first.strand, gene_id, name
        )
        .unwrap();
        for model in models {
            let exon_start = model.exons.first().unwrap().start;
            let exon_end = model.exons.last().unwrap().end;
            let mrna_start = exon_start.min(exon_end);
            let mrna_end = exon_start.max(exon_end);
            writeln!(
                output,
                "{}\ttransdecoder\tmRNA\t{}\t{}\t.\t{}\t.\tID={};Parent={};Name={}",
                model.contig, mrna_start, mrna_end, model.strand, model.model_id, gene_id, name
            )
            .unwrap();
            let cds_start = model.cds.iter().map(|cds| cds.span.start).min().unwrap();
            let cds_end = model.cds.iter().map(|cds| cds.span.end).max().unwrap();
            let exons: Vec<Span> = if model.strand == '-' {
                model.exons.iter().rev().copied().collect()
            } else {
                model.exons.clone()
            };
            let (utr5_total, utr3_total) = exons.iter().fold((0usize, 0usize), |totals, exon| {
                let (left, right) = subtract_cds(*exon, cds_start, cds_end);
                let (five, three) = if model.strand == '-' {
                    (right, left)
                } else {
                    (left, right)
                };
                (
                    totals.0 + five.map(|span| span.len()).unwrap_or(0),
                    totals.1 + three.map(|span| span.len()).unwrap_or(0),
                )
            });
            // Gene_obj::to_GFF3_format writes every 5'UTR segment first, then
            // the exon/CDS pairs, then the 3'UTRs (all in transcription order).
            let mut utr5 = 0;
            for exon in &exons {
                let (left, right) = subtract_cds(*exon, cds_start, cds_end);
                let five = if model.strand == '-' { right } else { left };
                if let Some(span) = five.filter(|_| utr5_total > 2) {
                    utr5 += 1;
                    writeln!(
                        output,
                        "{}\ttransdecoder\tfive_prime_UTR\t{}\t{}\t.\t{}\t.\tID={}.utr5p{};Parent={}",
                        model.contig, span.start, span.end, model.strand, model.model_id, utr5, model.model_id
                    )
                    .unwrap();
                }
            }
            for (index, exon) in exons.iter().enumerate() {
                writeln!(
                    output,
                    "{}\ttransdecoder\texon\t{}\t{}\t.\t{}\t.\tID={}.exon{};Parent={}",
                    model.contig,
                    exon.start,
                    exon.end,
                    model.strand,
                    model.model_id,
                    index + 1,
                    model.model_id
                )
                .unwrap();
                for cds in model
                    .cds
                    .iter()
                    .filter(|cds| cds.span.start >= exon.start && cds.span.end <= exon.end)
                {
                    writeln!(
                        output,
                        "{}\ttransdecoder\tCDS\t{}\t{}\t.\t{}\t{}\tID=cds.{};Parent={}",
                        model.contig,
                        cds.span.start,
                        cds.span.end,
                        model.strand,
                        cds.phase,
                        model.model_id,
                        model.model_id
                    )
                    .unwrap();
                }
            }
            let mut utr3 = 0;
            for exon in &exons {
                let (left, right) = subtract_cds(*exon, cds_start, cds_end);
                let three = if model.strand == '-' { left } else { right };
                if let Some(span) = three.filter(|_| utr3_total > 2) {
                    utr3 += 1;
                    writeln!(
                        output,
                        "{}\ttransdecoder\tthree_prime_UTR\t{}\t{}\t.\t{}\t.\tID={}.utr3p{};Parent={}",
                        model.contig, span.start, span.end, model.strand, model.model_id, utr3, model.model_id
                    )
                    .unwrap();
                }
            }
        }
        output.push('\n');
    }
    output
}

fn genome_bed(groups: &BTreeMap<String, Vec<GenomeOrf>>) -> String {
    // gff3_file_to_bed.pl -> GFF3_utils2::index_GFF3_gene_objs: contigs sorted,
    // genes by minimum feature coordinate then gene_id, transcripts by ID.
    let mut ordered: Vec<(&String, &Vec<GenomeOrf>)> = groups.iter().collect();
    let gene_start = |models: &Vec<GenomeOrf>| {
        models
            .iter()
            .flat_map(|model| model.exons.iter().map(|exon| exon.start))
            .min()
            .unwrap()
    };
    ordered.sort_by(|(id_a, a), (id_b, b)| {
        a[0].contig
            .cmp(&b[0].contig)
            .then_with(|| gene_start(a).cmp(&gene_start(b)))
            .then_with(|| id_a.cmp(id_b))
    });
    let mut output = String::new();
    for (gene_id, models) in ordered {
        let mut models: Vec<&GenomeOrf> = models.iter().collect();
        models.sort_by(|a, b| a.model_id.cmp(&b.model_id));
        let first = models[0];
        for model in models {
            let exon_start = model.exons.first().unwrap().start;
            let exon_end = model.exons.last().unwrap().end;
            let cds_start = model.cds.iter().map(|cds| cds.span.start).min().unwrap();
            let cds_end = model.cds.iter().map(|cds| cds.span.end).max().unwrap();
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
            let name = format!(
                "ID={};{};{}",
                model.model_id,
                gene_id,
                first.com_name.replace(' ', "_")
            );
            writeln!(
                output,
                "{}\t{}\t{}\t{}\t0\t{}\t{}\t{}\t0\t{}\t{}\t{}",
                model.contig,
                exon_start - 1,
                exon_end,
                name,
                model.strand,
                cds_start - 1,
                cds_end,
                model.exons.len(),
                sizes.join(","),
                starts.join(",")
            )
            .unwrap();
        }
    }
    output
}

pub fn propagate_orfs_to_genome(
    orf_gff3: &str,
    chains: &[GenomeChain],
    cdna_lengths: &HashMap<String, usize>,
) -> Result<GenomePropagation, String> {
    let chain_map: HashMap<&str, &GenomeChain> = chains
        .iter()
        .map(|chain| (chain.transcript_id.as_str(), chain))
        .collect();
    let input = parse_input_orfs(orf_gff3)?;
    let total = input.len();
    let mut groups: BTreeMap<String, Vec<GenomeOrf>> = BTreeMap::new();
    let mut propagated = 0;
    for orf in input {
        let Some(chain) = chain_map.get(orf.transcript_id.as_str()) else {
            eprintln!(
                "-WARNING, {} has no genome representation... skipping",
                orf.transcript_id
            );
            continue;
        };
        let transcript_len = *cdna_lengths.get(&orf.transcript_id).ok_or_else(|| {
            format!(
                "Error, genome propagation: no cDNA length for {}",
                orf.transcript_id
            )
        })?;
        if transcript_len != chain.transcript_len() {
            return Err(format!(
                "Error, genome propagation: cDNA length {} does not match chain length {} for {}",
                transcript_len,
                chain.transcript_len(),
                orf.transcript_id
            ));
        }
        if orf.strand == '-' && chain.exons.len() > 1 {
            eprintln!(
                "-Warning, shouldn't have a minus-strand ORF on a plus-strand spliced transcript structure. Skipping entry {}.",
                orf.model_id
            );
            continue;
        }
        let cds_start = orf.cds.iter().map(|span| span.start).min().unwrap();
        let cds_end = orf
            .cds
            .iter()
            .map(|span| span.end)
            .max()
            .unwrap()
            .min(transcript_len);
        if cds_start > transcript_len || cds_start > cds_end {
            return Err(format!(
                "Error, genome propagation: CDS outside transcript for {}",
                orf.model_id
            ));
        }
        let (left_pt, right_pt, genome_strand) = match (orf.strand, chain.strand) {
            ('+', '+') => (cds_start, cds_end, '+'),
            ('+', '-') => (
                transcript_len - cds_end + 1,
                transcript_len - cds_start + 1,
                '-',
            ),
            ('-', '+') => (cds_start, cds_end, '-'),
            ('-', '-') => (
                transcript_len - cds_end + 1,
                transcript_len - cds_start + 1,
                '+',
            ),
            _ => {
                return Err(format!(
                    "Error, genome propagation: invalid ORF strand {} for {}",
                    orf.strand, orf.model_id
                ))
            }
        };
        let genomic_left = map_transcript_position(left_pt, &chain.exons)?;
        let genomic_right = map_transcript_position(right_pt, &chain.exons)?;
        let cds_start_genome = genomic_left.min(genomic_right);
        let cds_end_genome = genomic_left.max(genomic_right);
        let mut cds = Vec::new();
        for exon in &chain.exons {
            let start = exon.start.max(cds_start_genome);
            let end = exon.end.min(cds_end_genome);
            if start <= end && exon.end >= cds_start_genome && exon.start <= cds_end_genome {
                cds.push(GenomeCds {
                    span: Span { start, end },
                    phase: 0,
                });
            }
        }
        if cds.is_empty() {
            return Err(format!(
                "Error, genome propagation: no CDS exon coords for {}",
                orf.model_id
            ));
        }
        if genome_strand == '-' {
            cds.reverse();
        }
        let mut cumulative = 0;
        for segment in &mut cds {
            segment.phase = match cumulative % 3 {
                0 => 0,
                1 => 2,
                _ => 1,
            };
            cumulative += segment.span.len();
        }
        let base_gene = if chain.gene_id.is_empty() {
            orf.input_gene_id
                .split("~~")
                .next()
                .unwrap_or(&orf.input_gene_id)
                .to_string()
        } else {
            chain.gene_id.clone()
        };
        let gene_id = format!("{}^{}^{}", base_gene, chain.contig, genome_strand);
        groups.entry(gene_id).or_default().push(GenomeOrf {
            contig: chain.contig.clone(),
            model_id: orf.model_id,
            com_name: orf.com_name,
            strand: genome_strand,
            exons: chain.exons.clone(),
            cds,
        });
        propagated += 1;
    }
    let gff3 = genome_gff3(&groups);
    let bed = genome_bed(&groups);
    eprintln!(
        "\n\n\tDone.  {propagated} / {total} transcript orfs could be propagated to the genome\n"
    );
    Ok(GenomePropagation {
        gff3,
        bed,
        propagated,
        total,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chain(strand: char) -> GenomeChain {
        GenomeChain {
            gene_id: "gene1".to_string(),
            transcript_id: "tx1".to_string(),
            contig: "chr1".to_string(),
            strand,
            exons: vec![
                Span {
                    start: 101,
                    end: 110,
                },
                Span {
                    start: 201,
                    end: 210,
                },
            ],
        }
    }

    fn orf_gff(strand: char) -> String {
        format!(
            "tx1\ttransdecoder\tgene\t1\t20\t.\t{strand}\t.\tID=G~~tx1.p1;Name=\"ORF type:complete (+),score=1.00\"\ntx1\ttransdecoder\tmRNA\t1\t20\t.\t{strand}\t.\tID=tx1.p1;Parent=G~~tx1.p1;Name=\"ORF type:complete (+),score=1.00\"\ntx1\ttransdecoder\texon\t1\t20\t.\t{strand}\t.\tID=tx1.p1.exon1;Parent=tx1.p1\ntx1\ttransdecoder\tCDS\t4\t15\t.\t{strand}\t0\tID=cds.tx1.p1;Parent=tx1.p1\n"
        )
    }

    #[test]
    fn argv_forwarding_and_decompressed_names_match_wrapper_contract() {
        let dir = std::env::temp_dir().join(format!("tdrs_wrapper_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let transcripts = dir.join("input.fa");
        std::fs::write(&transcripts, ">x\nAAA\n").unwrap();
        let mut opts = WrapperOptions {
            transcripts_file: Some(transcripts.to_string_lossy().into_owned()),
            output_dir: dir.to_string_lossy().into_owned(),
            min_protein_length: 25,
            strand_specific: true,
            genetic_code: "Tetrahymena".to_string(),
            gene_trans_map: Some("map.tsv".to_string()),
            complete_orfs_only: true,
            retain_multiple_orfs: true,
            no_refine_starts: true,
            max_qvalue: Some(0.03),
            precise: false,
            sensitive: false,
            preset: Some("ciliate".to_string()),
            verbose: true,
            ..WrapperOptions::default()
        };
        opts.top_orfs_train = 250;
        let resolved = resolve_wrapper(&opts).unwrap();
        assert_eq!(
            longorfs_argv(&opts, &resolved),
            [
                "-t",
                transcripts.to_str().unwrap(),
                "-m",
                "25",
                "-G",
                "Tetrahymena",
                "-O",
                dir.to_str().unwrap(),
                "-S",
                "--gene_trans_map",
                "map.tsv",
                "--complete_orfs_only"
            ]
        );
        let predict = predict_argv(&opts, &resolved);
        assert!(predict.windows(2).any(|pair| pair == ["-T", "250"]));
        assert!(predict.windows(2).any(|pair| pair == ["-G", "Tetrahymena"]));
        assert!(predict.contains(&"--retain_multiple_orfs".to_string()));
        assert!(predict.contains(&"--no_refine_starts".to_string()));
        assert!(predict
            .windows(2)
            .any(|pair| pair == ["--max_qvalue", "0.03"]));
        assert!(predict
            .windows(2)
            .any(|pair| pair == ["--preset", "ciliate"]));
        assert!(!predict.contains(&"--single_best_only".to_string()));
        opts.threads = 4;
        assert!(longorfs_argv(&opts, &resolved)
            .windows(2)
            .any(|pair| pair == ["-@", "4"]));
        assert!(predict_argv(&opts, &resolved)
            .windows(2)
            .any(|pair| pair == ["-@", "4"]));
        assert_eq!(decompressed_basename("/x/y.fa.gz"), "y.fa");
        assert_eq!(gtf_stem("/x/y.GTF"), "y");
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn validation_rejects_bad_modes_and_homology_inputs() {
        let bad = WrapperOptions {
            threads: 0,
            ..WrapperOptions::default()
        };
        assert!(resolve_wrapper(&bad)
            .unwrap_err()
            .contains("--threads must be at least 1"));
        let bad = WrapperOptions::default();
        assert!(resolve_wrapper(&bad).unwrap_err().contains("provide -t"));
        let bad = WrapperOptions {
            genome_file: Some("missing.fa".to_string()),
            ..WrapperOptions::default()
        };
        assert!(resolve_wrapper(&bad)
            .unwrap_err()
            .contains("provided together"));
        let bad = WrapperOptions {
            blast_tool: "DIAMOND".to_string(),
            ..WrapperOptions::default()
        };
        assert!(resolve_wrapper(&bad)
            .unwrap_err()
            .contains("must be 'diamond' or 'blastp'"));
    }

    #[test]
    fn gtf_chain_alignment_and_cdna_honor_both_strands() {
        let gtf = concat!(
            "chr1\ts\texon\t101\t110\t.\t+\t.\tgene_id \"g\"; transcript_id \"plus\";\n",
            "chr1\ts\texon\t201\t210\t.\t+\t.\tgene_id \"g\"; transcript_id \"plus\";\n",
            "chr1\ts\texon\t101\t110\t.\t-\t.\tgene_id \"g\"; transcript_id \"minus\";\n",
            "chr1\ts\texon\t201\t210\t.\t-\t.\tgene_id \"g\"; transcript_id \"minus\";\n"
        );
        let chains = parse_gtf(gtf).unwrap();
        assert_eq!(chains.len(), 2);
        assert_eq!(chains[0].transcript_id, "minus");
        assert_eq!(chains[0].transcript_len(), 20);
        let genome = format!(
            "{}ACGTACGTAA{}TTTTCCCCAA{}",
            "N".repeat(100),
            "N".repeat(90),
            "N".repeat(90)
        );
        let plus = extract_cdna(&chains[1], &genome).unwrap();
        assert_eq!(plus, "ACGTACGTAATTTTCCCCAA");
        let minus = extract_cdna(&chains[0], &genome).unwrap();
        assert_eq!(minus, "TTGGGGAAAATTACGTACGT");
        let alignment = alignment_gff3(&chains);
        let minus_first = alignment.lines().next().unwrap();
        assert!(minus_first.contains("\t201\t210\t100\t-"));
        assert!(minus_first.contains(" 1 10 +"));
        assert!(alignment
            .lines()
            .nth(1)
            .unwrap()
            .contains("\t101\t110\t100\t-"));
    }

    #[test]
    fn plus_chain_maps_cds_phase_utr_and_bed_in_correct_orders() {
        let lengths = HashMap::from([("tx1".to_string(), 20)]);
        let result = propagate_orfs_to_genome(&orf_gff('+'), &[chain('+')], &lengths).unwrap();
        assert_eq!(result.propagated, 1);
        let cds: Vec<&str> = result
            .gff3
            .lines()
            .filter(|line| line.contains("\tCDS\t"))
            .collect();
        assert_eq!(cds.len(), 2);
        assert!(cds[0].contains("\t104\t110\t.\t+\t0\t"));
        assert!(cds[1].contains("\t201\t205\t.\t+\t2\t"));
        assert!(result.gff3.contains("five_prime_UTR\t101\t103"));
        assert!(result.gff3.contains("three_prime_UTR\t206\t210"));
        let bed = result.bed.lines().next().unwrap();
        assert!(bed.starts_with("chr1\t100\t210\tID=tx1.p1;gene1^chr1^+;"));
        assert!(bed.ends_with("2\t10,10\t0,100"));
    }

    #[test]
    fn minus_chain_reverses_mapping_feature_order_and_phase() {
        let lengths = HashMap::from([("tx1".to_string(), 20)]);
        let result = propagate_orfs_to_genome(&orf_gff('+'), &[chain('-')], &lengths).unwrap();
        let cds: Vec<&str> = result
            .gff3
            .lines()
            .filter(|line| line.contains("\tCDS\t"))
            .collect();
        assert_eq!(cds.len(), 2);
        assert!(cds[0].contains("\t201\t207\t.\t-\t0\t"));
        assert!(cds[1].contains("\t106\t110\t.\t-\t2\t"));
        let exon_lines: Vec<&str> = result
            .gff3
            .lines()
            .filter(|line| line.contains("\texon\t"))
            .collect();
        assert!(exon_lines[0].contains("\t201\t210\t"));
        assert!(exon_lines[1].contains("\t101\t110\t"));
        assert!(result.bed.ends_with("2\t10,10\t0,100\n"));
    }

    #[test]
    fn opposite_orf_strand_skips_spliced_and_reorients_single_exon() {
        let lengths = HashMap::from([("tx1".to_string(), 20)]);
        let skipped = propagate_orfs_to_genome(&orf_gff('-'), &[chain('+')], &lengths).unwrap();
        assert_eq!(skipped.propagated, 0);
        let mut single = chain('+');
        single.exons = vec![Span {
            start: 101,
            end: 120,
        }];
        let mapped = propagate_orfs_to_genome(&orf_gff('-'), &[single], &lengths).unwrap();
        assert_eq!(mapped.propagated, 1);
        assert!(mapped.gff3.contains("\tgene\t101\t120\t.\t-\t."));
        assert!(mapped.gff3.contains("\tCDS\t104\t115\t.\t-\t0\t"));
    }

    #[test]
    fn malformed_gtf_and_chain_length_errors_are_explicit() {
        let error =
            parse_gtf("chr1\ts\texon\t10\t1\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n")
                .unwrap_err();
        assert!(error.starts_with("Error, invalid 1-based inclusive coordinates"));
        let duplicate = concat!(
            "chr1\ts\texon\t1\t10\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
            "chr1\ts\texon\t1\t10\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n"
        );
        assert!(parse_gtf(duplicate)
            .unwrap_err()
            .contains("overlapping or duplicate"));
        let lengths = HashMap::from([("tx1".to_string(), 19)]);
        let error = propagate_orfs_to_genome(&orf_gff('+'), &[chain('+')], &lengths).unwrap_err();
        assert!(error.starts_with("Error, genome propagation:"));
    }
}
