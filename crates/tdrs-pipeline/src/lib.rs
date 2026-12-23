//! tdrs-pipeline: TransDecoder.LongOrfs stage, single-threaded v7 parity.

pub mod decoy_stage;
pub mod gene_model;
pub mod homology;
pub mod homology_runner;
pub mod predict;
pub mod utilities;
pub mod wrapper;

use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use tdrs_io::{
    base_freqs_dat, create_cds_sequence, longorfs_params_json, orf_model_to_gff3, OrfModel,
};
use tdrs_v7_core::fasta::read_fasta_with_preheader_flag;
use tdrs_v7_core::scanner::{adjust_boundaries, capture_all_orfs_v7, ScanConfig};

pub struct LongOrfsOptions {
    pub transcripts_file: String,
    pub min_protein_length: i64,
    pub genetic_code: String,
    pub top_strand_only: bool,
    pub gene_trans_map_file: Option<String>,
    pub output_dir: String,
    pub complete_orfs_only: bool,
    pub verbose: bool,
}

pub fn basename(path: &str) -> String {
    Path::new(path)
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.to_string())
}

/// Read a FASTA file into records via the v7 reader (shared by stages).
pub fn read_fasta_records(path: &Path) -> Result<Vec<tdrs_v7_core::fasta::FastaRecord>, String> {
    tdrs_v7_core::fasta::read_fasta_with_preheader_flag(&path.to_string_lossy())
        .map(|(records, _)| records)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))
}

fn try_parse_gene_id_from_acc(acc: &str) -> Option<String> {
    // ^(\S+_c\d+_g\d+)_i\d+$
    if let Some(pos) = acc.rfind("_i") {
        let (head, tail) = (&acc[..pos], &acc[pos + 2..]);
        if !tail.is_empty() && tail.bytes().all(|b| b.is_ascii_digit()) {
            if let Some(gpos) = head.rfind("_g") {
                let (head2, gtail) = (&head[..gpos], &head[gpos + 2..]);
                if !gtail.is_empty() && gtail.bytes().all(|b| b.is_ascii_digit()) {
                    if let Some(cpos) = head2.rfind("_c") {
                        let (prefix, ctail) = (&head2[..cpos], &head2[cpos + 2..]);
                        if !prefix.is_empty()
                            && !prefix.contains(char::is_whitespace)
                            && !ctail.is_empty()
                            && ctail.bytes().all(|b| b.is_ascii_digit())
                        {
                            return Some(head.to_string());
                        }
                    }
                }
            }
        }
    }
    // ^(\S+_c\d+)_seq\d+$
    if let Some(pos) = acc.rfind("_seq") {
        let (head, tail) = (&acc[..pos], &acc[pos + 4..]);
        if !tail.is_empty() && tail.bytes().all(|b| b.is_ascii_digit()) {
            if let Some(cpos) = head.rfind("_c") {
                let (prefix, ctail) = (&head[..cpos], &head[cpos + 2..]);
                if !prefix.is_empty()
                    && !prefix.contains(char::is_whitespace)
                    && !ctail.is_empty()
                    && ctail.bytes().all(|b| b.is_ascii_digit())
                {
                    return Some(head.to_string());
                }
            }
        }
    }
    None
}

pub fn run_longorfs(opts: &LongOrfsOptions) -> Result<(), String> {
    let table = tdrs_v7_core::validate_genetic_code_cli(&opts.genetic_code)?;

    // .gz handling: create uncompressed basename in the CURRENT working
    // directory if absent, then use it (LongOrfs:131-139).
    let transcripts_file = if opts.transcripts_file.ends_with(".gz") {
        let mut uncompressed = basename(&opts.transcripts_file);
        uncompressed.truncate(uncompressed.len() - 3);
        if !Path::new(&uncompressed)
            .metadata()
            .map(|m| m.len() > 0)
            .unwrap_or(false)
        {
            let data = std::fs::read(&opts.transcripts_file).map_err(|e| e.to_string())?;
            let mut decoder = flate2::read::GzDecoder::new(&data[..]);
            let mut out = std::fs::File::create(&uncompressed).map_err(|e| e.to_string())?;
            std::io::copy(&mut decoder, &mut out).map_err(|e| e.to_string())?;
        }
        uncompressed
    } else {
        opts.transcripts_file.clone()
    };

    let workdir = PathBuf::from(format!(
        "{}/{}.transdecoder_dir",
        opts.output_dir,
        basename(&transcripts_file)
    ));
    std::fs::create_dir_all(&workdir).map_err(|e| e.to_string())?;
    let checkpoints_dir = workdir.join("__checkpoints_longorfs");
    std::fs::create_dir_all(&checkpoints_dir).map_err(|e| e.to_string())?;

    // params.json is rewritten on every invocation, even when resuming.
    std::fs::write(
        workdir.join("longorfs.params.json"),
        longorfs_params_json(
            opts.min_protein_length,
            &opts.genetic_code,
            opts.top_strand_only,
            opts.complete_orfs_only,
        ),
    )
    .map_err(|e| e.to_string())?;

    let mut gene_trans_map: HashMap<String, String> = HashMap::new();
    if let Some(map_file) = &opts.gene_trans_map_file {
        let text = std::fs::read_to_string(map_file)
            .map_err(|e| format!("Error, cannot open file {map_file}: {e}"))?;
        for line in text.lines() {
            let mut parts = line.splitn(2, '\t');
            if let (Some(g), Some(t)) = (parts.next(), parts.next()) {
                gene_trans_map.insert(t.to_string(), g.to_string());
            }
        }
    }

    // Only read the FASTA when some checkpoint requires it; a fully
    // checkpointed run must not pay for (or fail on) input parsing.
    let base_freqs_ok = checkpoints_dir.join("base_freqs_file.ok");
    let longorf_checkpoint = checkpoints_dir.join("TD.longorfs.ok");
    let need_base_freqs = !base_freqs_ok.exists();
    let need_scan = !longorf_checkpoint.exists();
    let (records, skipped_preheader) = if need_base_freqs || need_scan {
        read_fasta_with_preheader_flag(&transcripts_file)
            .map_err(|e| format!("cannot read {transcripts_file}: {e}"))?
    } else {
        (Vec::new(), false)
    };
    if skipped_preheader {
        eprintln!("Warning: skipping text before the first '>' header line in the FASTA file");
    }
    // Empty sequences make Perl confess; 1-2 nt only warns (handled in scanner).
    if let Some(empty) = records.iter().find(|r| r.sequence.is_empty()) {
        return Err(format!(
            "I require a cDNA nucleotide sequence as my only parameter (empty sequence in record: {})",
            empty.accession
        ));
    }

    // base frequencies (Pipeliner checkpoint semantics).
    if need_base_freqs {
        let dat = base_freqs_dat(
            records.iter().map(|r| r.sequence.as_str()),
            opts.top_strand_only,
        )
        .ok_or_else(|| "Illegal division by zero (no A/C/G/T bases counted)".to_string())?;
        std::fs::write(workdir.join("base_freqs.dat"), dat).map_err(|e| e.to_string())?;
        std::fs::write(&base_freqs_ok, "").map_err(|e| e.to_string())?;
    }

    if longorf_checkpoint.exists() {
        eprintln!(
            "-skipping long orf extraction, already completed earlier as per checkpoint: {}",
            longorf_checkpoint.display()
        );
        return Ok(());
    }

    let mut pep_out = String::new();
    let mut cds_out = String::new();
    let mut gff_out = String::new();
    let mut seen_prot_id: HashSet<String> = HashSet::new();
    let config = ScanConfig::v7_default(opts.complete_orfs_only, opts.top_strand_only);

    eprintln!("\n\n- extracting ORFs from transcripts.");
    eprintln!("-total transcripts to examine: {}", records.len());

    for rec in &records {
        let acc = rec.accession.as_str();
        let sequence = rec.sequence.as_str();
        let orfs = capture_all_orfs_v7(sequence, config, table);
        for orf in orfs {
            let length = ((orf.start - orf.stop).abs() + 1) / 3;
            if length < opts.min_protein_length {
                continue;
            }
            let (start, stop) = adjust_boundaries(orf.start, orf.stop, sequence.len() as i64);

            let gene_id = if !gene_trans_map.is_empty() {
                gene_trans_map.get(acc).cloned().ok_or_else(|| {
                    format!("Error, cannot locate gene identifier for transcript acc: [{acc}]")
                })?
            } else if let Some(parsed) = try_parse_gene_id_from_acc(acc) {
                parsed
            } else {
                format!("GENE.{acc}")
            };

            let mut pcounter = 1;
            let mut model_id = format!("{acc}.p{pcounter}");
            while seen_prot_id.contains(&model_id) {
                pcounter += 1;
                model_id = format!("{acc}.p{pcounter}");
            }
            seen_prot_id.insert(model_id.clone());
            let gene_id = format!("{gene_id}~~{model_id}");

            let cds = create_cds_sequence(sequence, start, stop, orf.orient);
            if cds.is_empty() {
                return Err(format!("Error, no CDS for gene: {acc} {start}-{stop}"));
            }

            let got_start = orf.protein.starts_with('M');
            let got_stop = orf.protein.ends_with('*');
            let prot_type = match (got_start, got_stop) {
                (true, true) => "complete",
                (true, false) => "3prime_partial",
                (false, true) => "5prime_partial",
                (false, false) => "internal",
            };

            writeln!(
                pep_out,
                ">{} type:{} gc:{} {}:{}-{}({})\n{}",
                model_id, prot_type, opts.genetic_code, acc, start, stop, orf.orient, orf.protein
            )
            .unwrap();
            writeln!(
                cds_out,
                ">{} type:{} {}:{}-{}({})\n{}",
                model_id, prot_type, acc, start, stop, orf.orient, cds
            )
            .unwrap();
            let phase = tdrs_v7_core::scanner::cds_start_phase(&cds, table)
                .ok_or_else(|| format!("Error, cannot determine CDS phase for {model_id}"))?;
            gff_out.push_str(&orf_model_to_gff3(&OrfModel {
                acc,
                model_id: &model_id,
                gene_id: &gene_id,
                prot_type,
                orient: orf.orient,
                start,
                stop,
                seq_len: sequence.len() as i64,
                phase,
            }));
            gff_out.push('\n');
        }
    }

    let prefix = workdir.join("longest_orfs");
    std::fs::write(prefix.with_extension("pep"), pep_out).map_err(|e| e.to_string())?;
    std::fs::write(prefix.with_extension("cds"), cds_out).map_err(|e| e.to_string())?;
    std::fs::write(prefix.with_extension("gff3"), gff_out).map_err(|e| e.to_string())?;
    std::fs::write(&longorf_checkpoint, "").map_err(|e| e.to_string())?;

    eprintln!("\n\n#################################\n### Done preparing long ORFs.  ###\n##################################\n");
    eprintln!(
        "\tUse file: {}  for Pfam and/or BlastP searches to enable homology-based coding region identification.\n",
        prefix.with_extension("pep").display()
    );
    eprintln!("\tThen, run TransDecoder.Predict for your final coding region predictions.\n");
    Ok(())
}
