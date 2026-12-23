//! Decoy stage: generate dinucleotide-shuffled decoy transcripts, scan and
//! score their ORFs with the same LongOrfs configuration, then compute
//! stratified q-values. Lives in tdrs-pipeline so it can call run_longorfs
//! without a dependency cycle (tdrs-decoy holds only pure functions).

use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;
use tdrs_decoy::prng::{dinucleotide_shuffle, format_g5, qvalues, Rng};
use tdrs_model::HexamerModel;
use tdrs_v7_core::fasta::FastaRecord;

use crate::{run_longorfs, LongOrfsOptions};

/// decoy_qvalues.pl reparses the two-decimal scores file before computing
/// eligibility, strata contrasts and q-values. Do not use the unrounded
/// in-memory scores: subtraction after rounding can change both contrast and
/// eligibility at the >0 boundary.
fn scores_as_written(scores: [f64; 6]) -> [f64; 6] {
    scores.map(|score| {
        format!("{score:.2}")
            .parse()
            .expect("two-decimal score remains a finite f64")
    })
}

fn read_params(workdir: &Path) -> (i64, String, bool, bool) {
    let text = std::fs::read_to_string(workdir.join("longorfs.params.json")).unwrap_or_default();
    let get = |key: &str| -> String {
        for line in text.lines() {
            if let Some((k, v)) = line.split_once(':') {
                if k.trim().trim_matches('"') == key {
                    return v.trim().trim_matches(',').trim_matches('"').to_string();
                }
            }
        }
        String::new()
    };
    let min_len = get("min_protein_length").parse::<i64>().unwrap_or(50);
    let mut code = get("genetic_code");
    if code.eq_ignore_ascii_case("universal") {
        code = "Universal".to_string();
    }
    let strand = get("strand_specific") == "true";
    let complete = get("complete_orfs_only") == "true";
    (min_len, code, strand, complete)
}

#[allow(clippy::too_many_arguments)]
pub fn compute_decoy_qvalues(
    records: &[FastaRecord],
    workdir: &Path,
    cds_scores: &HashMap<String, [f64; 6]>,
    hexamer: &HexamerModel,
    table: u16,
    shuffles: u32,
    seed: u32,
) -> Result<String, String> {
    let (min_len, code, strand_specific, complete_only) = read_params(workdir);

    // automatic shuffle count: clamp(ceil(20Mb / total_nt), 1, 50)
    let total_nt: usize = records.iter().map(|r| r.sequence.len()).sum();
    let n_shuffles = if shuffles == 0 {
        let denom = total_nt.max(1);
        let per = (20_000_000usize + denom - 1) / denom;
        per.clamp(1, 50) as u32
    } else {
        shuffles
    };

    // decoy FASTA: transcript-major, shuffle-minor, accession-sorted
    let mut sorted: Vec<&FastaRecord> = records.iter().collect();
    sorted.sort_by(|a, b| a.accession.cmp(&b.accession));
    let decoys_dir = workdir.join("decoys");
    std::fs::create_dir_all(&decoys_dir).map_err(|e| e.to_string())?;
    let mut fasta = String::new();
    let mut decoy_tx_len: HashMap<String, usize> = HashMap::new();
    for rec in sorted {
        let seq = rec.sequence.to_ascii_uppercase();
        for k in 0..n_shuffles {
            let mut rng = Rng::new(&format!("{seed}:{}:{k}", rec.accession));
            let shuffled = dinucleotide_shuffle(&seq, &mut rng);
            let id = format!("decoy{}_{}", k, rec.accession);
            decoy_tx_len.insert(id.clone(), shuffled.len());
            fasta.push_str(&format!(">{id}\n{shuffled}\n"));
        }
    }
    std::fs::write(decoys_dir.join("decoys.fa"), &fasta).map_err(|e| e.to_string())?;

    // scan decoy ORFs with the same configuration as the target
    run_longorfs(&LongOrfsOptions {
        transcripts_file: decoys_dir.join("decoys.fa").to_string_lossy().into_owned(),
        min_protein_length: min_len,
        genetic_code: code,
        top_strand_only: strand_specific,
        gene_trans_map_file: None,
        output_dir: decoys_dir.to_string_lossy().into_owned(),
        complete_orfs_only: complete_only,
        verbose: false,
    })?;

    // score decoy CDSs with the target's Markov model
    let decoy_cds_path = decoys_dir.join("decoys.fa.transdecoder_dir/longest_orfs.cds");
    let decoy_records = crate::read_fasta_records(&decoy_cds_path)?;
    let mut decoy_scores_text = String::from(
        "#acc\tMarkov_order\tseq_length\tscore_1\tscore_2\tscore_3\tscore_4\tscore_5\tscore_6\n",
    );
    let mut decoy_eligible: Vec<(String, f64)> = Vec::new();
    let mut n_decoy_orfs = 0usize;
    for rec in &decoy_records {
        let cds = rec.sequence.to_ascii_uppercase();
        let scores = scores_as_written(hexamer.six_frame_scores(&cds, table));
        n_decoy_orfs += 1;
        writeln!(
            decoy_scores_text,
            "{}\t5\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}",
            rec.accession,
            cds.len(),
            scores[0],
            scores[1],
            scores[2],
            scores[3],
            scores[4],
            scores[5]
        )
        .unwrap();
        let contrast = scores[0] - scores[1].max(scores[2]);
        if scores[0] > 0.0 && contrast > 0.0 {
            let (orf_type, tx_acc) = parse_cds_header(&rec.header);
            let codons = (cds.len() / 3) as i64;
            let tx_len = decoy_tx_len.get(&tx_acc).copied().unwrap_or(0) as i64;
            decoy_eligible.push((
                tdrs_decoy::prng::stratum(codons, tx_len, orf_type == "complete"),
                contrast,
            ));
        }
    }
    std::fs::write(
        decoys_dir.join("decoys.fa.transdecoder_dir/longest_orfs.cds.scores"),
        &decoy_scores_text,
    )
    .map_err(|e| e.to_string())?;

    // target eligible strata
    let target_cds_path = workdir.join("longest_orfs.cds");
    let target_records = crate::read_fasta_records(&target_cds_path)?;
    let tx_len: HashMap<&str, usize> = records
        .iter()
        .map(|r| (r.accession.as_str(), r.sequence.len()))
        .collect();
    let mut targets: HashMap<String, (String, f64)> = HashMap::new();
    for rec in &target_records {
        let scores = scores_as_written(match cds_scores.get(&rec.accession) {
            Some(s) => *s,
            None => continue,
        });
        let contrast = scores[0] - scores[1].max(scores[2]);
        if scores[0] > 0.0 && contrast > 0.0 {
            let (orf_type, tx_acc) = parse_cds_header(&rec.header);
            let codons = (rec.sequence.len() / 3) as i64;
            let len = tx_len.get(tx_acc.as_str()).copied().unwrap_or(0) as i64;
            targets.insert(
                rec.accession.clone(),
                (
                    tdrs_decoy::prng::stratum(codons, len, orf_type == "complete"),
                    contrast,
                ),
            );
        }
    }

    let q = qvalues(&targets, &decoy_eligible, n_shuffles);
    let n_eligible_decoys = decoy_eligible.len();
    eprintln!(
        "-decoys: {n_shuffles} shuffle(s) per transcript (seed {seed}), {n_decoy_orfs} decoy ORFs ({n_eligible_decoys} eligible); {} eligible candidates",
        targets.len()
    );

    let mut out = String::from("#orf_id\tstratum\tcontrast\tq\n");
    let mut ids: Vec<&String> = targets.keys().collect();
    ids.sort();
    for id in ids {
        let (stratum, contrast) = &targets[id];
        writeln!(
            out,
            "{}\t{}\t{:.2}\t{}",
            id,
            stratum,
            contrast,
            format_g5(q[id])
        )
        .unwrap();
    }
    Ok(out)
}

/// CDS header: ">acc.pN type:<type> <transcript>:<l>-<r>(<strand>)".
/// Returns (orf_type, transcript_accession).
pub(crate) fn parse_cds_header(header: &str) -> (String, String) {
    let mut parts = header.split_whitespace();
    let _acc = parts.next();
    let orf_type = parts
        .next()
        .and_then(|t| t.strip_prefix("type:"))
        .unwrap_or("internal")
        .to_string();
    let tx = parts
        .next()
        .map(|t| {
            t.rsplit_once(':')
                .map(|(a, _)| a.to_string())
                .unwrap_or_else(|| t.to_string())
        })
        .unwrap_or_default();
    (orf_type, tx)
}

#[cfg(test)]
mod tests {
    use super::scores_as_written;

    #[test]
    fn qvalue_contrast_uses_rounded_component_scores() {
        let scores = scores_as_written([42.5349, 0.0049, 0.0, 0.0, 0.0, 0.0]);
        let contrast = scores[0] - scores[1].max(scores[2]);
        assert!((contrast - 42.53).abs() < 1e-12);
    }

    #[test]
    fn qvalue_eligibility_sees_post_rounding_sign() {
        let scores = scores_as_written([0.004, 0.0, 0.0, 0.0, 0.0, 0.0]);
        assert_eq!(scores[0], 0.0);
        assert!(!(scores[0] > 0.0));
    }
}
