//! Decoy stage: generate dinucleotide-shuffled decoy transcripts, scan and
//! score their ORFs with the same LongOrfs configuration, then compute
//! stratified q-values. Lives in tdrs-pipeline so it can call run_longorfs
//! without a dependency cycle (tdrs-decoy holds only pure functions).

use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{BufWriter, Write as IoWrite};
use std::path::Path;
use tdrs_decoy::prng::{dinucleotide_shuffle, format_g5, qvalues, Rng};
use tdrs_model::HexamerModel;
use tdrs_v7_core::fasta::FastaRecord;

use crate::{run_longorfs_with_threads, LongOrfsOptions};

const DECOY_SHUFFLE_TRANSCRIPT_CHUNK: usize = 64;
const DECOY_SCORE_RECORD_CHUNK: usize = 64;
// Large writes avoid many small DrvFs/network-filesystem syscalls while
// retaining bounded memory instead of reconstructing complete output Strings.
const DECOY_WRITE_BUFFER_BYTES: usize = 8 * 1024 * 1024;
const CDS_SCORES_HEADER: &str =
    "#acc\tMarkov_order\tseq_length\tscore_1\tscore_2\tscore_3\tscore_4\tscore_5\tscore_6\n";

#[derive(Debug, PartialEq, Eq)]
struct ShuffledDecoy {
    id: String,
    sequence: String,
}

fn shuffle_decoy(accession: &str, sequence: &str, shuffle_index: u32, seed: u32) -> ShuffledDecoy {
    // Each job owns its PRNG. The seed is independent of scheduling and thread
    // count, exactly as in decoy_qvalues.pl.
    let mut rng = Rng::new(&format!("{seed}:{accession}:{shuffle_index}"));
    ShuffledDecoy {
        id: format!("decoy{shuffle_index}_{accession}"),
        sequence: dinucleotide_shuffle(sequence, &mut rng),
    }
}

fn write_shuffled_decoy<W: IoWrite>(
    writer: &mut W,
    decoy_tx_len: &mut HashMap<String, usize>,
    decoy: ShuffledDecoy,
) -> Result<(), String> {
    decoy_tx_len.insert(decoy.id.clone(), decoy.sequence.len());
    IoWrite::write_fmt(writer, format_args!(">{}\n{}\n", decoy.id, decoy.sequence))
        .map_err(|e| e.to_string())
}

fn write_decoy_fasta<W: IoWrite>(
    records: &[FastaRecord],
    n_shuffles: u32,
    seed: u32,
    writer: &mut W,
    threads: usize,
    transcript_chunk: usize,
) -> Result<HashMap<String, usize>, String> {
    if threads == 0 {
        return Err("Error, threads must be greater than zero".to_string());
    }
    assert!(transcript_chunk > 0);

    let mut sorted: Vec<&FastaRecord> = records.iter().collect();
    sorted.sort_by(|a, b| a.accession.cmp(&b.accession));
    let mut decoy_tx_len = HashMap::new();
    if threads == 1 {
        for rec in sorted {
            let sequence = rec.sequence.to_ascii_uppercase();
            for k in 0..n_shuffles {
                let decoy = shuffle_decoy(&rec.accession, &sequence, k, seed);
                write_shuffled_decoy(writer, &mut decoy_tx_len, decoy)?;
            }
        }
        return Ok(decoy_tx_len);
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| format!("Error, cannot create {threads}-thread decoy shuffle pool: {e}"))?;
    // Reuse one pool, but retain only one transcript chunk of uppercase input
    // and shuffled output. Indexed collection preserves transcript-major /
    // shuffle-minor order within each chunk; chunks are consumed in sorted
    // accession order by the single writer.
    for chunk in sorted.chunks(transcript_chunk) {
        let transcripts: Vec<(&str, String)> = chunk
            .iter()
            .map(|rec| (rec.accession.as_str(), rec.sequence.to_ascii_uppercase()))
            .collect();
        let jobs: Vec<(usize, u32)> = (0..transcripts.len())
            .flat_map(|index| (0..n_shuffles).map(move |k| (index, k)))
            .collect();
        let decoys: Vec<ShuffledDecoy> = pool.install(|| {
            jobs.par_iter()
                .map(|(index, k)| {
                    let (accession, sequence) = &transcripts[*index];
                    shuffle_decoy(accession, sequence, *k, seed)
                })
                .collect()
        });
        for decoy in decoys {
            write_shuffled_decoy(writer, &mut decoy_tx_len, decoy)?;
        }
    }
    Ok(decoy_tx_len)
}

fn score_decoy_cds_record(
    rec: &FastaRecord,
    hexamer: &HexamerModel,
    table: u16,
) -> (String, [f64; 6]) {
    let cds = rec.sequence.to_ascii_uppercase();
    let scores = hexamer.six_frame_scores(&cds, table);
    (cds, scores)
}

fn consume_decoy_score<W: IoWrite>(
    writer: &mut W,
    rec: &FastaRecord,
    cds: &str,
    raw_scores: [f64; 6],
    decoy_tx_len: &HashMap<String, usize>,
    decoy_eligible: &mut Vec<(String, f64)>,
) -> Result<(), String> {
    // Eligibility and contrast must use the same rounded values that are
    // written to the scores file, not the unrounded worker results.
    let scores = scores_as_written(raw_scores);
    IoWrite::write_fmt(
        writer,
        format_args!(
            "{}\t5\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\n",
            rec.accession,
            cds.len(),
            scores[0],
            scores[1],
            scores[2],
            scores[3],
            scores[4],
            scores[5]
        ),
    )
    .map_err(|e| e.to_string())?;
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
    Ok(())
}

fn write_decoy_scores<W: IoWrite>(
    records: &[FastaRecord],
    hexamer: &HexamerModel,
    table: u16,
    decoy_tx_len: &HashMap<String, usize>,
    writer: &mut W,
    threads: usize,
    record_chunk: usize,
) -> Result<(usize, Vec<(String, f64)>), String> {
    if threads == 0 {
        return Err("Error, threads must be greater than zero".to_string());
    }
    assert!(record_chunk > 0);
    writer
        .write_all(CDS_SCORES_HEADER.as_bytes())
        .map_err(|e| e.to_string())?;
    let mut decoy_eligible = Vec::new();
    if threads == 1 {
        for rec in records {
            let (cds, scores) = score_decoy_cds_record(rec, hexamer, table);
            consume_decoy_score(writer, rec, &cds, scores, decoy_tx_len, &mut decoy_eligible)?;
        }
        return Ok((records.len(), decoy_eligible));
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| format!("Error, cannot create {threads}-thread decoy scoring pool: {e}"))?;
    // Only one bounded chunk of uppercase CDS and raw scores is alive beyond
    // the worker computation. Formatting, rounding and eligible-order updates
    // remain serial and follow the original record order.
    for chunk in records.chunks(record_chunk) {
        let scored: Vec<(String, [f64; 6])> = pool.install(|| {
            chunk
                .par_iter()
                .map(|rec| score_decoy_cds_record(rec, hexamer, table))
                .collect()
        });
        for (rec, (cds, scores)) in chunk.iter().zip(scored) {
            consume_decoy_score(writer, rec, &cds, scores, decoy_tx_len, &mut decoy_eligible)?;
        }
    }
    Ok((records.len(), decoy_eligible))
}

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
    compute_decoy_qvalues_with_threads(
        records, workdir, cds_scores, hexamer, table, shuffles, seed, 1,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn compute_decoy_qvalues_with_threads(
    records: &[FastaRecord],
    workdir: &Path,
    cds_scores: &HashMap<String, [f64; 6]>,
    hexamer: &HexamerModel,
    table: u16,
    shuffles: u32,
    seed: u32,
    threads: usize,
) -> Result<String, String> {
    if threads == 0 {
        return Err("Error, threads must be greater than zero".to_string());
    }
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

    // decoy FASTA: transcript-major, shuffle-minor, accession-sorted. The
    // temporary shuffle pool has exited before decoy LongOrfs builds its own
    // local pool, so worker budgets cannot multiply through nested pools.
    let decoys_dir = workdir.join("decoys");
    std::fs::create_dir_all(&decoys_dir).map_err(|e| e.to_string())?;
    let decoy_tx_len = {
        let file =
            std::fs::File::create(decoys_dir.join("decoys.fa")).map_err(|e| e.to_string())?;
        let mut writer = BufWriter::with_capacity(DECOY_WRITE_BUFFER_BYTES, file);
        let lengths = write_decoy_fasta(
            records,
            n_shuffles,
            seed,
            &mut writer,
            threads,
            DECOY_SHUFFLE_TRANSCRIPT_CHUNK,
        )?;
        writer.flush().map_err(|e| e.to_string())?;
        lengths
    };

    // scan decoy ORFs with the same configuration as the target
    run_longorfs_with_threads(
        &LongOrfsOptions {
            transcripts_file: decoys_dir.join("decoys.fa").to_string_lossy().into_owned(),
            min_protein_length: min_len,
            genetic_code: code,
            top_strand_only: strand_specific,
            gene_trans_map_file: None,
            output_dir: decoys_dir.to_string_lossy().into_owned(),
            complete_orfs_only: complete_only,
            verbose: false,
        },
        threads,
    )?;

    // score decoy CDSs with the target's Markov model
    let decoy_cds_path = decoys_dir.join("decoys.fa.transdecoder_dir/longest_orfs.cds");
    let decoy_records = crate::read_fasta_records(&decoy_cds_path)?;
    let (n_decoy_orfs, decoy_eligible) = {
        let path = decoys_dir.join("decoys.fa.transdecoder_dir/longest_orfs.cds.scores");
        let file = std::fs::File::create(path).map_err(|e| e.to_string())?;
        let mut writer = BufWriter::with_capacity(DECOY_WRITE_BUFFER_BYTES, file);
        let summary = write_decoy_scores(
            &decoy_records,
            hexamer,
            table,
            &decoy_tx_len,
            &mut writer,
            threads,
            DECOY_SCORE_RECORD_CHUNK,
        )?;
        writer.flush().map_err(|e| e.to_string())?;
        summary
    };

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
    use super::*;

    fn record(accession: &str, sequence: &str) -> FastaRecord {
        FastaRecord {
            accession: accession.to_string(),
            header: accession.to_string(),
            sequence: sequence.to_string(),
        }
    }

    #[test]
    fn chunked_decoys_match_single_thread_across_chunks_and_seed_streams() {
        let records = vec![
            record("tx_c", "ACACGTGTACGT"),
            record("tx_a", "acgtacgtacgt"),
            record("tx_b", "AAAACCCCGGGGTTTT"),
        ];

        // Reconstruct every expected value directly from the frozen seed
        // formula rather than using the parallel implementation as an oracle.
        let mut sorted: Vec<&FastaRecord> = records.iter().collect();
        sorted.sort_by(|a, b| a.accession.cmp(&b.accession));
        let mut expected = String::new();
        for rec in sorted {
            let sequence = rec.sequence.to_ascii_uppercase();
            for k in 0..3 {
                let mut rng = Rng::new(&format!("17:{}:{k}", rec.accession));
                let shuffled = dinucleotide_shuffle(&sequence, &mut rng);
                expected.push_str(&format!(">decoy{k}_{}\n{shuffled}\n", rec.accession));
            }
        }

        // Two transcripts per chunk force both within-chunk and cross-chunk
        // ordering checks at every supported worker count.
        let mut single_output = Vec::new();
        let single_lengths = write_decoy_fasta(&records, 3, 17, &mut single_output, 1, 2).unwrap();
        assert_eq!(single_output, expected.as_bytes());
        for threads in [1, 2, 4, 8] {
            let mut output = Vec::new();
            let lengths = write_decoy_fasta(&records, 3, 17, &mut output, threads, 2).unwrap();
            assert_eq!(
                output,
                expected.as_bytes(),
                "decoys differ at {threads} threads"
            );
            assert_eq!(lengths, single_lengths);
        }
        let ids: Vec<&str> = expected.lines().step_by(2).collect();
        assert_eq!(
            ids,
            [
                ">decoy0_tx_a",
                ">decoy1_tx_a",
                ">decoy2_tx_a",
                ">decoy0_tx_b",
                ">decoy1_tx_b",
                ">decoy2_tx_b",
                ">decoy0_tx_c",
                ">decoy1_tx_c",
                ">decoy2_tx_c",
            ]
        );
        assert!(write_decoy_fasta(&records, 3, 17, &mut Vec::new(), 0, 2)
            .unwrap_err()
            .contains("greater than zero"));
    }

    #[test]
    fn chunked_decoy_scoring_matches_single_thread_across_chunks() {
        let training = record(
            "train",
            "ATGACGATGCTAGCTAGCATGCGTACGTAGCTAGCTGATCGTAGCTAGCTAA",
        );
        let background = HashMap::from([(b'A', 0.25), (b'C', 0.25), (b'G', 0.25), (b'T', 0.25)]);
        let (hexamer, _) = HexamerModel::train(&[&training], 1, &background);
        let mut records = vec![
            record("decoy1_tx_b", "ATGAAACCCGGGTTTACGACGACGATGATGATGATGTAA"),
            record(
                "decoy0_tx_a",
                "atgacgatgctagctagcatgcgtacgtagctagctgatcgtagctagctaa",
            ),
            record("decoy0_tx_b", "ATGACGTACGTACGTACGTACGTACGTACGTACGTAA"),
        ];
        let mut decoy_tx_len = HashMap::new();
        for (index, rec) in records.iter_mut().enumerate() {
            let tx_acc = format!("decoy0_tx_{index}");
            rec.header = format!(
                "{} type:complete {}:1-{}(+)",
                rec.accession,
                tx_acc,
                rec.sequence.len()
            );
            decoy_tx_len.insert(tx_acc, rec.sequence.len());
        }
        let run = |threads| {
            let mut output = Vec::new();
            let summary = write_decoy_scores(
                &records,
                &hexamer,
                1,
                &decoy_tx_len,
                &mut output,
                threads,
                2,
            )
            .unwrap();
            (output, summary)
        };
        let expected = run(1);
        for threads in [1, 2, 4, 8] {
            let actual = run(threads);
            assert_eq!(actual, expected, "decoy scores differ at {threads} threads");
        }
    }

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
