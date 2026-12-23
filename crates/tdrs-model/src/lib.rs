//! tdrs-model: training-set construction, hexamer Markov model, six-frame
//! scoring and frame contrast, ported from v7 util scripts and
//! PerlLib/Frame_contrast.pm.

pub mod preset;

use std::collections::HashMap;
use tdrs_v7_core::fasta::FastaRecord;
use tdrs_v7_core::{reverse_complement_v7, translate_sequence_v7};

pub const MARKOV_ORDER: usize = 5;
pub const CDS_SCORES_HEADER: &str =
    "#acc\tMarkov_order\tseq_length\tscore_1\tscore_2\tscore_3\tscore_4\tscore_5\tscore_6";

/// Perl sprintf("%.2f", value), followed by numeric comparison in the wmer
/// filters. Going through text also avoids the double-rounding introduced by
/// `(value * 100.0).round() / 100.0`.
fn perl_round_2(value: f64) -> f64 {
    format!("{value:.2}").parse().expect("two-decimal float")
}

fn trim_general_zeros(mut text: String) -> String {
    if text.contains('.') {
        while text.ends_with('0') {
            text.pop();
        }
        if text.ends_with('.') {
            text.pop();
        }
    }
    text
}

/// Stringification of a Perl 8-byte NV on the frozen oracle runtime. This is
/// the usual 15-significant-digit general format, including %g exponent rules
/// and trailing-zero removal; it is not Rust's shortest-roundtrip Display.
fn format_perl_nv(value: f64) -> String {
    const PRECISION: i32 = 15;
    if value == 0.0 {
        return "0".to_string();
    }
    if !value.is_finite() {
        return value.to_string();
    }

    let scientific = format!("{:.*e}", (PRECISION - 1) as usize, value);
    let (mantissa, exponent) = scientific.split_once('e').expect("scientific float");
    let exponent: i32 = exponent.parse().expect("float exponent");
    if exponent < -4 || exponent >= PRECISION {
        let mantissa = trim_general_zeros(mantissa.to_string());
        let sign = if exponent >= 0 { '+' } else { '-' };
        format!("{mantissa}e{sign}{:02}", exponent.abs())
    } else {
        let decimals = (PRECISION - 1 - exponent).max(0) as usize;
        trim_general_zeros(format!("{:.*}", decimals, value))
    }
}

/// One data row from score_CDS_likelihood_all_6_frames.pl. The input length is
/// the original, unshifted CDS length; only the six scores are rounded, after
/// all per-position additions have completed. Frame contrast is not a column.
pub fn format_cds_score_row(accession: &str, cds_len: usize, scores: &[f64; 6]) -> String {
    format!(
        "{accession}\t{MARKOV_ORDER}\t{cds_len}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\n",
        scores[0], scores[1], scores[2], scores[3], scores[4], scores[5]
    )
}

/// get_top_longest_fasta_entries.pl: reverse sort by sequence length (ties in
/// REVERSE input order), optional max length filter, take first N.
pub fn top_longest<'a>(
    records: &[&'a FastaRecord],
    num_longest: usize,
    max_len: Option<usize>,
) -> Vec<&'a FastaRecord> {
    // The Perl entry point rejects a false numTopLongest with usage. Do not
    // accidentally emit one record when the library receives N=0.
    assert!(num_longest > 0, "num_longest must be greater than zero");
    let mut entries: Vec<&&FastaRecord> = records.iter().collect();
    entries.sort_by(|a, b| a.sequence.len().cmp(&b.sequence.len()));
    entries.reverse();
    let mut out = Vec::new();
    for rec in entries {
        if let Some(max) = max_len {
            // Perl's `$ARGV[2] || -1` makes zero mean no maximum.
            if max > 0 && rec.sequence.len() > max {
                continue;
            }
        }
        out.push(*rec);
        if out.len() >= num_longest {
            break;
        }
    }
    out
}

/// exclude_similar_proteins.pl: spaced 5-mer low-complexity filter (<30%
/// unique) followed by 80% proxy de-redundancy using overlapping 5-mers.
/// Returns retained records in the same order they were examined (length
/// descending with ties in reverse input order).
pub fn exclude_similar_proteins<'a>(
    records: &[&'a FastaRecord],
    table_num: u16,
) -> Vec<&'a FastaRecord> {
    const WMER: usize = 5;
    const MAX_PER_ID: f64 = 80.0;
    let mut entries: Vec<&&FastaRecord> = records.iter().collect();
    entries.sort_by(|a, b| a.sequence.len().cmp(&b.sequence.len()));
    entries.reverse();

    let mut captured_wmers: HashMap<String, Vec<String>> = HashMap::new();
    let mut retained = Vec::new();
    for rec in entries {
        let prot = translate_sequence_v7(table_num, &rec.sequence, 1);
        let mut wmers: std::collections::HashSet<String> = std::collections::HashSet::new();
        let mut i = 0usize;
        while i + WMER <= prot.len() {
            wmers.insert(prot[i..i + WMER].to_string());
            i += WMER;
        }
        let mut prots_seen: HashMap<&str, usize> = HashMap::new();
        for w in &wmers {
            if let Some(v) = captured_wmers.get(w) {
                for acc in v {
                    *prots_seen.entry(acc.as_str()).or_insert(0) += 1;
                }
            }
        }
        let num_unique = wmers.len();
        // Perl reaches a division-by-zero error for an empty protein; silently
        // discarding just that record changes the training-set contract.
        assert!(
            !prot.is_empty(),
            "cannot compute wmer uniqueness for empty protein"
        );
        let pct_unique = num_unique as f64 / (prot.len() as f64 / WMER as f64) * 100.0;
        if perl_round_2(pct_unique) < 30.0 {
            continue; // low complexity
        }
        let proxy_per_id = if prots_seen.is_empty() {
            0.0
        } else {
            let max_seen = prots_seen.values().max().copied().unwrap_or(0);
            perl_round_2(max_seen as f64 / num_unique as f64 * 100.0)
        };
        if proxy_per_id <= MAX_PER_ID {
            // keep: store overlapping wmers
            let mut all_wmers: std::collections::HashSet<String> = std::collections::HashSet::new();
            for j in 0..=(prot.len().saturating_sub(WMER)) {
                if j + WMER <= prot.len() {
                    all_wmers.insert(prot[j..j + WMER].to_string());
                }
            }
            for w in all_wmers {
                captured_wmers
                    .entry(w)
                    .or_default()
                    .push(rec.accession.clone());
            }
            retained.push(*rec);
        }
    }
    retained
}

/// seq_n_baseprobs_to_loglikelihood_vals.pl: count framed kmers of orders
/// 0..=5 over the training CDSs (skipping the terminal stop codon), then
/// emit per-kmer log-likelihood vs background base probabilities.
pub struct HexamerModel {
    /// key "KMER-frame" -> log-likelihood (natural log)
    pub scores: HashMap<String, f64>,
}

impl HexamerModel {
    /// Returns (model, file_text) where file_text reproduces hexamer.scores
    /// byte-for-byte given the same inputs.
    pub fn train<'a>(
        training: &[&'a FastaRecord],
        table_num: u16,
        background: &HashMap<u8, f64>,
    ) -> (Self, String) {
        let stop_codons: std::collections::HashSet<String> =
            tdrs_v7_core::stop_codons_t(table_num).into_iter().collect();
        let mut framed: HashMap<String, u64> = HashMap::new();
        for rec in training {
            let sequence = rec.sequence.to_ascii_uppercase();
            let bytes = sequence.as_bytes();
            let seq_len = bytes.len();
            for order in 0..=MARKOV_ORDER {
                for i in order..seq_len {
                    let frame = i % 3;
                    if i == seq_len - 3 && frame == 0 {
                        let codon = &sequence[i..i + 3];
                        if stop_codons.contains(codon) {
                            break;
                        }
                    }
                    if order == 0 {
                        *framed.entry(format!("FRAME-{frame}")).or_insert(0) += 1;
                    }
                    let kmer = &sequence[i - order..=i];
                    *framed.entry(format!("{kmer}-{frame}")).or_insert(0) += 1;
                }
            }
        }
        let mut keys: Vec<&String> = framed.keys().collect();
        keys.sort();
        let mut text =
            String::from("#framed_kmer\tkmer_count\tkminus1_prefix_count\tloglikelihood\n");
        let mut scores = HashMap::new();
        for key in keys {
            let (kmer, frame) = key.rsplit_once('-').expect("framed key");
            if kmer
                .bytes()
                .any(|b| !matches!(b, b'G' | b'A' | b'T' | b'C'))
            {
                continue;
            }
            let frame_num: usize = frame.parse().expect("frame number");
            let count = framed[key];
            let prev_frame = (frame_num + 2) % 3;
            let kminus1_count = if kmer.len() > 1 {
                let prefix = &kmer[..kmer.len() - 1];
                framed
                    .get(&format!("{prefix}-{prev_frame}"))
                    .copied()
                    .unwrap_or(0)
            } else {
                framed
                    .get(&format!("FRAME-{prev_frame}"))
                    .copied()
                    .unwrap_or(0)
            };
            let markov_prob = (count as f64 + 1.0) / (kminus1_count as f64 + 4.0);
            let last_base = kmer.as_bytes()[kmer.len() - 1];
            let bg = *background.get(&last_base).unwrap_or_else(|| {
                panic!(
                    "no background probability set for base: {}",
                    last_base as char
                )
            });
            assert!(
                bg != 0.0,
                "no background probability set for base: {}",
                last_base as char
            );
            let ll = (markov_prob / bg).ln();
            let ll_text = format_perl_nv(ll);
            text.push_str(&format!("{key}\t{count}\t{kminus1_count}\t{ll_text}\n"));
            // Predict writes hexamer.scores and the scoring script reads those
            // values back. Preserve that serialization round trip instead of
            // scoring with extra in-memory digits unavailable to the oracle.
            scores.insert(
                key.clone(),
                ll_text.parse().expect("serialized log-likelihood"),
            );
        }
        (HexamerModel { scores }, text)
    }

    /// Parse a hexamer.scores file (used for decoy scoring and start
    /// refinement without retraining).
    pub fn parse(text: &str) -> Self {
        let mut scores = HashMap::new();
        for line in text.lines() {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let mut parts = line.split('\t');
            if let (Some(token), Some(_count), Some(_km1), Some(score)) =
                (parts.next(), parts.next(), parts.next(), parts.next())
            {
                if let Ok(v) = score.parse::<f64>() {
                    scores.insert(token.to_string(), v);
                }
            }
        }
        HexamerModel { scores }
    }

    /// Frame_contrast::score_CDS_via_Markov: accumulate log-likelihoods over
    /// the sequence, using shorter kmers at the 5' end and skipping the
    /// terminal stop codon. Returns 0 for sequences shorter than 6 nt.
    pub fn score_cds_via_markov(&self, sequence: &str, table_num: u16) -> f64 {
        let stop_codons: std::collections::HashSet<String> =
            tdrs_v7_core::stop_codons_t(table_num).into_iter().collect();
        let seq_length = sequence.len();
        if seq_length < MARKOV_ORDER + 1 {
            return 0.0;
        }
        let bytes = sequence.as_bytes();
        let mut score = 0.0;
        for i in 0..seq_length {
            let frame = i % 3;
            let markov_use = i.min(MARKOV_ORDER);
            let kmer = &sequence[i - markov_use..=i];
            if i == seq_length - 3
                && frame == 0
                && stop_codons.contains(
                    &bytes[i..i + 3]
                        .iter()
                        .map(|b| *b as char)
                        .collect::<String>(),
                )
            {
                break;
            }
            score += self
                .scores
                .get(&format!("{kmer}-{frame}"))
                .copied()
                .unwrap_or(0.0);
        }
        score
    }

    /// frame_contrast: in-frame score minus the better of the +1/+2 shifts.
    pub fn frame_contrast(&self, seq: &str, table_num: u16) -> f64 {
        let s0 = self.score_cds_via_markov(seq, table_num);
        let s1 = self.score_cds_via_markov(&seq[1.min(seq.len())..], table_num);
        let s2 = self.score_cds_via_markov(&seq[2.min(seq.len())..], table_num);
        s0 - s1.max(s2)
    }

    /// score_CDS_likelihood_all_6_frames.pl: scores for frames 0/1/2 on the
    /// forward sequence and on its reverse complement.
    pub fn six_frame_scores(&self, cds: &str, table_num: u16) -> [f64; 6] {
        // score_seq() applies uc before any frame shift or reverse complement.
        let cds = cds.to_ascii_uppercase();
        let rc = reverse_complement_v7(&cds);
        [
            self.score_cds_via_markov(&cds, table_num),
            self.score_cds_via_markov(&cds[1.min(cds.len())..], table_num),
            self.score_cds_via_markov(&cds[2.min(cds.len())..], table_num),
            self.score_cds_via_markov(&rc, table_num),
            self.score_cds_via_markov(&rc[1.min(rc.len())..], table_num),
            self.score_cds_via_markov(&rc[2.min(rc.len())..], table_num),
        ]
    }
}

/// median_training_contrast: median per-base frame contrast over training
/// ORFs with length >= 30 (None when empty).
pub fn median_training_contrast(
    model: &HexamerModel,
    training: &[&FastaRecord],
    table_num: u16,
) -> Option<f64> {
    let mut per_base: Vec<f64> = training
        .iter()
        .filter(|r| r.sequence.len() >= 30)
        .map(|r| {
            let seq = r.sequence.to_ascii_uppercase();
            model.frame_contrast(&seq, table_num) / seq.len() as f64
        })
        .collect();
    if per_base.is_empty() {
        return None;
    }
    per_base.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mid = per_base.len() / 2;
    Some(if per_base.len() % 2 == 1 {
        per_base[mid]
    } else {
        (per_base[mid - 1] + per_base[mid]) / 2.0
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;
    use tdrs_v7_core::fasta::FastaReader;

    fn rec(accession: &str, sequence: &str) -> FastaRecord {
        FastaRecord {
            accession: accession.to_string(),
            header: accession.to_string(),
            sequence: sequence.to_string(),
        }
    }

    fn refs(records: &[FastaRecord]) -> Vec<&FastaRecord> {
        records.iter().collect()
    }

    fn ids<'a>(records: &[&'a FastaRecord]) -> Vec<&'a str> {
        records.iter().map(|r| r.accession.as_str()).collect()
    }

    fn fasta_records(text: &str) -> Vec<FastaRecord> {
        FastaReader::new(Cursor::new(text)).collect()
    }

    fn mane_background() -> HashMap<u8, f64> {
        HashMap::from([(b'A', 0.281), (b'C', 0.219), (b'G', 0.219), (b'T', 0.281)])
    }

    fn unit_model() -> HexamerModel {
        let mut scores = HashMap::new();
        for len in 1..=MARKOV_ORDER + 1 {
            for mut code in 0..4usize.pow(len as u32) {
                let mut kmer = vec![b'A'; len];
                for base in kmer.iter_mut().rev() {
                    *base = b"ACGT"[code % 4];
                    code /= 4;
                }
                let kmer = String::from_utf8(kmer).unwrap();
                for frame in 0..3 {
                    scores.insert(format!("{kmer}-{frame}"), 1.0);
                }
            }
        }
        HexamerModel { scores }
    }

    fn assert_text_matches(actual: &str, expected: &str) {
        assert_eq!(
            actual.lines().count(),
            expected.lines().count(),
            "line count"
        );
        for (index, (a, e)) in actual.lines().zip(expected.lines()).enumerate() {
            assert_eq!(a, e, "line {}", index + 1);
        }
        assert_eq!(actual, expected, "final newline / byte representation");
    }

    #[test]
    fn top_longest_reverses_ties_filters_before_count_and_returns_available() {
        let records = vec![
            rec("first", "AAAAAA"),
            rec("second", "CCCCCC"),
            rec("third", "AAA"),
            rec("too_long", "AAAAAAAAA"),
        ];
        let records = refs(&records);
        assert_eq!(ids(&top_longest(&records, 2, Some(6))), ["second", "first"]);
        let all = ["too_long", "second", "first", "third"];
        assert_eq!(ids(&top_longest(&records, 20, None)), all);
        assert_eq!(ids(&top_longest(&records, 20, Some(0))), all);
    }

    #[test]
    #[should_panic(expected = "num_longest must be greater than zero")]
    fn top_longest_rejects_zero() {
        let record = rec("one", "AAA");
        let records = [&record];
        let _ = top_longest(&records, 0, None);
    }

    #[test]
    fn wmer_filters_duplicates_and_low_complexity_in_reverse_tie_order() {
        let sequence = "ATGGCTGACTTTGCCAAGGTTTGGTCAAC"; // MADFAKVWSN
        let records = vec![rec("first", sequence), rec("second", sequence)];
        let records = refs(&records);
        assert_eq!(ids(&exclude_similar_proteins(&records, 1)), ["second"]);

        let low_complexity = rec("low", &"AAA".repeat(30));
        let low_complexity = [&low_complexity];
        assert!(exclude_similar_proteins(&low_complexity, 1).is_empty());
        assert_eq!(perl_round_2(29.9949), 29.99);
        assert_eq!(perl_round_2(29.9951), 30.00);
        assert_eq!(perl_round_2(80.0049), 80.00);
        assert_eq!(perl_round_2(80.0051), 80.01);
    }

    #[test]
    #[should_panic(expected = "empty protein")]
    fn wmer_empty_protein_is_an_error_like_perl_division_by_zero() {
        let record = rec("empty", "");
        let records = [&record];
        let _ = exclude_similar_proteins(&records, 1);
    }

    #[test]
    fn perl_nv_format_uses_general_15_digit_representation() {
        assert_eq!(format_perl_nv(std::f64::consts::LN_2), "0.693147180559945");
        assert_eq!(format_perl_nv(0.003482611237154868), "0.00348261123715487");
        assert_eq!(format_perl_nv(1e20), "1e+20");
        assert_eq!(format_perl_nv(1e-5), "1e-05");
        assert_eq!(format_perl_nv(1.2300000000000002), "1.23");
        assert_eq!(format_perl_nv(-0.0), "0");
    }

    #[test]
    fn six_frames_uppercase_shift_after_reverse_complement_and_ignore_strand() {
        let mut model = unit_model();
        model.scores.insert("A-0".to_string(), 2.5);
        model.scores.insert("G-0".to_string(), 4.0);
        let expected = [10.5, 8.0, 10.0, 9.0, 9.5, 7.0];
        assert_eq!(model.six_frame_scores("ACGTACGTA", 1), expected);
        assert_eq!(model.six_frame_scores("acgtacgta", 1), expected);
        // score_1-max(score_2,score_3), never the reverse-complement frames.
        assert_eq!(model.frame_contrast("ACGTACGTA", 1), 0.5);
    }

    #[test]
    fn scoring_handles_terminal_stop_short_sequences_and_missing_tokens() {
        let model = unit_model();
        assert_eq!(
            model.six_frame_scores("ATGAAATAA", 1),
            [6.0, 8.0, 7.0, 9.0, 8.0, 7.0]
        );
        assert_eq!(model.score_cds_via_markov("AAAAA", 1), 0.0);
        let empty = HexamerModel {
            scores: HashMap::new(),
        };
        assert_eq!(empty.score_cds_via_markov("AAAAAA", 1), 0.0);
    }

    #[test]
    fn score_row_has_nine_columns_original_length_and_two_decimals() {
        let scores = [
            1289.302493856426,
            583.305130545113,
            588.458911862670,
            622.598997302450,
            687.032663812213,
            513.974948475086,
        ];
        let row = format_cds_score_row("NM_000014.6.p1", 4425, &scores);
        assert_eq!(
            row,
            "NM_000014.6.p1\t5\t4425\t1289.30\t583.31\t588.46\t622.60\t687.03\t513.97\n"
        );
        assert_eq!(CDS_SCORES_HEADER.split('\t').count(), 9);
        assert_eq!(row.trim_end().split('\t').count(), 9);
    }

    #[test]
    fn insufficient_training_is_empty_not_fabricated_and_median_is_optional() {
        let empty: Vec<&FastaRecord> = Vec::new();
        let (model, text) = HexamerModel::train(&empty, 1, &mane_background());
        assert!(model.scores.is_empty());
        assert_eq!(
            text,
            "#framed_kmer\tkmer_count\tkminus1_prefix_count\tloglikelihood\n"
        );
        assert_eq!(median_training_contrast(&model, &empty, 1), None);

        let model = unit_model();
        let records = vec![
            rec("thirty", &"A".repeat(30)),
            rec("thirty_six", &"C".repeat(36)),
            rec("short", &"G".repeat(29)),
        ];
        let records = refs(&records);
        let expected = (1.0 / 30.0 + 1.0 / 36.0) / 2.0;
        assert_eq!(
            median_training_contrast(&model, &records, 1),
            Some(expected)
        );
        assert_eq!(
            median_training_contrast(&model, &records[..1], 1),
            Some(1.0 / 30.0)
        );
        assert_eq!(median_training_contrast(&model, &records[2..], 1), None);
    }

    #[test]
    #[should_panic(expected = "no background probability")]
    fn zero_background_ratio_is_rejected() {
        let record = rec("one", "AAAAAA");
        let training = [&record];
        let background = HashMap::from([(b'A', 0.0), (b'C', 0.25), (b'G', 0.25), (b'T', 0.25)]);
        let _ = HexamerModel::train(&training, 1, &background);
    }

    #[test]
    fn mane_training_selection_matches_all_three_golden_orders() {
        let cds = fasta_records(include_str!(
            "../../../oracle/MANE/run1/MANE_test_rna.fna.transdecoder_dir/longest_orfs.cds"
        ));
        let golden_big = fasta_records(include_str!("../../../oracle/MANE/run1/MANE_test_rna.fna.transdecoder_dir/longest_orfs.cds.top_longest_5000"));
        let golden_nr = fasta_records(include_str!("../../../oracle/MANE/run1/MANE_test_rna.fna.transdecoder_dir/longest_orfs.cds.top_longest_5000.nr"));
        let golden_train = fasta_records(include_str!("../../../oracle/MANE/run1/MANE_test_rna.fna.transdecoder_dir/longest_orfs.cds.top_500_longest"));
        let cds = refs(&cds);
        let golden_big = refs(&golden_big);
        let golden_nr = refs(&golden_nr);
        let golden_train = refs(&golden_train);

        let top_big = top_longest(&cds, 5000, Some(5000));
        assert_eq!(top_big.len(), 18);
        assert_eq!(ids(&top_big), ids(&golden_big));
        let nr = exclude_similar_proteins(&top_big, 1);
        assert_eq!(nr.len(), 18);
        assert_eq!(ids(&nr), ids(&golden_nr));
        let training = top_longest(&nr, 500, None);
        assert_eq!(training.len(), 18);
        assert_eq!(ids(&training), ids(&golden_train));
    }

    #[test]
    fn mane_hexamer_and_all_18_score_rows_match_oracle_bytes() {
        let training = fasta_records(include_str!("../../../oracle/MANE/run1/MANE_test_rna.fna.transdecoder_dir/longest_orfs.cds.top_500_longest"));
        let training = refs(&training);
        let (model, hexamer_text) = HexamerModel::train(&training, 1, &mane_background());
        let oracle_hexamer = include_str!(
            "../../../oracle/MANE/run1/MANE_test_rna.fna.transdecoder_dir/hexamer.scores"
        );
        assert_eq!(model.scores.len(), 9053);
        assert_text_matches(&hexamer_text, oracle_hexamer);
        let reparsed = HexamerModel::parse(oracle_hexamer);
        assert_eq!(model.scores, reparsed.scores);

        let cds = fasta_records(include_str!(
            "../../../oracle/MANE/run1/MANE_test_rna.fna.transdecoder_dir/longest_orfs.cds"
        ));
        let mut score_text = format!("{CDS_SCORES_HEADER}\n");
        for record in &cds {
            let scores = model.six_frame_scores(&record.sequence, 1);
            score_text.push_str(&format_cds_score_row(
                &record.accession,
                record.sequence.len(),
                &scores,
            ));
        }
        assert_eq!(cds.len(), 18);
        assert_text_matches(&score_text, include_str!("../../../oracle/MANE/run1/MANE_test_rna.fna.transdecoder_dir/longest_orfs.cds.scores"));
    }
}
