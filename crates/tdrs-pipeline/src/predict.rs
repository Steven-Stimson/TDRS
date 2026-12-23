//! TransDecoder.Predict stage (no-homology path): training set, hexamer,
//! six-frame scores, decoy q-values, selection, Kozak/start refinement and
//! final pep/cds/gff3/bed outputs.

use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use tdrs_model::preset::{genetic_code_signature, Preset};
use tdrs_model::{exclude_similar_proteins, median_training_contrast, top_longest, HexamerModel};
use tdrs_v7_core::fasta::{read_fasta_with_preheader_flag, FastaRecord};
use tdrs_v7_core::reverse_complement_v7;

use crate::gene_model::{parse_gff3, protein_fasta_record, GeneModel};

pub struct PredictOptions {
    pub transcripts_file: String,
    pub output_dir: String,
    pub top_orfs_train: usize,
    pub max_prot_length_for_training: usize,
    pub genetic_code: String,
    pub retain_long_orfs_mode: String,
    pub retain_long_orfs_length: i64,
    pub max_qvalue: f64,
    pub decoy_shuffles: u32,
    pub decoy_seed: u32,
    pub start_contrast_alpha: f64,
    pub start_kozak_weight: f64,
    pub no_refine_starts: bool,
    pub retain_multiple_orfs: bool,
    pub preset: Option<String>,
    pub retain_pfam_hits: Option<String>,
    pub retain_blastp_hits: Option<String>,
}

fn fasta_format(rec: &FastaRecord) -> String {
    let mut out = format!(">{}\n", rec.header);
    for chunk in rec.sequence.as_bytes().chunks(60) {
        out.push_str(std::str::from_utf8(chunk).unwrap());
        out.push('\n');
    }
    // Sequence.get_FASTA_format applies s/(\S{60})/$1\n/g and then appends
    // another newline. Exact 60-nt multiples (and an empty sequence) therefore
    // retain one additional blank line that a conventional FASTA writer drops.
    if rec.sequence.len() % 60 == 0 {
        out.push('\n');
    }
    out
}

/// dynamic GC -> min length auto accept (0.999 quantile table).
fn dynamic_retain_long_orf_length(base_freqs_text: &str) -> Result<i64, String> {
    const GC_TABLE: [(i64, i64); 12] = [
        (25, 519),
        (30, 552),
        (35, 573),
        (40, 615),
        (45, 663),
        (50, 726),
        (55, 804),
        (60, 927),
        (65, 1083),
        (70, 1347),
        (75, 1746),
        (80, 2436),
    ];
    let mut gc_count = 0i64;
    let mut total = 0i64;
    for line in base_freqs_text.lines() {
        let mut parts = line.split('\t');
        let base = parts.next().unwrap_or("");
        let count: i64 = parts.next().and_then(|c| c.parse().ok()).unwrap_or(0);
        total += count;
        if base == "C" || base == "G" {
            gc_count += count;
        }
    }
    let pct_gc = if total > 0 {
        100.0 * gc_count as f64 / total as f64
    } else {
        -1.0
    };
    eprintln!("PCT_GC: {pct_gc}");
    if pct_gc <= 0.0 {
        return Err(format!("Error, didn't parse percent C from base_freqs.dat"));
    }
    for (gc, min_len) in GC_TABLE {
        if pct_gc <= gc as f64 {
            return Ok(min_len);
        }
    }
    Ok(1000000)
}

fn read_text(path: &Path) -> Result<String, String> {
    std::fs::read_to_string(path).map_err(|e| format!("cannot read {}: {e}", path.display()))
}

fn write_text(path: &Path, text: &str) -> Result<(), String> {
    std::fs::write(path, text).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

fn format_fasta_records(records: &[&FastaRecord]) -> String {
    records.iter().map(|rec| fasta_format(rec)).collect()
}

fn run_checkpoint<F>(dir: &Path, name: &str, action: F) -> Result<(), String>
where
    F: FnOnce() -> Result<(), String>,
{
    let marker = dir.join(name);
    if marker.exists() {
        eprintln!(
            "-- Skipping Predict stage, checkpoint [{}] exists.",
            marker.display()
        );
        return Ok(());
    }
    action()?;
    std::fs::write(&marker, "")
        .map_err(|e| format!("Error creating checkpoint file {}: {e}", marker.display()))
}

fn absolute_dir(path: &str) -> Result<PathBuf, String> {
    let path = PathBuf::from(path);
    if path.is_absolute() {
        Ok(path)
    } else {
        std::env::current_dir()
            .map(|cwd| cwd.join(path))
            .map_err(|e| format!("cannot determine current directory: {e}"))
    }
}

/// Predict:288-296: decompress .gz to a local basename only when that file
/// is absent or empty, then use the uncompressed name for all downstream paths.
fn prepare_transcripts(input: &str) -> Result<String, String> {
    if !input.ends_with(".gz") {
        return Ok(input.to_string());
    }
    let mut uncompressed = crate::basename(input);
    uncompressed.truncate(uncompressed.len() - 3);
    let nonempty = std::fs::metadata(&uncompressed)
        .map(|m| m.len() > 0)
        .unwrap_or(false);
    if !nonempty {
        let data = std::fs::read(input).map_err(|e| format!("cannot read {input}: {e}"))?;
        let mut decoder = flate2::read::GzDecoder::new(&data[..]);
        let mut out = std::fs::File::create(&uncompressed)
            .map_err(|e| format!("cannot create {uncompressed}: {e}"))?;
        std::io::copy(&mut decoder, &mut out)
            .map_err(|e| format!("cannot decompress {input}: {e}"))?;
    }
    Ok(uncompressed)
}

fn final_output_path(prefix: &Path, extension: &str) -> PathBuf {
    // Do not use PathBuf::with_extension: ".transdecoder" is part of the
    // required basename, not a replaceable extension (Predict:459-481).
    PathBuf::from(format!("{}.{}", prefix.display(), extension))
}

fn score_cds_record(rec: &FastaRecord, hexamer: &HexamerModel, table: u16) -> String {
    let cds = rec.sequence.to_ascii_uppercase();
    let scores = hexamer.six_frame_scores(&cds, table);
    format!(
        "{}\t5\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\n",
        rec.accession,
        cds.len(),
        scores[0],
        scores[1],
        scores[2],
        scores[3],
        scores[4],
        scores[5]
    )
}

fn score_cds_records(records: &[&FastaRecord], hexamer: &HexamerModel, table: u16) -> String {
    let mut text = String::from(
        "#acc\tMarkov_order\tseq_length\tscore_1\tscore_2\tscore_3\tscore_4\tscore_5\tscore_6\n",
    );
    for rec in records {
        text.push_str(&score_cds_record(rec, hexamer, table));
    }
    text
}

fn score_cds_records_with_threads(
    records: &[&FastaRecord],
    hexamer: &HexamerModel,
    table: u16,
    threads: usize,
) -> Result<String, String> {
    if threads == 0 {
        return Err("Error, threads must be greater than zero".to_string());
    }
    if threads == 1 {
        return Ok(score_cds_records(records, hexamer, table));
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| format!("Error, cannot create {threads}-thread scoring pool: {e}"))?;
    // Indexed parallel collection preserves the original CDS order. Formatting
    // and all file writes remain outside the worker pool.
    let rows: Vec<String> = pool.install(|| {
        records
            .par_iter()
            .map(|rec| score_cds_record(rec, hexamer, table))
            .collect()
    });
    let mut text = String::from(
        "#acc\tMarkov_order\tseq_length\tscore_1\tscore_2\tscore_3\tscore_4\tscore_5\tscore_6\n",
    );
    for row in rows {
        text.push_str(&row);
    }
    Ok(text)
}

/// Read the exact two-decimal values used by both downstream Perl consumers.
fn parse_scores(text: &str) -> Result<HashMap<String, [f64; 6]>, String> {
    const HEADER: [&str; 9] = [
        "#acc",
        "Markov_order",
        "seq_length",
        "score_1",
        "score_2",
        "score_3",
        "score_4",
        "score_5",
        "score_6",
    ];
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| "Error, empty CDS scores file".to_string())?;
    if header.split('\t').collect::<Vec<_>>() != HEADER {
        return Err("Error, CDS scores header must contain the frozen nine columns".to_string());
    }
    let mut out = HashMap::new();
    for (line_index, line) in lines.enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() != 9 {
            return Err(format!(
                "Error, CDS scores data row {} has {} columns instead of 9",
                line_index + 2,
                cols.len()
            ));
        }
        cols[1]
            .parse::<u64>()
            .map_err(|e| format!("Error, invalid Markov_order: {e}"))?;
        cols[2]
            .parse::<u64>()
            .map_err(|e| format!("Error, invalid seq_length: {e}"))?;
        let mut scores = [0.0; 6];
        for (i, col) in cols[3..9].iter().enumerate() {
            let value = col
                .parse::<f64>()
                .map_err(|e| format!("Error, invalid score for {}: {e}", cols[0]))?;
            if !value.is_finite() {
                return Err(format!("Error, non-finite score for {}", cols[0]));
            }
            scores[i] = value;
        }
        out.insert(cols[0].to_string(), scores);
    }
    Ok(out)
}

/// selector preserves score_1's original text in Name, independently of the
/// numeric values used for eligibility and ranking.
fn parse_score1_text(text: &str) -> HashMap<String, String> {
    text.lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .filter_map(|line| {
            let mut cols = line.split('\t');
            let orf = cols.next()?;
            let score = cols.nth(2)?;
            Some((orf.to_string(), score.to_string()))
        })
        .collect()
}

fn parse_qvalues(text: &str) -> Result<HashMap<String, f64>, String> {
    let mut out = HashMap::new();
    for (line_index, line) in text.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() != 4 {
            return Err(format!(
                "Error, q-value row {} has {} columns instead of 4",
                line_index + 1,
                cols.len()
            ));
        }
        let q = cols[3]
            .parse::<f64>()
            .map_err(|e| format!("Error, invalid q-value for {}: {e}", cols[0]))?;
        if !q.is_finite() {
            return Err(format!("Error, non-finite q-value for {}", cols[0]));
        }
        out.insert(cols[0].to_string(), q);
    }
    Ok(out)
}

/// decoy_qvalues.pl:71-88. Preset mode writes q=0/1 only for eligible
/// targets, then exits before any decoy generation or LongOrfs invocation.
fn preset_qvalues_text(
    transcripts: &[FastaRecord],
    cds_records: &[FastaRecord],
    cds_scores: &HashMap<String, [f64; 6]>,
    preset: &Preset,
    max_qvalue: f64,
) -> Result<String, String> {
    let tx_len: HashMap<&str, usize> = transcripts
        .iter()
        .map(|record| (record.accession.as_str(), record.sequence.len()))
        .collect();
    let mut targets: BTreeMap<String, (String, f64)> = BTreeMap::new();
    for record in cds_records {
        let Some(scores) = cds_scores.get(&record.accession) else {
            continue;
        };
        let contrast = scores[0] - scores[1].max(scores[2]);
        if scores[0] > 0.0 && contrast > 0.0 {
            let (orf_type, transcript_acc) = crate::decoy_stage::parse_cds_header(&record.header);
            let codons = (record.sequence.len() / 3) as i64;
            let len = tx_len.get(transcript_acc.as_str()).copied().unwrap_or(0) as i64;
            targets.insert(
                record.accession.clone(),
                (
                    tdrs_decoy::prng::stratum(codons, len, orf_type == "complete"),
                    contrast,
                ),
            );
        }
    }

    let level = preset.level(max_qvalue);
    let mut out = String::from("#orf_id\tstratum\tcontrast\tq\n");
    let mut n_pass = 0usize;
    for (orf_id, (stratum, contrast)) in &targets {
        let threshold = preset.threshold(stratum, max_qvalue)?;
        let q = if *contrast >= threshold { 0 } else { 1 };
        if q == 0 {
            n_pass += 1;
        }
        writeln!(out, "{orf_id}\t{stratum}\t{contrast:.2}\t{q}").unwrap();
    }
    eprintln!(
        "-preset thresholds at q {} (stored level {}): {} of {} eligible candidates pass",
        tdrs_decoy::prng::format_g5(max_qvalue),
        tdrs_decoy::prng::format_g5(level),
        n_pass,
        targets.len()
    );
    Ok(out)
}

/// Reload a Kozak model from a generated workdir file or directly from a
/// preset asset. Missing/empty paths mean frame-contrast-only refinement.
fn load_kozak_model(path: &Path) -> Result<Option<tdrs_decoy::KozakModel>, String> {
    if !path.metadata().map(|m| m.len() > 0).unwrap_or(false) {
        return Ok(None);
    }
    let text = read_text(&path)?;
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| format!("Error, empty Kozak model: {}", path.display()))?;
    let num_starts = header
        .split("; ")
        .nth(1)
        .and_then(|s| s.split_whitespace().next())
        .and_then(|s| s.parse::<usize>().ok())
        .unwrap_or(0);
    let labels = tdrs_decoy::position_labels();
    let mut log_odds: tdrs_decoy::LogOdds = std::array::from_fn(|_| HashMap::new());
    for (index, label) in labels.iter().enumerate() {
        let line = lines
            .next()
            .ok_or_else(|| format!("Error, truncated Kozak model {} at {label}", path.display()))?;
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() != 5 || cols[0] != label {
            return Err(format!("Error, invalid Kozak model row for {label}"));
        }
        for (base_index, base) in tdrs_decoy::BASES.iter().enumerate() {
            let value = cols[base_index + 1]
                .parse::<f64>()
                .map_err(|e| format!("Error, invalid Kozak score at {label}: {e}"))?;
            log_odds[index].insert(*base, value);
        }
    }
    Ok(Some(tdrs_decoy::KozakModel {
        log_odds,
        num_starts,
    }))
}

/// Digest::MD5::md5_hex for Predict's checkpoint input string. Kept local to
/// avoid adding a dependency or changing the frozen Cargo manifests.
fn md5_hex(input: &str) -> String {
    const S: [u32; 64] = [
        7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 5, 9, 14, 20, 5, 9, 14, 20, 5,
        9, 14, 20, 5, 9, 14, 20, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 6, 10,
        15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21,
    ];
    const K: [u32; 64] = [
        0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613,
        0xfd469501, 0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193,
        0xa679438e, 0x49b40821, 0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d,
        0x02441453, 0xd8a1e681, 0xe7d3fbc8, 0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed,
        0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a, 0xfffa3942, 0x8771f681, 0x6d9d6122,
        0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70, 0x289b7ec6, 0xeaa127fa,
        0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665, 0xf4292244,
        0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
        0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb,
        0xeb86d391,
    ];
    let mut message = input.as_bytes().to_vec();
    let bit_len = (message.len() as u64).wrapping_mul(8);
    message.push(0x80);
    while message.len() % 64 != 56 {
        message.push(0);
    }
    message.extend_from_slice(&bit_len.to_le_bytes());
    let (mut a0, mut b0, mut c0, mut d0) =
        (0x67452301u32, 0xefcdab89u32, 0x98badcfeu32, 0x10325476u32);
    for chunk in message.chunks_exact(64) {
        let mut words = [0u32; 16];
        for (i, word) in words.iter_mut().enumerate() {
            *word = u32::from_le_bytes(chunk[i * 4..i * 4 + 4].try_into().unwrap());
        }
        let (mut a, mut b, mut c, mut d) = (a0, b0, c0, d0);
        for i in 0..64 {
            let (f, g) = if i < 16 {
                ((b & c) | (!b & d), i)
            } else if i < 32 {
                ((d & b) | (!d & c), (5 * i + 1) % 16)
            } else if i < 48 {
                (b ^ c ^ d, (3 * i + 5) % 16)
            } else {
                (c ^ (b | !d), (7 * i) % 16)
            };
            let mixed = a.wrapping_add(f).wrapping_add(K[i]).wrapping_add(words[g]);
            a = d;
            d = c;
            c = b;
            b = b.wrapping_add(mixed.rotate_left(S[i]));
        }
        a0 = a0.wrapping_add(a);
        b0 = b0.wrapping_add(b);
        c0 = c0.wrapping_add(c);
        d0 = d0.wrapping_add(d);
    }
    let mut digest = String::with_capacity(32);
    for word in [a0, b0, c0, d0] {
        for byte in word.to_le_bytes() {
            write!(digest, "{byte:02x}").unwrap();
        }
    }
    digest
}

pub fn run_predict(opts: &PredictOptions) -> Result<(), String> {
    run_predict_with_threads(opts, 1)
}

pub fn run_predict_with_threads(opts: &PredictOptions, threads: usize) -> Result<(), String> {
    if threads == 0 {
        return Err("Error, threads must be greater than zero".to_string());
    }

    // Predict:270-282 resolves the preset before code_signature validates
    // either genetic code. Preserve that error precedence for bad inputs.
    let preset = match opts.preset.as_deref() {
        Some(name_or_dir) => {
            let preset = Preset::load(name_or_dir)?;
            let preset_signature = genetic_code_signature(&preset.meta.genetic_code)?;
            let cli_signature = genetic_code_signature(&opts.genetic_code)?;
            if preset_signature != cli_signature {
                return Err(format!(
                    "Error, preset {} was built with genetic code {}, not -G {}",
                    preset.meta.name, preset.meta.genetic_code, opts.genetic_code
                ));
            }
            eprintln!(
                "-preset {} ({}; GC {}%): coding model, training ORFs, start model and ORF thresholds from the preset",
                preset.meta.name,
                preset.meta.source,
                preset.meta.gc_pct.map(|v| v.to_string()).unwrap_or_default()
            );
            Some(preset)
        }
        None => None,
    };
    let table = tdrs_v7_core::validate_genetic_code_cli(&opts.genetic_code)?;
    let transcripts_file = prepare_transcripts(&opts.transcripts_file)?;
    let output_dir = absolute_dir(&opts.output_dir)?;
    let workdir = output_dir.join(format!(
        "{}.transdecoder_dir",
        crate::basename(&transcripts_file)
    ));
    if !workdir.is_dir() {
        return Err(format!(
            "Error, cannot find directory: {},  be sure to first run TransDecoder.LongOrfs before TransDecoder.Predict\n",
            workdir.display()
        ));
    }
    let checkpoints_dir = workdir.join("__checkpoints_TDpredict");
    std::fs::create_dir_all(&checkpoints_dir)
        .map_err(|e| format!("cannot create {}: {e}", checkpoints_dir.display()))?;

    let (records, skipped_preheader) = read_fasta_with_preheader_flag(&transcripts_file)
        .map_err(|e| format!("cannot read transcripts {transcripts_file}: {e}"))?;
    if skipped_preheader {
        eprintln!("Warning: skipping text before the first '>' header line in the FASTA file");
    }
    let seqs: HashMap<&str, &str> = records
        .iter()
        .map(|r| (r.accession.as_str(), r.sequence.as_str()))
        .collect();
    if preset.is_none() && records.len() < 1000 {
        eprintln!("\n-WARNING: only {} input transcripts: coding and start models learned from fewer than 1000 transcripts are unreliable, and noncoding sequences then often receive ORF calls. Consider --preset (bundled: apicomplexan, ciliate, fungus, green_alga, insect, mammal, plant) or a preset built from a related species' transcriptome.\n", records.len());
    }

    let cds_path = workdir.join("longest_orfs.cds");
    let cds_records = crate::read_fasta_records(&cds_path)?;
    let cds_refs: Vec<&FastaRecord> = cds_records.iter().collect();

    // Predict:318-378. Preset assets are copied directly on every invocation;
    // the non-preset top/NR/train checkpoints are otherwise unchanged.
    let red_num = opts.top_orfs_train * 10;
    let top_big_path = workdir.join(format!("longest_orfs.cds.top_longest_{red_num}"));
    let nr_path = workdir.join(format!("longest_orfs.cds.top_longest_{red_num}.nr"));
    let top_cds_path = workdir.join(format!(
        "longest_orfs.cds.top_{}_longest",
        opts.top_orfs_train
    ));
    let hexamer_path = workdir.join("hexamer.scores");
    if let Some(preset) = preset.as_ref() {
        preset.copy_training_orfs(&top_cds_path)?;
        preset.copy_hexamer_scores(&hexamer_path)?;
    } else {
        run_checkpoint(&checkpoints_dir, "get_longest_orfs.ok", || {
            let top_big = top_longest(&cds_refs, red_num, Some(opts.max_prot_length_for_training));
            write_text(&top_big_path, &format_fasta_records(&top_big))
        })?;
        run_checkpoint(&checkpoints_dir, "nr.ok", || {
            let top_big_records = crate::read_fasta_records(&top_big_path)?;
            let top_big: Vec<&FastaRecord> = top_big_records.iter().collect();
            let nr = exclude_similar_proteins(&top_big, table);
            eprintln!(
                "\n\t-redundancy-minimized set includes {} / {} = {:.2}%",
                nr.len(),
                top_big.len(),
                nr.len() as f64 / top_big.len().max(1) as f64 * 100.0
            );
            write_text(&nr_path, &format_fasta_records(&nr))
        })?;
        run_checkpoint(&checkpoints_dir, "top_train_select.ok", || {
            let nr_records = crate::read_fasta_records(&nr_path)?;
            let nr: Vec<&FastaRecord> = nr_records.iter().collect();
            let top_train = top_longest(&nr, opts.top_orfs_train, None);
            write_text(&top_cds_path, &format_fasta_records(&top_train))
        })?;
    }
    let top_train_records = crate::read_fasta_records(&top_cds_path)?;
    let top_train: Vec<&FastaRecord> = top_train_records.iter().collect();

    // Predict:350-364. Dynamic preset uses its own auto-accept and neither
    // reads base_freqs nor trains a new model. Strict mode remains explicit.
    let base_freqs_path = workdir.join("base_freqs.dat");
    let base_freqs_text = if preset.is_none() {
        Some(read_text(&base_freqs_path)?)
    } else {
        None
    };
    let retain_min_length = if opts.retain_long_orfs_mode == "dynamic" {
        if let Some(preset) = preset.as_ref() {
            let length = preset.auto_accept_nt();
            eprintln!("-preset long-ORF auto-accept: {length} nt");
            length
        } else if tdrs_v7_core::stop_codons_t(table).join(",") == "TAA,TAG,TGA" {
            dynamic_retain_long_orf_length(base_freqs_text.as_deref().unwrap())?
        } else {
            eprintln!(
                "-genetic code stop codons differ from TAA/TAG/TGA: no length-based ORF retention"
            );
            1000000000
        }
    } else {
        opts.retain_long_orfs_length
    };

    if preset.is_none() {
        run_checkpoint(&checkpoints_dir, "hexamer_scores.ok", || {
            let mut background: HashMap<u8, f64> = HashMap::new();
            for line in base_freqs_text.as_deref().unwrap().lines() {
                let mut p = line.split('\t');
                if let (Some(b), Some(_c), Some(r)) = (p.next(), p.next(), p.next()) {
                    let base = b.as_bytes().first().copied().ok_or_else(|| {
                        format!("Error, empty base in {}", base_freqs_path.display())
                    })?;
                    let ratio = r.parse::<f64>().map_err(|e| {
                        format!(
                            "Error, invalid base ratio in {}: {e}",
                            base_freqs_path.display()
                        )
                    })?;
                    background.insert(base, ratio);
                }
            }
            let (_, hexamer_text) = HexamerModel::train(&top_train, table, &background);
            write_text(&hexamer_path, &hexamer_text)
        })?;
    }
    // Parsing the persisted model is required on checkpoint resume and also
    // ensures scoring and refinement use precisely the model that was written.
    let hexamer = HexamerModel::parse(&read_text(&hexamer_path)?);

    let scores_path = workdir.join("longest_orfs.cds.scores");
    run_checkpoint(&checkpoints_dir, "score_cdss.ok", || {
        let scores = score_cds_records_with_threads(&cds_refs, &hexamer, table, threads)?;
        write_text(&scores_path, &scores)
    })?;
    let scores_text = read_text(&scores_path)?;
    let cds_scores = parse_scores(&scores_text)?;
    let score1_text = parse_score1_text(&scores_text);

    // Predict:384-395. Checkpoints incorporate parameter paths, not file
    // contents, in transcripts/decoys/preset/Pfam/BLAST order.
    let preset_dir = preset
        .as_ref()
        .map(|p| p.dir.to_string_lossy().into_owned())
        .unwrap_or_default();
    let mut checkpoint_inputs = vec![
        transcripts_file.clone(),
        format!(
            "decoys:{}:{}:{}",
            opts.decoy_seed, opts.decoy_shuffles, opts.max_qvalue
        ),
        format!("preset:{preset_dir}"),
    ];
    if let Some(path) = opts.retain_pfam_hits.as_ref() {
        checkpoint_inputs.push(path.clone());
    }
    if let Some(path) = opts.retain_blastp_hits.as_ref() {
        checkpoint_inputs.push(path.clone());
    }
    let checkpoint_input = checkpoint_inputs.join("^");
    let checkpoint_hash = md5_hex(&checkpoint_input);

    let qvalues_path = if preset.is_some() {
        workdir.join("preset_qvalues.tsv")
    } else {
        workdir.join("decoy_qvalues.tsv")
    };
    let qvalues_checkpoint = if preset.is_some() {
        format!("preset_qvalues.{checkpoint_hash}.ok")
    } else {
        format!(
            "decoy_qvalues.{}.{}.ok",
            opts.decoy_seed, opts.decoy_shuffles
        )
    };
    run_checkpoint(&checkpoints_dir, &qvalues_checkpoint, || {
        if let Some(preset) = preset.as_ref() {
            let qvalues_text =
                preset_qvalues_text(&records, &cds_records, &cds_scores, preset, opts.max_qvalue)?;
            write_text(&qvalues_path, &qvalues_text)
        } else {
            let qvalues_text = crate::decoy_stage::compute_decoy_qvalues_with_threads(
                &records,
                &workdir,
                &cds_scores,
                &hexamer,
                table,
                opts.decoy_shuffles,
                opts.decoy_seed,
                threads,
            )?;
            write_text(&qvalues_path, &qvalues_text)
        }
    })?;
    let qvalues = parse_qvalues(&read_text(&qvalues_path)?)?;

    let best_path = workdir.join("longest_orfs.cds.best_candidates.gff3");
    let select_checkpoint = format!("select_best_orfs.{checkpoint_hash}.ok");
    run_checkpoint(&checkpoints_dir, &select_checkpoint, || {
        let blast_hits = opts
            .retain_blastp_hits
            .as_deref()
            .map(|path| crate::homology::parse_blastp_hits(Path::new(path)))
            .transpose()?
            .unwrap_or_default();
        let pfam_hits = opts
            .retain_pfam_hits
            .as_deref()
            .map(|path| crate::homology::parse_pfam_hits(Path::new(path)))
            .transpose()?
            .unwrap_or_default();
        let models = parse_gff3(&read_text(&workdir.join("longest_orfs.gff3"))?);
        let best = select_best_orfs_with_homology_and_score_text(
            &models,
            &cds_scores,
            &score1_text,
            &qvalues,
            &blast_hits,
            &pfam_hits,
            retain_min_length,
            opts.max_qvalue,
            !opts.retain_multiple_orfs,
        )?;
        let text = best.iter().map(|m| m.to_gff3() + "\n").collect::<String>();
        write_text(&best_path, &text)
    })?;
    let best_text = read_text(&best_path)?;

    // --no_refine_starts bypasses both Kozak training and revised-starts
    // output. Otherwise each step has its own independently reusable marker.
    let final_gff_text = if opts.no_refine_starts {
        best_text
    } else {
        let kozak_model = if let Some(preset) = preset.as_ref() {
            match preset.kozak.as_deref() {
                Some(path) => load_kozak_model(path)?,
                None => None,
            }
        } else {
            let train_kozak_checkpoint = format!("train_kozak_model.{checkpoint_hash}.ok");
            run_checkpoint(&checkpoints_dir, &train_kozak_checkpoint, || {
                let num_atg_starts = count_atg_training_starts(&top_train, &seqs);
                if num_atg_starts < 50 {
                    let msg = format!("only {num_atg_starts} training ORFs start with ATG (minimum 50); start refinement will use frame contrast only");
                    eprintln!("WARNING: {msg}");
                    write_text(
                        &workdir.join("start_refinement.kozak.SKIPPED"),
                        &format!("{msg}\n"),
                    )
                } else {
                    tdrs_decoy::train_kozak_model(&top_train, &seqs, table, &workdir)?;
                    Ok(())
                }
            })?;
            load_kozak_model(&workdir.join("start_refinement.kozak.tsv"))?
        };
        let revised_path =
            workdir.join("longest_orfs.cds.best_candidates.gff3.revised_starts.gff3");
        let revise_checkpoint = format!("revise_starts.{checkpoint_hash}.ok");
        run_checkpoint(&checkpoints_dir, &revise_checkpoint, || {
            let best = parse_gff3(&best_text);
            let revised = refine_starts(
                &best,
                &seqs,
                &hexamer,
                &top_train,
                table,
                opts.start_contrast_alpha,
                opts.start_kozak_weight,
                kozak_model.as_ref(),
            )?;
            let text = revised
                .iter()
                .map(|m| m.to_gff3() + "\n")
                .collect::<String>();
            write_text(&revised_path, &text)
        })?;
        read_text(&revised_path)?
    };

    let final_prefix = output_dir.join(format!(
        "{}.transdecoder",
        crate::basename(&transcripts_file)
    ));
    let final_gff_path = final_output_path(&final_prefix, "gff3");
    let copy_checkpoint = format!("copy_to_final_outputfile.{checkpoint_hash}.ok");
    run_checkpoint(&checkpoints_dir, &copy_checkpoint, || {
        write_text(&final_gff_path, &final_gff_text)
    })?;

    let final_models = parse_gff3(&final_gff_text);
    let bed_checkpoint = format!("make_final_bed.{checkpoint_hash}.ok");
    run_checkpoint(&checkpoints_dir, &bed_checkpoint, || {
        let text = final_models.iter().map(|m| m.to_bed()).collect::<String>();
        write_text(&final_output_path(&final_prefix, "bed"), &text)
    })?;
    for (ext, seq_type, checkpoint_stem) in [
        ("pep", "prot", "make_final_pep"),
        ("cds", "CDS", "make_final_cds"),
    ] {
        let checkpoint = format!("{checkpoint_stem}.{checkpoint_hash}.ok");
        run_checkpoint(&checkpoints_dir, &checkpoint, || {
            let mut out = String::new();
            for model in &final_models {
                let seq = seqs.get(model.acc.as_str()).ok_or_else(|| {
                    format!(
                        "Error, transcript {} is absent from {transcripts_file}",
                        model.acc
                    )
                })?;
                if let Some(record) = protein_fasta_record(model, seq, seq_type, table) {
                    out.push_str(&record);
                } else {
                    eprintln!("-warning, no {seq_type} sequence for {}", model.model_id);
                }
            }
            write_text(&final_output_path(&final_prefix, ext), &out)
        })?;
    }
    eprintln!(
        "transdecoder is finished.  See output files {}.*\n",
        final_prefix.display()
    );
    Ok(())
}

/// select_best_ORFs_per_transcript.pl: filter by homology/length/q-value,
/// prioritize by homology_count, score_1, length, leftmost, plus strand.
fn select_best_orfs(
    models: &[GeneModel],
    cds_scores: &HashMap<String, [f64; 6]>,
    qvalues: &HashMap<String, f64>,
    min_length_auto_accept: i64,
    max_qvalue: f64,
    single_best: bool,
) -> Result<Vec<GeneModel>, String> {
    select_best_orfs_with_homology(
        models,
        cds_scores,
        qvalues,
        &HashMap::new(),
        &HashMap::new(),
        min_length_auto_accept,
        max_qvalue,
        single_best,
    )
}

#[allow(clippy::too_many_arguments)]
fn select_best_orfs_with_homology(
    models: &[GeneModel],
    cds_scores: &HashMap<String, [f64; 6]>,
    qvalues: &HashMap<String, f64>,
    blast_hits: &HashMap<String, Vec<String>>,
    pfam_hits: &HashMap<String, Vec<String>>,
    min_length_auto_accept: i64,
    max_qvalue: f64,
    single_best: bool,
) -> Result<Vec<GeneModel>, String> {
    let score1_text: HashMap<String, String> = cds_scores
        .iter()
        .map(|(orf, scores)| (orf.clone(), format!("{:.2}", scores[0])))
        .collect();
    select_best_orfs_with_homology_and_score_text(
        models,
        cds_scores,
        &score1_text,
        qvalues,
        blast_hits,
        pfam_hits,
        min_length_auto_accept,
        max_qvalue,
        single_best,
    )
}

#[allow(clippy::too_many_arguments)]
fn select_best_orfs_with_homology_and_score_text(
    models: &[GeneModel],
    cds_scores: &HashMap<String, [f64; 6]>,
    score1_text: &HashMap<String, String>,
    qvalues: &HashMap<String, f64>,
    blast_hits: &HashMap<String, Vec<String>>,
    pfam_hits: &HashMap<String, Vec<String>>,
    min_length_auto_accept: i64,
    max_qvalue: f64,
    single_best: bool,
) -> Result<Vec<GeneModel>, String> {
    let mut by_acc: BTreeMap<&str, Vec<&GeneModel>> = BTreeMap::new();
    for m in models {
        by_acc.entry(&m.acc).or_default().push(m);
    }
    let mut out = Vec::new();
    for (_acc, group) in by_acc {
        let mut entries: Vec<(GeneModel, u8)> = Vec::new();
        for m in group {
            // Homology bypasses thresholds, not the mandatory scores lookup.
            let scores = cds_scores
                .get(&m.model_id)
                .ok_or_else(|| format!("Error, missing a score entry for: {}", m.model_id))?;
            let contrast = scores[0] - scores[1].max(scores[2]);
            let q = qvalues.get(&m.model_id).copied().unwrap_or(1.0);
            let has_blast = blast_hits
                .get(&m.model_id)
                .map(|hits| !hits.is_empty())
                .unwrap_or(false);
            let has_pfam = pfam_hits
                .get(&m.model_id)
                .map(|hits| !hits.is_empty())
                .unwrap_or(false);
            let homology_count = u8::from(has_blast) + u8::from(has_pfam);
            let accepted = homology_count > 0
                || m.cds_len() >= min_length_auto_accept
                || (scores[0] > 0.0 && contrast > 0.0 && q <= max_qvalue);
            if !accepted {
                continue;
            }
            entries.push((m.clone(), homology_count));
        }
        entries.sort_by(|(a, homology_a), (b, homology_b)| {
            let sa = cds_scores[&a.model_id];
            let sb = cds_scores[&b.model_id];
            homology_b
                .cmp(homology_a)
                .then_with(|| sb[0].partial_cmp(&sa[0]).unwrap())
                .then_with(|| b.cds_len().cmp(&a.cds_len()))
                .then_with(|| a.sorted_span().0.cmp(&b.sorted_span().0))
                .then_with(|| a.sorted_span().1.cmp(&b.sorted_span().1))
                .then_with(|| a.orient.cmp(&b.orient))
        });
        if single_best {
            entries.truncate(1);
        } else {
            // selector:237-239,409-450. Any homology source bypasses overlap
            // screening; non-homology entries still require overlap <=10%.
            let mut selected: Vec<(GeneModel, u8)> = Vec::new();
            for (entry, homology_count) in entries {
                if homology_count > 0 || !has_sufficient_overlap(&entry, &selected) {
                    selected.push((entry, homology_count));
                }
            }
            entries = selected;
        }
        for (mut m, _) in entries {
            let score_text = score1_text
                .get(&m.model_id)
                .cloned()
                .unwrap_or_else(|| format!("{:.2}", cds_scores[&m.model_id][0]));
            let mut com_name = format!("{},score={}", m.com_name, score_text);
            if let Some(hits) = blast_hits.get(&m.model_id) {
                for hit in hits {
                    com_name.push(',');
                    com_name.push_str(hit);
                }
            }
            if let Some(hits) = pfam_hits.get(&m.model_id) {
                for hit in hits {
                    com_name.push(',');
                    com_name.push_str(hit);
                }
            }
            m.com_name = com_name;
            out.push(m);
        }
    }
    Ok(out)
}

/// Strictly greater than 10% of either CDS span; exactly 10% is retained.
fn has_sufficient_overlap(entry: &GeneModel, selected: &[(GeneModel, u8)]) -> bool {
    let (lend, rend) = entry.sorted_span();
    let gene_len = entry.cds_len();
    selected.iter().any(|(other, _)| {
        let (other_lend, other_rend) = other.sorted_span();
        let overlap = rend.min(other_rend) - lend.max(other_lend) + 1;
        overlap > 0 && (overlap * 100 > gene_len * 10 || overlap * 100 > other.cds_len() * 10)
    })
}

fn count_atg_training_starts(top_train: &[&FastaRecord], seqs: &HashMap<&str, &str>) -> usize {
    let re = |s: &str| -> Option<(String, i64, i64, char)> {
        let (left, strand) = s.rsplit_once('(')?;
        let strand = strand.strip_suffix(')')?.chars().next()?;
        let coords = left.split(' ').last()?;
        let (acc, range) = coords.split_once(':')?;
        let (l, r) = range.split_once('-')?;
        Some((acc.to_string(), l.parse().ok()?, r.parse().ok()?, strand))
    };
    let mut n = 0;
    for rec in top_train {
        if let Some((acc, lend, rend, strand)) = re(&rec.header) {
            if let Some(seq) = seqs.get(acc.as_str()) {
                let model = GeneModel {
                    acc: acc.clone(),
                    gene_id: String::new(),
                    model_id: String::new(),
                    com_name: String::new(),
                    orient: strand,
                    cds_end5: lend,
                    cds_end3: rend,
                    seq_len: seq.len() as i64,
                    phase: 0,
                };
                let cds = model.cds_sequence(seq);
                if cds.starts_with("ATG") {
                    n += 1;
                }
            }
        }
    }
    n
}

/// start_codon_refinement.pl: trim open 5' ends to the first in-frame ATG
/// when alpha*len + weight*kozak_bits exceeds the segment's coding score.
fn refine_starts(
    models: &[GeneModel],
    seqs: &HashMap<&str, &str>,
    hexamer: &HexamerModel,
    top_train: &[&FastaRecord],
    table: u16,
    alpha: f64,
    kozak_weight: f64,
    kozak_model: Option<&tdrs_decoy::KozakModel>,
) -> Result<Vec<GeneModel>, String> {
    let coding_contrast = match median_training_contrast(hexamer, top_train, table) {
        Some(c) => c,
        None => {
            eprintln!("WARNING: no training ORFs for start refinement; ORFs emitted unchanged");
            return Ok(models.to_vec());
        }
    };
    eprintln!("-training ORFs: median frame contrast {:.4} per base; open 5' ends trimmed to the first ATG when {:.2} x segment length + {} x Kozak bits exceeds the segment's coding score", coding_contrast, alpha, kozak_weight);
    if kozak_model.is_none() {
        eprintln!("-no Kozak model; start refinement uses frame contrast only");
    }
    let mut by_acc: BTreeMap<&str, Vec<&GeneModel>> = BTreeMap::new();
    for m in models {
        by_acc.entry(&m.acc).or_default().push(m);
    }
    let mut out = Vec::new();
    let mut num_revised = 0;
    for (acc, group) in by_acc {
        let seq = seqs
            .get(acc)
            .ok_or_else(|| format!("Error, transcript {acc} is absent from the input FASTA"))?
            .to_ascii_uppercase();
        for m in group {
            let mut m = m.clone();
            let orf_seq = m.cds_sequence(&seq);
            if !orf_seq.starts_with("ATG") {
                let orf_len = orf_seq.len();
                let mut atg: Option<usize> = None;
                let mut i = 3usize;
                while i + 3 < orf_len {
                    if &orf_seq[i..i + 3] == "ATG" {
                        atg = Some(i);
                        break;
                    }
                    i += 3;
                }
                if let Some(atg) = atg {
                    let coding_score =
                        hexamer.frame_contrast(&orf_seq[..atg], table) / coding_contrast;
                    let kozak_score = match kozak_model {
                        Some(km) => {
                            // Kozak is scored on the strand-oriented transcript
                            // (revcomp for minus-strand ORFs), exactly as in
                            // start_codon_refinement.pl.
                            let oriented = if m.orient == '+' {
                                seq.clone()
                            } else {
                                reverse_complement_v7(&seq)
                            };
                            tdrs_decoy::kozak_score(km, m.orient, m.sorted_span(), &oriented, atg)
                        }
                        None => 0.0,
                    };
                    let utr_score = alpha * atg as f64 + kozak_weight * kozak_score;
                    if coding_score < utr_score {
                        let new_start = if m.orient == '+' {
                            m.sorted_span().0 + atg as i64
                        } else {
                            m.sorted_span().1 - atg as i64
                        };
                        m.revise_start(new_start);
                        num_revised += 1;
                    }
                }
            }
            out.push(m);
        }
    }
    eprintln!("-number of revised start positions: {num_revised}");
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static TEMP_COUNTER: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(label: &str) -> PathBuf {
        let id = TEMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "tdrs_predict_{label}_{}_{}",
            std::process::id(),
            id
        ));
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn model(id: &str, start: i64, end: i64, orient: char) -> GeneModel {
        GeneModel {
            acc: "tx".to_string(),
            gene_id: format!("GENE.tx~~{id}"),
            model_id: id.to_string(),
            com_name: format!("ORF type:internal ({orient})"),
            orient,
            cds_end5: if orient == '+' { start } else { end },
            cds_end3: if orient == '+' { end } else { start },
            seq_len: 1000,
            phase: 0,
        }
    }

    fn positive_scores(score: f64) -> [f64; 6] {
        [score, score - 1.0, score - 2.0, 999.0, 999.0, 999.0]
    }

    fn zero_qvalues(models: &[GeneModel]) -> HashMap<String, f64> {
        models.iter().map(|m| (m.model_id.clone(), 0.0)).collect()
    }

    fn scores_for(models: &[GeneModel], value: f64) -> HashMap<String, [f64; 6]> {
        models
            .iter()
            .map(|m| (m.model_id.clone(), positive_scores(value)))
            .collect()
    }

    fn hit_map(id: &str, annotations: &[&str]) -> HashMap<String, Vec<String>> {
        HashMap::from([(
            id.to_string(),
            annotations.iter().map(|hit| hit.to_string()).collect(),
        )])
    }

    fn select_hits(
        models: &[GeneModel],
        scores: &HashMap<String, [f64; 6]>,
        qvalues: &HashMap<String, f64>,
        blast: &HashMap<String, Vec<String>>,
        pfam: &HashMap<String, Vec<String>>,
        single_best: bool,
    ) -> Result<Vec<GeneModel>, String> {
        select_best_orfs_with_homology(
            models,
            scores,
            qvalues,
            blast,
            pfam,
            1000000,
            0.05,
            single_best,
        )
    }

    #[test]
    fn training_fasta_writer_preserves_perl_exact_wrap_boundaries() {
        for (len, terminal_newlines) in [(0, 2), (60, 2), (120, 2), (61, 1)] {
            let record = FastaRecord {
                accession: "tx".to_string(),
                header: "tx description".to_string(),
                sequence: "A".repeat(len),
            };
            let text = fasta_format(&record);
            assert!(text.starts_with(">tx description\n"));
            assert_eq!(
                text.chars().rev().take_while(|c| *c == '\n').count(),
                terminal_newlines,
                "unexpected terminal newlines for length {len}"
            );
        }
    }

    #[test]
    fn md5_matches_perl_predict_checkpoint_hash() {
        assert_eq!(md5_hex(""), "d41d8cd98f00b204e9800998ecf8427e");
        assert_eq!(md5_hex("abc"), "900150983cd24fb0d6963f7d28e17f72");
        assert_eq!(
            md5_hex("MANE_test_rna.fna^decoys:42:0:0.05^preset:"),
            "a0ed9a65e89565bf1697b82761375f9b"
        );
    }

    #[test]
    fn scores_have_nine_columns_and_roundtrip_written_values() {
        let record = FastaRecord {
            accession: "tx.p1".to_string(),
            header: "tx.p1 type:complete tx:1-9(+)".to_string(),
            sequence: "ATGAAATAA".to_string(),
        };
        let model = HexamerModel {
            scores: HashMap::new(),
        };
        let text = score_cds_records(&[&record], &model, 1);
        let rows: Vec<&str> = text.lines().collect();
        assert_eq!(rows.len(), 2);
        assert!(rows.iter().all(|row| row.split('\t').count() == 9));
        assert_eq!(rows[1], "tx.p1\t5\t9\t0.00\t0.00\t0.00\t0.00\t0.00\t0.00");
        let parsed = parse_scores(&text).unwrap();
        assert_eq!(parsed["tx.p1"], [0.0; 6]);
        let malformed = text.replace("5\t9", "5");
        assert!(parse_scores(&malformed)
            .unwrap_err()
            .contains("instead of 9"));
    }

    #[test]
    fn parallel_cds_scoring_matches_single_threaded_bytes_and_order() {
        let record = |accession: &str, sequence: &str| FastaRecord {
            accession: accession.to_string(),
            header: format!("{accession} type:complete tx:1-{}(+)", sequence.len()),
            sequence: sequence.to_string(),
        };
        let training = record(
            "train",
            "ATGACGATGCTAGCTAGCATGCGTACGTAGCTAGCTGATCGTAGCTAGCTAA",
        );
        let background = HashMap::from([(b'A', 0.25), (b'C', 0.25), (b'G', 0.25), (b'T', 0.25)]);
        let (hexamer, _) = HexamerModel::train(&[&training], 1, &background);
        let records = vec![
            record(
                "z.p1",
                "atgacgatgctagctagcatgcgtacgtagctagctgatcgtagctagctaa",
            ),
            record("a.p1", "ATGAAACCCGGGTTTACGACGACGATGATGATGATGTAA"),
            record("m.p1", "ATGACGTACGTACGTACGTACGTACGTACGTACGTAA"),
        ];
        let refs: Vec<&FastaRecord> = records.iter().collect();
        let expected = score_cds_records(&refs, &hexamer, 1);

        for threads in [2, 4, 8] {
            let actual = score_cds_records_with_threads(&refs, &hexamer, 1, threads).unwrap();
            assert_eq!(actual, expected, "score bytes differ at {threads} threads");
        }
        let ids: Vec<&str> = expected
            .lines()
            .skip(1)
            .map(|line| line.split('\t').next().unwrap())
            .collect();
        assert_eq!(ids, ["z.p1", "a.p1", "m.p1"]);
    }

    #[test]
    fn predict_rejects_zero_threads_before_reading_inputs() {
        let opts = PredictOptions {
            transcripts_file: "does-not-exist.fa".to_string(),
            output_dir: "does-not-exist".to_string(),
            top_orfs_train: 500,
            max_prot_length_for_training: 5000,
            genetic_code: "Universal".to_string(),
            retain_long_orfs_mode: "dynamic".to_string(),
            retain_long_orfs_length: 1000000,
            max_qvalue: 0.05,
            decoy_shuffles: 0,
            decoy_seed: 42,
            start_contrast_alpha: 0.01,
            start_kozak_weight: 1.0,
            no_refine_starts: false,
            retain_multiple_orfs: false,
            preset: None,
            retain_pfam_hits: None,
            retain_blastp_hits: None,
        };
        assert_eq!(
            run_predict_with_threads(&opts, 0).unwrap_err(),
            "Error, threads must be greater than zero"
        );
    }

    #[test]
    fn final_path_preserves_transdecoder_suffix() {
        let prefix = Path::new("/out/sample.fa.transdecoder");
        assert_eq!(
            final_output_path(prefix, "gff3"),
            PathBuf::from("/out/sample.fa.transdecoder.gff3")
        );
    }

    #[test]
    fn single_best_uses_forward_three_frames_even_on_minus_strand() {
        let models = vec![model("low", 1, 99, '+'), model("high", 200, 298, '-')];
        let mut scores = scores_for(&models, 5.0);
        scores.insert("high".to_string(), [6.0, 5.0, 4.0, -999.0, -999.0, -999.0]);
        let selected = select_best_orfs(
            &models,
            &scores,
            &zero_qvalues(&models),
            1000000,
            0.05,
            true,
        )
        .unwrap();
        assert_eq!(selected.len(), 1);
        assert_eq!(selected[0].model_id, "high");
        assert!(selected[0].com_name.ends_with(",score=6.00"));
    }

    #[test]
    fn single_best_exact_ties_use_leftmost_then_plus_strand() {
        let tied = vec![model("minus", 20, 119, '-'), model("plus", 20, 119, '+')];
        let scores = scores_for(&tied, 5.0);
        let selected =
            select_best_orfs(&tied, &scores, &zero_qvalues(&tied), 1000000, 0.05, true).unwrap();
        assert_eq!(selected[0].model_id, "plus");

        let with_left = vec![tied[0].clone(), tied[1].clone(), model("left", 1, 100, '-')];
        let mut scores = scores;
        scores.insert("left".to_string(), positive_scores(5.0));
        let selected = select_best_orfs(
            &with_left,
            &scores,
            &zero_qvalues(&with_left),
            1000000,
            0.05,
            true,
        )
        .unwrap();
        assert_eq!(selected[0].model_id, "left");
    }

    #[test]
    fn multiple_orfs_remove_overlap_strictly_above_ten_percent() {
        let models = vec![
            model("best", 1, 100, '+'),
            model("duplicate", 1, 100, '+'),
            model("exactly_ten", 91, 190, '+'),
            model("separate", 201, 300, '+'),
        ];
        let mut scores = HashMap::new();
        for (index, entry) in models.iter().enumerate() {
            scores.insert(entry.model_id.clone(), positive_scores(10.0 - index as f64));
        }
        let selected = select_best_orfs(
            &models,
            &scores,
            &zero_qvalues(&models),
            1000000,
            0.05,
            false,
        )
        .unwrap();
        let ids: Vec<&str> = selected.iter().map(|m| m.model_id.as_str()).collect();
        assert_eq!(ids, ["best", "exactly_ten", "separate"]);
    }

    #[test]
    fn explicit_length_auto_accept_uses_nt_span() {
        let models = vec![model("hundred", 1, 100, '+'), model("short", 201, 299, '+')];
        let scores: HashMap<String, [f64; 6]> = models
            .iter()
            .map(|m| (m.model_id.clone(), [0.0; 6]))
            .collect();
        let selected =
            select_best_orfs(&models, &scores, &HashMap::new(), 100, 0.05, false).unwrap();
        assert_eq!(selected.len(), 1);
        assert_eq!(selected[0].model_id, "hundred");
        let missing = select_best_orfs(&models, &HashMap::new(), &HashMap::new(), 100, 0.05, true);
        assert!(missing.unwrap_err().contains("missing a score entry"));
    }

    #[test]
    fn dynamic_gc_threshold_uses_g_plus_c_counts() {
        let base_freqs = "A\t50\t0.5\nC\t25\t0.25\nG\t25\t0.25\nT\t0\t0.0\n";
        assert_eq!(dynamic_retain_long_orf_length(base_freqs).unwrap(), 726);
        assert!(dynamic_retain_long_orf_length("A\t0\t0\n").is_err());
    }

    #[test]
    fn count_training_starts_handles_both_strands() {
        let plus = FastaRecord {
            accession: "plus".to_string(),
            header: "txp.p1 type:complete txp:1-9(+)".to_string(),
            sequence: "ATGAAATAA".to_string(),
        };
        let minus = FastaRecord {
            accession: "minus".to_string(),
            header: "txm.p2 type:complete txm:9-1(-)".to_string(),
            sequence: "ATGAAATAA".to_string(),
        };
        let plus_transcript = "ATGAAATAA".to_string();
        let minus_transcript = reverse_complement_v7(&plus_transcript);
        let seqs = HashMap::from([
            ("txp", plus_transcript.as_str()),
            ("txm", minus_transcript.as_str()),
        ]);
        assert_eq!(count_atg_training_starts(&[&plus, &minus], &seqs), 2);
    }

    #[test]
    fn refinement_trims_first_inframe_atg_on_both_strands() {
        let training = FastaRecord {
            accession: "training".to_string(),
            header: "training".to_string(),
            sequence: "A".repeat(30),
        };
        let mut hexamer = HexamerModel {
            scores: HashMap::new(),
        };
        for i in 0..30 {
            let order = i.min(5);
            hexamer
                .scores
                .insert(format!("{}-{}", "A".repeat(order + 1), i % 3), 1.0);
        }
        let plus_seq = "CCCATGGGGTAA".to_string();
        let seqs = HashMap::from([("tx", plus_seq.as_str())]);
        let plus = model("plus", 1, 12, '+');
        let revised =
            refine_starts(&[plus], &seqs, &hexamer, &[&training], 1, 0.4, 17.0, None).unwrap();
        assert_eq!(revised[0].cds_end5, 4);
        assert!(revised[0].com_name.contains("3prime_partial"));
        assert_eq!(revised[0].cds_sequence(&plus_seq), "ATGGGGTAA");

        let minus_seq = reverse_complement_v7(&plus_seq);
        let seqs = HashMap::from([("tx", minus_seq.as_str())]);
        let minus = model("minus", 1, 12, '-');
        let revised =
            refine_starts(&[minus], &seqs, &hexamer, &[&training], 1, 0.4, 17.0, None).unwrap();
        assert_eq!(revised[0].cds_end5, 9);
        assert_eq!(revised[0].cds_sequence(&minus_seq), "ATGGGGTAA");
    }

    #[test]
    fn preset_qvalues_cover_threshold_equality_eligibility_and_q_one_selection() {
        let dir = temp_dir("preset_qvalues");
        std::fs::write(
            dir.join("preset.json"),
            "{\n \"name\": \"unit\",\n \"source\": \"unit\",\n \"genetic_code\": \"Universal\",\n \"gc_pct\": 50,\n \"auto_accept_nt\": 726,\n \"strata\": \"len_tx_type\"\n}\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("thresholds.tsv"),
            "#stratum\tq\tmin_contrast\tn_targets\n0,2,True\t0.05\t5\t1\n0,2,True\t0.2\t4\t1\n",
        )
        .unwrap();
        let preset = Preset::load_from_dir(&dir).unwrap();
        let transcripts = vec![FastaRecord {
            accession: "tx".to_string(),
            header: "tx".to_string(),
            sequence: "A".repeat(1000),
        }];
        let cds_records: Vec<FastaRecord> = ["tx.p1", "tx.p2", "tx.p3"]
            .into_iter()
            .map(|id| FastaRecord {
                accession: id.to_string(),
                header: format!("{id} type:complete tx:1-150(+)"),
                sequence: "A".repeat(150),
            })
            .collect();
        let scores = HashMap::from([
            ("tx.p1".to_string(), [4.99, 0.0, 0.0, 0.0, 0.0, 0.0]),
            ("tx.p2".to_string(), [5.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            ("tx.p3".to_string(), [1.0, 1.0, 0.0, 0.0, 0.0, 0.0]),
        ]);
        let text = preset_qvalues_text(&transcripts, &cds_records, &scores, &preset, 0.05).unwrap();
        assert_eq!(
            text,
            "#orf_id\tstratum\tcontrast\tq\ntx.p1\t0,2,True\t4.99\t1\ntx.p2\t0,2,True\t5.00\t0\n"
        );
        let sensitive =
            preset_qvalues_text(&transcripts, &cds_records, &scores, &preset, 0.2).unwrap();
        assert!(sensitive.ends_with("tx.p1\t0,2,True\t4.99\t0\ntx.p2\t0,2,True\t5.00\t0\n"));

        let models = vec![model("tx.p1", 1, 150, '+')];
        let qvalues = parse_qvalues(&text).unwrap();
        assert!(
            select_best_orfs(&models, &scores, &qvalues, 1000000, 0.05, true)
                .unwrap()
                .is_empty()
        );
        let accepted = select_best_orfs(&models, &scores, &qvalues, 1000000, 1.0, true).unwrap();
        assert_eq!(accepted.len(), 1);
        assert_eq!(accepted[0].model_id, "tx.p1");
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn bundled_kozak_loads_and_missing_model_means_frame_only() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../reference/TransDecoder-v7.0.0/PerlLib/presets/mammal/kozak.tsv");
        let model = load_kozak_model(&path).unwrap().unwrap();
        assert_eq!(model.num_starts, 308);
        assert_eq!(model.log_odds.len(), 8);
        assert!(model.log_odds[0].contains_key(&'A'));
        assert!(load_kozak_model(&path.with_file_name("missing-kozak.tsv"))
            .unwrap()
            .is_none());
    }

    #[test]
    fn h11_homology_bypasses_thresholds_but_still_requires_scores() {
        let models = vec![model("hit", 1, 90, '+')];
        let scores = HashMap::from([("hit".to_string(), [-4.0, -2.0, -1.0, 0.0, 0.0, 0.0])]);
        let blast = hit_map("hit", &["SUBJ|99.50|1"]);
        let selected = select_hits(
            &models,
            &scores,
            &HashMap::new(),
            &blast,
            &HashMap::new(),
            true,
        )
        .unwrap();
        assert_eq!(selected.len(), 1);
        assert!(selected[0].com_name.ends_with(",score=-4.00,SUBJ|99.50|1"));
        let error = select_hits(
            &models,
            &HashMap::new(),
            &HashMap::new(),
            &blast,
            &HashMap::new(),
            true,
        )
        .unwrap_err();
        assert!(error.contains("missing a score entry"));
    }

    #[test]
    fn h12_missing_q_defaults_to_one_without_homology() {
        let models = vec![model("short", 1, 90, '+')];
        let scores = scores_for(&models, 5.0);
        assert!(select_hits(
            &models,
            &scores,
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            true,
        )
        .unwrap()
        .is_empty());
        let retained = select_best_orfs_with_homology(
            &models,
            &scores,
            &HashMap::new(),
            &HashMap::new(),
            &HashMap::new(),
            90,
            0.05,
            true,
        )
        .unwrap();
        assert_eq!(retained.len(), 1);
    }

    #[test]
    fn h13_two_homology_sources_outrank_one_source_with_higher_score() {
        let models = vec![model("dual", 1, 99, '+'), model("single", 200, 298, '+')];
        let scores = HashMap::from([
            ("dual".to_string(), positive_scores(1.0)),
            ("single".to_string(), positive_scores(99.0)),
        ]);
        let blast = HashMap::from([
            ("dual".to_string(), vec!["B1".to_string()]),
            ("single".to_string(), vec!["B2".to_string()]),
        ]);
        let pfam = hit_map("dual", &["P1|PF00001.1|1e-5"]);
        let selected = select_hits(&models, &scores, &HashMap::new(), &blast, &pfam, true).unwrap();
        assert_eq!(selected[0].model_id, "dual");
    }

    #[test]
    fn h14_equal_homology_counts_use_score_length_lend_rend_and_strand() {
        fn rank(models: Vec<GeneModel>, scores: HashMap<String, [f64; 6]>) -> String {
            let blast: HashMap<String, Vec<String>> = models
                .iter()
                .map(|m| (m.model_id.clone(), vec!["hit".to_string()]))
                .collect();
            select_hits(
                &models,
                &scores,
                &HashMap::new(),
                &blast,
                &HashMap::new(),
                true,
            )
            .unwrap()[0]
                .model_id
                .clone()
        }
        let models = vec![model("low", 1, 99, '+'), model("high", 200, 298, '+')];
        let mut scores = scores_for(&models, 5.0);
        scores.insert("high".to_string(), positive_scores(6.0));
        assert_eq!(rank(models, scores), "high");

        let models = vec![model("short", 1, 90, '+'), model("long", 200, 299, '+')];
        let scores = scores_for(&models, 5.0);
        assert_eq!(rank(models, scores), "long");

        let models = vec![model("right", 200, 299, '+'), model("left", 1, 100, '+')];
        let scores = scores_for(&models, 5.0);
        assert_eq!(rank(models, scores), "left");

        let models = vec![model("minus", 20, 119, '-'), model("plus", 20, 119, '+')];
        let scores = scores_for(&models, 5.0);
        assert_eq!(rank(models, scores), "plus");
    }

    #[test]
    fn h15_predict_default_single_best_takes_only_the_first() {
        let models = vec![model("first", 1, 100, '+'), model("second", 201, 300, '+')];
        let scores = scores_for(&models, 5.0);
        let blast = hit_map("first", &["B1"]);
        let selected = select_hits(
            &models,
            &scores,
            &zero_qvalues(&models),
            &blast,
            &HashMap::new(),
            true,
        )
        .unwrap();
        assert_eq!(selected.len(), 1);
        assert_eq!(selected[0].model_id, "first");
    }

    #[test]
    fn h16_standalone_default_retains_nonoverlapping_orfs() {
        let models = vec![model("first", 1, 100, '+'), model("second", 201, 300, '+')];
        let scores = scores_for(&models, 5.0);
        let selected = select_hits(
            &models,
            &scores,
            &zero_qvalues(&models),
            &HashMap::new(),
            &HashMap::new(),
            false,
        )
        .unwrap();
        assert_eq!(selected.len(), 2);
    }

    #[test]
    fn h17_overlap_exactly_ten_percent_is_retained_but_greater_is_removed() {
        let models = vec![
            model("best", 1, 100, '+'),
            model("duplicate", 1, 100, '+'),
            model("exactly_ten", 91, 190, '+'),
            model("separate", 201, 300, '+'),
        ];
        let mut scores = HashMap::new();
        for (index, entry) in models.iter().enumerate() {
            scores.insert(entry.model_id.clone(), positive_scores(10.0 - index as f64));
        }
        let selected = select_hits(
            &models,
            &scores,
            &zero_qvalues(&models),
            &HashMap::new(),
            &HashMap::new(),
            false,
        )
        .unwrap();
        let ids: Vec<&str> = selected.iter().map(|m| m.model_id.as_str()).collect();
        assert_eq!(ids, ["best", "exactly_ten", "separate"]);
    }

    #[test]
    fn h18_homology_orfs_bypass_overlap_removal() {
        let models = vec![model("blast", 1, 150, '+'), model("pfam", 1, 150, '+')];
        let scores = scores_for(&models, 5.0);
        let blast = hit_map("blast", &["B1"]);
        let pfam = hit_map("pfam", &["P1|PF00001.1|1e-5"]);
        let selected = select_hits(
            &models,
            &scores,
            &zero_qvalues(&models),
            &blast,
            &pfam,
            false,
        )
        .unwrap();
        assert_eq!(selected.len(), 2);
    }

    #[test]
    fn h19_annotations_preserve_score_blast_pfam_order_and_duplicate_domains() {
        let models = vec![model("hit", 1, 150, '+')];
        let scores = scores_for(&models, 172.45);
        let blast = hit_map("hit", &["ADH4_SCHPO|100.00|0.0"]);
        let pfam = hit_map(
            "hit",
            &["Fe-ADH_2|PF13685.5|2.9e-20", "Fe-ADH_2|PF13685.5|47"],
        );
        let selected = select_hits(
            &models,
            &scores,
            &zero_qvalues(&models),
            &blast,
            &pfam,
            true,
        )
        .unwrap();
        let expected = "ORF type:internal (+),score=172.45,ADH4_SCHPO|100.00|0.0,Fe-ADH_2|PF13685.5|2.9e-20,Fe-ADH_2|PF13685.5|47";
        assert_eq!(selected[0].com_name, expected);
        let gff = selected[0].to_gff3();
        assert!(gff.contains(&format!("Name=\"{expected}\"")));
        let bed = selected[0].to_bed();
        assert!(bed.contains(&expected.replace(' ', "_")));
        let transcript = "A".repeat(1000);
        let pep = protein_fasta_record(&selected[0], &transcript, "prot", 1).unwrap();
        let cds = protein_fasta_record(&selected[0], &transcript, "CDS", 1).unwrap();
        assert!(pep.contains(expected));
        assert!(cds.contains(expected));
    }

    #[test]
    fn checkpoint_is_written_only_after_success_and_then_reused() {
        let id = TEMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "tdrs_predict_checkpoint_{}_{}",
            std::process::id(),
            id
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let mut calls = 0;
        let failed = run_checkpoint(&dir, "stage.ok", || {
            calls += 1;
            Err("deliberate failure".to_string())
        });
        assert!(failed.is_err());
        assert!(!dir.join("stage.ok").exists());
        run_checkpoint(&dir, "stage.ok", || {
            calls += 1;
            Ok(())
        })
        .unwrap();
        assert!(dir.join("stage.ok").exists());
        run_checkpoint(&dir, "stage.ok", || {
            calls += 1;
            Ok(())
        })
        .unwrap();
        assert_eq!(calls, 2);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn official_selector_four_modes_match_complete_gff3_golden_bytes() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../reference/TransDecoder-v7.0.0/__testing");
        let models = parse_gff3(&read_text(&root.join("longest_orfs.gff3")).unwrap());
        let scores_text = read_text(&root.join("longest_orfs.cds.scores")).unwrap();
        let scores = parse_scores(&scores_text).unwrap();
        let score1_text = parse_score1_text(&scores_text);
        let empty: HashMap<String, Vec<String>> = HashMap::new();
        let blast = crate::homology::parse_blastp_hits(&root.join("blastp.outfmt6")).unwrap();
        let pfam = crate::homology::parse_pfam_hits(&root.join("pfam.domtblout")).unwrap();
        let cases = [
            ("__test.simplest.expected", false, false),
            ("__test.single_best.expected", true, false),
            ("__test.wBlastNPfam.expected", false, true),
            ("__test.best_w_homology.expected", true, true),
        ];
        for (expected_name, single_best, with_homology) in cases {
            // The standalone selector was run without a q-value file, so its
            // positive-contrast branch is unconstrained. Predict's empty-map
            // "missing row defaults to q=1" semantics do not apply here.
            let standalone_qvalues = zero_qvalues(&models);
            let selected = select_best_orfs_with_homology_and_score_text(
                &models,
                &scores,
                &score1_text,
                &standalone_qvalues,
                if with_homology { &blast } else { &empty },
                if with_homology { &pfam } else { &empty },
                1000000,
                0.05,
                single_best,
            )
            .unwrap();
            let actual = selected
                .iter()
                .map(|model| model.to_gff3() + "\n")
                .collect::<String>();
            let expected = read_text(&root.join(expected_name)).unwrap();
            if actual != expected {
                let actual_lines: Vec<&str> = actual.lines().collect();
                let expected_lines: Vec<&str> = expected.lines().collect();
                let index = actual_lines
                    .iter()
                    .zip(&expected_lines)
                    .position(|(left, right)| left != right)
                    .unwrap_or(actual_lines.len().min(expected_lines.len()));
                panic!(
                    "complete selector golden: {expected_name}, first differing line {}: actual={:?} expected={:?}; line_counts={}/{}",
                    index + 1,
                    actual_lines.get(index),
                    expected_lines.get(index),
                    actual_lines.len(),
                    expected_lines.len()
                );
            }
        }
    }
}
