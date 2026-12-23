//! Parsers for the BLASTP/DIAMOND and Pfam evidence consumed by
//! select_best_ORFs_per_transcript.pl.
//!
//! Each returned annotation omits the leading comma used later by the Perl
//! selector when it concatenates a Name attribute. Records within each ORF
//! retain input order, including duplicate hits and domains. Neither parser
//! applies an E-value or identity threshold: the selector treats every input
//! record as evidence.

use std::collections::HashMap;
use std::fs::File;
use std::io::Read;
use std::path::Path;

fn read_input(path: &Path, missing_prefix: &str, open_prefix: &str) -> Result<String, String> {
    if !path.exists() {
        return Err(format!("{missing_prefix}{}", path.display()));
    }
    let mut file = File::open(path).map_err(|_| format!("{open_prefix}{}", path.display()))?;
    let mut text = String::new();
    file.read_to_string(&mut text)
        .map_err(|_| format!("{open_prefix}{}", path.display()))?;
    Ok(text)
}

fn field<'a>(fields: &[&'a str], index: usize) -> &'a str {
    fields.get(index).copied().unwrap_or("")
}

/// Parse BLASTP/DIAMOND outfmt6 using selector columns 0, 1, 2 and 10.
///
/// As in the Perl selector, lines are split on tabs without comment handling
/// or explicit column-count validation. Missing fields stringify as empty
/// text. Empty files produce an empty map.
pub fn parse_blastp_hits(path: &Path) -> Result<HashMap<String, Vec<String>>, String> {
    let text = read_input(path, "Error, cannot find file ", "Error, cannot open file ")?;
    let mut hits: HashMap<String, Vec<String>> = HashMap::new();
    for line in text.split_terminator('\n') {
        let fields: Vec<&str> = line.split('\t').collect();
        hits.entry(field(&fields, 0).to_string())
            .or_default()
            .push(format!(
                "{}|{}|{}",
                field(&fields, 1),
                field(&fields, 2),
                field(&fields, 10)
            ));
    }
    Ok(hits)
}

fn is_pfam_accession(value: &str) -> bool {
    value
        .strip_prefix("PF")
        .and_then(|rest| rest.as_bytes().first())
        .map(|byte| byte.is_ascii_digit())
        .unwrap_or(false)
}

/// Parse Pfam domtblout in either selector-supported layout.
///
/// hmmscan is recognized by x[1]=PF... and hmmsearch by x[4]=PF.... The
/// annotation is name|accession|x[12] (domain i-Evalue). Comment lines and
/// records without x[3] are skipped; every other unrecognized record is an
/// error. Empty files produce an empty map.
pub fn parse_pfam_hits(path: &Path) -> Result<HashMap<String, Vec<String>>, String> {
    let text = read_input(
        path,
        "Error, cannot find pfam hits file: ",
        // This is the actual selector open(2) error, including its colon.
        "Error, cannot open file: ",
    )?;
    let mut hits: HashMap<String, Vec<String>> = HashMap::new();
    for line in text.split_terminator('\n') {
        if line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split_whitespace().collect();
        if field(&fields, 3).is_empty() || field(&fields, 3) == "0" {
            continue;
        }
        let (orf_id, name, accession) = if is_pfam_accession(field(&fields, 1)) {
            (field(&fields, 3), field(&fields, 0), field(&fields, 1))
        } else if is_pfam_accession(field(&fields, 4)) {
            (field(&fields, 0), field(&fields, 3), field(&fields, 4))
        } else {
            return Err(format!(
                "Error, cannot decipher pfam hit formatting: {line}"
            ));
        };
        hits.entry(orf_id.to_string()).or_default().push(format!(
            "{}|{}|{}",
            name,
            accession,
            field(&fields, 12)
        ));
    }
    Ok(hits)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

    struct TestDir {
        path: PathBuf,
    }

    impl TestDir {
        fn new(label: &str) -> Self {
            let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!(
                "tdrs_homology_{label}_{}_{}",
                std::process::id(),
                id
            ));
            std::fs::create_dir_all(&path).unwrap();
            Self { path }
        }

        fn write(&self, name: &str, text: &str) -> PathBuf {
            let path = self.path.join(name);
            std::fs::write(&path, text).unwrap();
            path
        }

        fn missing(&self, name: &str) -> PathBuf {
            self.path.join(name)
        }
    }

    impl Drop for TestDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.path);
        }
    }

    fn hmmscan(orf: &str, name: &str, accession: &str, evalue: &str) -> String {
        format!("{name} {accession} 100 {orf} - 200 1e-30 50 0 1 1 1e-10 {evalue} 49 0.1\n")
    }

    fn hmmsearch(orf: &str, name: &str, accession: &str, evalue: &str) -> String {
        format!("{orf} - 200 {name} {accession} 100 1e-30 50 0 1 1 1e-10 {evalue} 49 0.1\n")
    }

    #[test]
    fn h01_blast_standard_outfmt6_uses_selector_columns_and_raw_text() {
        let dir = TestDir::new("h01");
        let path = dir.write(
            "blast.tsv",
            "ORF.1\tHIT_A\t100.00\t42\t0\t0\t1\t42\t1\t42\t0.0\t99.5\n",
        );
        let hits = parse_blastp_hits(&path).unwrap();
        assert_eq!(hits.len(), 1);
        assert_eq!(hits["ORF.1"], ["HIT_A|100.00|0.0"]);
        assert!(!hits["ORF.1"][0].starts_with(','));
    }

    #[test]
    fn h02_blast_duplicate_hits_preserve_file_order() {
        let dir = TestDir::new("h02");
        let path = dir.write(
            "blast.tsv",
            concat!(
                "ORF.1\tHIT_A\t99.00\t42\t0\t0\t1\t42\t1\t42\t1e-20\t90\n",
                "ORF.2\tHIT_Z\t80.0\t42\t0\t0\t1\t42\t1\t42\t2e-2\t80\n",
                "ORF.1\tHIT_A\t99.00\t42\t0\t0\t1\t42\t1\t42\t1e-20\t90\n",
                "ORF.1\tHIT_B\t88.80\t42\t0\t0\t1\t42\t1\t42\t999\t70\n",
            ),
        );
        let hits = parse_blastp_hits(&path).unwrap();
        assert_eq!(
            hits["ORF.1"],
            ["HIT_A|99.00|1e-20", "HIT_A|99.00|1e-20", "HIT_B|88.80|999"]
        );
        assert_eq!(hits["ORF.2"], ["HIT_Z|80.0|2e-2"]);
    }

    #[test]
    fn h03_blast_does_not_apply_another_threshold() {
        let dir = TestDir::new("h03");
        let path = dir.write(
            "blast.tsv",
            "ORF.weak\tWEAK_HIT\t1.00\t42\t0\t0\t1\t42\t1\t42\t0.25\t1\n",
        );
        let hits = parse_blastp_hits(&path).unwrap();
        assert_eq!(hits["ORF.weak"], ["WEAK_HIT|1.00|0.25"]);
    }

    #[test]
    fn h04_blast_missing_file_has_selector_error() {
        let dir = TestDir::new("h04");
        let path = dir.missing("absent.tsv");
        assert_eq!(
            parse_blastp_hits(&path).unwrap_err(),
            format!("Error, cannot find file {}", path.display())
        );
    }

    #[test]
    fn h05_blast_empty_file_is_empty_evidence() {
        let dir = TestDir::new("h05");
        let path = dir.write("empty.tsv", "");
        assert!(parse_blastp_hits(&path).unwrap().is_empty());
    }

    #[test]
    fn h06_pfam_hmmscan_layout_uses_name_accession_and_domain_ievalue() {
        let dir = TestDir::new("h06");
        let path = dir.write(
            "scan.domtblout",
            &hmmscan("ORF.scan", "Domain_A", "PF00001.1", "2.50e-07"),
        );
        let hits = parse_pfam_hits(&path).unwrap();
        assert_eq!(hits["ORF.scan"], ["Domain_A|PF00001.1|2.50e-07"]);
    }

    #[test]
    fn h07_pfam_hmmsearch_layout_uses_name_accession_and_domain_ievalue() {
        let dir = TestDir::new("h07");
        let path = dir.write(
            "search.domtblout",
            &hmmsearch("ORF.search", "Domain_B", "PF00002.2", "47"),
        );
        let hits = parse_pfam_hits(&path).unwrap();
        assert_eq!(hits["ORF.search"], ["Domain_B|PF00002.2|47"]);
    }

    #[test]
    fn h08_pfam_duplicate_domains_and_large_evalues_are_not_filtered() {
        let dir = TestDir::new("h08");
        let text = format!(
            "{}{}{}",
            hmmscan("ORF.multi", "Domain_A", "PF00001.1", "999"),
            hmmsearch("ORF.multi", "Domain_B", "PF00002.2", "0.0041"),
            hmmscan("ORF.multi", "Domain_A", "PF00001.1", "999")
        );
        let path = dir.write("multi.domtblout", &text);
        let hits = parse_pfam_hits(&path).unwrap();
        assert_eq!(
            hits["ORF.multi"],
            [
                "Domain_A|PF00001.1|999",
                "Domain_B|PF00002.2|0.0041",
                "Domain_A|PF00001.1|999"
            ]
        );
    }

    #[test]
    fn h09_pfam_unrecognized_record_has_selector_error() {
        let dir = TestDir::new("h09");
        let path = dir.write("bad.domtblout", "not a pfam row\n");
        assert_eq!(
            parse_pfam_hits(&path).unwrap_err(),
            "Error, cannot decipher pfam hit formatting: not a pfam row"
        );
    }

    #[test]
    fn h10_pfam_missing_file_has_selector_error() {
        let dir = TestDir::new("h10");
        let path = dir.missing("absent.domtblout");
        assert_eq!(
            parse_pfam_hits(&path).unwrap_err(),
            format!("Error, cannot find pfam hits file: {}", path.display())
        );
    }

    #[test]
    fn pfam_empty_comments_and_short_records_return_no_hits() {
        let dir = TestDir::new("pfam_empty");
        let empty = dir.write("empty.domtblout", "");
        assert!(parse_pfam_hits(&empty).unwrap().is_empty());
        let short = dir.write("short.domtblout", "# comment\nonly three fields\n");
        assert!(parse_pfam_hits(&short).unwrap().is_empty());
    }

    #[test]
    fn official_fixtures_match_selector_counts_order_and_duplicates() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../reference/TransDecoder-v7.0.0/__testing");
        let blast = parse_blastp_hits(&root.join("blastp.outfmt6")).unwrap();
        assert_eq!(blast.len(), 76);
        assert_eq!(blast["CUFF.38.1.p1"], ["YAO7_SCHPO|100.00|0.0"]);

        let pfam = parse_pfam_hits(&root.join("pfam.domtblout")).unwrap();
        assert_eq!(pfam.len(), 71);
        assert_eq!(
            pfam["CUFF.24.1.p1"],
            [
                "Sugar_tr|PF00083.23|8.3e-113",
                "MFS_1|PF07690.15|1.6e-16",
                "MFS_1|PF07690.15|1.6e-08",
                "MFS_3|PF05977.12|0.0041"
            ]
        );
    }
}
