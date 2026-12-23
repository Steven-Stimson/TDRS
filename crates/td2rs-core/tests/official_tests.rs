// Port of TD2 v1.1.0 official unit tests:
//   test_translate.py, test_find_orfs.py, test_find_orfs_real.py,
//   test_reverse_complement.py, test_gff.py (+ ambiguous-codon table coverage).
use td2rs_core::longorfs::*;
use td2rs_core::tables::{legal_tables, ncbi_table_name};
use td2rs_core::translator::*;

fn t1() -> Translator {
    Translator::new(1, false, false).unwrap()
}

fn find(orfs: &Result<(String, Vec<Orf>), Td2Error>) -> (String, Vec<Orf>) {
    orfs.as_ref().unwrap().clone()
}

// ---------- test_translate.py ----------

#[test]
fn test_translate_short() {
    let r = t1().translate("ATG").unwrap();
    assert_eq!(r.protein, "M");
    assert_eq!(r.start_positions, vec![0]);
    assert!(r.end_positions.is_empty());
}

#[test]
fn test_translate_returns_three_lists() {
    let r = t1().translate("ATGAAATAA").unwrap();
    assert_eq!(r.protein, "MK*");
    assert_eq!(r.start_positions, vec![0]);
    assert_eq!(r.end_positions, vec![2]);
}

#[test]
fn test_translate_rna_input_treated_as_dna() {
    let r = t1().translate("AUGAAA").unwrap();
    assert_eq!(r.protein, "MK");
    assert_eq!(r.start_positions, vec![0]);
    assert!(r.end_positions.is_empty());
}

#[test]
fn test_translate_lowercase_is_normalized() {
    let r = t1().translate("atgaaataa").unwrap();
    assert_eq!(r.protein, "MK*");
    assert_eq!(r.start_positions, vec![0]);
    assert_eq!(r.end_positions, vec![2]);
}

#[test]
fn test_translate_truncates_partial_codon() {
    assert_eq!(t1().translate("ATGAAAT").unwrap().protein, "MK");
}

#[test]
fn test_translate_unknown_codon_is_x() {
    assert_eq!(t1().translate("ATGNNNTAA").unwrap().protein, "MX*");
}

#[test]
fn test_translate_three_letter_codes() {
    let t = Translator::new(1, true, false).unwrap();
    assert_eq!(t.translate("ATGAAATAA").unwrap().protein, "MetLysTer");
}

#[test]
fn test_translate_illegal_letter_raises() {
    assert!(matches!(
        t1().translate("ATGZZZAAA"),
        Err(Td2Error::IllegalLetters(_))
    ));
}

#[test]
fn test_translate_alt_start_table1() {
    let default = Translator::new(1, false, false).unwrap();
    let alt = Translator::new(1, false, true).unwrap();
    assert!(default
        .translate("CTGAAATAA")
        .unwrap()
        .start_positions
        .is_empty());
    assert_eq!(alt.translate("CTGAAATAA").unwrap().start_positions, vec![0]);
}

#[test]
fn test_translate_three_frames_all_returned() {
    // Direct port: translate_three_frames returns labels "+1","+2","+3" in order.
    let t = t1();
    let seq = "ATGAAATAAG";
    let translations = t.translate_three_frames(seq, '+').unwrap();
    let labels: Vec<&str> = translations
        .iter()
        .map(|(label, _)| label.as_str())
        .collect();
    assert_eq!(labels, vec!["+1", "+2", "+3"]);
    assert_eq!(translations[0].1.protein, "MK*");
}

#[test]
fn test_table_2_mitochondrial_aga_is_stop() {
    let t = Translator::new(2, false, false).unwrap();
    let r = t.translate("ATGAAAAGA").unwrap();
    assert!(r.protein.ends_with('*'));
    assert_eq!(r.end_positions, vec![2]);
}

#[test]
fn test_table_2_ata_is_alt_initiator() {
    let default = Translator::new(2, false, false).unwrap();
    let alt = Translator::new(2, false, true).unwrap();
    assert!(default
        .translate("ATAAAATAA")
        .unwrap()
        .start_positions
        .is_empty());
    assert!(alt
        .translate("ATAAAATAA")
        .unwrap()
        .start_positions
        .contains(&0));
}

#[test]
fn test_invalid_table_raises() {
    assert!(matches!(
        Translator::new(999, false, false),
        Err(Td2Error::IllegalTable(999))
    ));
}

#[test]
fn test_stopless_tables_warn() {
    // Port of the capsys assertion: warning text contains "does not contain stop codons".
    let warning = stopless_warning(27).expect("table 27 warns");
    assert!(warning.contains("does not contain stop codons"));
    assert_eq!(warning, "[WARNING] Table 27 does not contain stop codons");
    assert!(stopless_warning(1).is_none());
    assert!(Translator::new(27, false, false).is_ok());
}

#[test]
fn test_legal_tables_matches_paper() {
    assert_eq!(legal_tables().len(), 26);
}

#[test]
fn test_one_to_three_letter_covers_all_aas() {
    for aa in "ACDEFGHIKLMNPQRSTVWY".chars() {
        assert_ne!(one_to_three_letter(aa), "Unk");
    }
    assert_eq!(one_to_three_letter('*'), "Ter");
    assert_eq!(one_to_three_letter('X'), "Unk");
}

#[test]
fn test_standardize_sequence_truncation_and_uppercase() {
    assert_eq!(standardize_sequence("atgaaat"), "ATGAAA");
    assert_eq!(standardize_sequence("AU"), "");
    assert_eq!(standardize_sequence("AUG"), "ATG");
}

#[test]
fn test_every_listed_table_loads() {
    for num in legal_tables() {
        let code = td2rs_core::tables::get_table(num).unwrap();
        // ATG maps to M (or I is not possible in our static tables; check M for all but known cases)
        let idx = td2rs_core::tables::codon_index(b'A', b'T', b'G').unwrap();
        assert!(code.aa[idx] == b'M' || code.aa[idx] == b'I');
        assert!(ncbi_table_name(num).is_some());
    }
}

// ---------- ambiguous-codon coverage (ambiguous_codon_test.py semantics) ----------

#[test]
fn test_ambiguous_codon_table_semantics() {
    let code = td2rs_core::tables::get_table(1).unwrap();
    let cases: [(&[u8], u8); 10] = [
        (b"TAR", b'*'), // TAA/TAG -> stop
        (b"TRA", b'*'), // TAA/TGA -> stop
        (b"GCN", b'A'), // all GCx -> Ala
        (b"ATH", b'I'), // ATA/ATC/ATT -> Ile
        (b"AAR", b'K'),
        (b"TGY", b'C'),
        (b"MGA", b'R'),
        (b"YTA", b'L'),
        (b"NNN", b'X'), // not in JSON -> dict.get default X
        (b"ATN", b'X'), // ATG vs others differ -> X
    ];
    for (codon, expected) in cases {
        let idx = td2rs_core::tables::codon_index(codon[0], codon[1], codon[2]).unwrap();
        assert_eq!(code.aa[idx], expected, "codon {codon:?}");
    }
    // Initiator priority over stop is exercised via translate():
    // a codon present in initiators never lands in end_positions.
    let r = t1().translate("ATGTAA").unwrap();
    assert_eq!(r.start_positions, vec![0]);
    assert_eq!(r.end_positions, vec![1]);
}

// ---------- test_find_orfs.py ----------

#[test]
fn test_complete_orf_returned() {
    let (protein, orfs) = find(&t1().find_orfs("AAAATGAAAAAATAAAAA", false, false, true, false));
    assert_eq!(protein, "KMKK*K");
    assert_eq!(orfs.len(), 1);
    assert_eq!(
        (orfs[0].start, orfs[0].end, orfs[0].orf_type),
        (1, 5, OrfType::Complete)
    );
}

#[test]
fn test_no_orf_without_partials_when_no_start() {
    let (_, orfs) = find(&t1().find_orfs("AAAAAATAAAAA", false, false, true, false));
    assert!(orfs.is_empty());
}

#[test]
fn test_five_prime_partial_emitted() {
    let (protein, orfs) = find(&t1().find_orfs("AAAAAATAAAAAATGAAATAA", true, false, true, false));
    assert_eq!(protein, "KK*KMK*");
    assert!(orfs
        .iter()
        .any(|o| (o.start, o.end, o.orf_type) == (0, 3, OrfType::FivePrimePartial)));
    assert!(orfs
        .iter()
        .any(|o| (o.start, o.end, o.orf_type) == (4, 7, OrfType::Complete)));
}

#[test]
fn test_three_prime_partial_emitted() {
    let (protein, orfs) = find(&t1().find_orfs("AAAATGAAAAAA", false, true, true, false));
    assert_eq!(protein, "KMKK");
    assert_eq!(orfs.len(), 1);
    assert_eq!(
        (orfs[0].start, orfs[0].end, orfs[0].orf_type),
        (1, 4, OrfType::ThreePrimePartial)
    );
}

#[test]
fn test_internal_orf_when_no_starts_and_no_stops() {
    let (protein, orfs) = find(&t1().find_orfs("AAAAAAAAA", true, true, true, false));
    assert_eq!(protein, "KKK");
    assert_eq!(orfs.len(), 1);
    assert_eq!(
        (orfs[0].start, orfs[0].end, orfs[0].orf_type),
        (0, 3, OrfType::Internal)
    );
}

#[test]
fn test_internal_when_start_after_protein_start_no_stop() {
    let (_, orfs) = find(&t1().find_orfs("AAAATGAAA", true, true, true, false));
    assert!(orfs
        .iter()
        .any(|o| (o.start, o.end, o.orf_type) == (0, 3, OrfType::Internal)));
}

#[test]
fn test_all_stopless_treats_every_non_stop_codon_as_start() {
    let (_, orfs) = find(&t1().find_orfs("AAAAAATAAAAA", false, false, true, true));
    assert!(orfs
        .iter()
        .any(|o| o.orf_type == OrfType::Complete && o.end == 3));
}

#[test]
fn test_overlapping_complete_orfs_share_no_stop() {
    let seq = "ATGAAATAAAAAATGGGGTAA";
    let (_, orfs) = find(&t1().find_orfs(seq, false, false, true, false));
    let completes: Vec<&Orf> = orfs
        .iter()
        .filter(|o| o.orf_type == OrfType::Complete)
        .collect();
    assert_eq!(completes.len(), 2);
    let ends: std::collections::BTreeSet<usize> = completes.iter().map(|o| o.end).collect();
    assert_eq!(ends, std::collections::BTreeSet::from([3, 7]));
}

// ---------- test_reverse_complement.py ----------

#[test]
fn test_reverse_complement_default() {
    assert_eq!(reverse_complement("GATACA"), "TGTATC");
}

#[test]
fn test_reverse_complement_n_padding() {
    assert_eq!(reverse_complement("NNNNNNA"), "TNNNNNN");
}

#[test]
fn test_reverse_complement_preserves_case() {
    assert_eq!(reverse_complement("aTGc"), "gCAt");
}

#[test]
fn test_reverse_complement_palindrome() {
    assert_eq!(reverse_complement("GAATTC"), "GAATTC");
}

#[test]
fn test_reverse_complement_empty() {
    assert_eq!(reverse_complement(""), "");
}

#[test]
fn test_complement_handles_iupac_ambiguity() {
    for (base, expected) in [
        ("R", "Y"),
        ("Y", "R"),
        ("S", "S"),
        ("W", "W"),
        ("K", "M"),
        ("M", "K"),
        ("B", "V"),
        ("V", "B"),
        ("D", "H"),
        ("H", "D"),
    ] {
        assert_eq!(complement(base), expected);
    }
}

#[test]
fn test_double_reverse_complement_is_identity() {
    let seq = "ACGTRYSWKMBDHVN";
    assert_eq!(reverse_complement(&reverse_complement(seq)), seq);
}

// ---------- test_gff.py ----------

fn rows(block: &str) -> Vec<Vec<String>> {
    block
        .trim()
        .lines()
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

#[test]
fn test_complete_orf_plus_strand_has_gene_mrna_exon_cds_and_utrs() {
    let block = create_gff_block("tx1", 300, 80, 10, 249, '+', 1, OrfType::Complete, None).unwrap();
    let r = rows(&block);
    let types: Vec<&str> = r.iter().map(|row| row[2].as_str()).collect();
    assert_eq!(
        types,
        vec![
            "gene",
            "mRNA",
            "five_prime_UTR",
            "exon",
            "CDS",
            "three_prime_UTR"
        ]
    );
    let cds = r.iter().find(|row| row[2] == "CDS").unwrap();
    assert_eq!(cds[3], "10");
    assert_eq!(cds[4], "249");
    assert_eq!(cds[6], "+");
}

#[test]
fn test_complete_orf_minus_strand_swaps_start_and_end() {
    let block = create_gff_block("tx1", 300, 80, 249, 10, '-', 1, OrfType::Complete, None).unwrap();
    let r = rows(&block);
    let cds = r.iter().find(|row| row[2] == "CDS").unwrap();
    assert!(cds[3].parse::<i64>().unwrap() < cds[4].parse::<i64>().unwrap());
    assert_eq!(cds[6], "-");
}

#[test]
fn test_partial_orfs_emit_5_and_3_prime_partial_flags() {
    let b5 = create_gff_block(
        "tx",
        300,
        50,
        1,
        150,
        '+',
        1,
        OrfType::FivePrimePartial,
        None,
    )
    .unwrap();
    let b3 = create_gff_block(
        "tx",
        300,
        50,
        10,
        300,
        '+',
        1,
        OrfType::ThreePrimePartial,
        None,
    )
    .unwrap();
    assert!(b5.contains("5_prime_partial=true"));
    assert!(b3.contains("3_prime_partial=true"));
}

#[test]
fn test_internal_orf_marks_both_partial_flags() {
    let block = create_gff_block("tx", 300, 100, 1, 300, '+', 1, OrfType::Internal, None).unwrap();
    assert!(block.contains("5_prime_partial=true"));
    assert!(block.contains("3_prime_partial=true"));
    assert!(!block.contains("five_prime_UTR"));
    assert!(!block.contains("three_prime_UTR"));
}

#[test]
fn test_invalid_orf_type_raises() {
    assert!(matches!(
        OrfType::from_str_strict("bogus"),
        Err(Td2Error::InvalidOrfType(_))
    ));
}

#[test]
fn test_get_genetic_code_uses_alt_suffix() {
    assert_eq!(get_genetic_code(1, false), "the standard code");
    assert_eq!(get_genetic_code(1, true), "the standard code_alt");
}

// ---------- test_find_orfs_real.py ----------

const NM_000014_6: &str = concat!(
    "GGGACCAGATGGATTGTAGGGAGTAGGGTACAATACAGTCTGTTCTCCTCCAGCTCCTTC",
    "TTTCTGCAACATGGGGAAGAACAAACTCCTTCATCCAAGTCTGGTTCTTCTCCTCTTGGT",
    "CCTCCTGCCCACAGACGCCTCAGTCTCTGGAAAACCGCAGTATATGGTTCTGGTCCCCTC",
    "CCTGCTCCACACTGAGACCACTGAGAAGGGCTGTGTCCTTCTGAGCTACCTGAATGAGAC",
    "AGTGACTGTAAGTGCTTCCTTGGAGTCTGTCAGGGGAAACAGGAGCCTCTTCACTGACCT",
    "GGAGGCGGAGAATGACGTACTCCACTGTGTCGCCTTCGCTGTCCCAAAGTCTTCATCCAA",
    "TGAGGAGGTAATGTTCCTCACTGTCCAAGTGAAAGGACCAACCCAAGAATTTAAGAAGCG",
    "GACCACAGTGATGGTTAAGAACGAGGACAGTCTGGTCTTTGTCCAGACAGACAAATCAAT",
    "CTACAAACCAGGGCAGACAGTGAAATTTCGTGTTGTCTCCATGGATGAAAACTTTCACCC",
    "CCTGAATGAGTTGATTCCACTAGTATACATTCAGGATCCCAAAGGAAATCGCATCGCACA",
    "ATGGCAGAGTTTCCAGTTAGAGGGTGGCCTCAAGCAATTTTCTTTTCCCCTCTCATCAGA",
    "GCCCTTCCAGGGCTCCTACAAGGTGGTGGTACAGAAGAAATCAGGTGGAAGGACAGAGCA",
    "CCCTTTCACCGTGGAGGAATTTGTTCTTCCCAAGTTTGAAGTACAAGTAACAGTGCCAAA",
    "GATAATCACCATCTTGGAAGAAGAGATGAATGTATCAGTGTGTGGCCTATACACATATGG",
    "GAAGCCTGTCCCTGGACATGTGACTGTGAGCATTTGCAGAAAGTATAGTGACGCTTCCGA",
    "CTGCCACGGTGAAGATTCACAGGCTTTCTGTGAGAAATTCAGTGGACAGCTAAACAGCCA",
    "TGGCTGCTTCTATCAGCAAGTAAAAACCAAGGTCTTCCAGCTGAAGAGGAAGGAGTATGA",
);

#[test]
fn test_find_orfs_returns_six_frames_with_complete_a2m_start() {
    let translator = t1();
    let frames =
        find_orfs_6frames(NM_000014_6, &translator, 100, 100, 1.1, false, false, false).unwrap();
    assert_eq!(frames.len(), 6);
    assert_eq!(frames.iter().filter(|f| f.strand == '+').count(), 3);
    assert_eq!(frames.iter().filter(|f| f.strand == '-').count(), 3);
    let mut found = false;
    for f in &frames {
        if f.strand != '+' {
            continue;
        }
        for orf in &f.orfs {
            let sub = f.protein[orf.start..orf.end].trim_end_matches('*');
            if sub.starts_with("MGKNKLLHPSLVLLLLVLLPTDA") {
                found = true;
            }
        }
    }
    assert!(found, "expected the canonical A2M signal-peptide ORF");
}

#[test]
fn test_strand_specific_skips_minus_strand() {
    let translator = t1();
    let frames =
        find_orfs_6frames(NM_000014_6, &translator, 100, 100, 1.1, true, false, false).unwrap();
    assert_eq!(frames.len(), 3);
    assert!(frames.iter().all(|f| f.strand == '+'));
}

#[test]
fn test_filter_len_uses_high_low_and_scale() {
    assert!(!filter_len(1000, 50, 100, 80, 1.1));
    assert!(filter_len(1000, 200, 100, 80, 1.1));
    assert!(!filter_len(1000, 90, 100, 80, 1.1));
    assert!(filter_len(200, 90, 100, 80, 1.1));
}

#[test]
fn test_calculate_start_end_strands() {
    let orf = Orf {
        start: 10,
        end: 20,
        orf_type: OrfType::Complete,
    };
    let (s, e) = calculate_start_end(&orf, 1000, '+', 1);
    assert_eq!((s, e), (31, 60));
    let (s, e) = calculate_start_end(&orf, 1000, '-', 1);
    assert_eq!(s, 1000 - 31 + 1);
    assert_eq!(e, 1000 - 60 + 1);
    assert!(s > e);
}

// ---------- review-driven regression tests (M1a critical-review) ----------

#[test]
fn test_complete_first_false_skips_nested_start() {
    // Expected values computed with TD2 v1.1.0 Python original:
    //   complete_first=True  -> [(0,4,'5prime_partial'), (1,4,'complete'), (4,7,'complete')]
    //   complete_first=False -> [(0,4,'5prime_partial'), (4,7,'complete')]
    let seq = "AAAATGAAATAAATGAAATAA"; // K M K * M K *
    let t = t1();
    let (protein, orfs) = find(&t.find_orfs(seq, true, false, true, false));
    assert_eq!(protein, "KMK*MK*");
    let trip: Vec<(usize, usize, OrfType)> =
        orfs.iter().map(|o| (o.start, o.end, o.orf_type)).collect();
    assert_eq!(
        trip,
        vec![
            (0, 4, OrfType::FivePrimePartial),
            (1, 4, OrfType::Complete),
            (4, 7, OrfType::Complete),
        ]
    );
    let (_, orfs_cf) = find(&t.find_orfs(seq, true, false, false, false));
    let trip_cf: Vec<(usize, usize, OrfType)> = orfs_cf
        .iter()
        .map(|o| (o.start, o.end, o.orf_type))
        .collect();
    assert_eq!(
        trip_cf,
        vec![(0, 4, OrfType::FivePrimePartial), (4, 7, OrfType::Complete),]
    );
}

#[test]
fn test_non_ascii_input_never_panics() {
    // Python behavior: standardize_sequence("éé") == "" (2 chars < 3);
    // translate("ATGééé") -> ValueError "Sequence ATGÉÉÉ contains illegal letters".
    assert_eq!(standardize_sequence("éé"), "");
    let err = t1().translate("ATGééé").unwrap_err();
    assert!(matches!(err, Td2Error::IllegalLetters(ref s) if s == "ATGÉÉÉ"));
    // rc/complement are char-wise in Python and pass non-ASCII through.
    assert_eq!(reverse_complement("ATGé"), "éCAT");
    assert_eq!(complement("éA"), "éT");
}

#[test]
fn test_write_gff_block_matches_allocating_reference() {
    let mut map = std::collections::BTreeMap::new();
    map.insert("tx1".to_string(), "GENE.custom".to_string());
    let types = [
        OrfType::Complete,
        OrfType::FivePrimePartial,
        OrfType::ThreePrimePartial,
        OrfType::Internal,
    ];
    for (start, end) in [(1, 300), (10, 249), (1, 249), (10, 300)] {
        for strand in ['+', '-'] {
            for orf_type in types {
                for with_map in [false, true] {
                    let map_ref = with_map.then_some(&map);
                    let expected =
                        create_gff_block("tx1", 300, 80, start, end, strand, 2, orf_type, map_ref)
                            .unwrap();
                    let mut actual = String::new();
                    write_gff_block(
                        &mut actual,
                        "tx1",
                        300,
                        80,
                        start,
                        end,
                        strand,
                        2,
                        orf_type,
                        map_ref,
                    )
                    .unwrap();
                    assert_eq!(
                        actual, expected,
                        "start={start} end={end} strand={strand} type={orf_type:?} map={with_map}"
                    );
                }
            }
        }
    }
}

#[test]
fn m2_rna_minus_strand_preserves_td2_complement_order() {
    let tr = Translator::new(1, false, false).unwrap();
    let frames = find_orfs_6frames("AUG", &tr, 0, 0, 1.1, false, false, false).unwrap();
    assert_eq!(frames[0].protein, "M");
    assert_eq!(frames[3].protein, "L");
    let reference = frames
        .iter()
        .map(|f| {
            let raw = match f.strand {
                '+' => "AUG".to_string(),
                '-' => reverse_complement("AUG"),
                _ => unreachable!(),
            };
            let i = (f.frame - 1) as usize;
            tr.find_orfs(raw.get(i..).unwrap_or(""), true, true, true, false)
                .unwrap()
                .0
        })
        .collect::<Vec<_>>();
    let actual = frames.iter().map(|f| f.protein.clone()).collect::<Vec<_>>();
    assert_eq!(actual, reference);
}

#[test]
fn m2_illegal_letter_error_uses_only_complete_codons() {
    let tr = Translator::new(1, false, false).unwrap();
    let err = match find_orfs_6frames("ATGZZZAAAC", &tr, 0, 0, 1.1, false, false, false) {
        Err(e) => e.to_string(),
        Ok(_) => panic!("illegal codon unexpectedly accepted"),
    };
    assert_eq!(err, "Sequence ATGZZZAAA contains illegal letters");
}
