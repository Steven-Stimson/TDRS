//! tdrs-v7-core: TransDecoder v7.0.0 specific adapters over td2rs-core.
//!
//! Only v7 differences live here: genetic-code name mapping (TransDecoder
//! names -> NCBI table numbers) and v7 translation semantics
//! (uppercase, U->T, unknown codon -> X, trailing partial codon dropped).
//!
//! DESIGN DECISIONS (critical-review 2026-12-21):
//! * Reuse scope = td2rs-core genetic-code TABLES only. The translation
//!   loop is a v7 adapter on purpose: td2rs_core::Translator::translate
//!   expands IUPAC codons through its 3375-entry table and offers
//!   alt_start semantics, whereas v7 Nuc_translator.pm maps ANY
//!   non-ACGT codon to 'X' with no IUPAC expansion and no alt-start
//!   rewriting. Sharing that translator would change v7 science.
//! * reverse_complement from td2rs-core is NOT used anywhere in TDRS:
//!   it complements B<->V and D<->H, while v7 Perl leaves B/D/H/V (and
//!   every other non-ACGTYRKM/U character) unchanged. Use
//!   reverse_complement_v7 for all nucleotide-level paths.

pub use td2rs_core::tables::{codon_index, get_table, legal_tables};

pub mod fasta;
pub mod scanner;

/// v7 reverse_complement(): Nuc_translator.pm
/// `$rc =~ tr/ACGTacgtyrkmYRKMUu/TGCAtgcarymkRYMKAa/;`
/// Only ACGT/YRKM (both cases) and U are complemented; every other byte
/// (including B/D/H/V/W/S/N/X) passes through unchanged.
pub fn reverse_complement_v7(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            b'y' => b'r',
            b'r' => b'y',
            b'k' => b'm',
            b'm' => b'k',
            b'Y' => b'R',
            b'R' => b'Y',
            b'K' => b'M',
            b'M' => b'K',
            b'U' => b'A',
            b'u' => b'a',
            other => other,
        })
        .map(char::from)
        .collect()
}

/// Strict CLI genetic-code validation. The v7 module layer accepts ONLY the
/// 24 canonical names; the LongOrfs/Predict layer additionally normalizes
/// the lowercase default "universal" to "Universal" (see
/// decoy_qvalues.pl read_longorfs_params). Anything else must be rejected
/// with the same behaviour as the Perl CLI, not silently normalized.
pub fn validate_genetic_code_cli(name: &str) -> Result<u16, String> {
    match name {
        "universal" => Ok(1),
        _ if TRANSDECODER_CODE_NAMES.contains(&name) => {
            Ok(transdecoder_code_to_ncbi(name).expect("listed name is mapped"))
        }
        _ => Err(format!(
            "Sorry, {name} is not currently supported or recognized."
        )),
    }
}

/// Map a TransDecoder v7 genetic-code name to the NCBI table number whose
/// codon assignments replicate PerlLib/Nuc_translator.pm.
///
/// Names and groupings follow %SUPPORTED_GENETIC_CODES and
/// use_specified_genetic_code()/_set_mitochondrial_code() in
/// reference/TransDecoder-v7.0.0/PerlLib/Nuc_translator.pm.
/// The caller-facing name "universal" (lowercase, as written by
/// TransDecoder.LongOrfs -G universal) is normalized to "Universal".
pub fn transdecoder_code_to_ncbi(name: &str) -> Option<u16> {
    let normalized = if name.eq_ignore_ascii_case("universal") {
        "Universal"
    } else {
        name
    };
    Some(match normalized {
        "Universal" => 1,
        // Nuc_translator.pm: Tetrahymena|Acetabularia|Ciliate|Dasycladacean|Hexamita
        // all set UAA/UAG = Q (NCBI table 6 behaviour).
        "Tetrahymena" | "Acetabularia" | "Ciliate" | "Dasycladacean" | "Hexamita" => 6,
        "Candida" => 12,                // CUG = S
        "Euplotid" => 10,               // UGA = C
        "SR1_Gracilibacteria" => 25,    // UGA = G
        "Pachysolen_tannophilus" => 26, // CUG = A
        "Mesodinium" => 29,             // UAA/UAG = Y
        "Peritrich" => 30,              // UAA/UAG = E
        "Mitochondrial-Vertebrates" => 2,
        "Mitochondrial-Yeast" => 3,
        "Mitochondrial-Protozoan" => 4,
        "Mitochondrial-Invertebrates" => 5,
        "Mitochondrial-Echinoderm" | "Mitochondrial-Flatworm" => 9,
        "Mitochondrial-Ascidian" => 13,
        "Mitochondrial-Chlorophycean" => 16,
        "Mitochondrial-Trematode" => 21,
        "Mitochondrial-Scenedesmus_obliquus" => 22,
        "Mitochondrial-Thraustochytrium" => 23,
        "Mitochondrial-Pterobranchia" => 24,
        _ => return None,
    })
}

/// All 24 TransDecoder v7 supported genetic-code names, sorted (same order as
/// Perl `sort keys %SUPPORTED_GENETIC_CODES`).
pub const TRANSDECODER_CODE_NAMES: [&str; 24] = [
    "Acetabularia",
    "Candida",
    "Ciliate",
    "Dasycladacean",
    "Euplotid",
    "Hexamita",
    "Mesodinium",
    "Mitochondrial-Ascidian",
    "Mitochondrial-Chlorophycean",
    "Mitochondrial-Echinoderm",
    "Mitochondrial-Flatworm",
    "Mitochondrial-Invertebrates",
    "Mitochondrial-Protozoan",
    "Mitochondrial-Pterobranchia",
    "Mitochondrial-Scenedesmus_obliquus",
    "Mitochondrial-Thraustochytrium",
    "Mitochondrial-Trematode",
    "Mitochondrial-Vertebrates",
    "Mitochondrial-Yeast",
    "Pachysolen_tannophilus",
    "Peritrich",
    "SR1_Gracilibacteria",
    "Tetrahymena",
    "Universal",
];

/// Translate one codon (T alphabet, uppercase) with the given NCBI table.
/// Returns b'X' for any codon containing non-ACGT (IUPAC or other) bases,
/// replicating Perl: known table lookup else 'X' for 3-mers.
pub fn translate_codon_t(table_num: u16, codon: &[u8]) -> u8 {
    if codon.len() != 3 {
        return b'X';
    }
    // v7 Perl has no IUPAC expansion: any non-ACGT codon is simply absent
    // from the 64-entry table and becomes X.
    if !codon.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        return b'X';
    }
    let table = get_table(table_num).expect("legal NCBI table");
    let idx = codon_index(codon[0], codon[1], codon[2]).expect("ACGT is IUPAC-indexable");
    table.aa[idx]
}

/// v7 translate_sequence() semantics for a single frame.
///
/// * input uppercased, U converted to T
/// * `frame` 1..=6; frames 4..6 reverse-complement first (4->1, 5->2, 6->3)
/// * unknown/ambiguous codon -> 'X'; trailing 1-2 nt dropped
pub fn translate_sequence_v7(table_num: u16, sequence: &str, frame: u8) -> String {
    assert!((1..=6).contains(&frame), "frame must be 1..=6");
    let mut seq: Vec<u8> = sequence
        .as_bytes()
        .iter()
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            other => other,
        })
        .collect();
    let mut f = frame;
    if f > 3 {
        seq =
            reverse_complement_v7(std::str::from_utf8(&seq).expect("ascii sequence")).into_bytes();
        f -= 3;
    }
    let start = (f - 1) as usize;
    let mut protein = Vec::with_capacity(seq.len() / 3 + 1);
    let mut i = start;
    while i + 3 <= seq.len() {
        protein.push(translate_codon_t(table_num, &seq[i..i + 3]));
        i += 3;
    }
    String::from_utf8(protein).expect("protein is ascii")
}

/// Stop codons (T alphabet, sorted) for an NCBI table, derived from the
/// shared td2rs-core table rather than a separate hand-written list.
pub fn stop_codons_t(table_num: u16) -> Vec<String> {
    let mut stops = Vec::new();
    for b0 in b"ACGT" {
        for b1 in b"ACGT" {
            for b2 in b"ACGT" {
                let codon = [*b0, *b1, *b2];
                if translate_codon_t(table_num, &codon) == b'*' {
                    stops.push(String::from_utf8(codon.to_vec()).expect("ascii"));
                }
            }
        }
    }
    stops.sort();
    stops
}
