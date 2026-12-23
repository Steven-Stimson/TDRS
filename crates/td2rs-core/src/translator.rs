// Port of TD2/translator.py (TD2 v1.1.0). Branch-for-branch parity is the contract;
// see docs/SEMANTIC_FREEZE.md A1-A3.
use crate::tables::{get_table, legal_tables, stopless_tables, GeneticCode};
use std::fmt;

#[derive(Debug)]
pub enum Td2Error {
    IllegalTable(u16),
    IllegalLetters(String),
    InvalidOrfType(String),
}

impl fmt::Display for Td2Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Td2Error::IllegalTable(t) => write!(f, "Table {t} is not a legal table"),
            Td2Error::IllegalLetters(s) => write!(f, "Sequence {s} contains illegal letters"),
            Td2Error::InvalidOrfType(t) => write!(f, "Invalid ORF type: {t}"),
        }
    }
}

impl std::error::Error for Td2Error {}

/// standardize_sequence: upper() -> strip() -> truncate to multiple of 3 -> U->T.
/// Sequences shorter than one codon standardize to "".
/// ASCII fast path; non-ASCII input takes a char-safe slow path replicating
/// Python's Unicode upper()/len()/slicing semantics (no panics on bad input).
pub fn standardize_sequence(sequence: &str) -> String {
    if sequence.is_ascii() {
        let upper = sequence.to_ascii_uppercase();
        let trimmed = upper.trim();
        let length = trimmed.len();
        if length < 3 {
            return String::new();
        }
        let truncated = &trimmed[..length - (length % 3)];
        return truncated.replace('U', "T");
    }
    let upper: String = sequence.chars().flat_map(|c| c.to_uppercase()).collect();
    let trimmed = upper.trim();
    let n = trimmed.chars().count();
    if n < 3 {
        return String::new();
    }
    let truncated: String = trimmed.chars().take(n - n % 3).collect();
    truncated.replace('U', "T")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OrfType {
    Complete,
    FivePrimePartial,
    ThreePrimePartial,
    Internal,
}

impl OrfType {
    pub fn as_str(&self) -> &'static str {
        match self {
            OrfType::Complete => "complete",
            OrfType::FivePrimePartial => "5prime_partial",
            OrfType::ThreePrimePartial => "3prime_partial",
            OrfType::Internal => "internal",
        }
    }

    /// Mirrors the Python ValueError on invalid ORF types (test_gff.py).
    pub fn from_str_strict(s: &str) -> Result<Self, Td2Error> {
        match s {
            "complete" => Ok(OrfType::Complete),
            "5prime_partial" => Ok(OrfType::FivePrimePartial),
            "3prime_partial" => Ok(OrfType::ThreePrimePartial),
            "internal" => Ok(OrfType::Internal),
            other => Err(Td2Error::InvalidOrfType(other.to_string())),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Orf {
    pub start: usize, // 0-based codon index (inclusive)
    pub end: usize,   // 0-based codon index (exclusive; includes the stop codon for complete ORFs)
    pub orf_type: OrfType,
}

impl Orf {
    fn new(start: usize, end: usize, orf_type: OrfType) -> Self {
        Orf {
            start,
            end,
            orf_type,
        }
    }
}

#[derive(Debug)]
pub struct Translation {
    pub protein: String,
    pub start_positions: Vec<usize>,
    pub end_positions: Vec<usize>,
}

/// Reusable allocation workspace for the M2 streaming hot path. Contents are
/// valid only for the current frame; callers format that frame before reuse.
#[derive(Default)]
pub struct OrfWorkspace {
    pub protein: String,
    pub start_positions: Vec<usize>,
    pub end_positions: Vec<usize>,
    pub orfs: Vec<Orf>,
}

pub struct Translator {
    pub table_num: u16,
    pub three_letter: bool,
    pub alt_start: bool,
    code: &'static GeneticCode,
}

impl Translator {
    pub fn new(table: u16, three_letter: bool, alt_start: bool) -> Result<Self, Td2Error> {
        if !legal_tables().contains(&table) {
            return Err(Td2Error::IllegalTable(table));
        }
        if stopless_tables().contains(&table) {
            if let Some(warning) = stopless_warning(table) {
                println!("{warning}");
            }
        }
        Ok(Translator {
            table_num: table,
            three_letter,
            alt_start,
            code: get_table(table).unwrap(),
        })
    }

    #[inline]
    fn initiator_bitmap(&self) -> &'static [u8; 3375] {
        if self.alt_start {
            self.code.complete_initiators
        } else {
            self.code.initiators
        }
    }
    #[inline]
    fn initiator_mask(&self) -> u16 {
        if self.alt_start {
            1 << 9
        } else {
            1 << 8
        }
    }

    /// translate(): per-codon table lookup; initiator test has priority over stop.
    pub fn translate(&self, sequence: &str) -> Result<Translation, Td2Error> {
        let dna = standardize_sequence(sequence);
        if !dna.is_ascii() {
            return Err(Td2Error::IllegalLetters(dna));
        }
        self.translate_normalized_ascii(&dna)
    }

    fn translate_normalized_ascii(&self, dna: &str) -> Result<Translation, Td2Error> {
        let mut ws = OrfWorkspace::default();
        self.translate_normalized_ascii_into(dna, &mut ws)?;
        Ok(Translation {
            protein: ws.protein,
            start_positions: ws.start_positions,
            end_positions: ws.end_positions,
        })
    }

    /// Translate into retained allocations. Illegal-letter checking is fused
    /// with codon lookup, and the error contains the complete standardized
    /// frame exactly like TD2's pre-validation error.
    fn translate_normalized_ascii_into(
        &self,
        dna: &str,
        ws: &mut OrfWorkspace,
    ) -> Result<(), Td2Error> {
        let initiators = self.initiator_bitmap();
        let initiator_mask = self.initiator_mask();
        let usable = dna.len() - dna.len() % 3;
        let bytes = &dna.as_bytes()[..usable];
        ws.protein.clear();
        ws.start_positions.clear();
        ws.end_positions.clear();
        ws.protein.reserve(bytes.len() / 3);

        for (codon_no, i) in (0..bytes.len()).step_by(3).enumerate() {
            let a = crate::tables::base_index(bytes[i]);
            let b = crate::tables::base_index(bytes[i + 1]);
            let c = crate::tables::base_index(bytes[i + 2]);
            let (Some(a), Some(b), Some(c)) = (a, b, c) else {
                return Err(Td2Error::IllegalLetters(dna[..usable].to_string()));
            };
            let (aa, is_start) = if (a | b | c) < 4 {
                let descriptor = self.code.canonical[(a << 4) | (b << 2) | c];
                (descriptor as u8, descriptor & initiator_mask != 0)
            } else {
                let idx = a * 225 + b * 15 + c;
                (self.code.aa[idx], initiators[idx] == 1)
            };
            if is_start {
                ws.start_positions.push(codon_no);
            } else if aa == b'*' {
                ws.end_positions.push(codon_no);
            }
            if self.three_letter {
                ws.protein.push_str(one_to_three_letter(aa as char));
            } else {
                // aa is always ASCII and the retained String contains only ASCII.
                unsafe { ws.protein.as_mut_vec().push(aa) };
            }
        }
        Ok(())
    }

    /// find_orfs(): direct port of the TD2 two-pointer state machine.
    /// Note: like the Python original, `all_stopless` uses len(sequence)/3 of the
    /// *input* argument (pre-standardization); translate() standardizes internally.
    pub fn find_orfs(
        &self,
        sequence: &str,
        five_prime_partial: bool,
        three_prime_partial: bool,
        complete_first: bool,
        all_stopless: bool,
    ) -> Result<(String, Vec<Orf>), Td2Error> {
        let translation = self.translate(sequence)?;
        self.find_orfs_from_translation(
            translation,
            sequence.len(),
            five_prime_partial,
            three_prime_partial,
            complete_first,
            all_stopless,
        )
    }

    /// M2 fast path for a normalized full-length ASCII transcript slice. The
    /// original (pre-normalization) frame length is passed separately because
    /// TD2's all_stopless branch uses len(sequence)/3 before standardization.
    pub(crate) fn find_orfs_normalized_ascii(
        &self,
        sequence: &str,
        original_sequence_len: usize,
        five_prime_partial: bool,
        three_prime_partial: bool,
        complete_first: bool,
        all_stopless: bool,
    ) -> Result<(String, Vec<Orf>), Td2Error> {
        let translation = self.translate_normalized_ascii(sequence)?;
        self.find_orfs_from_translation(
            translation,
            original_sequence_len,
            five_prime_partial,
            three_prime_partial,
            complete_first,
            all_stopless,
        )
    }

    /// M2 zero-reallocation variant. The workspace is cleared logically but its
    /// String/Vec capacities survive across frames, transcripts and chunks.
    pub fn find_orfs_normalized_ascii_reuse(
        &self,
        sequence: &str,
        original_sequence_len: usize,
        five_prime_partial: bool,
        three_prime_partial: bool,
        complete_first: bool,
        all_stopless: bool,
        ws: &mut OrfWorkspace,
    ) -> Result<(), Td2Error> {
        self.translate_normalized_ascii_into(sequence, ws)?;
        Self::build_orfs(
            original_sequence_len,
            five_prime_partial,
            three_prime_partial,
            complete_first,
            all_stopless,
            ws,
        );
        Ok(())
    }

    /// Indexed hot path: base indices are computed once per strand by the
    /// caller and shared by all three frames. Invalid bytes remain u8::MAX and
    /// produce the same per-frame IllegalLetters error as the original path.
    /// `base_indices` must contain only IUPAC indices 0..=14 or u8::MAX;
    /// debug builds reject any other synthetic values.
    pub fn find_orfs_indexed_ascii_reuse(
        &self,
        sequence: &str,
        base_indices: &[u8],
        original_sequence_len: usize,
        five_prime_partial: bool,
        three_prime_partial: bool,
        complete_first: bool,
        all_stopless: bool,
        ws: &mut OrfWorkspace,
    ) -> Result<(), Td2Error> {
        assert_eq!(sequence.len(), base_indices.len());
        debug_assert!(base_indices.iter().all(|&i| i <= 14 || i == u8::MAX));
        self.translate_indexed_ascii_into(sequence, base_indices, ws)?;
        Self::build_orfs(
            original_sequence_len,
            five_prime_partial,
            three_prime_partial,
            complete_first,
            all_stopless,
            ws,
        );
        Ok(())
    }

    fn translate_indexed_ascii_into(
        &self,
        dna: &str,
        base_indices: &[u8],
        ws: &mut OrfWorkspace,
    ) -> Result<(), Td2Error> {
        let initiators = self.initiator_bitmap();
        let initiator_mask = self.initiator_mask();
        let usable = dna.len() - dna.len() % 3;
        ws.protein.clear();
        ws.start_positions.clear();
        ws.end_positions.clear();
        ws.protein.reserve(usable / 3);
        for (codon_no, i) in (0..usable).step_by(3).enumerate() {
            let a = base_indices[i] as usize;
            let b = base_indices[i + 1] as usize;
            let c = base_indices[i + 2] as usize;
            if (a | b | c) == u8::MAX as usize {
                return Err(Td2Error::IllegalLetters(dna[..usable].to_string()));
            }
            let (aa, is_start) = if (a | b | c) < 4 {
                let descriptor = self.code.canonical[(a << 4) | (b << 2) | c];
                (descriptor as u8, descriptor & initiator_mask != 0)
            } else {
                let idx = a * 225 + b * 15 + c;
                (self.code.aa[idx], initiators[idx] == 1)
            };
            if is_start {
                ws.start_positions.push(codon_no);
            } else if aa == b'*' {
                ws.end_positions.push(codon_no);
            }
            if self.three_letter {
                ws.protein.push_str(one_to_three_letter(aa as char));
            } else {
                unsafe { ws.protein.as_mut_vec().push(aa) };
            }
        }
        Ok(())
    }

    fn find_orfs_from_translation(
        &self,
        translation: Translation,
        original_sequence_len: usize,
        five_prime_partial: bool,
        three_prime_partial: bool,
        complete_first: bool,
        all_stopless: bool,
    ) -> Result<(String, Vec<Orf>), Td2Error> {
        let mut ws = OrfWorkspace {
            protein: translation.protein,
            start_positions: translation.start_positions,
            end_positions: translation.end_positions,
            orfs: Vec::new(),
        };
        Self::build_orfs(
            original_sequence_len,
            five_prime_partial,
            three_prime_partial,
            complete_first,
            all_stopless,
            &mut ws,
        );
        Ok((ws.protein, ws.orfs))
    }

    fn build_orfs(
        original_sequence_len: usize,
        five_prime_partial: bool,
        three_prime_partial: bool,
        complete_first: bool,
        all_stopless: bool,
        ws: &mut OrfWorkspace,
    ) {
        ws.orfs.clear();
        if all_stopless {
            let n = original_sequence_len / 3;
            ws.start_positions = (0..n).filter(|i| !ws.end_positions.contains(i)).collect();
        }
        let protein_len = ws.protein.len();
        let start_positions = &ws.start_positions;
        let end_positions = &ws.end_positions;
        let orfs = &mut ws.orfs;
        let mut cur_pos: i64 = -1;
        let mut start_index = 0usize;
        let mut end_index = 0usize;

        if start_positions.is_empty() {
            if five_prime_partial && !end_positions.is_empty() {
                orfs.push(Orf::new(0, end_positions[0] + 1, OrfType::FivePrimePartial));
            } else if five_prime_partial && three_prime_partial && end_positions.is_empty() {
                orfs.push(Orf::new(0, protein_len, OrfType::Internal));
            }
            return;
        } else if end_positions.is_empty() {
            if five_prime_partial && three_prime_partial && start_positions[0] != 0 {
                orfs.push(Orf::new(0, protein_len, OrfType::Internal));
            } else if three_prime_partial {
                orfs.push(Orf::new(
                    start_positions[0],
                    protein_len,
                    OrfType::ThreePrimePartial,
                ));
            }
            return;
        }

        if five_prime_partial && start_positions[0] > 0 {
            orfs.push(Orf::new(0, end_positions[0] + 1, OrfType::FivePrimePartial));
            if !complete_first {
                cur_pos = end_positions[end_index] as i64;
            }
        }

        while start_index < start_positions.len() && end_index < end_positions.len() {
            if (start_positions[start_index] as i64) <= cur_pos {
                start_index += 1;
            } else if end_positions[end_index] <= start_positions[start_index] {
                end_index += 1;
            } else {
                orfs.push(Orf::new(
                    start_positions[start_index],
                    end_positions[end_index] + 1,
                    OrfType::Complete,
                ));
                cur_pos = end_positions[end_index] as i64;
            }
        }

        if three_prime_partial && start_index < start_positions.len() {
            orfs.push(Orf::new(
                start_positions[start_index],
                protein_len,
                OrfType::ThreePrimePartial,
            ));
        }
    }
}

/// stopless-table warning text (TD2 prints it to stdout on Translator init).
pub fn stopless_warning(table: u16) -> Option<String> {
    if stopless_tables().contains(&table) {
        Some(format!(
            "[WARNING] Table {table} does not contain stop codons"
        ))
    } else {
        None
    }
}

impl Translator {
    /// translate_three_frames(): frames labelled "+1"/"+2"/"+3" (or "-" with strand='-').
    pub fn translate_three_frames(
        &self,
        sequence: &str,
        strand: char,
    ) -> Result<Vec<(String, Translation)>, Td2Error> {
        let mut out = Vec::with_capacity(3);
        for frame in 0..3usize {
            let frame_seq = sequence.get(frame..).unwrap_or("");
            let tr = self.translate(frame_seq)?;
            out.push((format!("{strand}{}", frame + 1), tr));
        }
        Ok(out)
    }
}

pub fn one_to_three_letter(aa: char) -> &'static str {
    match aa {
        'A' => "Ala",
        'R' => "Arg",
        'N' => "Asn",
        'D' => "Asp",
        'C' => "Cys",
        'Q' => "Gln",
        'E' => "Glu",
        'G' => "Gly",
        'H' => "His",
        'I' => "Ile",
        'L' => "Leu",
        'K' => "Lys",
        'M' => "Met",
        'F' => "Phe",
        'P' => "Pro",
        'S' => "Ser",
        'T' => "Thr",
        'W' => "Trp",
        'Y' => "Tyr",
        'V' => "Val",
        '*' => "Ter",
        _ => "Unk", // dict.get(amino_acid, 'Unk')
    }
}

#[cfg(test)]
mod canonical_table_tests {
    #[test]
    fn canonical_descriptors_match_all_full_tables() {
        for code in crate::tables::ALL_TABLES.iter() {
            for a in 0..4usize {
                for b in 0..4usize {
                    for c in 0..4usize {
                        let compact = (a << 4) | (b << 2) | c;
                        let full = a * 225 + b * 15 + c;
                        let descriptor = code.canonical[compact];
                        assert_eq!(descriptor as u8, code.aa[full]);
                        assert_eq!((descriptor & (1 << 8)) != 0, code.initiators[full] == 1);
                        assert_eq!(
                            (descriptor & (1 << 9)) != 0,
                            code.complete_initiators[full] == 1
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn indexed_frames_match_original_across_tables_and_modes() {
        let sequence = "ACGTRYSWKMBDHVNACGATGGCTTAAACGTTTAGNNATGATGATGATGTAA";
        let normalized = crate::translator::standardize_sequence(sequence);
        let indices: Vec<u8> = normalized
            .bytes()
            .map(|b| crate::tables::base_index(b).unwrap_or(u8::MAX as usize) as u8)
            .collect();
        for table in crate::tables::legal_tables() {
            for alt_start in [false, true] {
                for all_stopless in [false, true] {
                    let translator =
                        crate::translator::Translator::new(table, false, alt_start).unwrap();
                    let (protein, orfs) = translator
                        .find_orfs(sequence, true, true, true, all_stopless)
                        .unwrap();
                    let mut ws = crate::translator::OrfWorkspace::default();
                    translator
                        .find_orfs_indexed_ascii_reuse(
                            &normalized,
                            &indices,
                            normalized.len(),
                            true,
                            true,
                            true,
                            all_stopless,
                            &mut ws,
                        )
                        .unwrap();
                    assert_eq!(
                        ws.protein, protein,
                        "table={table} alt={alt_start} stopless={all_stopless}"
                    );
                    assert_eq!(
                        ws.orfs, orfs,
                        "table={table} alt={alt_start} stopless={all_stopless}"
                    );
                }
            }
        }
    }

    #[test]
    fn indexed_frames_match_errors_and_short_boundaries() {
        let cases = [
            "",
            "A",
            "AT",
            "ATG",
            "ATGA",
            "ATGAA",
            "ATGZZZAAAC",
            "ZATGAA",
            "ATGZAA",
            "ATGAZ",
            "AATGZZ",
            "AUGAUGUAA",
        ];
        let translator = crate::translator::Translator::new(2, false, true).unwrap();
        for sequence in cases {
            let normalized = crate::translator::standardize_sequence(sequence);
            let indices: Vec<u8> = normalized
                .bytes()
                .map(|b| crate::tables::base_index(b).unwrap_or(u8::MAX as usize) as u8)
                .collect();
            for frame in 0..3usize {
                let frame_seq = normalized.get(frame..).unwrap_or("");
                let frame_indices = indices.get(frame..).unwrap_or(&[]);
                for complete_first in [false, true] {
                    for all_stopless in [false, true] {
                        let mut expected = crate::translator::OrfWorkspace::default();
                        let mut actual = crate::translator::OrfWorkspace::default();
                        let old = translator.find_orfs_normalized_ascii_reuse(
                            frame_seq,
                            normalized.len().saturating_sub(frame),
                            true,
                            true,
                            complete_first,
                            all_stopless,
                            &mut expected,
                        );
                        let new = translator.find_orfs_indexed_ascii_reuse(
                            frame_seq,
                            frame_indices,
                            normalized.len().saturating_sub(frame),
                            true,
                            true,
                            complete_first,
                            all_stopless,
                            &mut actual,
                        );
                        match (old, new) {
                            (Ok(()), Ok(())) => {
                                assert_eq!(actual.protein, expected.protein);
                                assert_eq!(actual.orfs, expected.orfs);
                            }
                            (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
                            pair => panic!(
                                "old/new result mismatch for {sequence:?} frame={frame}: {pair:?}"
                            ),
                        }
                    }
                }
            }
        }
    }
}
