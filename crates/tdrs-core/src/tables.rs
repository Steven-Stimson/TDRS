// Compile-time embedded genetic-code tables (see build.rs) + NCBI table names.
// Names replicate LongOrfs.py ncbi_table_mapping exactly, including the
// trailing space in table 15 ("Blepharisma Nuclear Code ").

pub struct GeneticCode {
    pub num: u16,
    pub aa: &'static [u8; 3375],
    pub initiators: &'static [u8; 3375],
    pub complete_initiators: &'static [u8; 3375],
    /// Low byte = amino acid; bit 8 = normal initiator; bit 9 = alt initiator.
    /// Canonical ACG(T) codons use a compact 64-entry hot-path table.
    pub canonical: &'static [u16; 64],
}

include!(concat!(env!("OUT_DIR"), "/tables_generated.rs"));

pub const NCBI_TABLE_NAMES: [(u16, &str); 26] = [
    (1, "The Standard Code"),
    (2, "The Vertebrate Mitochondrial Code"),
    (3, "The Yeast Mitochondrial Code"),
    (4, "The Mold, Protozoan, and Coelenterate Mitochondrial Code and the Mycoplasma/Spiroplasma Code"),
    (5, "The Invertebrate Mitochondrial Code"),
    (6, "The Ciliate, Dasycladacean and Hexamita Nuclear Code"),
    (9, "The Echinoderm and Flatworm Mitochondrial Code"),
    (10, "The Euplotid Nuclear Code"),
    (11, "The Bacterial, Archaeal and Plant Plastid Code"),
    (12, "The Alternative Yeast Nuclear Code"),
    (13, "The Ascidian Mitochondrial Code"),
    (14, "The Alternative Flatworm Mitochondrial Code"),
    (15, "Blepharisma Nuclear Code "),
    (16, "Chlorophycean Mitochondrial Code"),
    (21, "Trematode Mitochondrial Code"),
    (22, "Scenedesmus obliquus Mitochondrial Code"),
    (23, "Thraustochytrium Mitochondrial Code"),
    (24, "Rhabdopleuridae Mitochondrial Code"),
    (25, "Candidate Division SR1 and Gracilibacteria Code"),
    (26, "Pachysolen tannophilus Nuclear Code"),
    (27, "Karyorelict Nuclear Code"),
    (28, "Condylostoma Nuclear Code"),
    (29, "Mesodinium Nuclear Code"),
    (30, "Peritrich Nuclear Code"),
    (31, "Blastocrithidia Nuclear Code"),
    (33, "Cephalodiscidae Mitochondrial UAA-Tyr Code"),
];

pub fn get_table(num: u16) -> Option<&'static GeneticCode> {
    ALL_TABLES.iter().find(|t| t.num == num)
}

pub fn legal_tables() -> [u16; 26] {
    [
        1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 15, 16, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30,
        31, 33,
    ]
}

pub fn stopless_tables() -> [u16; 3] {
    [27, 28, 31]
}

pub fn ncbi_table_name(num: u16) -> Option<&'static str> {
    NCBI_TABLE_NAMES
        .iter()
        .find(|(n, _)| *n == num)
        .map(|(_, name)| *name)
}

/// IUPAC alphabet index: A C G T R Y S W K M B D H V N -> 0..14.
/// A direct byte table avoids three branchy match decisions per codon.
const fn make_base_lookup() -> [u8; 256] {
    let mut out = [u8::MAX; 256];
    let letters = *b"ACGTRYSWKMBDHVN";
    let mut i = 0;
    while i < letters.len() {
        out[letters[i] as usize] = i as u8;
        i += 1;
    }
    out
}

static BASE_LOOKUP: [u8; 256] = make_base_lookup();

#[inline]
pub fn base_index(b: u8) -> Option<usize> {
    let i = BASE_LOOKUP[b as usize];
    (i != u8::MAX).then_some(i as usize)
}

#[inline]
pub fn codon_index(b0: u8, b1: u8, b2: u8) -> Option<usize> {
    let a = BASE_LOOKUP[b0 as usize];
    let b = BASE_LOOKUP[b1 as usize];
    let c = BASE_LOOKUP[b2 as usize];
    if (a | b | c) == u8::MAX {
        None
    } else {
        Some(a as usize * 225 + b as usize * 15 + c as usize)
    }
}
