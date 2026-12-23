// Build-time embedding of the 26 NCBI genetic-code tables shipped with TD2 v1.1.0.
// Each table becomes a full 15^3 = 3375-entry lookup over the IUPAC alphabet
// (A C G T R Y S W K M B D H V N). Entries absent from the JSON map to 'X',
// replicating Python's dict.get(codon, 'X'). Initiator bitmaps replicate
// `codon in initiators` with initiator priority handled by the caller.
use serde_json::Value;
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

const LEGAL_TABLES: [u8; 26] = [
    1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 15, 16, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 33,
];

fn base_index(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        b'R' => 4,
        b'Y' => 5,
        b'S' => 6,
        b'W' => 7,
        b'K' => 8,
        b'M' => 9,
        b'B' => 10,
        b'D' => 11,
        b'H' => 12,
        b'V' => 13,
        b'N' => 14,
        other => panic!("illegal IUPAC base {} in table JSON", other as char),
    }
}

fn codon_index(codon: &str) -> usize {
    let b = codon.as_bytes();
    assert_eq!(b.len(), 3, "codon {codon} is not 3 letters");
    base_index(b[0]) * 225 + base_index(b[1]) * 15 + base_index(b[2])
}

fn main() {
    println!("cargo:rerun-if-changed=tables");
    let out_dir = env::var("OUT_DIR").unwrap();
    let dest = Path::new(&out_dir).join("tables_generated.rs");
    let mut out = String::new();

    for num in LEGAL_TABLES {
        let path = format!("tables/table_{num}.json");
        let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("read {path}: {e}"));
        let json: Value = serde_json::from_str(&text).unwrap();
        let obj = json.as_object().unwrap();

        let mut aa = [b'X'; 3375];
        let codons = match obj.get("codons") {
            Some(Value::Object(map)) => map,
            _ => panic!("table {num}: missing codons object"),
        };
        for (codon, val) in codons {
            let letter = val.as_str().unwrap();
            assert_eq!(letter.len(), 1);
            aa[codon_index(codon)] = letter.as_bytes()[0];
        }

        let mut init = [0u8; 3375];
        let mut cinit = [0u8; 3375];
        for (key, bitmap) in [
            ("initiators", &mut init),
            ("complete_initiators", &mut cinit),
        ] {
            for val in obj.get(key).unwrap().as_array().unwrap() {
                let codon = val.as_str().unwrap();
                bitmap[codon_index(codon)] = 1;
            }
        }

        writeln!(out, "pub static TABLE_{num}_AA: [u8; 3375] = {aa:?};").unwrap();
        writeln!(out, "pub static TABLE_{num}_INIT: [u8; 3375] = {init:?};").unwrap();
        writeln!(out, "pub static TABLE_{num}_CINIT: [u8; 3375] = {cinit:?};").unwrap();
        let mut canonical = [0u16; 64];
        for (compact, slot) in canonical.iter_mut().enumerate() {
            let full = (compact / 16) * 225 + ((compact / 4) % 4) * 15 + compact % 4;
            *slot = aa[full] as u16 | ((init[full] as u16) << 8) | ((cinit[full] as u16) << 9);
        }
        writeln!(
            out,
            "pub static TABLE_{num}_CANONICAL: [u16; 64] = {canonical:?};"
        )
        .unwrap();
    }

    out.push_str("pub static ALL_TABLES: [GeneticCode; 26] = [\n");
    for num in LEGAL_TABLES {
        writeln!(
            out,
            "    GeneticCode {{ num: {num}, aa: &TABLE_{num}_AA, initiators: &TABLE_{num}_INIT, complete_initiators: &TABLE_{num}_CINIT, canonical: &TABLE_{num}_CANONICAL }},"
        )
        .unwrap();
    }
    out.push_str("];\n");

    fs::write(&dest, out).unwrap();
}
