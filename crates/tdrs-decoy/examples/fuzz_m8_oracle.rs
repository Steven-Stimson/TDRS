//! Test-only M8 differential fuzz oracle (calls existing tdrs_decoy::prng and
//! tdrs_v7_core::fasta public functions; no scientific logic here).
use std::collections::{BTreeMap, HashMap};
use std::io::{self, BufRead, Write};
use std::panic::{catch_unwind, AssertUnwindSafe};
use tdrs_decoy::prng::{dinucleotide_shuffle_bytes, format_g5, qvalues, shuffle_in_place, Rng};
use tdrs_v7_core::fasta::read_fasta_with_preheader_flag;

const HEX: &[u8; 16] = b"0123456789abcdef";

fn hx_encode(data: &[u8]) -> String {
    if data.is_empty() {
        return "-".to_string();
    }
    let mut s = String::with_capacity(data.len() * 2);
    for &b in data {
        s.push(HEX[(b >> 4) as usize] as char);
        s.push(HEX[(b & 15) as usize] as char);
    }
    s
}

fn hx_decode(tok: &str) -> Vec<u8> {
    if tok == "-" {
        return Vec::new();
    }
    let bytes = tok.as_bytes();
    let val = |c: u8| -> u8 {
        match c {
            b'0'..=b'9' => c - b'0',
            b'a'..=b'f' => c - b'a' + 10,
            b'A'..=b'F' => c - b'A' + 10,
            _ => 0,
        }
    };
    let mut out = Vec::with_capacity((bytes.len() + 1) / 2);
    let mut i = 0usize;
    while i + 1 < bytes.len() {
        out.push((val(bytes[i]) << 4) | val(bytes[i + 1]));
        i += 2;
    }
    out
}

fn text(tok: &str) -> String {
    String::from_utf8_lossy(&hx_decode(tok)).into_owned()
}

fn parse_hex_bits(tok: &str) -> Result<f64, String> {
    u64::from_str_radix(tok, 16)
        .map(f64::from_bits)
        .map_err(|e| format!("bad f64 bits {tok}: {e}"))
}

fn run_line(parts: &[&str]) -> Result<String, String> {
    let kind = *parts.first().ok_or_else(|| "empty case".to_string())?;
    // parts[1] is the case id; fields for the operation start at parts[2].
    let f = &parts[2..];
    match kind {
        "SHUFFLE" => {
            if f.len() != 2 {
                return Err(format!("SHUFFLE expects 2 fields, got {}", f.len()));
            }
            let seed = text(f[0]);
            let seq = text(f[1]);
            let mut rng = Rng::new(&seed);
            let out = dinucleotide_shuffle_bytes(seq.as_bytes(), &mut rng);
            let n1 = rng.next32();
            let n2 = rng.next32();
            let n3 = rng.next32();
            Ok(format!("{} {} {} {}", hx_encode(&out), n1, n2, n3))
        }
        "SHUFFLE_ARRAY" => {
            if f.len() < 2 {
                return Err("SHUFFLE_ARRAY expects seed and count".to_string());
            }
            let seed = text(f[0]);
            let n: usize = f[1].parse().map_err(|e| format!("bad n: {e}"))?;
            if f.len() != 2 + n {
                return Err(format!(
                    "SHUFFLE_ARRAY expects {} tokens, got {}",
                    n,
                    f.len() - 2
                ));
            }
            let mut arr: Vec<String> = f[2..].iter().map(|t| text(t)).collect();
            let mut rng = Rng::new(&seed);
            shuffle_in_place(&mut rng, &mut arr);
            let out = if arr.is_empty() {
                "-".to_string()
            } else {
                arr.iter()
                    .map(|t| hx_encode(t.as_bytes()))
                    .collect::<Vec<_>>()
                    .join(",")
            };
            let n1 = rng.next32();
            let n2 = rng.next32();
            let n3 = rng.next32();
            Ok(format!("{} {} {} {}", out, n1, n2, n3))
        }
        "QVALUES" => {
            if f.len() < 3 {
                return Err("QVALUES expects n_shuffles, nt, nd".to_string());
            }
            let n_shuffles: u32 = f[0].parse().map_err(|e| format!("bad n_shuffles: {e}"))?;
            let nt: usize = f[1].parse().map_err(|e| format!("bad nt: {e}"))?;
            let nd: usize = f[2].parse().map_err(|e| format!("bad nd: {e}"))?;
            let expected = 3 + nt * 3 + nd * 2;
            if f.len() != expected {
                return Err(format!(
                    "QVALUES expects {expected} fields, got {}",
                    f.len()
                ));
            }
            let mut targets: HashMap<String, (String, f64)> = HashMap::new();
            let mut pos = 3usize;
            for _ in 0..nt {
                let id = text(f[pos]);
                let stratum = text(f[pos + 1]);
                let contrast = parse_hex_bits(f[pos + 2])?;
                pos += 3;
                targets.insert(id, (stratum, contrast));
            }
            let mut decoys: Vec<(String, f64)> = Vec::with_capacity(nd);
            for _ in 0..nd {
                let stratum = text(f[pos]);
                let contrast = parse_hex_bits(f[pos + 1])?;
                pos += 2;
                decoys.push((stratum, contrast));
            }
            let q = qvalues(&targets, &decoys, n_shuffles);
            let mut ids: Vec<&String> = q.keys().collect();
            ids.sort();
            let pairs = if ids.is_empty() {
                "-".to_string()
            } else {
                ids.iter()
                    .map(|id| {
                        format!(
                            "{}:{:016x}",
                            hx_encode(id.as_bytes()),
                            q[id.as_str()].to_bits()
                        )
                    })
                    .collect::<Vec<_>>()
                    .join(",")
            };
            Ok(format!("{} {}", ids.len(), pairs))
        }
        "FORMAT_G5" => {
            if f.len() != 1 {
                return Err("FORMAT_G5 expects 1 field".to_string());
            }
            let x = parse_hex_bits(f[0])?;
            Ok(hx_encode(format_g5(x).as_bytes()))
        }
        "FASTA" => {
            if f.len() != 1 {
                return Err("FASTA expects path".to_string());
            }
            let path = text(f[0]);
            let (records, skipped) =
                read_fasta_with_preheader_flag(&path).map_err(|e| e.to_string())?;
            // The parser function returns the flag; production call sites print
            // the warning when this flag is true. Actual warning text is not
            // emitted by this function, so warn_actual is always "-".
            let mut body = format!("- {} {}", if skipped { 1 } else { 0 }, records.len());
            for rec in records {
                body.push(' ');
                // Sequence::new: split(/\s+/, $header, 2) on an empty header
                // yields no fields, so Perl's accession is undef ("U").
                if rec.header.is_empty() {
                    body.push_str("U");
                } else {
                    body.push_str(&hx_encode(rec.accession.as_bytes()));
                }
                body.push(' ');
                body.push_str(&hx_encode(rec.header.as_bytes()));
                body.push(' ');
                body.push_str(&hx_encode(rec.sequence.as_bytes()));
            }
            Ok(body)
        }
        "FASTA_DECOY" => {
            if f.len() != 2 {
                return Err("FASTA_DECOY expects path and seed".to_string());
            }
            let path = text(f[0]);
            let seed = text(f[1]);
            let (records, skipped) =
                read_fasta_with_preheader_flag(&path).map_err(|e| e.to_string())?;
            let mut t: BTreeMap<String, String> = BTreeMap::new();
            for rec in records {
                t.insert(rec.accession, rec.sequence.to_ascii_uppercase());
            }
            let mut items: Vec<String> = Vec::new();
            for (tid, seq) in &t {
                let mut rng = Rng::new(&format!("{seed}:{tid}:0"));
                let shuf = dinucleotide_shuffle_bytes(seq.as_bytes(), &mut rng);
                let decoy_id = format!("decoy0_{tid}");
                items.push(format!(
                    "{}:{}:{}",
                    hx_encode(tid.as_bytes()),
                    hx_encode(decoy_id.as_bytes()),
                    hx_encode(&shuf)
                ));
            }
            let mut body = format!("- {} {}", if skipped { 1 } else { 0 }, t.len());
            for item in items {
                body.push(' ');
                body.push_str(&item);
            }
            Ok(body)
        }
        other => Err(format!("unknown op {other}")),
    }
}

fn main() {
    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());
    for line in stdin.lock().lines() {
        let line = match line {
            Ok(l) => l,
            Err(e) => {
                let _ = writeln!(out, "STDIN_ERROR - ERROR {}", hx_encode(e.to_string().as_bytes()));
                break;
            }
        };
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() {
            continue;
        }
        let parts: Vec<&str> = line.split(' ').filter(|s| !s.is_empty()).collect();
        if parts.len() < 2 {
            let _ = writeln!(out, "PROTOCOL - ERROR {}", hx_encode(line.as_bytes()));
            continue;
        }
        let (kind, id) = (parts[0], parts[1]);
        // A boundary case may panic inside the scientific function (e.g. a
        // direct non-ASCII sequence reaches dinucleotide_shuffle). Record it
        // as a per-case ERROR and keep running the remaining cases.
        let outcome = catch_unwind(AssertUnwindSafe(|| run_line(&parts)));
        match outcome {
            Ok(Ok(body)) => {
                let _ = writeln!(out, "{kind} {id} OK {body}");
            }
            Ok(Err(e)) => {
                let _ = writeln!(out, "{kind} {id} ERROR {}", hx_encode(e.as_bytes()));
            }
            Err(payload) => {
                let msg = if let Some(s) = payload.downcast_ref::<&str>() {
                    (*s).to_string()
                } else if let Some(s) = payload.downcast_ref::<String>() {
                    s.clone()
                } else {
                    "panic".to_string()
                };
                let _ = writeln!(
                    out,
                    "{kind} {id} ERROR {}",
                    hx_encode(format!("rust panic: {msg}").as_bytes())
                );
            }
        }
    }
}
