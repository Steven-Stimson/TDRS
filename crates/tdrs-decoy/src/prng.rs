//! Bit-exact port of PerlLib/Decoys.pm: FNV-1a32, xoshiro128**, unbiased
//! below(), Fisher-Yates, dinucleotide shuffle, strata and q-values.

use std::collections::HashMap;

const M32: u32 = 0xFFFFFFFF;

pub fn fnv1a32(text: &str) -> u32 {
    let mut h: u32 = 0x811C9DC5;
    for b in text.as_bytes() {
        h = ((h ^ (*b as u32)).wrapping_mul(0x01000193)) & M32;
    }
    h
}

#[derive(Clone)]
pub struct Rng {
    s: [u32; 4],
}

impl Rng {
    pub fn new(seed: &str) -> Self {
        let mut s = [0u32; 4];
        for i in 0..4 {
            s[i] = fnv1a32(&format!("{seed}#{i}"));
        }
        if s.iter().all(|x| *x == 0) {
            s[0] = 1;
        }
        Rng { s }
    }

    pub fn next32(&mut self) -> u32 {
        let result = (self.s[1].wrapping_mul(5).rotate_left(7)).wrapping_mul(9) & M32;
        let t = (self.s[1] << 9) & M32;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(11);
        result
    }

    /// uniform integer in [0, n) by rejection sampling
    pub fn below(&mut self, n: usize) -> usize {
        let n64 = n as u64;
        let limit = (4294967296u64 / n64) * n64;
        loop {
            let r = self.next32() as u64;
            if r < limit {
                return (r % n64) as usize;
            }
        }
    }
}

pub fn shuffle_in_place<T>(rng: &mut Rng, array: &mut [T]) {
    for i in (1..array.len()).rev() {
        let j = rng.below(i + 1);
        array.swap(i, j);
    }
}

/// dinucleotide_shuffle: same first/last base and dinucleotide counts,
/// using Wilson's loop-erased random walks for the last-exit tree.
pub fn dinucleotide_shuffle(seq: &str, rng: &mut Rng) -> String {
    // Perl Decoys.pm walks the raw byte string, not Unicode scalar values.
    String::from_utf8(dinucleotide_shuffle_bytes(seq.as_bytes(), rng))
        .expect("dinucleotide shuffle of an ASCII/UTF-8 coding sequence")
}

/// Byte-exact form used by the differential fuzzer and non-ASCII edge cases.
pub fn dinucleotide_shuffle_bytes(seq: &[u8], rng: &mut Rng) -> Vec<u8> {
    let n = seq.len();
    if n < 3 {
        return seq.to_vec();
    }
    let bases: Vec<u8> = seq.to_vec();
    let mut edges: HashMap<u8, Vec<u8>> = HashMap::new();
    for i in 0..n - 1 {
        edges.entry(bases[i]).or_default().push(bases[i + 1]);
    }
    let end = bases[n - 1];
    let mut in_tree: HashMap<u8, bool> = HashMap::new();
    in_tree.insert(end, true);
    let mut nxt: HashMap<u8, u8> = HashMap::new();
    let mut last: HashMap<u8, u8> = HashMap::new();
    let mut vertices: Vec<u8> = edges.keys().copied().collect();
    vertices.sort();
    for v in vertices.iter().copied() {
        let mut u = v;
        while !in_tree.get(&u).copied().unwrap_or(false) {
            let out = &edges[&u];
            let w = out[rng.below(out.len())];
            nxt.insert(u, w);
            u = w;
        }
        let mut u = v;
        while !in_tree.get(&u).copied().unwrap_or(false) {
            in_tree.insert(u, true);
            last.insert(u, nxt[&u]);
            u = nxt[&u];
        }
    }
    let mut order: HashMap<u8, Vec<u8>> = HashMap::new();
    for v in vertices.iter().copied() {
        let mut out = edges[&v].clone();
        if let Some(lv) = last.get(&v) {
            if let Some(pos) = out.iter().position(|x| x == lv) {
                out.remove(pos);
            }
        }
        shuffle_in_place(rng, &mut out);
        if let Some(lv) = last.get(&v) {
            out.push(*lv);
        }
        order.insert(v, out);
    }
    let mut pos: HashMap<u8, usize> = HashMap::new();
    let mut res = vec![bases[0]];
    let mut u = bases[0];
    for _ in 1..n {
        let w = order[&u][pos.get(&u).copied().unwrap_or(0)];
        res.push(w);
        *pos.entry(u).or_insert(0) += 1;
        u = w;
    }
    res
}

pub fn length_bin(codons: i64) -> i64 {
    if codons < 50 {
        return -1;
    }
    let mut k = 0;
    let mut edge = 50.0 * 1.1;
    while (codons as f64) >= edge {
        k += 1;
        edge *= 1.1;
    }
    k
}

pub fn tx_bin(tx_len: i64) -> i64 {
    if tx_len < 500 {
        return 0;
    }
    let mut x = tx_len / 500;
    let mut bits = 0;
    while x > 0 {
        bits += 1;
        x >>= 1;
    }
    bits
}

pub fn stratum(codons: i64, tx_len: i64, complete: bool) -> String {
    format!(
        "{},{},{}",
        length_bin(codons),
        tx_bin(tx_len),
        if complete { "True" } else { "False" }
    )
}

/// Decoys::qvalues: stratified target-decoy FDR with running minimum.
/// targets: orf_id -> (stratum, contrast); decoys: list of (stratum, contrast).
pub fn qvalues(
    targets: &HashMap<String, (String, f64)>,
    decoys: &[(String, f64)],
    n_shuffles: u32,
) -> HashMap<String, f64> {
    let mut tby: HashMap<&str, Vec<f64>> = HashMap::new();
    for (k, c) in targets.values() {
        tby.entry(k.as_str()).or_default().push(*c);
    }
    let mut dby: HashMap<&str, Vec<f64>> = HashMap::new();
    for (k, c) in decoys {
        dby.entry(k.as_str()).or_default().push(*c);
    }
    let mut q_of: HashMap<&str, (Vec<f64>, Vec<f64>)> = HashMap::new();
    for (k, mut tc) in tby {
        tc.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let mut dc = dby.remove(k).unwrap_or_default();
        dc.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let nd = dc.len();
        let nt = tc.len();
        let mut q = Vec::with_capacity(nt);
        let mut run_min: Option<f64> = None;
        let mut j = 0usize;
        for i in 0..nt {
            let c = tc[i];
            while j < nd && dc[j] < c {
                j += 1;
            }
            let fdr = (nd - j) as f64 / n_shuffles as f64 / (nt - i) as f64;
            if run_min.map_or(true, |m| fdr < m) {
                run_min = Some(fdr);
            }
            q.push(run_min.unwrap());
        }
        q_of.insert(k, (tc, q));
    }
    let mut out = HashMap::new();
    for (orf_id, (k, c)) in targets {
        let (tc, q) = &q_of[k.as_str()];
        let (mut lo, mut hi) = (0usize, tc.len());
        while lo < hi {
            let mid = (lo + hi) / 2;
            if tc[mid] < *c {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        out.insert(orf_id.clone(), q[lo]);
    }
    out
}

/// C's sprintf("%.5g", x): 5 significant digits, %e when exp < -4 or >= 5,
/// with trailing zeros (and a bare trailing dot) stripped.
pub fn format_g5(x: f64) -> String {
    if x == 0.0 {
        return "0".to_string();
    }
    if x.is_nan() {
        return "nan".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 {
            "inf".to_string()
        } else {
            "-inf".to_string()
        };
    }

    // C's %g chooses fixed vs scientific notation using the exponent after
    // rounding to five significant digits. Computing floor(log10(x)) first
    // misclassifies values such as 99999.9, which must become "1e+05".
    let scientific = format!("{:.4e}", x);
    let (mantissa, exponent) = scientific.split_once('e').unwrap();
    let exp_num: i32 = exponent.parse().unwrap();
    if exp_num < -4 || exp_num >= 5 {
        let mantissa = trim_zeros(mantissa);
        format!("{}e{:+03}", mantissa, exp_num)
    } else {
        let decimals = (5 - 1 - exp_num).max(0) as usize;
        trim_zeros(&format!("{:.*}", decimals, x))
    }
}

fn trim_zeros(s: &str) -> String {
    let mut out = s.to_string();
    if out.contains('.') {
        while out.ends_with('0') {
            out.pop();
        }
        if out.ends_with('.') {
            out.pop();
        }
    }
    if out.is_empty() || out == "-" {
        out.push('0');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fnv_golden() {
        assert_eq!(fnv1a32(""), 0x811C9DC5);
        assert_eq!(fnv1a32("a"), 0xE40C292C);
    }

    #[test]
    fn xoshiro_golden() {
        let mut rng = Rng::new("42:x:0");
        let expected = [330423170, 325826645, 3944918289, 989894671, 3051725679];
        for e in expected {
            assert_eq!(rng.next32(), e);
        }
    }

    #[test]
    fn shuffle_golden() {
        let mut rng = Rng::new("42:x:0");
        let out = dinucleotide_shuffle("ATGCGCGTATTAGCCGATAGGCTAGCTAACG", &mut rng);
        assert_eq!(out, "ATTATAATAGCGACGCCTAGGCGCGTGCTAG");
    }

    #[test]
    fn strata_golden() {
        assert_eq!(stratum(49, 400, true), "-1,0,True");
        assert_eq!(stratum(50, 500, false), "0,1,False");
        assert_eq!(stratum(56, 999, true), "1,1,True");
        assert_eq!(stratum(100, 4000, true), "7,4,True");
    }

    #[test]
    fn qvalues_golden() {
        let mut targets = HashMap::new();
        for i in 0..10 {
            targets.insert(format!("t{i}"), ("s".to_string(), (i + 1) as f64));
        }
        let decoys = vec![("s".to_string(), 1.5), ("s".to_string(), 2.5)];
        let q = qvalues(&targets, &decoys, 1);
        assert_eq!(q["t9"], 0.0);
        assert_eq!(q["t2"], 0.0);
        assert!((q["t1"] - 1.0 / 9.0).abs() < 1e-12);
        assert!((q["t0"] - 0.2).abs() < 1e-12);
    }

    #[test]
    fn below_rejects_and_consumes_until_an_accepted_word() {
        let mut rng = Rng::new("42:x:0");
        assert_eq!(rng.next32(), 330423170);
        assert_eq!(rng.next32(), 325826645);
        let mut expected = rng.clone();
        assert_eq!(expected.next32(), 3944918289); // >= 3_000_000_000: reject
        assert_eq!(expected.next32(), 989894671); // accept
        assert_eq!(rng.below(3_000_000_000), 989894671);
        // below consumed exactly the same two words as the explicit oracle.
        assert_eq!(rng.next32(), expected.next32());
    }

    #[test]
    fn short_shuffle_returns_input_without_consuming_rng() {
        for seq in ["", "A", "AC"] {
            let mut rng = Rng::new("42:x:0");
            let mut expected = rng.clone();
            assert_eq!(dinucleotide_shuffle(seq, &mut rng), seq);
            assert_eq!(rng.next32(), expected.next32());
        }
    }

    #[test]
    fn shuffle_preserves_length_endpoints_and_dinucleotide_counts() {
        fn counts(seq: &str) -> HashMap<[u8; 2], usize> {
            let mut out = HashMap::new();
            for pair in seq.as_bytes().windows(2) {
                *out.entry([pair[0], pair[1]]).or_insert(0) += 1;
            }
            out
        }

        let input = "ATGCGCGTATTAGCCGATAGGCTAGCTAACG";
        let mut rng = Rng::new("42:x:0");
        let output = dinucleotide_shuffle(input, &mut rng);
        assert_eq!(output.len(), input.len());
        assert_eq!(output.as_bytes()[0], input.as_bytes()[0]);
        assert_eq!(
            output.as_bytes()[output.len() - 1],
            input.as_bytes()[input.len() - 1]
        );
        assert_eq!(counts(&output), counts(input));
    }

    #[test]
    fn qvalues_cover_ties_empty_decoys_and_values_above_one() {
        let targets = HashMap::from([
            ("tie_a".to_string(), ("s".to_string(), 1.0)),
            ("tie_b".to_string(), ("s".to_string(), 1.0)),
            ("empty".to_string(), ("empty".to_string(), 2.0)),
            ("uncapped".to_string(), ("uncapped".to_string(), 1.0)),
        ]);
        let decoys = vec![
            ("s".to_string(), 1.0),
            ("uncapped".to_string(), 1.0),
            ("uncapped".to_string(), 1.0),
            ("uncapped".to_string(), 1.0),
            ("decoy_only".to_string(), 99.0),
        ];
        let q = qvalues(&targets, &decoys, 2);
        assert_eq!(q["tie_a"], 0.25);
        assert_eq!(q["tie_b"], 0.25);
        assert_eq!(q["empty"], 0.0);
        assert_eq!(q["uncapped"], 1.5);
        assert_eq!(q.len(), targets.len());
    }

    #[test]
    fn format_g5_uses_the_exponent_after_rounding() {
        assert_eq!(format_g5(99999.9), "1e+05");
        assert_eq!(format_g5(0.00009999999), "0.0001");
        assert_eq!(format_g5(9.99999), "10");
        assert_eq!(format_g5(0.00001), "1e-05");
        assert_eq!(format_g5(0.30666666666666664), "0.30667");
        assert_eq!(format_g5(0.0), "0");
    }

    #[test]
    fn strata_cover_exact_integer_and_transcript_boundaries() {
        assert_eq!(length_bin(49), -1);
        assert_eq!(length_bin(50), 0);
        assert_eq!(length_bin(54), 0);
        // Frozen Perl runtime: 50*1.1 = 55.000000000000007, so 55 remains bin 0.
        assert_eq!(length_bin(55), 0);
        assert_eq!(length_bin(60), 1);
        assert_eq!(length_bin(61), 2);
        assert_eq!(tx_bin(499), 0);
        assert_eq!(tx_bin(500), 1);
        assert_eq!(tx_bin(999), 1);
        assert_eq!(tx_bin(1000), 2);
        assert_eq!(tx_bin(1999), 2);
        assert_eq!(tx_bin(2000), 3);
        assert_eq!(tx_bin(3999), 3);
        assert_eq!(tx_bin(4000), 4);
    }
}
