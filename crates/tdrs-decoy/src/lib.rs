//! tdrs-decoy: decoy PRNG/shuffle/q-values (prng) and the Kozak start-codon
//! context model (Kozak_model.pm).

pub mod prng;

use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;
use tdrs_v7_core::fasta::FastaRecord;
use tdrs_v7_core::reverse_complement_v7;

pub const UPSTREAM: usize = 6;
pub const DOWNSTREAM: usize = 2;
pub const BASES: [char; 4] = ['A', 'C', 'G', 'T'];

pub type Counts = [HashMap<char, u64>; UPSTREAM + DOWNSTREAM];
pub type LogOdds = [HashMap<char, f64>; UPSTREAM + DOWNSTREAM];

pub struct KozakModel {
    pub log_odds: LogOdds,
    pub num_starts: usize,
}

pub fn position_labels() -> Vec<String> {
    let mut labels: Vec<String> = (1..=UPSTREAM).rev().map(|i| format!("-{i}")).collect();
    labels.extend((4..=(3 + DOWNSTREAM)).map(|i| format!("+{i}")));
    labels
}

pub fn new_counts() -> Counts {
    std::array::from_fn(|_| HashMap::new())
}

/// window: bases at -6..-1 and +4..+5 around the ATG at zero-based index.
pub fn window(seq: &str, atg_index: usize) -> [Option<char>; UPSTREAM + DOWNSTREAM] {
    let bytes = seq.as_bytes();
    let mut out: [Option<char>; UPSTREAM + DOWNSTREAM] = [None; UPSTREAM + DOWNSTREAM];
    let positions: Vec<i64> = ((atg_index as i64 - UPSTREAM as i64)..atg_index as i64)
        .chain(((atg_index as i64 + 3)..=(atg_index as i64 + 2 + DOWNSTREAM as i64)))
        .collect();
    for (k, j) in positions.iter().enumerate() {
        if *j >= 0 && (*j as usize) < bytes.len() {
            let b = bytes[*j as usize] as char;
            if matches!(b, 'A' | 'C' | 'G' | 'T') {
                out[k] = Some(b);
            }
        }
    }
    out
}

pub fn add_site(counts: &mut Counts, seq: &str, atg_index: usize) {
    for (k, b) in window(seq, atg_index).iter().enumerate() {
        if let Some(b) = b {
            *counts[k].entry(*b).or_insert(0) += 1;
        }
    }
}

pub fn log_odds_model(pos: &Counts, neg: &Counts) -> LogOdds {
    std::array::from_fn(|k| {
        let pt: u64 = 4 + BASES
            .iter()
            .map(|b| pos[k].get(b).copied().unwrap_or(0))
            .sum::<u64>();
        let nt: u64 = 4 + BASES
            .iter()
            .map(|b| neg[k].get(b).copied().unwrap_or(0))
            .sum::<u64>();
        let mut m = HashMap::new();
        for b in BASES {
            let pv = (pos[k].get(&b).copied().unwrap_or(0) + 1) as f64 / pt as f64;
            let nv = (neg[k].get(&b).copied().unwrap_or(0) + 1) as f64 / nt as f64;
            m.insert(b, (pv / nv).log2());
        }
        m
    })
}

pub fn score(model: &LogOdds, seq: &str, atg_index: usize) -> f64 {
    window(seq, atg_index)
        .iter()
        .enumerate()
        .filter_map(|(k, b)| b.map(|b| model[k][&b]))
        .sum()
}

/// train_kozak_model.pl: learn start contexts from training ORF starts vs
/// internal in-frame ATGs, writing kozak.tsv/counts.tsv/logo.svg.
pub fn train_kozak_model(
    top_train: &[&FastaRecord],
    seqs: &HashMap<&str, &str>,
    _table_num: u16,
    workdir: &Path,
) -> Result<KozakModel, String> {
    let mut pos = new_counts();
    let mut neg = new_counts();
    let mut num_starts = 0usize;
    for rec in top_train {
        let Some((acc, lend, rend, strand)) = parse_orf_header(&rec.header) else {
            continue;
        };
        let Some(seq) = seqs.get(acc.as_str()) else {
            continue;
        };
        let (mut lend, mut rend) = (lend.min(rend), lend.max(rend));
        let mut seq = seq.to_ascii_uppercase();
        if strand == '-' {
            seq = reverse_complement_v7(&seq);
            (lend, rend) = (seq.len() as i64 - rend + 1, seq.len() as i64 - lend + 1);
        }
        let start = (lend - 1) as usize;
        let end = rend as usize;
        if seq[start..start + 3] != *"ATG" {
            continue;
        }
        num_starts += 1;
        add_site(&mut pos, &seq, start);
        let mut i = start + 3;
        while i + 3 < end {
            if &seq[i..i + 3] == "ATG" {
                add_site(&mut neg, &seq, i);
            }
            i += 3;
        }
    }
    let log_odds = log_odds_model(&pos, &neg);
    write_model(
        &log_odds,
        num_starts,
        &workdir.join("start_refinement.kozak.tsv"),
    )?;
    write_counts(
        &pos,
        &neg,
        &workdir.join("start_refinement.kozak.counts.tsv"),
    )?;
    write_logo_svg(
        &pos,
        &log_odds,
        num_starts,
        &workdir.join("start_refinement.kozak.logo.svg"),
    )?;
    eprintln!("-Kozak model from {num_starts} training starts");
    Ok(KozakModel {
        log_odds,
        num_starts,
    })
}

/// Score the ATG at `atg` within an ORF. `orient` is the ORF strand and
/// `span` its CDS coordinates sorted ascending; `transcript_seq` must be the
/// strand-oriented transcript (revcomp for minus-strand ORFs).
pub fn kozak_score(
    model: &KozakModel,
    orient: char,
    span: (i64, i64),
    transcript_seq: &str,
    atg: usize,
) -> f64 {
    let start_index = if orient == '+' {
        (span.0 - 1) as usize
    } else {
        transcript_seq.len() - span.1 as usize
    };
    score(&model.log_odds, transcript_seq, start_index + atg)
}

fn parse_orf_header(header: &str) -> Option<(String, i64, i64, char)> {
    let (left, strand) = header.rsplit_once('(')?;
    let strand = strand.strip_suffix(')')?.chars().next()?;
    let coords = left.split(' ').last()?;
    let (acc, range) = coords.split_once(':')?;
    let (l, r) = range.split_once('-')?;
    Some((acc.to_string(), l.parse().ok()?, r.parse().ok()?, strand))
}

fn write_model(model: &LogOdds, num_starts: usize, path: &Path) -> Result<(), String> {
    let labels = position_labels();
    let mut out = format!("#position\tA\tC\tG\tT  (log2-odds in bits, start vs internal in-frame ATG; {num_starts} training starts)\n");
    for (k, label) in labels.iter().enumerate() {
        writeln!(
            out,
            "{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}",
            label, model[k][&'A'], model[k][&'C'], model[k][&'G'], model[k][&'T']
        )
        .unwrap();
    }
    std::fs::write(path, out).map_err(|e| e.to_string())
}

fn write_counts(pos: &Counts, neg: &Counts, path: &Path) -> Result<(), String> {
    let labels = position_labels();
    let mut out = String::from("#position\tstart_A\tstart_C\tstart_G\tstart_T\tinternal_A\tinternal_C\tinternal_G\tinternal_T\n");
    for (k, label) in labels.iter().enumerate() {
        write!(out, "{}", label).unwrap();
        for counts in [pos, neg] {
            for b in BASES {
                write!(out, "\t{}", counts[k].get(&b).copied().unwrap_or(0)).unwrap();
            }
        }
        out.push('\n');
    }
    std::fs::write(path, out).map_err(|e| e.to_string())
}

fn nice_ceiling(v: f64) -> f64 {
    for step in [0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0] {
        if v <= step {
            return step;
        }
    }
    (v as i64 + 1) as f64
}

fn write_logo_svg(
    pos: &Counts,
    model: &LogOdds,
    num_starts: usize,
    path: &Path,
) -> Result<(), String> {
    let color = |b: char| match b {
        'A' => "#109648",
        'C' => "#255C99",
        'G' => "#F7B32B",
        _ => "#D62839",
    };
    let labels = position_labels();
    let mut cols: Vec<String> = labels[..UPSTREAM].to_vec();
    cols.extend(["A".to_string(), "T".to_string(), "G".to_string()]);
    cols.extend(labels[UPSTREAM..].to_vec());
    let ncol = cols.len();
    let (colw, left, top_h, bot_h, gap) = (40.0, 56.0, 150.0, 220.0, 56.0);

    let mut ic_stack = Vec::new();
    let mut up_stack = Vec::new();
    let mut dn_stack = Vec::new();
    let (mut max_ic, mut max_lo): (f64, f64) = (0.5, 1.0);
    for k in 0..UPSTREAM + DOWNSTREAM {
        let n: u64 = BASES
            .iter()
            .map(|b| pos[k].get(b).copied().unwrap_or(0))
            .sum();
        let mut f: HashMap<char, f64> = HashMap::new();
        for b in BASES {
            f.insert(
                b,
                (pos[k].get(&b).copied().unwrap_or(0) as f64 + 0.5) / (n as f64 + 2.0),
            );
        }
        let entropy: f64 = BASES.iter().map(|b| -f[&b] * f[&b].log2()).sum();
        let ic = 2.0 - entropy;
        let mut stack: Vec<(char, f64)> = BASES.iter().map(|b| (*b, f[&b] * ic)).collect();
        stack.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
        ic_stack.push(stack);
        if ic > max_ic {
            max_ic = ic;
        }
        let mut up: Vec<(char, f64)> = BASES
            .iter()
            .filter(|b| model[k][b] > 0.0)
            .map(|b| (*b, model[k][b]))
            .collect();
        up.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
        let mut dn: Vec<(char, f64)> = BASES
            .iter()
            .filter(|b| model[k][b] < 0.0)
            .map(|b| (*b, -model[k][b]))
            .collect();
        dn.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap()); // Perl sorts by the negative log-odds descending == stored magnitude ascending
        let u: f64 = up.iter().map(|e| e.1).sum();
        let d: f64 = dn.iter().map(|e| e.1).sum();
        max_lo = max_lo.max(u).max(d);
        up_stack.push(up);
        dn_stack.push(dn);
    }
    let ic_top = nice_ceiling(max_ic);
    let lo_top = nice_ceiling(max_lo);
    let top_y0 = 40.0 + top_h;
    let bot_axis = top_y0 + gap + bot_h / 2.0;
    let height = top_y0 + gap + bot_h + 40.0;
    let width = left + ncol as f64 * colw + 20.0;
    let ic_px = top_h / ic_top;
    let lo_px = (bot_h / 2.0) / lo_top;

    let mut svg: Vec<String> = Vec::new();
    svg.push(format!(r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" font-family="Helvetica,Arial,sans-serif">"#));
    svg.push(r#"<rect width="100%" height="100%" fill="white"/>"#.to_string());
    svg.push(format!(r#"<text x="{left}" y="22" font-size="14">Start-codon context of {num_starts} training ORF starts (bits)</text>"#));
    svg.push(format!(r#"<text x="{left}" y="{}" font-size="14">Log2-odds vs in-frame ATGs inside the training ORFs</text>"#, top_y0 + gap - 14.0));

    let glyph_w = |b: char| match b {
        'A' | 'C' => 72.0,
        'G' => 78.0,
        _ => 61.0,
    };
    let letter = |svg: &mut Vec<String>, b: char, x: f64, y_base: f64, h: f64| {
        if h < 0.5 {
            return;
        }
        svg.push(format!(
            r#"<text x="0" y="0" font-size="100" font-weight="bold" fill="{}" transform="translate({:.1},{:.1}) scale({:.4},{:.4})">{}</text>"#,
            color(b),
            x + 2.0,
            y_base,
            (colw - 4.0) / glyph_w(b),
            h / 72.0,
            b
        ));
    };

    for c in 0..ncol {
        let x = left + c as f64 * colw;
        let is_atg = c >= UPSTREAM && c < UPSTREAM + 3;
        svg.push(format!(
            r#"<text x="{:.1}" y="{:.1}" font-size="{}" text-anchor="middle"{}>{}</text>"#,
            x + colw / 2.0,
            height - 14.0,
            if is_atg { 16 } else { 12 },
            if is_atg {
                r##" font-weight="bold" fill="#888888""##
            } else {
                ""
            },
            cols[c]
        ));
        if is_atg {
            continue;
        }
        let k = if c < UPSTREAM { c } else { c - 3 };
        let mut y = top_y0;
        for (b, hval) in &ic_stack[k] {
            let h = hval * ic_px;
            letter(&mut svg, *b, x, y, h);
            y -= h;
        }
        let mut yup = bot_axis;
        for (b, hval) in &up_stack[k] {
            let h = hval * lo_px;
            letter(&mut svg, *b, x, yup, h);
            yup -= h;
        }
        let mut ydn = bot_axis;
        for (b, hval) in &dn_stack[k] {
            let h = hval * lo_px;
            ydn += h;
            letter(&mut svg, *b, x, ydn, h);
        }
    }

    let xr = left + ncol as f64 * colw;
    svg.push(format!(
        r#"<line x1="{left}" y1="{top_y0}" x2="{xr}" y2="{top_y0}" stroke="black"/>"#
    ));
    svg.push(format!(
        r#"<line x1="{left}" y1="{bot_axis}" x2="{xr}" y2="{bot_axis}" stroke="black"/>"#
    ));
    svg.push(format!(
        r#"<line x1="{}" y1="{:.1}" x2="{}" y2="{:.1}" stroke="black"/>"#,
        left - 4.0,
        top_y0 - top_h,
        left - 4.0,
        top_y0
    ));
    svg.push(format!(
        r#"<line x1="{}" y1="{:.1}" x2="{}" y2="{:.1}" stroke="black"/>"#,
        left - 4.0,
        bot_axis - bot_h / 2.0,
        left - 4.0,
        bot_axis + bot_h / 2.0
    ));
    for (label, y) in [
        ("0".to_string(), top_y0),
        (format!("{}", ic_top / 2.0), top_y0 - top_h / 2.0),
        (format!("{ic_top}"), top_y0 - top_h),
        (format!("+{lo_top}"), bot_axis - bot_h / 2.0),
        ("0".to_string(), bot_axis),
        (format!("-{lo_top}"), bot_axis + bot_h / 2.0),
    ] {
        svg.push(format!(
            r#"<text x="{}" y="{:.1}" font-size="11" text-anchor="end">{}</text>"#,
            left - 8.0,
            y + 4.0,
            label
        ));
    }
    svg.push("</svg>".to_string());
    std::fs::write(path, svg.join("\n") + "\n").map_err(|e| e.to_string())
}

#[cfg(test)]
mod kozak_tests {
    use super::*;

    #[test]
    fn window_includes_minus_one_and_both_downstream_bases() {
        let observed = window("AACCGGATGCT", 6);
        let expected = [
            Some('A'),
            Some('A'),
            Some('C'),
            Some('C'),
            Some('G'),
            Some('G'),
            Some('C'),
            Some('T'),
        ];
        assert_eq!(observed, expected);
        assert_eq!(
            position_labels(),
            vec!["-6", "-5", "-4", "-3", "-2", "-1", "+4", "+5"]
        );
    }
}
