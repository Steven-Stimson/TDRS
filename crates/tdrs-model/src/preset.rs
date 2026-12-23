//! TransDecoder v7 preset assets and threshold lookup semantics.
//! Mirrors PerlLib/Presets.pm without adding a JSON or compression stack beyond
//! the flate2 dependency already used by the workspace.

use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};

pub const DEFAULT_PRESET_ROOT: &str = "presets";
pub const NO_AUTO_ACCEPT_NT: i64 = 1_000_000_000;

#[derive(Debug, Clone)]
pub struct PresetMeta {
    pub name: String,
    pub source: String,
    pub genetic_code: String,
    pub strata: String,
    pub gc_pct: Option<f64>,
    pub auto_accept_nt: Option<i64>,
}

#[derive(Debug)]
struct ThresholdLevel {
    q: f64,
    table: HashMap<String, f64>,
    order: Vec<String>,
}

#[derive(Debug)]
pub struct Preset {
    pub dir: PathBuf,
    pub meta: PresetMeta,
    pub hexamer_scores: Option<PathBuf>,
    pub training_orfs: Option<PathBuf>,
    pub kozak: Option<PathBuf>,
    levels: Vec<ThresholdLevel>,
}

pub fn bundled_root() -> PathBuf {
    if let Some(root) = std::env::var_os("TDRS_PRESET_ROOT")
        .filter(|value| !value.is_empty())
        .map(PathBuf::from)
    {
        return root;
    }

    // Conda and other prefix installations can place the assets beside bin/.
    if let Ok(executable) = std::env::current_exe() {
        if let Some(prefix) = executable.parent().and_then(|bin| bin.parent()) {
            let installed = prefix.join("share/tdrs/presets");
            if installed.is_dir() {
                return installed;
            }
        }
    }

    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(DEFAULT_PRESET_ROOT)
}

pub fn bundled_presets(root: &Path) -> Vec<String> {
    let mut names = Vec::new();
    if let Ok(entries) = std::fs::read_dir(root) {
        for entry in entries.flatten() {
            let path = entry.path();
            if path.join("preset.json").exists() {
                if let Some(name) = path.file_name() {
                    names.push(name.to_string_lossy().into_owned());
                }
            }
        }
    }
    names.sort();
    names
}

impl Preset {
    pub fn load(name_or_dir: &str) -> Result<Self, String> {
        Self::load_with_root(name_or_dir, &bundled_root())
    }

    pub fn load_with_root(name_or_dir: &str, root: &Path) -> Result<Self, String> {
        let custom = PathBuf::from(name_or_dir);
        if custom.join("preset.json").exists() {
            return Self::load_from_dir(&custom);
        }
        let bundled = root.join(name_or_dir);
        if bundled.join("preset.json").exists() {
            return Self::load_from_dir(&bundled);
        }
        let available = bundled_presets(root);
        let available = if available.is_empty() {
            "none installed".to_string()
        } else {
            available.join(", ")
        };
        Err(format!(
            "Error, no preset '{name_or_dir}': not a preset directory or a bundled preset ({available})"
        ))
    }

    pub fn load_from_dir(dir: &Path) -> Result<Self, String> {
        let json_path = dir.join("preset.json");
        let json = std::fs::read_to_string(&json_path)
            .map_err(|_| format!("Error, cannot open {}", json_path.display()))?;
        let auto_token = json_token(&json, "auto_accept_nt");
        let auto_accept_nt = match auto_token.as_deref() {
            Some("null") | None => None,
            Some(value) => {
                let numeric = value.parse::<f64>().map_err(|e| {
                    format!(
                        "Error, invalid auto_accept_nt in {}: {e}",
                        json_path.display()
                    )
                })?;
                if !numeric.is_finite()
                    || numeric.fract() != 0.0
                    || numeric < i64::MIN as f64
                    || numeric >= -(i64::MIN as f64)
                {
                    return Err(format!(
                        "Error, invalid auto_accept_nt in {}: expected an integer-valued nt length",
                        json_path.display()
                    ));
                }
                Some(numeric as i64)
            }
        };
        let meta = PresetMeta {
            name: json_string(&json, "name").unwrap_or_default(),
            source: json_string(&json, "source").unwrap_or_default(),
            genetic_code: json_string(&json, "genetic_code").unwrap_or_default(),
            strata: json_string(&json, "strata").unwrap_or_default(),
            gc_pct: json_token(&json, "gc_pct").and_then(|v| v.parse::<f64>().ok()),
            auto_accept_nt,
        };
        let thresholds_path = find_file(dir, "thresholds.tsv")
            .ok_or_else(|| format!("Error, no thresholds.tsv in {}", dir.display()))?;
        let thresholds = read_asset_string(&thresholds_path)?;
        let levels = parse_thresholds(&thresholds)?;
        if levels.is_empty() {
            return Err(format!(
                "Error, no q levels in {}",
                thresholds_path.display()
            ));
        }
        Ok(Self {
            dir: dir.to_path_buf(),
            meta,
            hexamer_scores: find_file(dir, "hexamer.scores"),
            training_orfs: find_file(dir, "training_orfs.cds"),
            kozak: dir
                .join("kozak.tsv")
                .exists()
                .then(|| dir.join("kozak.tsv")),
            levels,
        })
    }

    pub fn auto_accept_nt(&self) -> i64 {
        self.meta.auto_accept_nt.unwrap_or(NO_AUTO_ACCEPT_NT)
    }

    pub fn level(&self, q: f64) -> f64 {
        self.levels[self.level_index(q)].q
    }

    fn level_index(&self, q: f64) -> usize {
        let mut selected = None;
        for (index, level) in self.levels.iter().enumerate() {
            if level.q <= q + 1e-12 {
                selected = Some(index);
            }
        }
        selected.unwrap_or(0)
    }

    pub fn threshold(&self, stratum: &str, q: f64) -> Result<f64, String> {
        let level = &self.levels[self.level_index(q)];
        if let Some(value) = level.table.get(stratum) {
            return Ok(*value);
        }
        let requested: Vec<&str> = stratum.split(',').collect();
        if requested.len() < 2 {
            return Err(format!("Error, invalid stratum '{stratum}'"));
        }
        let rest = requested[1..].join(",");
        let mut candidates: Vec<&String> = level
            .order
            .iter()
            .filter(|candidate| {
                let fields: Vec<&str> = candidate.split(',').collect();
                fields.len() >= 2 && fields[1..].join(",") == rest
            })
            .collect();
        if candidates.is_empty() && requested.len() == 3 {
            candidates = level
                .order
                .iter()
                .filter(|candidate| {
                    candidate
                        .split(',')
                        .nth(2)
                        .map(|kind| kind == requested[2])
                        .unwrap_or(false)
                })
                .collect();
        }
        if candidates.is_empty() {
            candidates = level.order.iter().collect();
        }

        let requested_len = parse_bin(requested[0], stratum)?;
        let requested_tx = parse_bin(requested[1], stratum)?;
        let mut best: Option<(&String, f64, f64)> = None;
        for candidate in candidates {
            let fields: Vec<&str> = candidate.split(',').collect();
            let len_distance = (parse_bin(fields[0], candidate)? - requested_len).abs();
            let tx_distance = if fields.len() > 1 {
                (parse_bin(fields[1], candidate)? - requested_tx).abs()
            } else {
                0.0
            };
            if best
                .map(|(_, best_len, best_tx)| {
                    len_distance < best_len || (len_distance == best_len && tx_distance < best_tx)
                })
                .unwrap_or(true)
            {
                best = Some((candidate, len_distance, tx_distance));
            }
        }
        let best = best
            .map(|(candidate, _, _)| candidate)
            .ok_or_else(|| format!("Error, no threshold candidates for '{stratum}'"))?;
        level
            .table
            .get(best)
            .copied()
            .ok_or_else(|| format!("Error, no threshold for '{best}'"))
    }

    pub fn copy_training_orfs(&self, destination: &Path) -> Result<(), String> {
        let source = self
            .training_orfs
            .as_deref()
            .ok_or_else(|| "Error, cannot open training_orfs.cds".to_string())?;
        copy_plain(source, destination)
    }

    pub fn copy_hexamer_scores(&self, destination: &Path) -> Result<(), String> {
        let source = self
            .hexamer_scores
            .as_deref()
            .ok_or_else(|| "Error, cannot open hexamer.scores".to_string())?;
        copy_plain(source, destination)
    }
}

fn parse_bin(text: &str, stratum: &str) -> Result<f64, String> {
    text.parse::<f64>()
        .map_err(|e| format!("Error, invalid bin in stratum '{stratum}': {e}"))
}

fn find_file(dir: &Path, name: &str) -> Option<PathBuf> {
    [dir.join(format!("{name}.gz")), dir.join(name)]
        .into_iter()
        .find(|path| path.exists())
}

pub fn read_asset_bytes(path: &Path) -> Result<Vec<u8>, String> {
    let bytes =
        std::fs::read(path).map_err(|e| format!("Error, cannot open {}: {e}", path.display()))?;
    if path.extension().map(|ext| ext == "gz").unwrap_or(false) {
        // gzip -dc, used by Presets.pm, decodes every member of a
        // concatenated gzip stream rather than stopping after the first.
        let mut decoder = flate2::read::MultiGzDecoder::new(&bytes[..]);
        let mut out = Vec::new();
        decoder
            .read_to_end(&mut out)
            .map_err(|e| format!("Error, cannot read {}: {e}", path.display()))?;
        Ok(out)
    } else {
        Ok(bytes)
    }
}

pub fn read_asset_string(path: &Path) -> Result<String, String> {
    String::from_utf8(read_asset_bytes(path)?)
        .map_err(|e| format!("Error, non-UTF-8 asset {}: {e}", path.display()))
}

pub fn copy_plain(source: &Path, destination: &Path) -> Result<(), String> {
    let bytes = read_asset_bytes(source)?;
    std::fs::write(destination, bytes)
        .map_err(|e| format!("Error, cannot write {}: {e}", destination.display()))
}

fn parse_thresholds(text: &str) -> Result<Vec<ThresholdLevel>, String> {
    let mut levels: Vec<ThresholdLevel> = Vec::new();
    for (index, line) in text.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 4 {
            return Err(format!("Error, invalid thresholds row {}", index + 1));
        }
        let q = fields[1]
            .parse::<f64>()
            .map_err(|e| format!("Error, invalid q in thresholds row {}: {e}", index + 1))?;
        let contrast = if fields[2] == "inf" {
            f64::INFINITY
        } else {
            fields[2].parse::<f64>().map_err(|e| {
                format!(
                    "Error, invalid contrast in thresholds row {}: {e}",
                    index + 1
                )
            })?
        };
        let level = match levels.iter_mut().find(|level| level.q == q) {
            Some(level) => level,
            None => {
                levels.push(ThresholdLevel {
                    q,
                    table: HashMap::new(),
                    order: Vec::new(),
                });
                levels.last_mut().unwrap()
            }
        };
        level.table.insert(fields[0].to_string(), contrast);
        level.order.push(fields[0].to_string());
    }
    levels.sort_by(|a, b| a.q.partial_cmp(&b.q).unwrap());
    Ok(levels)
}

fn json_string(text: &str, key: &str) -> Option<String> {
    let rest = json_after_key(text, key)?;
    let rest = rest.strip_prefix('"')?;
    let end = rest.find('"')?;
    Some(rest[..end].to_string())
}

fn json_token(text: &str, key: &str) -> Option<String> {
    let rest = json_after_key(text, key)?;
    let end = rest
        .find(|c: char| c == ',' || c == '}' || c.is_whitespace())
        .unwrap_or(rest.len());
    Some(rest[..end].to_string())
}

fn json_after_key<'a>(text: &'a str, key: &str) -> Option<&'a str> {
    let needle = format!("\"{key}\"");
    let start = text.find(&needle)? + needle.len();
    let rest = &text[start..];
    let colon = rest.find(':')?;
    Some(rest[colon + 1..].trim_start())
}

/// Translation signature of all 64 codons, used by Predict to verify that a
/// preset and -G denote the same genetic code even when their names differ.
pub fn genetic_code_signature(code: &str) -> Result<String, String> {
    let normalized = if code.is_empty()
        || code.eq_ignore_ascii_case("universal")
        || code.eq_ignore_ascii_case("standard")
    {
        "Universal"
    } else {
        code
    };
    let table = tdrs_v7_core::validate_genetic_code_cli(normalized)?;
    let mut codons = String::new();
    for a in ['T', 'C', 'A', 'G'] {
        for b in ['T', 'C', 'A', 'G'] {
            for c in ['T', 'C', 'A', 'G'] {
                codons.push(a);
                codons.push(b);
                codons.push(c);
            }
        }
    }
    Ok(tdrs_v7_core::translate_sequence_v7(table, &codons, 1))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::sync::Mutex;

    static TEMP_COUNTER: AtomicU64 = AtomicU64::new(0);
    static ENV_LOCK: Mutex<()> = Mutex::new(());

    fn temp_dir(label: &str) -> PathBuf {
        let id = TEMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir =
            std::env::temp_dir().join(format!("tdrs_preset_{label}_{}_{}", std::process::id(), id));
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn write_json(dir: &Path, name: &str, code: &str, auto: &str) {
        std::fs::write(
            dir.join("preset.json"),
            format!(
                "{{\n \"name\": \"{name}\",\n \"source\": \"unit\",\n \"genetic_code\": \"{code}\",\n \"gc_pct\": 50.0,\n \"auto_accept_nt\": {auto},\n \"strata\": \"len_tx_type\"\n}}\n"
            ),
        )
        .unwrap();
    }

    fn write_thresholds(dir: &Path, text: &str) {
        std::fs::write(dir.join("thresholds.tsv"), text).unwrap();
    }

    fn gzip_members(path: &Path, members: &[&str]) {
        let mut file = std::fs::File::create(path).unwrap();
        for member in members {
            let mut encoder = flate2::write::GzEncoder::new(file, flate2::Compression::default());
            encoder.write_all(member.as_bytes()).unwrap();
            file = encoder.finish().unwrap();
        }
    }

    fn gzip(path: &Path, text: &str) {
        gzip_members(path, &[text]);
    }

    #[test]
    fn plain_and_gzip_assets_prefer_gzip_and_copy_exact_bytes() {
        let dir = temp_dir("copy");
        write_json(&dir, "custom", "Universal", "null");
        write_thresholds(&dir, "0,0,True\t0.2\t99\t1\n");
        gzip(
            &dir.join("thresholds.tsv.gz"),
            "#stratum\tq\tmin_contrast\tn_targets\n0,0,True\t0.05\t1\t1\n",
        );
        std::fs::write(dir.join("hexamer.scores"), "plain hexamer\n").unwrap();
        std::fs::write(dir.join("training_orfs.cds"), ">plain\nAAA\n").unwrap();
        gzip_members(
            &dir.join("hexamer.scores.gz"),
            &["gzip one\n", "gzip two without final newline"],
        );
        gzip(&dir.join("training_orfs.cds.gz"), ">gzip\nCCC\n");
        let preset = Preset::load_from_dir(&dir).unwrap();
        assert!(preset
            .hexamer_scores
            .as_ref()
            .unwrap()
            .ends_with("hexamer.scores.gz"));
        assert!(preset
            .training_orfs
            .as_ref()
            .unwrap()
            .ends_with("training_orfs.cds.gz"));
        assert_eq!(preset.level(0.1), 0.05, "thresholds.gz must win");
        assert_eq!(preset.auto_accept_nt(), NO_AUTO_ACCEPT_NT);
        let hex_out = dir.join("hex.out");
        let training_out = dir.join("training.out");
        preset.copy_hexamer_scores(&hex_out).unwrap();
        preset.copy_training_orfs(&training_out).unwrap();
        assert_eq!(
            std::fs::read(&hex_out).unwrap(),
            b"gzip one\ngzip two without final newline"
        );
        assert_eq!(std::fs::read(&training_out).unwrap(), b">gzip\nCCC\n");
        assert!(preset.kozak.is_none());

        // Presets.pm only auto-discovers plaintext kozak.tsv, never .gz.
        gzip(
            &dir.join("kozak.tsv.gz"),
            "compressed but not an interface\n",
        );
        let without_plain_kozak = Preset::load_from_dir(&dir).unwrap();
        assert!(without_plain_kozak.kozak.is_none());
        std::fs::write(dir.join("kozak.tsv"), "plain kozak\n").unwrap();
        let with_plain_kozak = Preset::load_from_dir(&dir).unwrap();
        assert!(with_plain_kozak
            .kozak
            .as_ref()
            .unwrap()
            .ends_with("kozak.tsv"));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn plaintext_only_custom_preset_is_supported() {
        let dir = temp_dir("plain");
        write_json(&dir, "plain", "Universal", "726.0");
        write_thresholds(&dir, "0,0,True\t0.05\t1.25\t1\n");
        std::fs::write(dir.join("hexamer.scores"), "plain\n").unwrap();
        std::fs::write(dir.join("training_orfs.cds"), ">plain\nAAA\n").unwrap();
        let preset = Preset::load_from_dir(&dir).unwrap();
        assert_eq!(preset.auto_accept_nt(), 726);
        assert_eq!(preset.threshold("0,0,True", 0.05).unwrap(), 1.25);
        assert!(preset.hexamer_scores.unwrap().ends_with("hexamer.scores"));
        assert!(preset.training_orfs.unwrap().ends_with("training_orfs.cds"));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn bundled_resolution_env_root_and_unknown_error_are_deterministic() {
        let root = temp_dir("resolve");
        for name in ["zeta", "alpha"] {
            let dir = root.join(name);
            std::fs::create_dir(&dir).unwrap();
            write_json(&dir, name, "Universal", "726");
            write_thresholds(&dir, "0,0,True\t0.05\t1\t1\n");
        }
        assert_eq!(bundled_presets(&root), ["alpha", "zeta"]);
        assert_eq!(
            Preset::load_with_root("alpha", &root).unwrap().meta.name,
            "alpha"
        );
        let error = Preset::load_with_root("missing", &root).unwrap_err();
        assert!(error.contains("not a preset directory or a bundled preset (alpha, zeta)"));

        let _guard = ENV_LOCK.lock().unwrap();
        let old = std::env::var_os("TDRS_PRESET_ROOT");
        std::env::set_var("TDRS_PRESET_ROOT", &root);
        assert_eq!(bundled_root(), root);
        match old {
            Some(value) => std::env::set_var("TDRS_PRESET_ROOT", value),
            None => std::env::remove_var("TDRS_PRESET_ROOT"),
        }
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn default_bundled_root_is_cwd_independent() {
        let _guard = ENV_LOCK.lock().unwrap();
        let old = std::env::var_os("TDRS_PRESET_ROOT");
        std::env::remove_var("TDRS_PRESET_ROOT");
        let root = bundled_root();
        assert!(root.is_absolute());
        assert!(root.join("mammal/preset.json").is_file());
        assert_eq!(Preset::load("mammal").unwrap().meta.name, "mammal");
        match old {
            Some(value) => std::env::set_var("TDRS_PRESET_ROOT", value),
            None => std::env::remove_var("TDRS_PRESET_ROOT"),
        }
    }

    #[test]
    fn thresholds_cover_level_fallback_inf_and_file_order_ties() {
        let dir = temp_dir("thresholds");
        write_json(&dir, "custom", "Universal", "726");
        write_thresholds(
            &dir,
            concat!(
                "#stratum\tq\tmin_contrast\tn_targets\n",
                "0,1,True\t0.001\t0.1\t1\n",
                "0,1,True\t0.01\t0.2\t1\n",
                "0,1,True\t0.02\t0.3\t1\n",
                "0,1,True\t0.05\t10\t1\n",
                "2,1,True\t0.05\t20\t1\n",
                "4,1,True\t0.05\tinf\t1\n",
                "2,3,True\t0.05\t30\t1\n",
                "2,5,True\t0.05\t50\t1\n",
                "8,7,False\t0.05\t80\t1\n",
                "0,9,False\t0.05\t90\t1\n",
                "0,1,True\t0.2\t200\t1\n",
            ),
        );
        let preset = Preset::load_from_dir(&dir).unwrap();
        assert_eq!(preset.level(0.0005), 0.001, "below all levels");
        assert_eq!(preset.level(0.03), 0.02, "largest level <= q");
        assert_eq!(preset.level(0.05), 0.05);
        assert_eq!(preset.level(0.5), 0.2, "above all levels");
        assert_eq!(preset.level(0.05 - 2e-12), 0.02);
        assert_eq!(preset.level(0.05 - 5e-13), 0.05, "1e-12 tolerance");

        assert_eq!(preset.threshold("2,3,True", 0.05).unwrap(), 30.0, "exact");
        assert_eq!(
            preset.threshold("1,1,True", 0.05).unwrap(),
            10.0,
            "same tx/type: equal len distance keeps first file row"
        );
        assert_eq!(
            preset.threshold("3,9,True", 0.05).unwrap(),
            50.0,
            "same type: len distance first, then tx distance"
        );
        assert_eq!(
            preset.threshold("3,1,True", 0.05).unwrap(),
            20.0,
            "same type: complete distance tie keeps first file row"
        );
        assert_eq!(
            preset.threshold("0,0,Missing", 0.05).unwrap(),
            10.0,
            "no same type: fall back to all rows"
        );
        assert_eq!(
            preset.threshold("1.5,1,True", 0.05).unwrap(),
            20.0,
            "Perl bins use NV arithmetic, not integer parsing"
        );
        assert_eq!(preset.threshold("1e0,1,True", 0.05).unwrap(), 10.0);
        assert!(preset.threshold("4,1,True", 0.05).unwrap().is_infinite());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn all_seven_bundled_presets_match_perl_metadata_levels_and_fallbacks() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("presets");
        let cases = [
            ("apicomplexan", "Universal", 519, 0.12),
            ("ciliate", "Tetrahymena", NO_AUTO_ACCEPT_NT, 6.19),
            ("fungus", "Universal", 615, 5.75),
            ("green_alga", "Universal", 1347, 1.30),
            ("insect", "Universal", 804, 9.65),
            ("mammal", "Universal", 726, 9.01),
            ("plant", "Universal", 663, 4.95),
        ];
        assert_eq!(
            bundled_presets(&root),
            cases.map(|case| case.0.to_string()).to_vec()
        );
        for (name, code, auto_accept, missing_stratum_threshold) in cases {
            let preset = Preset::load_with_root(name, &root).unwrap();
            assert_eq!(preset.meta.name, name);
            assert_eq!(preset.meta.genetic_code, code);
            assert_eq!(preset.auto_accept_nt(), auto_accept);
            assert!(preset
                .hexamer_scores
                .as_ref()
                .unwrap()
                .ends_with("hexamer.scores.gz"));
            assert!(preset
                .training_orfs
                .as_ref()
                .unwrap()
                .ends_with("training_orfs.cds.gz"));
            assert!(preset.kozak.as_ref().unwrap().ends_with("kozak.tsv"));
            assert_eq!(preset.levels.len(), 10);
            assert_eq!(preset.level(0.0005), 0.001);
            assert_eq!(preset.level(0.03), 0.02);
            assert_eq!(preset.level(0.05), 0.05);
            assert_eq!(preset.level(0.5), 0.5);
            assert_eq!(preset.level(1.0), 0.5);
            assert_eq!(
                preset.threshold("-1,0,False", 0.05).unwrap(),
                missing_stratum_threshold,
                "Perl fallback golden for {name}"
            );
        }
    }

    #[test]
    fn missing_or_corrupt_assets_fail_at_threshold_load_or_copy_stage() {
        let dir = temp_dir("missing");
        write_json(&dir, "custom", "Universal", "726");
        let error = Preset::load_from_dir(&dir).unwrap_err();
        assert_eq!(
            error,
            format!("Error, no thresholds.tsv in {}", dir.display())
        );
        write_thresholds(&dir, "0,0,True\t0.05\t1\t1\n");
        let preset = Preset::load_from_dir(&dir).unwrap();
        assert!(preset.kozak.is_none(), "missing Kozak is not an error");
        let hex_out = dir.join("hex.out");
        let training_out = dir.join("training.out");
        let error = preset.copy_hexamer_scores(&hex_out).unwrap_err();
        assert!(error.contains("cannot open hexamer.scores"));
        assert!(!hex_out.exists());
        let error = preset.copy_training_orfs(&training_out).unwrap_err();
        assert!(error.contains("cannot open training_orfs.cds"));
        assert!(!training_out.exists());

        std::fs::write(dir.join("hexamer.scores.gz"), b"not gzip").unwrap();
        let preset = Preset::load_from_dir(&dir).unwrap();
        let error = preset.copy_hexamer_scores(&hex_out).unwrap_err();
        assert!(error.contains("cannot read"), "copy-stage error: {error}");
        assert!(error.contains("hexamer.scores.gz"));

        std::fs::write(dir.join("thresholds.tsv.gz"), b"not gzip").unwrap();
        let error = Preset::load_from_dir(&dir).unwrap_err();
        assert!(error.contains("cannot read"), "load-stage error: {error}");
        assert!(error.contains("thresholds.tsv.gz"));
        std::fs::remove_dir_all(dir).unwrap();

        let no_json = temp_dir("no_json");
        let error = Preset::load_from_dir(&no_json).unwrap_err();
        assert!(error.contains("cannot open"));
        assert!(error.contains("preset.json"));
        std::fs::remove_dir_all(no_json).unwrap();
    }

    #[test]
    fn genetic_code_signatures_normalize_standard_and_universal() {
        let universal = genetic_code_signature("Universal").unwrap();
        assert_eq!(universal.len(), 64);
        for alias in ["", "universal", "UNIVERSAL", "standard", "StAnDaRd"] {
            assert_eq!(genetic_code_signature(alias).unwrap(), universal);
        }
        assert_ne!(genetic_code_signature("Tetrahymena").unwrap(), universal);
        assert_eq!(
            genetic_code_signature("not-a-code").unwrap_err(),
            "Sorry, not-a-code is not currently supported or recognized."
        );
    }

    #[test]
    fn all_genetic_code_signatures_match_perl_64_codon_goldens() {
        let cases = [
            (
                "Acetabularia",
                "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Candida",
                "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Ciliate",
                "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Dasycladacean",
                "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Euplotid",
                "FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Hexamita",
                "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Mesodinium",
                "FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Ascidian",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Chlorophycean",
                "FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Echinoderm",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Flatworm",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Invertebrates",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Protozoan",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Pterobranchia",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Scenedesmus_obliquus",
                "FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Thraustochytrium",
                "FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Trematode",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Vertebrates",
                "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
            ),
            (
                "Mitochondrial-Yeast",
                "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Pachysolen_tannophilus",
                "FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Peritrich",
                "FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "SR1_Gracilibacteria",
                "FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Tetrahymena",
                "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
            (
                "Universal",
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
            ),
        ];
        assert_eq!(cases.len(), tdrs_v7_core::TRANSDECODER_CODE_NAMES.len());
        let mismatches: Vec<String> = cases
            .into_iter()
            .filter_map(|(code, expected)| {
                let actual = genetic_code_signature(code).unwrap();
                (actual != expected).then(|| format!("{code}: actual={actual} expected={expected}"))
            })
            .collect();
        assert!(mismatches.is_empty(), "{}", mismatches.join("\n"));
    }
}
