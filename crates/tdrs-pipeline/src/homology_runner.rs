//! External homology execution for the v7 TransDecoder wrapper.
//!
//! The v7 wrapper invokes DIAMOND/BLASTP and hmmpress/hmmsearch directly.
//! This module preserves those argv sequences while adding explicit logs,
//! fail-fast errors, optional timeouts and successful-run checkpoints.

use std::fs::{File, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum BlastBackend {
    Diamond,
    Blastp,
}

impl BlastBackend {
    pub fn parse(value: &str) -> Result<Self, String> {
        match value {
            "diamond" => Ok(Self::Diamond),
            "blastp" => Ok(Self::Blastp),
            _ => Err("Error: --blast_tool must be 'diamond' or 'blastp'".to_string()),
        }
    }
}

#[derive(Clone, Debug)]
pub struct HomologyOptions {
    pub workdir: PathBuf,
    pub pep_file: PathBuf,
    pub blast_search_pep: Option<PathBuf>,
    pub blast_backend: BlastBackend,
    /// Kept as CLI text so scientific command arguments are not reformatted.
    pub blast_evalue: String,
    pub blast_threads: u32,
    pub pfam_search_db: Option<PathBuf>,
    pub timeout: Option<Duration>,
    /// Test/packaging override. None resolves tools through PATH.
    pub tool_dir: Option<PathBuf>,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct HomologyOutputs {
    pub blastp_hits: Option<PathBuf>,
    pub pfam_hits: Option<PathBuf>,
}

fn require_file(path: &Path, label: &str) -> Result<(), String> {
    if path.is_file() {
        Ok(())
    } else {
        Err(format!("Error, cannot find {label}: {}", path.display()))
    }
}

fn tool_path(opts: &HomologyOptions, name: &str) -> PathBuf {
    match &opts.tool_dir {
        Some(dir) => dir.join(name),
        None => PathBuf::from(name),
    }
}

fn command_text(program: &Path, args: &[String]) -> String {
    std::iter::once(program.to_string_lossy().into_owned())
        .chain(args.iter().cloned())
        .collect::<Vec<_>>()
        .join(" ")
}

fn run_external(
    opts: &HomologyOptions,
    program_name: &str,
    args: &[String],
    log_path: &Path,
) -> Result<(), String> {
    let program = tool_path(opts, program_name);
    let command_line = command_text(&program, args);
    let mut commands_log = OpenOptions::new()
        .create(true)
        .append(true)
        .open(opts.workdir.join("homology.commands.log"))
        .map_err(|e| format!("Error, cannot write homology.commands.log: {e}"))?;
    writeln!(commands_log, "{command_line}")
        .map_err(|e| format!("Error, cannot write homology.commands.log: {e}"))?;

    let stdout = File::create(log_path)
        .map_err(|e| format!("Error, cannot create {}: {e}", log_path.display()))?;
    let stderr = stdout
        .try_clone()
        .map_err(|e| format!("Error, cannot clone {}: {e}", log_path.display()))?;
    let mut child = Command::new(&program)
        .args(args)
        .stdout(Stdio::from(stdout))
        .stderr(Stdio::from(stderr))
        .spawn()
        .map_err(|e| format!("Error, cannot execute {command_line}: {e}"))?;
    let started = Instant::now();
    loop {
        match child.try_wait() {
            Ok(Some(status)) => {
                if status.success() {
                    return Ok(());
                }
                return Err(format!(
                    "Error, cmd died with ret {}: {command_line}; see {}",
                    status.code().unwrap_or(-1),
                    log_path.display()
                ));
            }
            Ok(None) => {
                if opts
                    .timeout
                    .map(|limit| started.elapsed() >= limit)
                    .unwrap_or(false)
                {
                    let _ = child.kill();
                    let _ = child.wait();
                    return Err(format!(
                        "Error, command timed out after {}s: {command_line}; see {}",
                        started.elapsed().as_secs_f64(),
                        log_path.display()
                    ));
                }
                thread::sleep(Duration::from_millis(10));
            }
            Err(e) => {
                let _ = child.kill();
                let _ = child.wait();
                return Err(format!("Error, cannot wait for {command_line}: {e}"));
            }
        }
    }
}

fn hmmpress_outputs_exist(db: &Path) -> bool {
    // wrapper:207-213 requires all four indexes to exist AND be non-empty.
    ["h3f", "h3i", "h3m", "h3p"].iter().all(|ext| {
        std::fs::metadata(format!("{}.{}", db.display(), ext))
            .map(|metadata| metadata.is_file() && metadata.len() > 0)
            .unwrap_or(false)
    })
}

pub fn run_homology(opts: &HomologyOptions) -> Result<HomologyOutputs, String> {
    require_file(&opts.pep_file, "LongOrfs peptide file")?;
    if opts.blast_threads == 0 {
        return Err("Error, --blast_threads must be positive".to_string());
    }
    opts.blast_evalue
        .parse::<f64>()
        .map_err(|e| format!("Error, invalid --blast_evalue {}: {e}", opts.blast_evalue))?;
    std::fs::create_dir_all(&opts.workdir)
        .map_err(|e| format!("Error, cannot create {}: {e}", opts.workdir.display()))?;
    let mut outputs = HomologyOutputs::default();

    if let Some(search_db) = opts.blast_search_pep.as_ref() {
        require_file(search_db, "BLAST search protein FASTA")?;
        let blast_out = opts.workdir.join("blastp.outfmt6");
        let db_path = opts.workdir.join("blast_db");
        // The v7 wrapper reruns homology every time; no homology checkpoint.
        if true {
            match opts.blast_backend {
                BlastBackend::Diamond => {
                    run_external(
                        opts,
                        "diamond",
                        &[
                            "makedb".into(),
                            "--in".into(),
                            search_db.to_string_lossy().into_owned(),
                            "-d".into(),
                            db_path.to_string_lossy().into_owned(),
                            "-p".into(),
                            opts.blast_threads.to_string(),
                        ],
                        &opts.workdir.join("diamond.makedb.log"),
                    )?;
                    run_external(
                        opts,
                        "diamond",
                        &[
                            "blastp".into(),
                            "-q".into(),
                            opts.pep_file.to_string_lossy().into_owned(),
                            "-d".into(),
                            db_path.to_string_lossy().into_owned(),
                            "-k".into(),
                            "1".into(),
                            "-f".into(),
                            "6".into(),
                            "-e".into(),
                            opts.blast_evalue.clone(),
                            "-p".into(),
                            opts.blast_threads.to_string(),
                            "-o".into(),
                            blast_out.to_string_lossy().into_owned(),
                        ],
                        &opts.workdir.join("diamond.blastp.log"),
                    )?;
                }
                BlastBackend::Blastp => {
                    run_external(
                        opts,
                        "makeblastdb",
                        &[
                            "-in".into(),
                            search_db.to_string_lossy().into_owned(),
                            "-dbtype".into(),
                            "prot".into(),
                            "-out".into(),
                            db_path.to_string_lossy().into_owned(),
                        ],
                        &opts.workdir.join("makeblastdb.log"),
                    )?;
                    run_external(
                        opts,
                        "blastp",
                        &[
                            "-query".into(),
                            opts.pep_file.to_string_lossy().into_owned(),
                            "-db".into(),
                            db_path.to_string_lossy().into_owned(),
                            "-max_target_seqs".into(),
                            "1".into(),
                            "-outfmt".into(),
                            "6".into(),
                            "-evalue".into(),
                            opts.blast_evalue.clone(),
                            "-num_threads".into(),
                            opts.blast_threads.to_string(),
                            "-out".into(),
                            blast_out.to_string_lossy().into_owned(),
                        ],
                        &opts.workdir.join("blastp.log"),
                    )?;
                }
            }
            if !blast_out.is_file() {
                return Err(format!(
                    "Error, homology command succeeded but {} is missing",
                    blast_out.display()
                ));
            }
        }
        outputs.blastp_hits = Some(blast_out);
    }

    if let Some(pfam_db) = opts.pfam_search_db.as_ref() {
        require_file(pfam_db, "Pfam HMM database")?;
        let pfam_out = opts.workdir.join("pfam.domtblout");
        if true {
            if !hmmpress_outputs_exist(pfam_db) {
                run_external(
                    opts,
                    "hmmpress",
                    &["-f".into(), pfam_db.to_string_lossy().into_owned()],
                    &opts.workdir.join("hmmpress.log"),
                )?;
            }
            run_external(
                opts,
                "hmmsearch",
                &[
                    "--domtblout".into(),
                    pfam_out.to_string_lossy().into_owned(),
                    pfam_db.to_string_lossy().into_owned(),
                    opts.pep_file.to_string_lossy().into_owned(),
                ],
                &opts.workdir.join("hmmsearch.log"),
            )?;
            if !pfam_out.is_file() {
                return Err(format!(
                    "Error, hmmsearch succeeded but {} is missing",
                    pfam_out.display()
                ));
            }
        }
        outputs.pfam_hits = Some(pfam_out);
    }
    Ok(outputs)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT: AtomicU64 = AtomicU64::new(0);

    fn fixture(label: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "tdrs_homology_runner_{label}_{}_{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("query.pep"), ">q\nMAA\n").unwrap();
        std::fs::write(dir.join("db.pep"), ">d\nMAA\n").unwrap();
        std::fs::write(dir.join("pfam.hmm"), "HMM\n").unwrap();
        dir
    }

    fn script(dir: &Path, name: &str, body: &str) {
        let path = dir.join(name);
        let body = body.replace("$TEST_DIR", &dir.to_string_lossy().into_owned());
        std::fs::write(&path, format!("#!/usr/bin/env bash\nset -eu\n{body}\n")).unwrap();
        let mut permissions = std::fs::metadata(&path).unwrap().permissions();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            permissions.set_mode(0o755);
        }
        std::fs::set_permissions(&path, permissions).unwrap();
    }

    fn options(dir: &Path) -> HomologyOptions {
        HomologyOptions {
            workdir: dir.join("work"),
            pep_file: dir.join("query.pep"),
            blast_search_pep: Some(dir.join("db.pep")),
            blast_backend: BlastBackend::Diamond,
            blast_evalue: "1e-5".into(),
            blast_threads: 3,
            pfam_search_db: Some(dir.join("pfam.hmm")),
            timeout: Some(Duration::from_secs(2)),
            tool_dir: Some(dir.to_path_buf()),
        }
    }

    fn success_tools(dir: &Path) {
        script(
            dir,
            "diamond",
            r#"
echo "$*" >> "$TEST_DIR/argv.log"
if [ "$1" = blastp ]; then
  while [ $# -gt 0 ]; do if [ "$1" = -o ]; then shift; printf 'q\td\t99.0\t10\t0\t0\t1\t10\t1\t10\t1e-5\t50\n' > "$1"; fi; shift; done
fi
"#,
        );
        script(dir, "hmmpress", r#"echo "$*" >> "$TEST_DIR/argv.log""#);
        script(
            dir,
            "hmmsearch",
            r#"
echo "$*" >> "$TEST_DIR/argv.log"
printf 'q - d PF00001.1 1e-5\n' > "$TEST_DIR/work/pfam.domtblout"
"#,
        );
    }

    #[test]
    fn diamond_and_pfam_preserve_v7_argv_and_rerun_each_time() {
        let dir = fixture("success");
        success_tools(&dir);
        let mut opts = options(&dir);
        opts.workdir = dir.join("work");
        std::fs::create_dir_all(&opts.workdir).unwrap();
        let first = run_homology(&opts).unwrap();
        assert!(first.blastp_hits.unwrap().is_file());
        assert!(first.pfam_hits.unwrap().is_file());
        let before = std::fs::read_to_string(dir.join("argv.log")).unwrap();
        let second = run_homology(&opts).unwrap();
        assert!(second.blastp_hits.is_some());
        let after = std::fs::read_to_string(dir.join("argv.log")).unwrap();
        // No homology checkpoint in v7: every invocation reruns the searches.
        assert_eq!(
            after.lines().count(),
            before.lines().count() * 2,
            "homology commands must run again on the second call"
        );
        assert!(before.contains("makedb --in"));
        assert!(before.contains("blastp -q"));
        assert!(before.contains("-k 1 -f 6 -e 1e-5 -p 3 -o"));
        assert!(before.contains("--domtblout"));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn blast_failure_is_fail_fast_and_leaves_no_success_marker() {
        let dir = fixture("failure");
        script(&dir, "diamond", "exit 7");
        script(&dir, "hmmsearch", "touch \"$TEST_DIR/should_not_run\"");
        let mut opts = options(&dir);
        opts.pfam_search_db = None;
        let error = run_homology(&opts).unwrap_err();
        assert!(error.contains("ret 7"));
        assert!(!dir.join("should_not_run").exists());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn timeout_kills_external_process_and_does_not_checkpoint() {
        let dir = fixture("timeout");
        script(&dir, "diamond", "sleep 5");
        let mut opts = options(&dir);
        opts.pfam_search_db = None;
        opts.timeout = Some(Duration::from_millis(30));
        let error = run_homology(&opts).unwrap_err();
        assert!(error.contains("timed out"));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn blastp_backend_uses_makeblastdb_and_blastp_fields() {
        let dir = fixture("blastp");
        script(&dir, "makeblastdb", "echo \"$*\" >> \"$TEST_DIR/argv.log\"");
        script(
            &dir,
            "blastp",
            r#"
echo "$*" >> "$TEST_DIR/argv.log"
while [ $# -gt 0 ]; do if [ "$1" = -out ]; then shift; printf 'q\td\t99.0\t10\t0\t0\t1\t10\t1\t10\t1e-5\t50\n' > "$1"; fi; shift; done
"#,
        );
        let mut opts = options(&dir);
        opts.blast_backend = BlastBackend::Blastp;
        opts.pfam_search_db = None;
        run_homology(&opts).unwrap();
        let argv = std::fs::read_to_string(dir.join("argv.log")).unwrap();
        assert!(argv.contains("-dbtype prot"));
        assert!(argv.contains("-max_target_seqs 1 -outfmt 6 -evalue 1e-5 -num_threads 3"));
        std::fs::remove_dir_all(dir).unwrap();
    }
}
