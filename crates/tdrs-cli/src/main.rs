//! TDRS multicall binary: TDRS / TDRS.LongOrfs / TDRS.Predict / tdrs.
//!
//! Applet selection: argv[0] basename, or `tdrs <applet> ...`.
//! LongOrfs CLI replicates util/TransDecoder.LongOrfs GetOptions semantics:
//! -h prints the original usage to STDERR and exits 255.

use clap::{Arg, ArgAction, Command};
use tdrs_pipeline::wrapper::{run_wrapper, WrapperOptions};
use tdrs_pipeline::{run_longorfs_with_threads, LongOrfsOptions};

const LONGORFS_USAGE: &str = include_str!("longorfs_usage.txt");
const PREDICT_USAGE: &str = include_str!("predict_usage.txt");

fn parse_threads(value: &str) -> Result<usize, String> {
    let threads = value
        .parse::<usize>()
        .map_err(|_| "thread count must be a positive integer".to_string())?;
    if threads == 0 {
        return Err("thread count must be at least 1".to_string());
    }
    Ok(threads)
}

fn threads_arg() -> Arg {
    Arg::new("threads")
        .short('@')
        .long("threads")
        .num_args(1)
        .value_name("int")
        .value_parser(parse_threads)
        .default_value("1")
}

fn longorfs_command() -> Command {
    Command::new("TDRS.LongOrfs")
        .args_override_self(true)
        .disable_help_flag(true)
        .disable_version_flag(true)
        .arg(
            Arg::new("t")
                .short('t')
                .long("t")
                .num_args(1)
                .value_name("string"),
        )
        .arg(
            Arg::new("m")
                .short('m')
                .long("m")
                .num_args(1)
                .value_name("int")
                .default_value("50"),
        )
        .arg(
            Arg::new("genetic_code")
                .short('G')
                .long("genetic_code")
                .alias("G")
                .num_args(1)
                .default_value("universal"),
        )
        .arg(
            Arg::new("h")
                .short('h')
                .long("h")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("v")
                .short('v')
                .long("v")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("S")
                .short('S')
                .long("S")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("gene_trans_map")
                .long("gene_trans_map")
                .num_args(1),
        )
        .arg(
            Arg::new("output_dir")
                .short('O')
                .long("output_dir")
                .alias("O")
                .num_args(1),
        )
        .arg(
            Arg::new("complete_orfs_only")
                .long("complete_orfs_only")
                .action(ArgAction::SetTrue),
        )
        .arg(threads_arg())
}

fn die_usage() -> ! {
    eprint!("{LONGORFS_USAGE}");
    std::process::exit(255);
}

fn die_predict_usage() -> ! {
    eprint!("{PREDICT_USAGE}");
    std::process::exit(255);
}

fn predict_command() -> Command {
    Command::new("TDRS.Predict")
        .args_override_self(true)
        .disable_help_flag(true)
        .disable_version_flag(true)
        .arg(Arg::new("t").short('t').long("t").num_args(1))
        .arg(
            Arg::new("h")
                .short('h')
                .long("h")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("v")
                .short('v')
                .long("v")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("T")
                .short('T')
                .long("T")
                .num_args(1)
                .value_parser(clap::value_parser!(usize))
                .default_value("500"),
        )
        .arg(
            Arg::new("retain_long_orfs_mode")
                .long("retain_long_orfs_mode")
                .num_args(1)
                .default_value("dynamic"),
        )
        .arg(
            Arg::new("retain_long_orfs_length")
                .long("retain_long_orfs_length")
                .num_args(1)
                .value_parser(clap::value_parser!(i64))
                .default_value("1000000"),
        )
        .arg(
            Arg::new("retain_pfam_hits")
                .long("retain_pfam_hits")
                .num_args(1),
        )
        .arg(
            Arg::new("retain_blastp_hits")
                .long("retain_blastp_hits")
                .num_args(1),
        )
        .arg(
            Arg::new("retain_multiple_orfs")
                .long("retain_multiple_orfs")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("single_best_only")
                .long("single_best_only")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("output_dir")
                .short('O')
                .long("output_dir")
                .alias("O")
                .num_args(1),
        )
        .arg(
            Arg::new("max_qvalue")
                .long("max_qvalue")
                .alias("decoy_q")
                .num_args(1)
                .value_parser(clap::value_parser!(f64)),
        )
        .arg(
            Arg::new("precise")
                .long("precise")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("sensitive")
                .long("sensitive")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("decoy_shuffles")
                .long("decoy_shuffles")
                .num_args(1)
                .value_parser(clap::value_parser!(u32))
                .default_value("0"),
        )
        .arg(
            Arg::new("decoy_seed")
                .long("decoy_seed")
                .num_args(1)
                .value_parser(clap::value_parser!(u32))
                .default_value("42"),
        )
        .arg(Arg::new("preset").long("preset").num_args(1))
        .arg(
            Arg::new("start_contrast_alpha")
                .long("start_contrast_alpha")
                .num_args(1)
                .value_parser(clap::value_parser!(f64))
                .default_value("0.4"),
        )
        .arg(
            Arg::new("start_kozak_weight")
                .long("start_kozak_weight")
                .num_args(1)
                .value_parser(clap::value_parser!(f64))
                .default_value("17"),
        )
        .arg(
            Arg::new("genetic_code")
                .short('G')
                .long("genetic_code")
                .alias("G")
                .num_args(1)
                .default_value("Universal"),
        )
        .arg(
            Arg::new("no_refine_starts")
                .long("no_refine_starts")
                .action(ArgAction::SetTrue),
        )
        .arg(threads_arg().alias("cpu"))
        .arg(Arg::new("reuse").long("reuse").action(ArgAction::SetTrue))
        .arg(Arg::new("search_pfam").long("search_pfam").num_args(1))
        .arg(Arg::new("debug").long("debug").action(ArgAction::SetTrue))
}

const WRAPPER_USAGE: &str = include_str!("wrapper_usage.txt");

fn wrapper_command() -> Command {
    Command::new("TDRS")
        .args_override_self(true)
        .disable_help_flag(true)
        .disable_version_flag(true)
        .arg(
            Arg::new("t")
                .short('t')
                .long("transcripts")
                .alias("t")
                .num_args(1),
        )
        .arg(Arg::new("genome").long("genome").num_args(1))
        .arg(Arg::new("gtf").long("gtf").num_args(1))
        .arg(
            Arg::new("m")
                .short('m')
                .long("m")
                .num_args(1)
                .value_parser(clap::value_parser!(i64))
                .default_value("50"),
        )
        .arg(
            Arg::new("S")
                .short('S')
                .long("S")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("genetic_code")
                .short('G')
                .long("genetic_code")
                .alias("G")
                .num_args(1)
                .default_value("universal"),
        )
        .arg(
            Arg::new("gene_trans_map")
                .long("gene_trans_map")
                .num_args(1),
        )
        .arg(
            Arg::new("complete_orfs_only")
                .long("complete_orfs_only")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("blast_search_pep")
                .long("blast_search_pep")
                .num_args(1),
        )
        .arg(
            Arg::new("blast_tool")
                .long("blast_tool")
                .num_args(1)
                .default_value("diamond"),
        )
        .arg(
            Arg::new("blast_evalue")
                .long("blast_evalue")
                .num_args(1)
                .value_parser(clap::value_parser!(f64))
                .default_value("0.00001"),
        )
        .arg(
            Arg::new("blast_threads")
                .long("blast_threads")
                .num_args(1)
                .value_parser(clap::value_parser!(i64))
                .default_value("1"),
        )
        .arg(
            Arg::new("T")
                .short('T')
                .long("T")
                .num_args(1)
                .value_parser(clap::value_parser!(usize))
                .default_value("500"),
        )
        .arg(
            Arg::new("retain_long_orfs_mode")
                .long("retain_long_orfs_mode")
                .num_args(1)
                .default_value("dynamic"),
        )
        .arg(
            Arg::new("retain_long_orfs_length")
                .long("retain_long_orfs_length")
                .num_args(1)
                .value_parser(clap::value_parser!(i64))
                .default_value("1000000"),
        )
        .arg(
            Arg::new("pfam_search_db")
                .long("pfam_search_db")
                .alias("pfam-search-db")
                .num_args(1),
        )
        .arg(
            Arg::new("single_best_only")
                .long("single_best_only")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("retain_multiple_orfs")
                .long("retain_multiple_orfs")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("no_refine_starts")
                .long("no_refine_starts")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("max_qvalue")
                .long("max_qvalue")
                .num_args(1)
                .value_parser(clap::value_parser!(f64)),
        )
        .arg(
            Arg::new("precise")
                .long("precise")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("sensitive")
                .long("sensitive")
                .action(ArgAction::SetTrue),
        )
        .arg(Arg::new("preset").long("preset").num_args(1))
        .arg(threads_arg())
        .arg(
            Arg::new("output_dir")
                .short('O')
                .long("output_dir")
                .alias("O")
                .num_args(1),
        )
        .arg(
            Arg::new("v")
                .short('v')
                .long("verbose")
                .alias("v")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("h")
                .short('h')
                .long("help")
                .alias("h")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("version")
                .long("version")
                .action(ArgAction::SetTrue),
        )
}

fn run_wrapper_applet(args: Vec<String>) -> i32 {
    let args: Vec<String> = std::iter::once("TDRS".to_string()).chain(args).collect();
    let matches = match wrapper_command().try_get_matches_from(args) {
        Ok(matches) => matches,
        Err(error) => {
            eprintln!("Error, don't understand options: {error}");
            return 255;
        }
    };
    if matches.get_flag("h") {
        print!("{WRAPPER_USAGE}");
        return 0;
    }
    if matches.get_flag("version") {
        println!("TransDecoder 7.0.0");
        return 0;
    }
    let output_dir = matches
        .get_one::<String>("output_dir")
        .cloned()
        .unwrap_or_else(|| {
            std::env::current_dir()
                .map(|path| path.to_string_lossy().into_owned())
                .unwrap_or_else(|_| ".".to_string())
        });
    let opts = WrapperOptions {
        transcripts_file: matches.get_one::<String>("t").cloned(),
        genome_file: matches.get_one::<String>("genome").cloned(),
        gtf_file: matches.get_one::<String>("gtf").cloned(),
        min_protein_length: matches.get_one::<i64>("m").copied().unwrap(),
        strand_specific: matches.get_flag("S"),
        genetic_code: matches.get_one::<String>("genetic_code").cloned().unwrap(),
        gene_trans_map: matches.get_one::<String>("gene_trans_map").cloned(),
        complete_orfs_only: matches.get_flag("complete_orfs_only"),
        blast_search_pep: matches.get_one::<String>("blast_search_pep").cloned(),
        blast_tool: matches.get_one::<String>("blast_tool").cloned().unwrap(),
        blast_evalue: matches.get_one::<f64>("blast_evalue").copied().unwrap(),
        blast_threads: matches.get_one::<i64>("blast_threads").copied().unwrap(),
        threads: matches.get_one::<usize>("threads").copied().unwrap(),
        top_orfs_train: matches.get_one::<usize>("T").copied().unwrap(),
        retain_long_orfs_mode: matches
            .get_one::<String>("retain_long_orfs_mode")
            .cloned()
            .unwrap(),
        retain_long_orfs_length: matches
            .get_one::<i64>("retain_long_orfs_length")
            .copied()
            .unwrap(),
        pfam_search_db: matches.get_one::<String>("pfam_search_db").cloned(),
        single_best_only: matches.get_flag("single_best_only"),
        retain_multiple_orfs: matches.get_flag("retain_multiple_orfs"),
        no_refine_starts: matches.get_flag("no_refine_starts"),
        max_qvalue: matches.get_one::<f64>("max_qvalue").copied(),
        precise: matches.get_flag("precise"),
        sensitive: matches.get_flag("sensitive"),
        preset: matches.get_one::<String>("preset").cloned(),
        output_dir,
        verbose: matches.get_flag("v"),
    };
    match run_wrapper(&opts) {
        Ok(_) => 0,
        Err(error) => {
            if error.starts_with("Error: provide -t/--transcripts") {
                // wrapper:183 dies with the message followed by the full usage.
                eprintln!("{error}\n{WRAPPER_USAGE}");
            } else {
                eprintln!("{error}");
            }
            wrapper_error_exit_code(&error, opts.transcripts_file.is_some())
        }
    }
}

fn wrapper_error_exit_code(error: &str, transcripts_option_supplied: bool) -> i32 {
    // Perl `die` uses $! when a failed -s/-e test set errno (ENOENT => 2);
    // pure usage/logic dies have $! == 0 and therefore exit 255.
    if error.contains("file not found:")
        || (error.starts_with("Error: provide -t/--transcripts") && transcripts_option_supplied)
    {
        2
    } else {
        255
    }
}

fn resolve_max_qvalue(matches: &clap::ArgMatches) -> Result<f64, String> {
    let q_flags = matches.get_one::<f64>("max_qvalue").is_some() as u8
        + matches.get_flag("precise") as u8
        + matches.get_flag("sensitive") as u8;
    if q_flags > 1 {
        return Err("Error, use only one of --max_qvalue, --precise and --sensitive".to_string());
    }
    Ok(if matches.get_flag("precise") {
        0.01
    } else if matches.get_flag("sensitive") {
        0.2
    } else {
        matches
            .get_one::<f64>("max_qvalue")
            .copied()
            .unwrap_or(0.05)
    })
}

fn predict_error_exit_code(error: &str) -> i32 {
    // Presets::resolve/new/copy_plain use confess. The frozen entry exits 20
    // for unknown names and 2 for asset load/copy failures; explicit Predict
    // die paths (q conflicts and genetic-code mismatch) exit 255.
    if error.starts_with("Error, no preset '")
        && error.contains("not a preset directory or a bundled preset")
    {
        20
    } else if error.starts_with("Error, no thresholds.tsv in")
        || error.starts_with("Error, cannot open ")
        || error.starts_with("Error, cannot read ")
        || error.starts_with("Error, cannot write ")
    {
        2
    } else {
        255
    }
}

fn run_predict_applet(args: Vec<String>) -> i32 {
    let args: Vec<String> = std::iter::once("TDRS.Predict".to_string())
        .chain(args)
        .collect();
    let matches = match predict_command().try_get_matches_from(args) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("Error, don't understand options: {e}");
            return 255;
        }
    };
    if matches.get_flag("h") {
        die_predict_usage();
    }
    let transcripts = matches.get_one::<String>("t").cloned();
    let ok_input = transcripts
        .as_ref()
        .map(|p| std::fs::metadata(p).map(|m| m.len() > 0).unwrap_or(false))
        .unwrap_or(false);
    if !ok_input {
        die_predict_usage();
    }
    // Predict:263-268: q-value conflicts are diagnosed before preset loading,
    // homology validation, workdir creation or any scientific side effect.
    let max_qvalue = match resolve_max_qvalue(&matches) {
        Ok(q) => q,
        Err(e) => {
            eprintln!("{e}");
            return 255;
        }
    };
    let opts = tdrs_pipeline::predict::PredictOptions {
        transcripts_file: transcripts.unwrap(),
        output_dir: matches
            .get_one::<String>("output_dir")
            .cloned()
            .unwrap_or_else(|| {
                std::env::current_dir()
                    .map(|p| p.to_string_lossy().into_owned())
                    .unwrap_or_else(|_| ".".to_string())
            }),
        top_orfs_train: matches.get_one::<usize>("T").copied().unwrap(),
        max_prot_length_for_training: 5000,
        genetic_code: matches.get_one::<String>("genetic_code").cloned().unwrap(),
        retain_long_orfs_mode: matches
            .get_one::<String>("retain_long_orfs_mode")
            .cloned()
            .unwrap(),
        retain_long_orfs_length: matches
            .get_one::<i64>("retain_long_orfs_length")
            .copied()
            .unwrap(),
        max_qvalue,
        decoy_shuffles: matches.get_one::<u32>("decoy_shuffles").copied().unwrap(),
        decoy_seed: matches.get_one::<u32>("decoy_seed").copied().unwrap(),
        start_contrast_alpha: matches
            .get_one::<f64>("start_contrast_alpha")
            .copied()
            .unwrap(),
        start_kozak_weight: matches
            .get_one::<f64>("start_kozak_weight")
            .copied()
            .unwrap(),
        no_refine_starts: matches.get_flag("no_refine_starts"),
        retain_multiple_orfs: matches.get_flag("retain_multiple_orfs"),
        preset: matches.get_one::<String>("preset").cloned(),
        retain_pfam_hits: matches.get_one::<String>("retain_pfam_hits").cloned(),
        retain_blastp_hits: matches.get_one::<String>("retain_blastp_hits").cloned(),
    };
    let threads = matches.get_one::<usize>("threads").copied().unwrap();
    match tdrs_pipeline::predict::run_predict_with_threads(&opts, threads) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("{e}");
            predict_error_exit_code(&e)
        }
    }
}

fn run_longorfs_applet(args: Vec<String>) -> i32 {
    // clap's get_matches_from expects argv[0] to be the binary name.
    let args: Vec<String> = std::iter::once("TDRS.LongOrfs".to_string())
        .chain(args)
        .collect();
    let matches = match longorfs_command().try_get_matches_from(args) {
        Ok(m) => m,
        Err(e) => {
            // Getopt::Long pass_through + @ARGV check behaviour.
            eprintln!("Error, don't understand options: {e}");
            return 255;
        }
    };
    if matches.get_flag("h") {
        die_usage();
    }
    let transcripts = matches.get_one::<String>("t").cloned();
    let ok_input = transcripts
        .as_ref()
        .map(|p| std::fs::metadata(p).map(|m| m.len() > 0).unwrap_or(false))
        .unwrap_or(false);
    if !ok_input {
        die_usage();
    }
    let output_dir = matches
        .get_one::<String>("output_dir")
        .cloned()
        .unwrap_or_else(|| {
            std::env::current_dir()
                .map(|p| p.to_string_lossy().into_owned())
                .unwrap_or_else(|_| ".".to_string())
        });
    let min_protein_length = match matches.get_one::<String>("m").map(|v| v.parse::<i64>()) {
        Some(Ok(n)) => n,
        Some(Err(_)) => {
            // GetOptions m=i rejects non-integer values; never silently
            // fall back to the default (critical-review #1).
            eprintln!("Error, invalid integer for option -m");
            return 255;
        }
        None => 50,
    };
    let opts = LongOrfsOptions {
        transcripts_file: transcripts.unwrap(),
        min_protein_length,
        genetic_code: matches.get_one::<String>("genetic_code").cloned().unwrap(),
        top_strand_only: matches.get_flag("S"),
        gene_trans_map_file: matches.get_one::<String>("gene_trans_map").cloned(),
        output_dir,
        complete_orfs_only: matches.get_flag("complete_orfs_only"),
        verbose: matches.get_flag("v"),
    };
    let threads = matches.get_one::<usize>("threads").copied().unwrap();
    match run_longorfs_with_threads(&opts, threads) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("{e}");
            255
        }
    }
}

fn utility_text(path: &str) -> Result<String, String> {
    std::fs::read_to_string(path).map_err(|e| format!("cannot open file {path}: {e}"))
}

fn utility_genome(path: &str) -> Result<std::collections::HashMap<String, String>, String> {
    let records = tdrs_pipeline::read_fasta_records(std::path::Path::new(path))?;
    Ok(records
        .into_iter()
        .map(|record| (record.accession, record.sequence))
        .collect())
}

fn run_utility_applet(applet: &str, args: &[String]) -> i32 {
    let result: Result<String, String> = (|| match applet {
        "TDRS.gff3_file_to_proteins" => {
            let mut gff3 = None;
            let mut fasta = None;
            let mut seq_type = "prot".to_string();
            let mut genetic_code = "Universal".to_string();
            let mut index = 0;
            while index < args.len() {
                let value = |index: usize| -> Result<String, String> {
                    args.get(index + 1)
                        .cloned()
                        .ok_or_else(|| format!("missing value for {}", args[index]))
                };
                match args[index].as_str() {
                    "--gff3" => gff3 = Some(value(index)?),
                    "--fasta" => fasta = Some(value(index)?),
                    "--seqType" => seq_type = value(index)?,
                    "--genetic_code" => genetic_code = value(index)?,
                    option => return Err(format!("unknown option {option}")),
                }
                index += 2;
            }
            let gff3 = gff3.ok_or_else(|| "--gff3 is required".to_string())?;
            let fasta = fasta.ok_or_else(|| "--fasta is required".to_string())?;
            let table = tdrs_v7_core::validate_genetic_code_cli(&genetic_code)?;
            tdrs_pipeline::utilities::gff3_file_to_proteins(
                &utility_text(&gff3)?,
                &utility_genome(&fasta)?,
                &seq_type,
                table,
            )
        }
        "TDRS.gff3_file_to_bed" => {
            let path = args.first().ok_or_else(|| "usage: gff3_file".to_string())?;
            if args.len() != 1 {
                return Err("usage: gff3_file".to_string());
            }
            tdrs_pipeline::utilities::gff3_file_to_bed(&utility_text(path)?)
        }
        "TDRS.gtf_to_bed" => {
            let path = args
                .first()
                .ok_or_else(|| "usage: cufflinks.gtf".to_string())?;
            if args.len() != 1 {
                return Err("usage: cufflinks.gtf".to_string());
            }
            tdrs_pipeline::utilities::gtf_to_bed(&utility_text(path)?)
        }
        "TDRS.remove_eclipsed_ORFs" => {
            let path = args.first().ok_or_else(|| "usage: gff3_file".to_string())?;
            if args.len() != 1 {
                return Err("usage: gff3_file".to_string());
            }
            tdrs_pipeline::utilities::remove_eclipsed_orfs(&utility_text(path)?)
        }
        "TDRS.gtf_to_alignment_gff3" => {
            let path = args
                .first()
                .ok_or_else(|| "usage: cufflinks.gtf".to_string())?;
            if args.len() != 1 {
                return Err("usage: cufflinks.gtf".to_string());
            }
            tdrs_pipeline::utilities::gtf_to_alignment(&utility_text(path)?)
        }
        "TDRS.gtf_genome_to_cdna_fasta" => {
            if args.len() != 2 {
                return Err("usage: cufflinks.gtf genome.fasta".to_string());
            }
            tdrs_pipeline::utilities::gtf_genome_to_cdna(
                &utility_text(&args[0])?,
                &utility_genome(&args[1])?,
            )
        }
        "TDRS.cdna_alignment_orf_to_genome_orf" => {
            if args.len() < 3 || args.len() > 4 {
                return Err(
                    "usage: cdna_orfs.genes.gff3 cdna_genome.alignments.gff3 cdna.fasta [DEBUG]"
                        .to_string(),
                );
            }
            let orf_gff = utility_text(&args[0])?;
            let chains = tdrs_pipeline::wrapper::parse_gtf(&utility_text(&args[1])?)?;
            let records = tdrs_pipeline::read_fasta_records(std::path::Path::new(&args[2]))?;
            let lengths = records
                .into_iter()
                .map(|record| (record.accession, record.sequence.len()))
                .collect();
            Ok(tdrs_pipeline::wrapper::propagate_orfs_to_genome(&orf_gff, &chains, &lengths)?.gff3)
        }
        _ => return Err(format!("unknown utility {applet}")),
    })();
    match result {
        Ok(text) => {
            print!("{text}");
            0
        }
        Err(error) => {
            eprintln!("{applet}: {error}");
            255
        }
    }
}

fn main() {
    let argv: Vec<String> = std::env::args().collect();
    let prog = std::path::Path::new(&argv[0])
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "tdrs".to_string());
    let (applet, rest): (String, Vec<String>) = match prog.as_str() {
        "TDRS"
        | "TDRS.LongOrfs"
        | "TDRS.Predict"
        | "TransDecoder"
        | "TransDecoder.LongOrfs"
        | "TransDecoder.Predict" => (prog.clone(), argv[1..].to_vec()),
        _ => {
            if argv.len() > 1 && !argv[1].starts_with('-') {
                (argv[1].clone(), argv[2..].to_vec())
            } else {
                // With no explicit applet, tdrs/tdrs-cli behaves like the
                // TransDecoder wrapper; `tdrs --version` therefore works too.
                ("TDRS".to_string(), argv[1..].to_vec())
            }
        }
    };
    let code = match applet.as_str() {
        "TDRS.LongOrfs" | "TransDecoder.LongOrfs" | "LongOrfs" | "longorfs" => {
            run_longorfs_applet(rest)
        }
        "TDRS.Predict" | "TransDecoder.Predict" | "Predict" | "predict" => run_predict_applet(rest),
        "TDRS" | "TransDecoder" => run_wrapper_applet(rest),
        "TDRS.gff3_file_to_proteins"
        | "TDRS.gff3_file_to_bed"
        | "TDRS.gtf_to_bed"
        | "TDRS.remove_eclipsed_ORFs"
        | "TDRS.gtf_to_alignment_gff3"
        | "TDRS.gtf_genome_to_cdna_fasta"
        | "TDRS.cdna_alignment_orf_to_genome_orf" => run_utility_applet(&applet, &rest),
        other => {
            eprintln!("unknown applet: {other}");
            2
        }
    };
    std::process::exit(code);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn predict_usage_is_the_perl_text_not_a_dependency_error() {
        assert!(PREDICT_USAGE.contains("Transdecoder.LongOrfs|http://transdecoder.github.io"));
        assert!(PREDICT_USAGE.contains(".Predict"));
        assert!(PREDICT_USAGE.contains("apicomplexan, ciliate, fungus"));
        assert!(!PREDICT_USAGE.contains("Can't locate URI/Escape.pm"));
    }

    #[test]
    fn predict_registers_all_25_perl_options() {
        assert_eq!(predict_command().get_arguments().count(), 25);
        let matches = predict_command()
            .try_get_matches_from([
                "TDRS.Predict",
                "-t",
                "tx.fa",
                "--decoy_q",
                "0.01",
                "--single_best_only",
                "--retain_long_orfs_mode",
                "strict",
                "--retain_long_orfs_length",
                "123",
                "--cpu",
                "2",
                "--reuse",
                "--search_pfam",
                "legacy",
                "--debug",
            ])
            .unwrap();
        assert_eq!(resolve_max_qvalue(&matches).unwrap(), 0.01);
        assert_eq!(
            matches.get_one::<i64>("retain_long_orfs_length"),
            Some(&123)
        );
        assert!(matches.get_flag("single_best_only"));
        assert!(!matches.get_flag("retain_multiple_orfs"));
        assert_eq!(matches.get_one::<usize>("threads"), Some(&2));
    }

    #[test]
    fn qvalue_presets_are_normalized_and_mutually_exclusive() {
        let precise = predict_command()
            .try_get_matches_from(["TDRS.Predict", "--preset", "mammal", "--precise"])
            .unwrap();
        assert_eq!(resolve_max_qvalue(&precise).unwrap(), 0.01);
        assert_eq!(
            precise.get_one::<String>("preset").map(String::as_str),
            Some("mammal")
        );
        let sensitive = predict_command()
            .try_get_matches_from(["TDRS.Predict", "--sensitive"])
            .unwrap();
        assert_eq!(resolve_max_qvalue(&sensitive).unwrap(), 0.2);
        for args in [
            vec!["TDRS.Predict", "--max_qvalue", "0.01", "--precise"],
            vec![
                "TDRS.Predict",
                "--preset",
                "mammal",
                "--precise",
                "--sensitive",
            ],
            vec!["TDRS.Predict", "--decoy_q", "0.2", "--sensitive"],
        ] {
            let conflict = predict_command().try_get_matches_from(args).unwrap();
            assert_eq!(
                resolve_max_qvalue(&conflict).unwrap_err(),
                "Error, use only one of --max_qvalue, --precise and --sensitive"
            );
        }
    }

    #[test]
    fn preset_error_exit_codes_match_resolve_asset_and_die_paths() {
        assert_eq!(
            predict_error_exit_code(
                "Error, no preset 'x': not a preset directory or a bundled preset (mammal)"
            ),
            20
        );
        assert_eq!(
            predict_error_exit_code("Error, no thresholds.tsv in /tmp/x"),
            2
        );
        assert_eq!(
            predict_error_exit_code("Error, cannot open hexamer.scores"),
            2
        );
        assert_eq!(
            predict_error_exit_code("Error, cannot open training_orfs.cds"),
            2
        );
        assert_eq!(
            predict_error_exit_code(
                "Error, preset ciliate was built with genetic code Tetrahymena, not -G Universal"
            ),
            255
        );
        assert_eq!(
            predict_error_exit_code(
                "Error, use only one of --max_qvalue, --precise and --sensitive"
            ),
            255
        );
    }

    #[test]
    fn wrapper_registers_all_perl_options_aliases_and_threads() {
        assert_eq!(wrapper_command().get_arguments().count(), 28);
        let matches = wrapper_command()
            .try_get_matches_from([
                "TDRS",
                "--transcripts",
                "tx.fa",
                "--genome",
                "genome.fa",
                "--gtf",
                "tx.gtf",
                "--pfam-search-db",
                "Pfam-A.hmm",
                "--single_best_only",
                "--blast_tool",
                "blastp",
                "--blast_evalue",
                "1e-4",
                "--blast_threads",
                "3",
                "--version",
            ])
            .unwrap();
        assert_eq!(
            matches
                .get_one::<String>("pfam_search_db")
                .map(String::as_str),
            Some("Pfam-A.hmm")
        );
        assert_eq!(matches.get_one::<i64>("blast_threads"), Some(&3));
        assert!(matches.get_flag("single_best_only"));
        assert!(matches.get_flag("version"));
        assert!(matches.get_flag("h") == false);
    }

    #[test]
    fn wrapper_defaults_match_perl() {
        let matches = wrapper_command().try_get_matches_from(["TDRS"]).unwrap();
        assert_eq!(matches.get_one::<i64>("m"), Some(&50));
        assert_eq!(matches.get_one::<usize>("T"), Some(&500));
        assert_eq!(
            matches.get_one::<i64>("retain_long_orfs_length"),
            Some(&1000000)
        );
        assert_eq!(matches.get_one::<i64>("blast_threads"), Some(&1));
        assert_eq!(matches.get_one::<usize>("threads"), Some(&1));
        assert_eq!(
            matches.get_one::<String>("blast_tool").map(String::as_str),
            Some("diamond")
        );
        assert_eq!(
            matches
                .get_one::<String>("genetic_code")
                .map(String::as_str),
            Some("universal")
        );
        assert_eq!(matches.get_one::<f64>("blast_evalue"), Some(&1e-5));
    }

    #[test]
    fn perl_double_dash_single_letter_names_and_repeats_are_accepted() {
        let longorfs = longorfs_command()
            .try_get_matches_from([
                "TDRS.LongOrfs",
                "--t",
                "first.fa",
                "--t",
                "second.fa",
                "--m",
                "51",
                "--m",
                "52",
                "--G",
                "universal",
                "--O",
                "out",
                "--h",
                "--h",
                "--v",
                "--v",
                "--S",
                "--S",
            ])
            .unwrap();
        assert_eq!(
            longorfs.get_one::<String>("t").map(String::as_str),
            Some("second.fa")
        );
        assert_eq!(
            longorfs.get_one::<String>("m").map(String::as_str),
            Some("52")
        );
        assert!(longorfs.get_flag("h"));
        assert!(longorfs.get_flag("v"));
        assert!(longorfs.get_flag("S"));

        let predict = predict_command()
            .try_get_matches_from([
                "TDRS.Predict",
                "--t",
                "tx.fa",
                "--T",
                "400",
                "--T",
                "600",
                "--G",
                "Universal",
                "--O",
                "out",
                "--h",
                "--h",
                "--v",
                "--v",
            ])
            .unwrap();
        assert_eq!(predict.get_one::<usize>("T"), Some(&600));
        assert!(predict.get_flag("h"));
        assert!(predict.get_flag("v"));

        let wrapper = wrapper_command()
            .try_get_matches_from([
                "TDRS",
                "--t",
                "first.fa",
                "--t",
                "second.fa",
                "--m",
                "50",
                "--m",
                "51",
                "--T",
                "400",
                "--T",
                "600",
                "--G",
                "universal",
                "--O",
                "out",
                "--v",
                "--v",
                "--h",
                "--h",
                "--version",
                "--version",
            ])
            .unwrap();
        assert_eq!(
            wrapper.get_one::<String>("t").map(String::as_str),
            Some("second.fa")
        );
        assert_eq!(wrapper.get_one::<i64>("m"), Some(&51));
        assert_eq!(wrapper.get_one::<usize>("T"), Some(&600));
        assert!(wrapper.get_flag("h"));
        assert!(wrapper.get_flag("v"));
        assert!(wrapper.get_flag("version"));
    }

    #[test]
    fn td2rs_style_threads_are_available_on_every_entry_point() {
        let longorfs = longorfs_command()
            .try_get_matches_from(["TDRS.LongOrfs", "-@8"])
            .unwrap();
        assert_eq!(longorfs.get_one::<usize>("threads"), Some(&8));
        let predict = predict_command()
            .try_get_matches_from(["TDRS.Predict", "--threads", "4"])
            .unwrap();
        assert_eq!(predict.get_one::<usize>("threads"), Some(&4));
        let wrapper = wrapper_command()
            .try_get_matches_from(["TDRS", "-@", "2"])
            .unwrap();
        assert_eq!(wrapper.get_one::<usize>("threads"), Some(&2));
    }

    #[test]
    fn invalid_numeric_values_are_rejected_instead_of_using_defaults() {
        for command in [
            longorfs_command().try_get_matches_from(["TDRS.LongOrfs", "-@", "0"]),
            predict_command().try_get_matches_from(["TDRS.Predict", "--threads", "0"]),
            wrapper_command().try_get_matches_from(["TDRS", "-@", "-2"]),
            wrapper_command().try_get_matches_from(["TDRS", "--threads", "nope"]),
        ] {
            assert!(command.is_err());
        }
        for args in [
            vec!["TDRS.Predict", "-T", "nope"],
            vec!["TDRS.Predict", "--decoy_shuffles", "nope"],
            vec!["TDRS.Predict", "--max_qvalue", "nope"],
            vec!["TDRS.Predict", "--start_contrast_alpha", "nope"],
            vec!["TDRS.Predict", "--retain_long_orfs_length", "nope"],
        ] {
            assert!(predict_command().try_get_matches_from(args).is_err());
        }
        assert!(predict_command()
            .try_get_matches_from(["TDRS.Predict", "--help"])
            .is_err());
    }
}
