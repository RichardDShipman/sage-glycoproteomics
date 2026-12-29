use clap::{value_parser, Arg, Command, ValueHint};
use rayon::ThreadPoolBuilder;
use sage_cli::input::Input;
use sage_cli::runner::Runner;

fn main() -> anyhow::Result<()> {
    env_logger::Builder::default()
        .filter_level(log::LevelFilter::Error)
        .parse_env(env_logger::Env::default().filter_or("SAGE_LOG", "error,sage=info"))
        .init();

    let matches = Command::new("sage")
        .version(clap::crate_version!())
        .author("Michael Lazear <michaellazear92@gmail.com>")
        .about("\u{1F52E} Sage \u{1F9D9} - Proteomics searching so fast it feels like magic!")
        .arg(
            Arg::new("parameters")
                .required(true)
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help("Path to configuration parameters (JSON file)")
                .value_hint(ValueHint::FilePath),
        )
        .arg(
            Arg::new("mzml_paths")
                .num_args(1..)
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help(
                    "Paths to mzML files to process. Overrides mzML files listed in the \
                     configuration file.",
                )
                .value_hint(ValueHint::FilePath),
        )
        .arg(
            Arg::new("fasta")
                .short('f')
                .long("fasta")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help(
                    "Path to FASTA database. Overrides the FASTA file \
                     specified in the configuration file.",
                )
                .value_hint(ValueHint::FilePath),
        )
        .arg(
            Arg::new("output_directory")
                .short('o')
                .long("output_directory")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help(
                    "Path where search and quant results will be written. \
                     Overrides the directory specified in the configuration file.",
                )
                .value_hint(ValueHint::DirPath),
        )
        .arg(
            Arg::new("batch-size")
                .long("batch-size")
                .value_parser(value_parser!(u16).range(1..))
                .help("Number of files to load and search in parallel (default = # of CPUs/2)")
                .value_hint(ValueHint::Other),
        )
        .arg(
            Arg::new("parquet")
                .long("parquet")
                .action(clap::ArgAction::SetTrue)
                .help("Write search output in parquet format instead of tsv"),
        )
        .arg(
            Arg::new("annotate-matches")
                .long("annotate-matches")
                .action(clap::ArgAction::SetTrue)
                .help("Write matched fragments output file."),
        )
        .arg(
            Arg::new("write-pin")
                .long("write-pin")
                .action(clap::ArgAction::SetTrue)
                .help("Write percolator-compatible `.pin` output files"),
        )
        .arg(
            Arg::new("write-report")
                .long("write-report")
                .action(clap::ArgAction::SetTrue)
                .help("Write `.html` report file"),
        )
        .arg(
            Arg::new("glycan")
                .long("glycan")
                .action(clap::ArgAction::SetTrue)
                .help("Enable intact glycopeptide search and diagnostic oxonium triage (Sage-Glycoproteomics)"),
        )
        .arg(
            Arg::new("fragmentation")
                .long("fragmentation")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .help("Dissociation mode for glycopeptide scoring: hcd, sce_hcd, cid, etd, ethcd, etcid, or [EXPERIMENTAL] ai_etd, timstof_pasef, auto"),
        )
        .arg(
            Arg::new("tolerance-1-k0")
                .long("tolerance-1-k0")
                .value_parser(value_parser!(f64))
                .help("[EXPERIMENTAL] Ion mobility 1/K0 tolerance window [V*s/cm^2] for timsTOF-PASEF 4D de-chimerization (default: 0.05)"),
        )
        .arg(
            Arg::new("glycan-db")
                .long("glycan-db")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .value_hint(ValueHint::FilePath)
                .help("Path to a custom static glycan database TSV file (overrides built-in N+O glycan database)"),
        )
        .arg(
            Arg::new("contaminant-fasta")
                .long("contaminant-fasta")
                .value_parser(clap::builder::NonEmptyStringValueParser::new())
                .value_hint(ValueHint::FilePath)
                .help("Path to a contaminant FASTA database (e.g., cRAP.fasta) merged prior to decoy generation"),
        )
        .arg(
            Arg::new("write-matched-ions")
                .long("write-matched-ions")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("no-write-matched-ions")
                .help("Write per-ion matched fragment series table (`results.sage_glycoproteomics.matched_ions.tsv`)"),
        )
        .arg(
            Arg::new("no-write-matched-ions")
                .long("no-write-matched-ions")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("write-matched-ions")
                .help("Disable writing per-ion matched fragment series table"),
        )
        .arg(
            Arg::new("max-glycans")
                .long("max-glycans")
                .value_parser(value_parser!(u8).range(1..=2))
                .help("Maximum glycans per peptide: 1 or 2 (2 enables [EXPERIMENTAL] multi-glycosite pairing and increases search time; 3-glycan search not yet implemented)"),
        )
        .arg(
            Arg::new("include-unoccupied")
                .long("include-unoccupied")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("no-include-unoccupied")
                .help("[EXPERIMENTAL] Also search oxonium-negative / unmatched spectra with base Sage for unoccupied peptides and site_occupancy_summary.csv (default: off)"),
        )
        .arg(
            Arg::new("no-include-unoccupied")
                .long("no-include-unoccupied")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("include-unoccupied")
                .help("Disable base Sage unoccupied-peptide search and site_occupancy_summary.csv (already off by default in --glycan mode)"),
        )
        .arg(
            Arg::new("unassigned-spectra")
                .long("unassigned-spectra")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("no-unassigned-spectra")
                .help("[EXPERIMENTAL] Emit results.sage_glycoproteomics.unassigned_spectra.tsv and results.sage_glycoproteomics.unassigned_summary.json (default: off; requires --glycan)"),
        )
        .arg(
            Arg::new("no-unassigned-spectra")
                .long("no-unassigned-spectra")
                .action(clap::ArgAction::SetTrue)
                .conflicts_with("unassigned-spectra")
                .help("Disable unassigned spectra list output (default)"),
        )
        .arg(
            Arg::new("resume")
                .long("resume")
                .action(clap::ArgAction::SetTrue)
                .help("Resume a multi-file --glycan run from glyco_checkpoint.json in the output directory"),
        )
        .arg(
            Arg::new("disable-telemetry")
                .long("disable-telemetry-i-dont-want-to-improve-sage")
                .action(clap::ArgAction::SetFalse)
                .help("Disable anonymous run telemetry (enabled by default; sends version, counts, runtime, OS, RAM, CPU count to telemetry.lazear.org)"),
        )
        .arg(
            Arg::new("stack-size")
                .long("stack-size")
                .value_parser(value_parser!(u32).range(1..))
                .help("Set Rayon worker thread stack size in MiB (default: 2 MiB)")
                .value_hint(ValueHint::Other),
        )
        .help_template(
            "{usage-heading} {usage}\n\n\
             {about-with-newline}\n\
             Written by {author-with-newline}Version {version}\n\n\
             {all-args}{after-help}",
        )
        .get_matches();

    let stack_size_mib = matches.get_one::<u32>("stack-size").copied().unwrap_or(2);
    let stack_size_bytes = stack_size_mib as usize * 1024 * 1024;
    log::trace!(
        "setting Rayon worker thread stack size to {} MiB",
        stack_size_mib
    );
    ThreadPoolBuilder::new()
        .stack_size(stack_size_bytes)
        .build_global()
        .expect("configure Rayon pool");

    let parallel = matches
        .get_one::<u16>("batch-size")
        .copied()
        .unwrap_or_else(|| num_cpus::get() as u16 / 2) as usize;

    let parquet = matches.get_one::<bool>("parquet").copied().unwrap_or(false);
    let send_telemetry = matches
        .get_one::<bool>("disable-telemetry")
        .copied()
        .unwrap_or(true);
    let resume = matches.get_one::<bool>("resume").copied().unwrap_or(false);

    let input = Input::from_arguments(matches)?;

    let mut runner = input
        .build()
        .and_then(|parameters| Runner::new(parameters, parallel))?;
    runner.set_telemetry_enabled(send_telemetry);
    runner.set_resume_enabled(resume);
    if send_telemetry {
        log::info!(
            "Telemetry: enabled (pass --disable-telemetry-i-dont-want-to-improve-sage to opt out)"
        );
    } else {
        log::info!("Telemetry: disabled");
    }

    let tel = runner.run(parallel, parquet)?;

    if send_telemetry {
        tel.send();
    }

    Ok(())
}
