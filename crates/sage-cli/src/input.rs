use anyhow::{ensure, Context};
use clap::ArgMatches;
use sage_cloudpath::tdf::BrukerProcessingConfig;
use sage_cloudpath::Url;
use sage_core::scoring::ScoreType;
use sage_core::{
    database::{Builder, Parameters},
    lfq::LfqSettings,
    mass::Tolerance,
    tmt::Isobaric,
};
use serde::{Deserialize, Serialize};

#[derive(Serialize, Clone)]
/// Actual search parameters - may include overrides or default values not set by user
pub struct Search {
    pub version: String,
    pub database: Parameters,
    pub quant: QuantSettings,
    pub precursor_tol: Tolerance,
    pub fragment_tol: Tolerance,
    pub precursor_charge: (u8, u8),
    pub override_precursor_charge: bool,
    pub isotope_errors: (i8, i8),
    pub deisotope: bool,
    pub chimera: bool,
    pub wide_window: bool,
    pub min_peaks: usize,
    pub max_peaks: usize,
    pub max_fragment_charge: Option<u8>,
    pub min_matched_peaks: u16,
    pub report_psms: usize,
    pub predict_rt: bool,
    pub mzml_paths: Vec<Url>,
    pub output_paths: Vec<Url>,
    pub bruker_config: BrukerProcessingConfig,
    pub protein_grouping: bool,
    pub protein_grouping_peptide_fdr: f32,

    #[serde(skip_serializing)]
    pub output_directory: Url,

    #[serde(skip_serializing)]
    pub write_pin: bool,

    #[serde(skip_serializing)]
    pub write_report: bool,

    #[serde(skip_serializing)]
    pub annotate_matches: bool,

    #[serde(default)]
    pub contaminant_fasta: Option<String>,
    #[serde(default)]
    pub contaminant_tag: String,
    pub write_matched_ions: bool,

    pub score_type: ScoreType,

    pub glycan: Option<sage_core::glycan::GlycanSearchParameters>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
/// Input search parameters deserialized from JSON file
pub struct Input {
    pub database: Builder,
    pub precursor_tol: Tolerance,
    pub fragment_tol: Tolerance,
    pub report_psms: Option<usize>,
    pub chimera: Option<bool>,
    pub wide_window: Option<bool>,
    pub min_peaks: Option<usize>,
    pub max_peaks: Option<usize>,
    pub max_fragment_charge: Option<u8>,
    pub min_matched_peaks: Option<u16>,
    pub precursor_charge: Option<(u8, u8)>,
    pub override_precursor_charge: Option<bool>,
    pub isotope_errors: Option<(i8, i8)>,
    pub deisotope: Option<bool>,
    pub quant: Option<QuantOptions>,
    pub predict_rt: Option<bool>,
    pub output_directory: Option<String>,
    pub mzml_paths: Option<Vec<String>>,
    pub bruker_config: Option<BrukerProcessingConfig>,
    pub protein_grouping: Option<bool>,
    pub protein_grouping_peptide_fdr: Option<f32>,

    pub annotate_matches: Option<bool>,
    pub write_pin: Option<bool>,
    pub write_report: Option<bool>,
    pub score_type: Option<ScoreType>,
    pub glycan: Option<GlycanOptions>,
    #[serde(default)]
    pub contaminant_fasta: Option<String>,
    #[serde(default)]
    pub contaminant_tag: Option<String>,
    #[serde(default)]
    pub write_matched_ions: Option<bool>,
}

#[derive(Serialize, Deserialize, Debug)]
#[serde(deny_unknown_fields)]
pub struct LfqOptions {
    pub peak_scoring: Option<sage_core::lfq::PeakScoringStrategy>,
    pub integration: Option<sage_core::lfq::IntegrationStrategy>,
    pub spectral_angle: Option<f64>,
    pub ppm_tolerance: Option<f32>,
    pub mobility_pct_tolerance: Option<f32>,
    pub combine_charge_states: Option<bool>,
    pub peptide_q_value: Option<f32>,
}

impl From<LfqOptions> for LfqSettings {
    fn from(value: LfqOptions) -> LfqSettings {
        let default = LfqSettings::default();
        let settings = LfqSettings {
            peak_scoring: value.peak_scoring.unwrap_or(default.peak_scoring),
            integration: value.integration.unwrap_or(default.integration),
            spectral_angle: value.spectral_angle.unwrap_or(default.spectral_angle).abs(),
            ppm_tolerance: value.ppm_tolerance.unwrap_or(default.ppm_tolerance).abs(),
            peptide_q_value: value.peptide_q_value.unwrap_or(default.peptide_q_value),
            mobility_pct_tolerance: value
                .mobility_pct_tolerance
                .unwrap_or(default.mobility_pct_tolerance),
            combine_charge_states: value
                .combine_charge_states
                .unwrap_or(default.combine_charge_states),
        };
        if settings.ppm_tolerance > 20.0 {
            log::warn!("lfq_settings.ppm_tolerance is higher than expected");
        }
        if settings.mobility_pct_tolerance > 4.0 {
            log::warn!("lfq_settings.mobility_pct_tolerance is higher than expected");
        }
        if settings.mobility_pct_tolerance < 0.05 {
            log::warn!("lfq_settings.mobility_pct_tolerance is smaller than expected");
        }
        if settings.spectral_angle < 0.50 {
            log::warn!("lfq_settings.spectral_angle is lower than expected");
        }
        if settings.peptide_q_value > 0.01 {
            log::info!("lfq_settings.peptide_q_value is higher than expected, expect increased runtime and memory usage");
        }
        if settings.peptide_q_value < 0.01 {
            log::warn!("lfq_settings.peptide_q_value is lower than expected, not all identified peptides will have MS1 intensities extracted");
        }

        settings
    }
}

#[derive(Serialize, Deserialize, Debug)]
#[serde(deny_unknown_fields)]
pub struct TmtOptions {
    pub level: Option<u8>,
    pub sn: Option<bool>,
}

#[derive(Copy, Clone, Serialize, Debug)]
pub struct TmtSettings {
    pub level: u8,
    pub sn: bool,
}

impl From<TmtOptions> for TmtSettings {
    fn from(value: TmtOptions) -> Self {
        let default = Self::default();
        Self {
            level: value.level.unwrap_or(default.level),
            sn: value.sn.unwrap_or(default.sn),
        }
    }
}

impl Default for TmtSettings {
    fn default() -> Self {
        Self {
            level: 3,
            sn: false,
        }
    }
}

#[derive(Serialize, Deserialize, Default, Debug)]
#[serde(deny_unknown_fields)]
pub struct QuantOptions {
    pub tmt: Option<Isobaric>,
    #[serde(rename = "tmt_settings")]
    pub tmt_options: Option<TmtOptions>,

    pub lfq: Option<bool>,
    #[serde(rename = "lfq_settings")]
    pub lfq_options: Option<LfqOptions>,
}

#[derive(Serialize, Default, Clone)]
pub struct QuantSettings {
    pub tmt: Option<Isobaric>,
    pub tmt_settings: TmtSettings,
    pub lfq: bool,
    pub lfq_settings: LfqSettings,
}

impl From<QuantOptions> for QuantSettings {
    fn from(value: QuantOptions) -> Self {
        Self {
            tmt: value.tmt,
            tmt_settings: value.tmt_options.map(Into::into).unwrap_or_default(),

            lfq: value.lfq.unwrap_or(false),
            lfq_settings: value.lfq_options.map(Into::into).unwrap_or_default(),
        }
    }
}

/// Optional intact glycopeptide search and diagnostic oxonium gating configuration.
#[derive(Serialize, Deserialize, Debug, Clone, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct GlycanOptions {
    /// Target glycan linkage modality: "n_linked", "o_linked", or "both"
    pub mode: Option<sage_core::glycan::GlycanMode>,
    /// Dissociation and fragmentation modality: "hcd", "sce_hcd", "cid", "etd", "ethcd", "etcid", "ai_etd", "timstof_pasef", or "auto"
    pub fragmentation_mode: Option<sage_core::glycan::DissociationMode>,
    /// Minimum relative oxonium ion intensity threshold (fraction of base peak, e.g. 0.02)
    pub min_oxonium_intensity: Option<f64>,
    /// Whether mandatory peptide core fragment ion evidence (Y0, Y1) is required
    pub require_core_fragments: Option<bool>,
    /// Minimum intact peptide core fragment score (Y0, Y1)
    pub min_fragment_score: Option<f64>,
    /// Minimum total spectral match hyperscore threshold
    pub min_total_score: Option<f64>,
    /// Enable diagnostic oxonium ion spectral triage
    pub oxonium_triage: Option<bool>,
    /// False discovery rate threshold for intact glycopeptides
    pub fdr_threshold: Option<f64>,
    /// [EXPERIMENTAL] Ion mobility tolerance for timsTOF 1/K0 de-chimerization [V*s/cm^2]
    pub tolerance_1_k0: Option<f64>,
    /// Target glycan composition library name or static TSV path
    pub library: Option<String>,
    /// Static glycan database TSV path (alias for custom library file, analogous to `database.fasta`)
    #[serde(default, alias = "glycan_database")]
    pub database: Option<String>,
    /// Structured glycan library config (preset, path, sha256, include_entrapment)
    #[serde(default)]
    pub glycan_library: Option<sage_core::glycan::library::GlycanLibraryConfig>,
    /// [EXPERIMENTAL] Enable Workstream E sialic-acid loss hypotheses (composition - k*NeuAc, k=1,2)
    #[serde(default)]
    pub allow_sialic_loss: Option<bool>,
    /// [EXPERIMENTAL] Allow truncated N-glycan stubs (`Hex < 3` or `HexNAc < 2`) in NLinked mode
    #[serde(default)]
    pub allow_truncated_n_core: Option<bool>,
    /// [EXPERIMENTAL] Enable Pass-2 open-delta search on unidentified oxonium-positive spectra
    #[serde(default)]
    pub open_delta_search: Option<bool>,
    /// Open-delta search mass window [Da]
    #[serde(default)]
    pub open_delta_window_da: Option<f64>,
    /// Allow Neu5Gc-containing compositions as biological targets (default: true)
    #[serde(default)]
    pub allow_neugc: Option<bool>,
    /// [EXPERIMENTAL] Maximum glycans per peptide (default: 1; >=2 enables multi-glycosite pairing and warns)
    #[serde(default)]
    pub max_glycans: Option<u8>,
    /// [EXPERIMENTAL] Search oxonium-negative / unmatched spectra with base Sage for unoccupied peptides and site macro-occupancy (default: false)
    #[serde(default)]
    pub include_unoccupied: Option<bool>,
    /// [EXPERIMENTAL] Emit results.sage_glycoproteomics.unassigned_spectra.tsv and results.sage_glycoproteomics.unassigned_summary.json (default: false)
    #[serde(default)]
    pub unassigned_spectra: Option<bool>,
    /// Minimum glycan tier emitted in results.sage_glycoproteomics.unassigned_spectra.tsv (default: "G1")
    #[serde(default)]
    pub unassigned_min_tier: Option<String>,
    /// Enable decoy/null control for unassigned spectra false-evidence rate (default: true)
    #[serde(default)]
    pub unassigned_decoy_control: Option<bool>,
}

impl Default for GlycanOptions {
    fn default() -> Self {
        Self {
            mode: Some(sage_core::glycan::GlycanMode::NLinked),
            fragmentation_mode: Some(sage_core::glycan::DissociationMode::Hcd),
            min_oxonium_intensity: Some(0.02),
            require_core_fragments: Some(true),
            min_fragment_score: Some(5.0),
            min_total_score: Some(12.0),
            oxonium_triage: Some(true),
            fdr_threshold: Some(0.01),
            tolerance_1_k0: Some(0.05),
            library: Some("default".to_string()),
            database: None,
            glycan_library: None,
            allow_sialic_loss: Some(false),
            allow_truncated_n_core: Some(false),
            open_delta_search: Some(false),
            open_delta_window_da: Some(300.0),
            allow_neugc: Some(true),
            max_glycans: Some(1),
            include_unoccupied: Some(false),
            unassigned_spectra: Some(false),
            unassigned_min_tier: Some("G1".to_string()),
            unassigned_decoy_control: Some(true),
        }
    }
}

impl From<GlycanOptions> for sage_core::glycan::GlycanSearchParameters {
    fn from(value: GlycanOptions) -> Self {
        let default = Self::default();
        let params = Self {
            mode: value.mode.unwrap_or(default.mode),
            fragmentation_mode: value.fragmentation_mode.unwrap_or(default.fragmentation_mode),
            min_oxonium_intensity: value.min_oxonium_intensity.unwrap_or(default.min_oxonium_intensity),
            require_core_fragments: value.require_core_fragments.unwrap_or(default.require_core_fragments),
            min_fragment_score: value.min_fragment_score.unwrap_or(default.min_fragment_score),
            min_total_score: value.min_total_score.unwrap_or(default.min_total_score),
            oxonium_triage: value.oxonium_triage.unwrap_or(default.oxonium_triage),
            fdr_threshold: value.fdr_threshold.unwrap_or(default.fdr_threshold),
            tolerance_1_k0: value.tolerance_1_k0.unwrap_or(default.tolerance_1_k0),
            precursor_tol_ppm: default.precursor_tol_ppm,
            precursor_tol_da: default.precursor_tol_da,
            fragment_tol_ppm: default.fragment_tol_ppm,
            fragment_tol_da: default.fragment_tol_da,
            library: value.database.or(value.library).unwrap_or(default.library),
            glycan_library: value.glycan_library.or(default.glycan_library),
            allow_sialic_loss: value.allow_sialic_loss.unwrap_or(default.allow_sialic_loss),
            allow_truncated_n_core: value.allow_truncated_n_core.unwrap_or(default.allow_truncated_n_core),
            open_delta_search: value.open_delta_search.unwrap_or(default.open_delta_search),
            open_delta_window_da: value.open_delta_window_da.unwrap_or(default.open_delta_window_da),
            allow_neugc: value.allow_neugc.unwrap_or(default.allow_neugc),
            max_glycans: value.max_glycans.unwrap_or(default.max_glycans),
            include_unoccupied: value.include_unoccupied.unwrap_or(default.include_unoccupied),
            unassigned_spectra: value.unassigned_spectra.unwrap_or(default.unassigned_spectra),
            unassigned_min_tier: value.unassigned_min_tier.unwrap_or(default.unassigned_min_tier),
            unassigned_decoy_control: value
                .unassigned_decoy_control
                .unwrap_or(default.unassigned_decoy_control),
        };
        params.log_experimental_warnings();
        if params.min_oxonium_intensity > 0.10 {
            log::warn!("glycan.min_oxonium_intensity is higher than recommended (0.01-0.05)");
        }
        if params.min_total_score < 5.0 {
            log::warn!("glycan.min_total_score is unusually low, risk of higher FDR");
        }
        params
    }
}

impl Input {
    pub fn from_arguments(matches: ArgMatches) -> anyhow::Result<Self> {
        let path = matches
            .get_one::<String>("parameters")
            .expect("required parameters");
        let mut input = Input::load(path)
            .with_context(|| format!("Failed to read parameters from `{path}`"))?;

        // Handle JSON configuration overrides
        if let Some(output_directory) = matches.get_one::<String>("output_directory") {
            input.output_directory = Some(output_directory.into());
        }
        if let Some(fasta) = matches.get_one::<String>("fasta") {
            input.database.fasta = Some(fasta.into());
        }
        if let Some(mzml_paths) = matches.get_many::<String>("mzml_paths") {
            input.mzml_paths = Some(mzml_paths.into_iter().map(|p| p.into()).collect());
        }

        if let Some(write_pin) = matches.get_one::<bool>("write-pin").copied() {
            input.write_pin = Some(write_pin);
        }

        if let Some(write_report) = matches.get_one::<bool>("write-report").copied() {
            input.write_report = Some(write_report);
        }

        if let Some(annotate_matches) = matches.get_one::<bool>("annotate-matches").copied() {
            input.annotate_matches = Some(annotate_matches);
        }

        if let Some(true) = matches.get_one::<bool>("glycan").copied() {
            if input.glycan.is_none() {
                input.glycan = Some(GlycanOptions::default());
            }
        }

        if let Some(frag_mode_str) = matches.get_one::<String>("fragmentation") {
            let parsed_mode = sage_core::glycan::DissociationMode::from_str_mode(frag_mode_str)
                .with_context(|| {
                    format!(
                        "Invalid `--fragmentation` mode `{}`. Valid modes: hcd, sce_hcd, cid, etd, ethcd, etcid, ai_etd, timstof_pasef, auto",
                        frag_mode_str
                    )
                })?;
            let gly = input.glycan.get_or_insert_with(GlycanOptions::default);
            gly.fragmentation_mode = Some(parsed_mode);
        }

        if let Some(tol_k0) = matches.get_one::<f64>("tolerance-1-k0").copied() {
            let gly = input.glycan.get_or_insert_with(GlycanOptions::default);
            gly.tolerance_1_k0 = Some(tol_k0);
        }

        if let Some(db_path) = matches.get_one::<String>("glycan-db") {
            let gly = input.glycan.get_or_insert_with(GlycanOptions::default);
            gly.database = Some(db_path.clone());
            gly.library = Some(db_path.clone());
        }

        if let Some(crap_path) = matches.get_one::<String>("contaminant-fasta") {
            input.contaminant_fasta = Some(crap_path.clone());
        }

        if let Some(true) = matches.get_one::<bool>("write-matched-ions").copied() {
            input.write_matched_ions = Some(true);
        }

        if let Some(true) = matches.get_one::<bool>("no-write-matched-ions").copied() {
            input.write_matched_ions = Some(false);
        }

        if let Some(max_g) = matches.get_one::<u8>("max-glycans").copied() {
            let gly = input.glycan.get_or_insert_with(GlycanOptions::default);
            gly.max_glycans = Some(max_g);
        }

        if let Some(true) = matches.get_one::<bool>("include-unoccupied").copied() {
            let gly = input.glycan.get_or_insert_with(GlycanOptions::default);
            gly.include_unoccupied = Some(true);
        }

        if let Some(true) = matches.get_one::<bool>("no-include-unoccupied").copied() {
            let gly = input.glycan.get_or_insert_with(GlycanOptions::default);
            gly.include_unoccupied = Some(false);
        }

        let cli_unassigned_on = matches
            .get_one::<bool>("unassigned-spectra")
            .copied()
            .unwrap_or(false);
        let cli_unassigned_off = matches
            .get_one::<bool>("no-unassigned-spectra")
            .copied()
            .unwrap_or(false);
        if cli_unassigned_on || cli_unassigned_off {
            let Some(ref mut gly) = input.glycan else {
                anyhow::bail!(
                    "--unassigned-spectra / --no-unassigned-spectra requires --glycan mode or a `glycan` config section"
                );
            };
            gly.unassigned_spectra = Some(cli_unassigned_on);
        }

        // avoid to later panic if these parameters are not set (but doesn't check if files exist)

        ensure!(
            input.database.fasta.is_some(),
            "`database.fasta` must be set. For more information try '--help'"
        );
        ensure!(
            input
                .mzml_paths
                .as_ref()
                .map(|p| p.len())
                .unwrap_or_default()
                > 0,
            "`mzml_paths` must be set. For more information try '--help'"
        );

        Ok(input)
    }

    pub fn load<S: AsRef<str>>(path: S) -> anyhow::Result<Self> {
        let value: serde_json::Value = sage_cloudpath::util::read_json(path).map_err(anyhow::Error::from)?;
        Self::from_json_value(value)
    }

    /// Validate unknown configuration keys across all nesting levels (including `database`
    /// and `database.enzyme` without modifying upstream `sage_core::database::Builder`),
    /// then deserialize strictly into `Input`.
    pub fn from_json_value(value: serde_json::Value) -> anyhow::Result<Self> {
        validate_unknown_keys(&value)?;
        serde_json::from_value(value).map_err(anyhow::Error::from)
    }

    fn check_mass_tolerances(tolerance: &Tolerance) {
        let (lo, hi) = match tolerance {
            Tolerance::Ppm(lo, hi) => (*lo, *hi),
            Tolerance::Pct(lo, hi) => {
                log::warn!(
                    "Pct tolerances are very rarely used for mass tolerances, did you mean ppm?"
                );
                (*lo, *hi)
            }
            Tolerance::Da(lo, hi) => (*lo, *hi),
        };
        if hi.abs() > lo.abs() {
            log::warn!(
                "Tolerances are applied to experimental masses, not theoretical: [{}, {}]",
                lo,
                hi
            );
        }
        if lo > 0.0 {
            log::warn!(
                "The `left` tolerance should probably be negative, for example: [{}, {}]",
                -lo,
                hi.abs()
            )
        }
        if hi < 0.0 {
            log::warn!(
                "The `right` tolerance should probably be positive, for example: [{}, {}]",
                -lo.abs(),
                hi
            )
        }
    }

    pub fn build(mut self) -> anyhow::Result<Search> {
        let database = self
            .database
            .make_parameters()
            .context("invalid modification configuration")?;

        Self::check_mass_tolerances(&self.fragment_tol);
        Self::check_mass_tolerances(&self.precursor_tol);

        if let Some(isotope_errors) = self.isotope_errors {
            if isotope_errors.0 > isotope_errors.1 {
                log::error!("Minimum isotope_error value greater than maximum! Typical usage: `isotope_errors: [-1, 3]`");
                std::process::exit(1);
            }
        }
        if let Some(charges) = self.precursor_charge {
            if charges.0 > charges.1 {
                log::error!(
                    "Precursor charges should be specified [low, high], user provided: [{}, {}]",
                    charges.0,
                    charges.1
                );
                std::process::exit(1);
            }
        }

        if !self.predict_rt.unwrap_or(true)
            && self.quant.as_ref().and_then(|q| q.lfq).unwrap_or(false)
        {
            log::warn!(
                "`predict_rt: false` and `lfq: true` are incompatible. Setting `predict_rt: true`"
            );
            self.predict_rt = Some(true);
        }

        let mzml_paths = self
            .mzml_paths
            .expect("'mzml_paths' must be provided!")
            .iter()
            .map(|s| sage_cloudpath::to_url(s))
            .collect::<Result<Vec<_>, _>>()?;

        let output_directory = match self.output_directory {
            Some(path) => {
                match sage_cloudpath::try_parse_url(&path) {
                    Some(mut url) => {
                        // Valid URL, might still be a local directory that doesn't exist
                        if url.scheme() == "file" {
                            let path = url.to_file_path().expect("url scheme is file");
                            std::fs::create_dir_all(path)?;
                        }

                        if !url.path().ends_with("/") {
                            url.set_path(&format!("{}/", url.path()));
                        }
                        url
                    }
                    None => {
                        // Treat as a local path (covers Windows `C:\...` which
                        // otherwise parses as a URL with scheme `c`).
                        let path = std::path::Path::new(&path);
                        std::fs::create_dir_all(path)?;
                        Url::from_directory_path(path.canonicalize()?).expect("valid path")
                    }
                }
            }
            None => {
                let dir = std::env::current_dir()?;
                Url::from_directory_path(dir).expect("valid path")
            }
        };

        let score_type = self.score_type.unwrap_or(ScoreType::SageHyperScore);

        if let Some(ref g) = self.glycan {
            validate_glycan_options(g)?;
        }

        Ok(Search {
            version: clap::crate_version!().into(),
            database,
            quant: self.quant.map(Into::into).unwrap_or_default(),
            mzml_paths,
            output_directory,
            precursor_tol: self.precursor_tol,
            fragment_tol: self.fragment_tol,
            report_psms: self.report_psms.unwrap_or(1),
            max_peaks: self.max_peaks.unwrap_or(150),
            min_peaks: self.min_peaks.unwrap_or(15),
            min_matched_peaks: self.min_matched_peaks.unwrap_or(4),
            max_fragment_charge: self.max_fragment_charge,
            annotate_matches: self.annotate_matches.unwrap_or(false),
            precursor_charge: self.precursor_charge.unwrap_or((2, 4)),
            override_precursor_charge: self.override_precursor_charge.unwrap_or(false),
            isotope_errors: self.isotope_errors.unwrap_or((0, 0)),
            deisotope: self.deisotope.unwrap_or(true),
            chimera: self.chimera.unwrap_or(false),
            wide_window: self.wide_window.unwrap_or(false),
            predict_rt: self.predict_rt.unwrap_or(true),
            output_paths: Vec::new(),
            write_pin: self.write_pin.unwrap_or(false),
            bruker_config: self.bruker_config.unwrap_or_default(),
            write_report: self.write_report.unwrap_or(false),
            protein_grouping: self.protein_grouping.unwrap_or(true),
            protein_grouping_peptide_fdr: self.protein_grouping_peptide_fdr.unwrap_or(0.01),
            contaminant_fasta: self.contaminant_fasta,
            contaminant_tag: self.contaminant_tag.unwrap_or_else(|| "cRAP_".to_string()),
            write_matched_ions: self.write_matched_ions.unwrap_or(true),
            score_type,
            glycan: self.glycan.map(|g| {
                let mut gp: sage_core::glycan::GlycanSearchParameters = g.into();
                match self.precursor_tol {
                    sage_core::mass::Tolerance::Ppm(lo, hi) => {
                        gp.precursor_tol_ppm = (lo.abs().max(hi.abs())) as f64;
                        gp.precursor_tol_da = None;
                    }
                    sage_core::mass::Tolerance::Da(lo, hi) => {
                        gp.precursor_tol_da = Some((lo.abs().max(hi.abs())) as f64);
                    }
                    sage_core::mass::Tolerance::Pct(lo, hi) => {
                        gp.precursor_tol_ppm = ((lo.abs().max(hi.abs())) as f64) * 1e4;
                        gp.precursor_tol_da = None;
                    }
                }
                match self.fragment_tol {
                    sage_core::mass::Tolerance::Ppm(lo, hi) => {
                        gp.fragment_tol_ppm = (lo.abs().max(hi.abs())) as f64;
                        gp.fragment_tol_da = None;
                    }
                    sage_core::mass::Tolerance::Da(lo, hi) => {
                        gp.fragment_tol_da = Some((lo.abs().max(hi.abs())) as f64);
                    }
                    sage_core::mass::Tolerance::Pct(lo, hi) => {
                        gp.fragment_tol_ppm = ((lo.abs().max(hi.abs())) as f64) * 1e4;
                        gp.fragment_tol_da = None;
                    }
                }
                gp
            }),
        })
    }
}

#[cfg(test)]
mod test {

    use super::*;
    use sage_core::{
        database::EnzymeBuilder,
        enzyme::EnzymeParameters,
        glycan::{GlycanMode, GlycanSearchParameters},
    };

    #[test]
    fn deserialize_enzyme_builder() -> Result<(), serde_json::Error> {
        let a: EnzymeBuilder = serde_json::from_value(serde_json::json!({
            "cleave_at": "KR",
        }))?;
        let b: EnzymeBuilder = serde_json::from_value(serde_json::json!({
            "cleave_at": "KR",
            "restrict": "P",
        }))?;
        let c: EnzymeBuilder = serde_json::from_value(serde_json::json!({
            "cleave_at": "KR",
            "restrict": "",
        }))?;

        let a: EnzymeParameters = a.into();
        let b: EnzymeParameters = b.into();
        let c: EnzymeParameters = c.into();

        assert_eq!(a.enzyme.map(|e| e.skip_suffix), Some([false; 26]));
        {
            let mut expected = [false; 26];
            expected[(b'P' - b'A') as usize] = true;
            assert_eq!(b.enzyme.map(|e| e.skip_suffix), Some(expected));
        }
        assert_eq!(c.enzyme.map(|e| e.skip_suffix), Some([false; 26]));

        Ok(())
    }

    #[test]
    fn deserialize_glycan_options() -> Result<(), serde_json::Error> {
        let json_val = serde_json::json!({
            "mode": "o_linked",
            "min_oxonium_intensity": 0.05,
            "require_core_fragments": true,
            "min_fragment_score": 6.5,
            "min_total_score": 15.0,
            "oxonium_triage": true,
            "fdr_threshold": 0.005,
            "library": "mucin_core_custom"
        });

        let opt: GlycanOptions = serde_json::from_value(json_val)?;
        assert_eq!(opt.mode, Some(GlycanMode::OLinked));
        assert_eq!(opt.min_oxonium_intensity, Some(0.05));
        assert_eq!(opt.require_core_fragments, Some(true));
        assert_eq!(opt.min_fragment_score, Some(6.5));
        assert_eq!(opt.min_total_score, Some(15.0));

        let params: GlycanSearchParameters = opt.into();
        assert_eq!(params.mode, GlycanMode::OLinked);
        assert_eq!(params.min_oxonium_intensity, 0.05);
        assert_eq!(params.min_total_score, 15.0);
        assert_eq!(params.library, "mucin_core_custom");

        // Verify default conversion
        let default_opt = GlycanOptions::default();
        let default_params: GlycanSearchParameters = default_opt.into();
        assert_eq!(default_params.mode, GlycanMode::NLinked);
        assert_eq!(default_params.fragmentation_mode, sage_core::glycan::DissociationMode::Hcd);
        assert_eq!(default_params.tolerance_1_k0, 0.05);
        assert_eq!(default_params.min_oxonium_intensity, 0.02);
        assert_eq!(default_params.min_total_score, 12.0);

        Ok(())
    }

    fn minimal_valid_config() -> serde_json::Value {
        serde_json::json!({
            "database": {
                "bucket_size": 8192,
                "enzyme": {
                    "missed_cleavages": 2,
                    "min_len": 5,
                    "max_len": 50,
                    "cleave_at": "KR",
                    "restrict": "P",
                    "c_terminal": true
                },
                "peptide_min_mass": 500.0,
                "peptide_max_mass": 5000.0,
                "ion_kinds": ["b", "y"],
                "min_ion_index": 2,
                "static_mods": {"C": 57.021464},
                "variable_mods": {"M": [15.994915]},
                "max_variable_mods": 1,
                "decoy_tag": "rev_",
                "generate_decoys": true,
                "fasta": "../../tests/Q99536.fasta"
            },
            "precursor_tol": {"ppm": [-10.0, 10.0]},
            "fragment_tol": {"ppm": [-20.0, 20.0]},
            "isotope_errors": [-1, 1],
            "deisotope": true,
            "mzml_paths": ["../../tests/LQSRPAAPPAPGPGQLTLR.mzML"],
            "glycan": {
                "mode": "both",
                "fragmentation_mode": "hcd",
                "library": "default",
                "oxonium_triage": true,
                "require_core_fragments": true,
                "min_oxonium_intensity": 0.02,
                "min_fragment_score": 5.0,
                "min_total_score": 12.0,
                "fdr_threshold": 0.01,
                "max_glycans": 1,
                "include_unoccupied": false
            }
        })
    }

    #[test]
    fn test_unknown_top_level_key_errors_with_key_name() {
        let mut cfg = minimal_valid_config();
        cfg.as_object_mut()
            .unwrap()
            .insert("bogus_top_key".into(), serde_json::json!(true));
        let err = Input::from_json_value(cfg).err().expect("must fail").to_string();
        assert!(err.contains("bogus_top_key"), "unexpected error: {err}");
    }

    #[test]
    fn test_unknown_glycan_ledger_key_errors_with_key_name() {
        let mut cfg = minimal_valid_config();
        cfg["glycan"]
            .as_object_mut()
            .unwrap()
            .insert("unassigned_specta".into(), serde_json::json!(true));
        let err = Input::from_json_value(cfg).err().expect("must fail").to_string();
        assert!(err.contains("unassigned_specta"), "unexpected error: {err}");
    }

    #[test]
    fn test_unknown_database_or_enzyme_key_errors_with_key_name() {
        let mut cfg_db = minimal_valid_config();
        cfg_db["database"]
            .as_object_mut()
            .unwrap()
            .insert("decoy_prefix".into(), serde_json::json!("rev_"));
        let err_db = Input::from_json_value(cfg_db).err().expect("must fail").to_string();
        assert!(err_db.contains("database.decoy_prefix"), "unexpected error: {err_db}");

        let mut cfg_enz = minimal_valid_config();
        cfg_enz["database"]["enzyme"]
            .as_object_mut()
            .unwrap()
            .insert("missed_cleavage".into(), serde_json::json!(2));
        let err_enz = Input::from_json_value(cfg_enz).err().expect("must fail").to_string();
        assert!(err_enz.contains("database.enzyme.missed_cleavage"), "unexpected error: {err_enz}");
    }

    #[test]
    fn test_valid_hgi_config_deserializes_cleanly() {
        let cfg = minimal_valid_config();
        let parsed = Input::from_json_value(cfg).expect("valid config must deserialize");
        assert!(parsed.glycan.is_some());
    }

    #[test]
    fn test_precursor_tol_da_and_pct_propagate() {
        let mut cfg_da = minimal_valid_config();
        cfg_da["precursor_tol"] = serde_json::json!({"da": [-0.02, 0.02]});
        let s_da = Input::from_json_value(cfg_da).unwrap().build().unwrap();
        let gp_da = s_da.glycan.unwrap();
        assert!((gp_da.precursor_tol_da.unwrap() - 0.02).abs() < 1e-6);

        let mut cfg_pct = minimal_valid_config();
        cfg_pct["precursor_tol"] = serde_json::json!({"pct": [-0.002, 0.002]});
        let s_pct = Input::from_json_value(cfg_pct).unwrap().build().unwrap();
        let gp_pct = s_pct.glycan.unwrap();
        assert!(gp_pct.precursor_tol_da.is_none());
        assert!((gp_pct.precursor_tol_ppm - 20.0).abs() < 1e-4);
    }

    #[test]
    fn test_max_glycans_out_of_range_fails_loud() {
        for bad in [0u8, 3u8, 4u8] {
            let mut cfg = minimal_valid_config();
            cfg["glycan"]["max_glycans"] = serde_json::json!(bad);
            let err = Input::from_json_value(cfg)
                .unwrap()
                .build()
                .err()
                .expect("must fail loud without clamping")
                .to_string();
            assert!(err.contains("max_glycans"), "{err}");
        }
    }

    #[test]
    fn test_glycan_numeric_ranges_validated() {
        let mut cfg = minimal_valid_config();
        cfg["glycan"]["fdr_threshold"] = serde_json::json!(0.0);
        assert!(Input::from_json_value(cfg).unwrap().build().is_err());

        let mut cfg2 = minimal_valid_config();
        cfg2["glycan"]["min_oxonium_intensity"] = serde_json::json!(1.5);
        assert!(Input::from_json_value(cfg2).unwrap().build().is_err());

        let mut cfg3 = minimal_valid_config();
        cfg3["glycan"]["tolerance_1_k0"] = serde_json::json!(0.0);
        assert!(Input::from_json_value(cfg3).unwrap().build().is_err());

        let mut cfg4 = minimal_valid_config();
        cfg4["glycan"]["open_delta_window_da"] = serde_json::json!(-10.0);
        assert!(Input::from_json_value(cfg4).unwrap().build().is_err());

        let mut cfg5 = minimal_valid_config();
        cfg5["glycan"]["unassigned_min_tier"] = serde_json::json!("G9");
        assert!(Input::from_json_value(cfg5).unwrap().build().is_err());
    }

    #[test]
    fn test_unassigned_spectra_defaults_and_min_tier_g1() {
        let cfg = minimal_valid_config();
        let search = Input::from_json_value(cfg).unwrap().build().unwrap();
        let gp = search.glycan.unwrap();
        assert!(!gp.unassigned_spectra);
        assert_eq!(gp.unassigned_min_tier, "G1");
        assert!(gp.unassigned_decoy_control);
    }

    #[test]
    fn test_write_matched_ions_false_propagates_and_serializes() {
        let mut cfg = minimal_valid_config();
        cfg["write_matched_ions"] = serde_json::json!(false);
        let search = Input::from_json_value(cfg).unwrap().build().unwrap();
        assert!(!search.write_matched_ions);
        let serialized = serde_json::to_value(&search).unwrap();
        assert_eq!(serialized["write_matched_ions"], serde_json::json!(false));
    }

    #[test]
    fn test_glycan_mode_compatibility_errors_and_warnings() {
        let base = Input::from_json_value(minimal_valid_config()).unwrap().build().unwrap();
        let warns = validate_glycan_mode_compatibility(&base, false).expect("standard HGI passes");
        assert!(warns.is_empty(), "{warns:?}");

        assert!(validate_glycan_mode_compatibility(&base, true).is_err());

        let mut pin = base.clone();
        pin.write_pin = true;
        assert!(validate_glycan_mode_compatibility(&pin, false).is_err());

        let mut lfq = base.clone();
        lfq.quant.lfq = true;
        assert!(validate_glycan_mode_compatibility(&lfq, false).is_err());

        let mut tmt = base.clone();
        tmt.quant.tmt = Some(sage_core::tmt::Isobaric::Tmt16);
        assert!(validate_glycan_mode_compatibility(&tmt, false).is_err());

        let mut warn_cfg = base;
        warn_cfg.chimera = true;
        warn_cfg.write_report = true;
        warn_cfg.annotate_matches = true;
        let warns2 = validate_glycan_mode_compatibility(&warn_cfg, false).unwrap();
        assert_eq!(warns2.len(), 3, "{warns2:?}");
    }
}

/// Validate compatibility between `--glycan` mode and base-Sage options (`T21`).
/// Hard-errors on unsupported output/quant pipelines and returns non-fatal warnings for ignored flags.
pub fn validate_glycan_mode_compatibility(
    params: &Search,
    parquet: bool,
) -> anyhow::Result<Vec<String>> {
    if params.glycan.is_none() {
        return Ok(Vec::new());
    }
    if parquet {
        anyhow::bail!("--parquet is not supported in --glycan mode");
    }
    if params.write_pin {
        anyhow::bail!("write_pin / --write-pin is not supported in --glycan mode");
    }
    if params.quant.lfq {
        anyhow::bail!("quant.lfq is not supported in --glycan mode");
    }
    if params.quant.tmt.is_some() {
        anyhow::bail!("quant.tmt is not supported in --glycan mode");
    }
    let mut warnings = Vec::new();
    if params.chimera {
        warnings.push("chimera=true is ignored in --glycan mode".to_string());
    }
    if params.write_report {
        warnings.push("write_report=true is ignored in --glycan mode".to_string());
    }
    if params.annotate_matches {
        warnings.push(
            "annotate_matches=true is ignored in --glycan mode (use --write-matched-ions instead)"
                .to_string(),
        );
    }
    for w in &warnings {
        log::warn!("{w}");
    }
    Ok(warnings)
}

/// Validate numeric bounds on `GlycanOptions` before conversion (fail loud, never clamp silently).
pub fn validate_glycan_options(g: &GlycanOptions) -> anyhow::Result<()> {
    if let Some(mg) = g.max_glycans {
        ensure!(
            (1..=2).contains(&mg),
            "glycan.max_glycans must be 1 or 2 (3-glycan search is not yet implemented), got {mg}"
        );
    }
    if let Some(fdr) = g.fdr_threshold {
        ensure!(
            fdr.is_finite() && fdr > 0.0 && fdr <= 1.0,
            "glycan.fdr_threshold must be finite and in (0.0, 1.0], got {fdr}"
        );
    }
    if let Some(ox) = g.min_oxonium_intensity {
        ensure!(
            ox.is_finite() && (0.0..=1.0).contains(&ox),
            "glycan.min_oxonium_intensity must be finite and in [0.0, 1.0], got {ox}"
        );
    }
    if let Some(k0) = g.tolerance_1_k0 {
        ensure!(
            k0.is_finite() && k0 > 0.0,
            "glycan.tolerance_1_k0 must be finite and > 0.0, got {k0}"
        );
    }
    if let Some(win) = g.open_delta_window_da {
        ensure!(
            win.is_finite() && win > 0.0,
            "glycan.open_delta_window_da must be finite and > 0.0, got {win}"
        );
    }
    if let Some(fs) = g.min_fragment_score {
        ensure!(
            fs.is_finite() && fs >= 0.0,
            "glycan.min_fragment_score must be finite and >= 0.0, got {fs}"
        );
    }
    if let Some(ts) = g.min_total_score {
        ensure!(
            ts.is_finite() && ts >= 0.0,
            "glycan.min_total_score must be finite and >= 0.0, got {ts}"
        );
    }
    if let Some(ref tier) = g.unassigned_min_tier {
        sage_core::glycan::unassigned::GlycanTier::parse_str(tier)
            .map_err(|e| anyhow::anyhow!("glycan.unassigned_min_tier: {e}"))?;
    }
    Ok(())
}

fn check_allowed_keys(
    obj: &serde_json::Map<String, serde_json::Value>,
    prefix: &str,
    allowed: &[&str],
) -> anyhow::Result<()> {
    for key in obj.keys() {
        if !allowed.contains(&key.as_str()) {
            let full = if prefix.is_empty() {
                key.clone()
            } else {
                format!("{prefix}.{key}")
            };
            anyhow::bail!("Unknown configuration key '{full}'");
        }
    }
    Ok(())
}

/// Fail loud on any unrecognized configuration key at every nesting level.
fn validate_unknown_keys(value: &serde_json::Value) -> anyhow::Result<()> {
    let Some(root) = value.as_object() else {
        return Ok(());
    };
    const TOP_KEYS: &[&str] = &[
        "database",
        "precursor_tol",
        "fragment_tol",
        "report_psms",
        "chimera",
        "wide_window",
        "min_peaks",
        "max_peaks",
        "max_fragment_charge",
        "min_matched_peaks",
        "precursor_charge",
        "override_precursor_charge",
        "isotope_errors",
        "deisotope",
        "quant",
        "predict_rt",
        "output_directory",
        "mzml_paths",
        "bruker_config",
        "protein_grouping",
        "protein_grouping_peptide_fdr",
        "annotate_matches",
        "write_pin",
        "write_report",
        "score_type",
        "glycan",
        "contaminant_fasta",
        "contaminant_tag",
        "write_matched_ions",
    ];
    check_allowed_keys(root, "", TOP_KEYS)?;

    if let Some(db) = root.get("database").and_then(|v| v.as_object()) {
        const DB_KEYS: &[&str] = &[
            "bucket_size",
            "enzyme",
            "peptide_min_mass",
            "peptide_max_mass",
            "ion_kinds",
            "min_ion_index",
            "static_mods",
            "variable_mods",
            "max_variable_mods",
            "max_combinations",
            "decoy_tag",
            "generate_decoys",
            "fasta",
            "prefilter_chunk_size",
            "prefilter",
            "prefilter_low_memory",
        ];
        check_allowed_keys(db, "database", DB_KEYS)?;
        if let Some(enz) = db.get("enzyme").and_then(|v| v.as_object()) {
            const ENZ_KEYS: &[&str] = &[
                "missed_cleavages",
                "min_len",
                "max_len",
                "cleave_at",
                "restrict",
                "c_terminal",
                "semi_enzymatic",
            ];
            check_allowed_keys(enz, "database.enzyme", ENZ_KEYS)?;
        }
    }

    if let Some(quant) = root.get("quant").and_then(|v| v.as_object()) {
        check_allowed_keys(quant, "quant", &["tmt", "tmt_settings", "lfq", "lfq_settings"])?;
        if let Some(tmt) = quant.get("tmt_settings").and_then(|v| v.as_object()) {
            check_allowed_keys(tmt, "quant.tmt_settings", &["level", "sn"])?;
        }
        if let Some(lfq) = quant.get("lfq_settings").and_then(|v| v.as_object()) {
            check_allowed_keys(
                lfq,
                "quant.lfq_settings",
                &[
                    "peak_scoring",
                    "integration",
                    "spectral_angle",
                    "ppm_tolerance",
                    "mobility_pct_tolerance",
                    "combine_charge_states",
                    "peptide_q_value",
                ],
            )?;
        }
    }

    if let Some(gly) = root.get("glycan").and_then(|v| v.as_object()) {
        const GLY_KEYS: &[&str] = &[
            "mode",
            "fragmentation_mode",
            "min_oxonium_intensity",
            "require_core_fragments",
            "min_fragment_score",
            "min_total_score",
            "oxonium_triage",
            "fdr_threshold",
            "tolerance_1_k0",
            "library",
            "database",
            "glycan_database",
            "glycan_library",
            "allow_sialic_loss",
            "allow_truncated_n_core",
            "open_delta_search",
            "open_delta_window_da",
            "allow_neugc",
            "max_glycans",
            "include_unoccupied",
            "unassigned_spectra",
            "unassigned_min_tier",
            "unassigned_decoy_control",
        ];
        check_allowed_keys(gly, "glycan", GLY_KEYS)?;
        if let Some(lib) = gly.get("glycan_library").and_then(|v| v.as_object()) {
            check_allowed_keys(
                lib,
                "glycan.glycan_library",
                &["preset", "path", "sha256", "include_entrapment"],
            )?;
        }
    }
    Ok(())
}
