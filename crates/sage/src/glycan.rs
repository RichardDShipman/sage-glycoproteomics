//! Intact Glycopeptide Search, Oxonium Ion Triage, and Multi-Dissociation Module
//! 
//! Principal Author: Richard David Shipman III
//! AI Coding Agent: Google Antigravity (Gemini 4 Hydrogen Medium, Gemini Helium Medium)
//! Branch: glyco
//! License: MIT

use serde::{Deserialize, Serialize};

pub mod candidates;
pub mod composition;
pub mod fdr;
pub mod library;
pub mod localization;
pub mod open_search;
pub mod preflight;
pub mod scoring;
pub mod substituents;
pub mod triage;
pub mod unassigned;
pub use localization::*;
pub use triage::*;

/// Monoisotopic masses of common monosaccharide building blocks in daltons.
pub const HEX_MASS: f64 = 162.052824;      // Hexose (Gal, Man, Glc)
pub const HEXNAC_MASS: f64 = 203.079373;   // N-acetylhexosamine (GlcNAc, GalNAc)
pub const DHEX_MASS: f64 = 146.057909;     // Deoxyhexose (Fucose)
pub const NEUAC_MASS: f64 = 291.095417;    // N-acetylneuraminic acid (Sialic acid)
pub const NEUGC_MASS: f64 = 307.090331;    // N-glycolylneuraminic acid
pub const XYL_MASS: f64 = 132.042259;      // Xylose (Pentose, C5H8O4)
pub const PHO_MASS: f64 = 79.966331;       // Phosphate
pub const SULF_MASS: f64 = 79.956815;      // Sulfate

/// Target glycan linkage modality for intact glycoproteomics search.
#[derive(Copy, Clone, Serialize, Deserialize, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum GlycanMode {
    /// Intact N-linked glycopeptides (canonical N-[!P]-[S|T] sequons)
    NLinked,
    /// Intact mucin-type O-linked glycopeptides (Ser/Thr sites)
    OLinked,
    /// Both N-linked and O-linked simultaneous search
    Both,
}

impl Default for GlycanMode {
    fn default() -> Self {
        Self::NLinked
    }
}

/// Comprehensive parameters governing intact glycoproteomics search,
/// diagnostic oxonium ion spectral triage, and core peptide fragment validation.
#[derive(Clone, Serialize, Deserialize, Debug, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct GlycanSearchParameters {
    /// Glycopeptide search modality (N-linked, O-linked, or Both)
    pub mode: GlycanMode,
    /// Dissociation and fragmentation modality (HCD, CID, ETD, EThcD, timsTOF-PASEF, or Auto)
    #[serde(default)]
    pub fragmentation_mode: DissociationMode,
    /// Minimum relative oxonium ion intensity threshold (fraction of base peak, e.g. 0.02 = 2%)
    pub min_oxonium_intensity: f64,
    /// Whether mandatory peptide core fragment ion evidence (Y0, Y1) is required
    pub require_core_fragments: bool,
    /// Minimum intact peptide core fragment score (Y0, Y1)
    pub min_fragment_score: f64,
    /// Minimum total spectral match hyperscore threshold
    pub min_total_score: f64,
    /// Enable diagnostic oxonium ion spectral triage (skip non-glycopeptide spectra early)
    pub oxonium_triage: bool,
    /// False discovery rate threshold for intact glycopeptide matches
    pub fdr_threshold: f64,
    /// Ion mobility tolerance for timsTOF 1/K0 de-chimerization [V*s/cm^2]
    #[serde(default = "default_tolerance_1_k0")]
    pub tolerance_1_k0: f64,
    /// Dynamic precursor mass tolerance in ppm (wired from JSON config, FR-GS-15)
    #[serde(default = "default_precursor_tol_ppm")]
    pub precursor_tol_ppm: f64,
    /// Optional absolute precursor mass tolerance in Da (when `precursor_tol` is configured in Da)
    #[serde(default)]
    pub precursor_tol_da: Option<f64>,
    /// Dynamic fragment mass tolerance in ppm (wired from JSON config, FR-GS-15)
    #[serde(default = "default_fragment_tol_ppm")]
    pub fragment_tol_ppm: f64,
    /// Optional absolute fragment mass tolerance in Da (for ion-trap CID, R6)
    #[serde(default)]
    pub fragment_tol_da: Option<f64>,
    /// Target glycan composition library name or path
    pub library: String,
    /// Structured glycan library config (preset, path, sha256, include_entrapment)
    #[serde(default)]
    pub glycan_library: Option<library::GlycanLibraryConfig>,
    /// Enable Workstream E sialic-acid loss hypotheses (composition - k*NeuAc, k=1,2)
    #[serde(default)]
    pub allow_sialic_loss: bool,
    /// Allow truncated N-glycan stubs (`Hex < 3` or `HexNAc < 2`, e.g. EndoH) in NLinked mode
    #[serde(default)]
    pub allow_truncated_n_core: bool,
    /// Enable Pass-2 open-delta search on unidentified oxonium-positive spectra (Workstream F)
    #[serde(default)]
    pub open_delta_search: bool,
    /// Open-delta search mass window [Da] for Pass-2
    #[serde(default = "default_open_delta_window_da")]
    pub open_delta_window_da: f64,
    /// Allow Neu5Gc-containing compositions as biological targets (default: true)
    #[serde(default = "default_true")]
    pub allow_neugc: bool,
    /// Maximum glycans per peptide (default: 1; >=2 enables multi-glycosite pairing and warns)
    #[serde(default = "default_max_glycans")]
    pub max_glycans: u8,
    /// Search oxonium-negative / unmatched spectra with base Sage for unoccupied peptides and site macro-occupancy (default: false)
    #[serde(default)]
    pub include_unoccupied: bool,
    /// [EXPERIMENTAL] Collect read-only unassigned spectra evidence at existing gates (default: false; zero scoring/FDR feedback)
    #[serde(default)]
    pub unassigned_spectra: bool,
    /// Minimum glycan tier emitted in `results.sage_glycoproteomics.unassigned_spectra.tsv` (locked default: "G1" per D1)
    #[serde(default = "default_unassigned_min_tier")]
    pub unassigned_min_tier: String,
    /// Enable decoy/null control alongside unassigned spectra list (benchmarked true vs false per D2)
    #[serde(default = "default_true")]
    pub unassigned_decoy_control: bool,
}

fn default_unassigned_min_tier() -> String {
    "G1".to_string()
}

fn default_true() -> bool {
    true
}

fn default_max_glycans() -> u8 {
    1
}

fn default_open_delta_window_da() -> f64 {
    300.0
}

fn default_tolerance_1_k0() -> f64 {
    0.05
}

fn default_precursor_tol_ppm() -> f64 {
    10.0
}

fn default_fragment_tol_ppm() -> f64 {
    20.0
}

impl Default for GlycanSearchParameters {
    fn default() -> Self {
        Self {
            mode: GlycanMode::NLinked,
            fragmentation_mode: DissociationMode::Hcd,
            min_oxonium_intensity: 0.02,
            require_core_fragments: true,
            min_fragment_score: 5.0,
            min_total_score: 12.0,
            oxonium_triage: true,
            fdr_threshold: 0.01,
            tolerance_1_k0: 0.05,
            precursor_tol_ppm: 10.0,
            precursor_tol_da: None,
            fragment_tol_ppm: 20.0,
            fragment_tol_da: None,
            library: "default".to_string(),
            glycan_library: None,
            allow_sialic_loss: false,
            allow_truncated_n_core: false,
            open_delta_search: false,
            open_delta_window_da: 300.0,
            allow_neugc: true,
            max_glycans: 1,
            include_unoccupied: false,
            unassigned_spectra: false,
            unassigned_min_tier: "G1".to_string(),
            unassigned_decoy_control: true,
        }
    }
}

impl GlycanSearchParameters {
    /// Return canonical labels for all `[EXPERIMENTAL]` features enabled by these parameters.
    /// Defaults must leave this list empty so no experimental feature is silently active.
    pub fn experimental_features_active(&self) -> Vec<&'static str> {
        let mut active = Vec::new();
        if self.max_glycans >= 2 {
            active.push("max_glycans>=2");
        }
        if self.open_delta_search {
            active.push("open_delta_search");
        }
        if self.allow_sialic_loss {
            active.push("allow_sialic_loss");
        }
        if self.allow_truncated_n_core {
            active.push("allow_truncated_n_core");
        }
        if self.include_unoccupied {
            active.push("include_unoccupied");
        }
        if self.unassigned_spectra {
            active.push("unassigned_spectra");
        }
        match self.fragmentation_mode {
            DissociationMode::TimsTofPasef => active.push("fragmentation_mode:timstof_pasef"),
            DissociationMode::AiEtd => active.push("fragmentation_mode:ai_etd"),
            DissociationMode::Auto => active.push("fragmentation_mode:auto"),
            _ => {}
        }
        active
    }

    /// Log a clear `[EXPERIMENTAL]` warning for each active experimental feature.
    pub fn log_experimental_warnings(&self) {
        for feat in self.experimental_features_active() {
            log::warn!(
                "[EXPERIMENTAL] glycan feature '{feat}' is enabled; output requires written promotion criteria and PI approval before default-on use."
            );
        }
    }
}

/// Representation of an intact N- or O-glycan monosaccharide composition.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct GlycanComposition {
    pub hex: u8,
    pub hexnac: u8,
    pub dhex: u8,
    pub neuac: u8,
    pub neugc: u8,
    #[serde(default)]
    pub xyl: u8,
    #[serde(default)]
    pub pho: u8,
    #[serde(default)]
    pub sulf: u8,
}

impl GlycanComposition {
    /// Create a new glycan composition.
    pub fn new(hex: u8, hexnac: u8, dhex: u8, neuac: u8) -> Self {
        Self {
            hex,
            hexnac,
            dhex,
            neuac,
            neugc: 0,
            xyl: 0,
            pho: 0,
            sulf: 0,
        }
    }

    /// Calculate the neutral monoisotopic mass of this glycan composition.
    pub fn monoisotopic_mass(&self) -> f64 {
        (self.hex as f64) * HEX_MASS
            + (self.hexnac as f64) * HEXNAC_MASS
            + (self.dhex as f64) * DHEX_MASS
            + (self.neuac as f64) * NEUAC_MASS
            + (self.neugc as f64) * NEUGC_MASS
            + (self.xyl as f64) * XYL_MASS
            + (self.pho as f64) * PHO_MASS
            + (self.sulf as f64) * SULF_MASS
    }

    /// Zero-allocation iterator over theoretical intact glycosidic Y-ions (`T12`).
    pub fn for_each_theoretical_y_ion(
        &self,
        pep_mass: f64,
        max_charge: u8,
        mut f: impl FnMut(GlycopeptideFragment),
    ) {
        let proton = 1.00727646677;
        let y0_neutral = pep_mass;
        let y1_neutral = pep_mass + HEXNAC_MASS;
        let y1_fuc_neutral = pep_mass + HEXNAC_MASS + DHEX_MASS;
        let y2_neutral = pep_mass + 2.0 * HEXNAC_MASS;
        let y3_neutral = pep_mass + 2.0 * HEXNAC_MASS + HEX_MASS;
        let ycore_neutral = pep_mass + 2.0 * HEXNAC_MASS + 3.0 * HEX_MASS;
        let ycore_fuc_neutral = pep_mass + 2.0 * HEXNAC_MASS + 3.0 * HEX_MASS + DHEX_MASS;

        for z in 1..=max_charge.clamp(1, 3) {
            let z_f = z as f64;
            f(GlycopeptideFragment {
                kind: GlycopeptideFragmentKind::Y0,
                mz: (y0_neutral + z_f * proton) / z_f,
                charge: z,
            });
            if self.hexnac >= 1 {
                f(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::Y1,
                    mz: (y1_neutral + z_f * proton) / z_f,
                    charge: z,
                });
            }
            if self.hexnac >= 1 && self.dhex >= 1 {
                f(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::Y1Fuc,
                    mz: (y1_fuc_neutral + z_f * proton) / z_f,
                    charge: z,
                });
            }
            if self.hexnac >= 2 {
                f(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::Y2,
                    mz: (y2_neutral + z_f * proton) / z_f,
                    charge: z,
                });
            }
            if self.hexnac >= 2 && self.hex >= 1 {
                f(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::Y3,
                    mz: (y3_neutral + z_f * proton) / z_f,
                    charge: z,
                });
            }
            if self.hexnac >= 2 && self.hex >= 3 {
                f(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::YCore,
                    mz: (ycore_neutral + z_f * proton) / z_f,
                    charge: z,
                });
                if self.dhex >= 1 {
                    f(GlycopeptideFragment {
                        kind: GlycopeptideFragmentKind::YCoreFuc,
                        mz: (ycore_fuc_neutral + z_f * proton) / z_f,
                        charge: z,
                    });
                }
            }
        }
    }

    /// Generates theoretical intact glycosidic Y-ions and neutral loss ions
    pub fn theoretical_y_ions(&self, pep_mass: f64, max_charge: u8) -> Vec<GlycopeptideFragment> {
        let mut frags = Vec::with_capacity(16);
        self.for_each_theoretical_y_ion(pep_mass, max_charge, |frag| frags.push(frag));
        frags
    }

    /// Zero-allocation iterator over precursor sequential glycosidic neutral loss ions (`T12`).
    pub fn for_each_theoretical_neutral_loss_ion(
        &self,
        precursor_neutral_mass: f64,
        max_charge: u8,
        mut f: impl FnMut(GlycopeptideFragment),
    ) {
        let proton = 1.00727646677;
        let mut losses = [0.0_f64; 6];
        let mut n_losses = 0usize;
        if self.neuac >= 1 {
            losses[n_losses] = NEUAC_MASS;
            n_losses += 1;
        }
        if self.neugc >= 1 {
            losses[n_losses] = NEUGC_MASS;
            n_losses += 1;
        }
        if self.hex >= 1 {
            losses[n_losses] = HEX_MASS;
            n_losses += 1;
        }
        if self.hexnac >= 1 {
            losses[n_losses] = HEXNAC_MASS;
            n_losses += 1;
        }
        if self.dhex >= 1 {
            losses[n_losses] = DHEX_MASS;
            n_losses += 1;
        }
        if self.hex >= 1 && self.hexnac >= 1 {
            losses[n_losses] = HEX_MASS + HEXNAC_MASS;
            n_losses += 1;
        }

        for z in 1..=max_charge.clamp(1, 4) {
            let z_f = z as f64;
            for &loss in &losses[..n_losses] {
                if precursor_neutral_mass > loss + 100.0 {
                    f(GlycopeptideFragment {
                        kind: GlycopeptideFragmentKind::GlycanNeutralLoss,
                        mz: ((precursor_neutral_mass - loss) + z_f * proton) / z_f,
                        charge: z,
                    });
                }
            }
        }
    }

    /// Generates theoretical precursor sequential glycosidic neutral loss ions for resonant CID
    /// (`[M + zH - NeuAc]^z+`, `[M + zH - Hex]^z+`, `[M + zH - HexNAc]^z+`, `[M + zH - dHex]^z+`,
    /// `[M + zH - Hex - HexNAc]^z+`).
    pub fn theoretical_neutral_loss_ions(
        &self,
        precursor_neutral_mass: f64,
        max_charge: u8,
    ) -> Vec<GlycopeptideFragment> {
        let mut frags = Vec::with_capacity(12);
        self.for_each_theoretical_neutral_loss_ion(precursor_neutral_mass, max_charge, |frag| {
            frags.push(frag)
        });
        frags
    }

    /// Generates theoretical intact-glycan radical `c` and `z_dot` ions for ETD / EThcD / AI-ETD
    /// site localization around the modified `site_index` (0-based residue index).
    pub fn theoretical_cz_glyco_ions(
        &self,
        peptide_seq: &str,
        site_index: usize,
    ) -> Vec<GlycopeptideFragment> {
        let bytes = peptide_seq.as_bytes();
        if bytes.len() < 2 || site_index >= bytes.len() {
            return Vec::new();
        }
        let proton = 1.00727646677;
        let nh3_mass = 17.02654910;
        let z_dot_offset = 1.99184055; // H2O - NH2 radical offset for z_dot
        let glycan_mass = self.monoisotopic_mass();

        fn aa_mass(b: u8) -> f64 {
            match b {
                b'A' => 71.037114,
                b'R' => 156.101111,
                b'N' | b'J' => 114.042927,
                b'D' => 115.026943,
                b'C' => 160.030649, // Carbamidomethylated Cys default
                b'E' => 129.042593,
                b'Q' => 128.058578,
                b'G' => 57.021464,
                b'H' => 137.058912,
                b'I' | b'L' => 113.084064,
                b'K' => 128.094963,
                b'M' => 131.040485,
                b'F' => 147.068414,
                b'P' => 97.052764,
                b'S' => 87.032028,
                b'T' => 101.047679,
                b'W' => 186.079313,
                b'Y' => 163.063329,
                b'V' => 99.068414,
                _ => 110.0,
            }
        }

        let mut frags = Vec::with_capacity(bytes.len() * 4);
        let mut prefix_mass = 0.0;
        for i in 0..bytes.len() - 1 {
            prefix_mass += aa_mass(bytes[i]);
            if i < site_index {
                let c_neutral = prefix_mass + nh3_mass;
                for z in 1..=2u8 {
                    let mz = (c_neutral + (z as f64) * proton) / (z as f64);
                    if (150.0..=2000.0).contains(&mz) {
                        frags.push(GlycopeptideFragment {
                            kind: GlycopeptideFragmentKind::BackboneB,
                            mz,
                            charge: z,
                        });
                    }
                }
            } else {
                let c_neutral = prefix_mass + nh3_mass + glycan_mass;
                for z in 1..=3u8 {
                    let mz = (c_neutral + (z as f64) * proton) / (z as f64);
                    if (150.0..=2000.0).contains(&mz) {
                        frags.push(GlycopeptideFragment {
                            kind: GlycopeptideFragmentKind::RadicalCWithGlycan,
                            mz,
                            charge: z,
                        });
                    }
                }
            }
        }

        let mut suffix_mass = 0.0;
        for i in (1..bytes.len()).rev() {
            suffix_mass += aa_mass(bytes[i]);
            if i > site_index {
                let z_neutral = suffix_mass + z_dot_offset;
                for z in 1..=2u8 {
                    let mz = (z_neutral + (z as f64) * proton) / (z as f64);
                    if (150.0..=2000.0).contains(&mz) {
                        frags.push(GlycopeptideFragment {
                            kind: GlycopeptideFragmentKind::BackboneY,
                            mz,
                            charge: z,
                        });
                    }
                }
            } else {
                let z_neutral = suffix_mass + z_dot_offset + glycan_mass;
                for z in 1..=3u8 {
                    let mz = (z_neutral + (z as f64) * proton) / (z as f64);
                    if (150.0..=2000.0).contains(&mz) {
                        frags.push(GlycopeptideFragment {
                            kind: GlycopeptideFragmentKind::RadicalZWithGlycan,
                            mz,
                            charge: z,
                        });
                    }
                }
            }
        }

        frags
    }

    /// Parse a glycan shorthand string, such as `Hex(5)HexNAc(4)NeuAc(1)Fuc(1)`,
    /// `Hex(7)HexNAc(2)Pho(2)`, or concise `N4H5F1S1`. Returns `None` on any error;
    /// use [`Self::try_parse_shorthand`] for the reason.
    pub fn parse_shorthand(s: &str) -> Option<Self> {
        Self::try_parse_shorthand(s).ok()
    }

    /// Parse a glycan shorthand string, reporting unknown tokens by name and position.
    pub fn try_parse_shorthand(s: &str) -> Result<Self, substituents::CompositionParseError> {
        substituents::parse_composition(s)
    }

    /// Predict the chromatographic retention shift (Delta RT in minutes) imparted by
    /// this glycan composition relative to bare peptide in RPLC (Arbor Findings 33 & 34).
    pub fn predict_retention_shift(&self, isomer: FucosylationIsomer) -> f32 {
        // Linear monosaccharide polarity additivity coefficients (Finding 33)
        let base_shift = (self.hexnac as f32) * 1.15
            + (self.neuac as f32) * 0.23
            - (self.hex as f32) * 0.03
            - (self.dhex as f32) * 0.40;

        // Core vs Antenna solvophobic shift (Finding 34: Antenna fucose confers +18.79 min delay)
        match isomer {
            FucosylationIsomer::PureAntenna => base_shift + 18.79,
            FucosylationIsomer::Dual => base_shift + 9.40,
            _ => base_shift,
        }
    }
}

/// Checks whether a peptide sequence contains the canonical consensus N-glycosylation sequon
/// `N - [^P] - [S|T|C]`.
pub fn has_consensus_sequon(seq: &str) -> bool {
    let bytes = seq.as_bytes();
    if bytes.len() < 3 {
        return false;
    }

    for i in 0..bytes.len() - 2 {
        if bytes[i] == b'N' && bytes[i + 1] != b'P' && (bytes[i + 2] == b'S' || bytes[i + 2] == b'T' || bytes[i + 2] == b'C') {
            return true;
        }
    }

    false
}

/// Checks whether a peptide sequence contains a forward or reversed consensus N-glycosylation sequon.
/// In reverse-decoy strategies, a canonical N-[^P]-[S|T|C] sequon becomes [S|T|C]-[^P]-N.
/// Allowing reversed sequons for decoy peptides preserves target-decoy database symmetry in intact glycopeptide search.
pub fn has_reversed_sequon(seq: &str) -> bool {
    let bytes = seq.as_bytes();
    if bytes.len() < 3 {
        return false;
    }
    for i in 0..bytes.len() - 2 {
        if (bytes[i] == b'S' || bytes[i] == b'T' || bytes[i] == b'C') && bytes[i + 1] != b'P' && bytes[i + 2] == b'N' {
            return true;
        }
    }
    false
}

pub fn has_consensus_or_reversed_sequon(seq: &str) -> bool {
    has_consensus_sequon(seq) || has_reversed_sequon(seq)
}

/// O-Glycan Core Structural Types (Arbor Finding 48).
/// Represents canonical mammalian O-GalNAc glycan cores and oncofetal truncated structures.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum OGlycanCoreType {
    /// Unsubstituted Tn antigen (GalNAc-alpha-Ser/Thr)
    Tn,
    /// Sialyl-Tn antigen (NeuAc-alpha2,6-GalNAc-alpha-Ser/Thr)
    STn,
    /// Core 1 (T antigen: Gal-beta1,3-GalNAc)
    Core1,
    /// Core 2 (Gal-beta1,3-[GlcNAc-beta1,6-]GalNAc)
    Core2,
    /// Core 3 (GlcNAc-beta1,3-GalNAc)
    Core3,
    /// Core 4 (GlcNAc-beta1,3-[GlcNAc-beta1,6-]GalNAc)
    Core4,
    /// Complex extended / polylactosamine elongation
    Extended,
}

/// Intact O-Glycan Composition Representation (Arbor Finding 48).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OGlycanComposition {
    pub hexnac: usize,
    pub hex: usize,
    pub fuc: usize,
    pub neuac: usize,
    pub core_type: OGlycanCoreType,
}

impl OGlycanComposition {
    pub fn new(hexnac: usize, hex: usize, fuc: usize, neuac: usize) -> Self {
        let core = Self::classify_core(hexnac, hex, fuc, neuac);
        Self {
            hexnac,
            hex,
            fuc,
            neuac,
            core_type: core,
        }
    }

    /// Classifies an O-glycan composition into its primary biosynthetic core archetype
    pub fn classify_core(hexnac: usize, hex: usize, _fuc: usize, neuac: usize) -> OGlycanCoreType {
        if hexnac == 1 && hex == 0 && neuac == 0 {
            OGlycanCoreType::Tn
        } else if hexnac == 1 && hex == 0 && neuac >= 1 {
            OGlycanCoreType::STn
        } else if hexnac == 1 && hex >= 1 {
            OGlycanCoreType::Core1
        } else if hexnac == 2 && hex >= 1 {
            OGlycanCoreType::Core2
        } else if hexnac == 2 && hex == 0 {
            OGlycanCoreType::Core3
        } else if hexnac >= 3 && hex == 0 {
            OGlycanCoreType::Core4
        } else {
            OGlycanCoreType::Extended
        }
    }

    /// Computes monoisotopic neutral mass of the O-glycan
    pub fn monoisotopic_mass(&self) -> f64 {
        self.hexnac as f64 * 203.079373
            + self.hex as f64 * 162.052824
            + self.fuc as f64 * 146.057909
            + self.neuac as f64 * 291.095417
    }
}

/// O-Glycan Theoretical Library Generator (Arbor Finding 48).
/// Produces focused combinatorial O-glycan compositions without combinatorial explosion.
pub struct OGlycanLibraryGenerator;

impl OGlycanLibraryGenerator {
    /// Generates standard mammalian O-glycan search library
    pub fn generate_canonical_library() -> Vec<OGlycanComposition> {
        let mut library = Vec::new();
        // Standard O-glycan bounds: HexNAc 1..5, Hex 0..5, Fuc 0..3, NeuAc 0..3
        for hexnac in 1..=5 {
            for hex in 0..=5 {
                for fuc in 0..=3 {
                    for neuac in 0..=3 {
                        // Biological constraints: total monosaccharides <= 12
                        if (hexnac + hex + fuc + neuac) <= 12 {
                            library.push(OGlycanComposition::new(hexnac, hex, fuc, neuac));
                        }
                    }
                }
            }
        }
        library.sort_by(|a, b| a.monoisotopic_mass().total_cmp(&b.monoisotopic_mass()));
        library
    }
}

impl OGlycanComposition {
    /// Convert an O-glycan composition into the unified `GlycanComposition` representation.
    pub fn to_composition(&self) -> GlycanComposition {
        GlycanComposition {
            hex: self.hex as u8,
            hexnac: self.hexnac as u8,
            dhex: self.fuc as u8,
            neuac: self.neuac as u8,
            neugc: 0,
            xyl: 0,
            pho: 0,
            sulf: 0,
        }
    }
}

/// O-Glycopeptide Spectral Hyperscorer (Arbor Finding 48).
/// Evaluates intact O-glycopeptide tandem mass spectra across stepped HCD and ETD/EThcD regimes.
/// Kind of intact glycopeptide fragment ion across multi-dissociation regimes.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum GlycopeptideFragmentKind {
    /// Bare intact peptide (Y0)
    Y0,
    /// Peptide + 1 HexNAc (Y1)
    Y1,
    /// Peptide + 1 HexNAc + 1 dHex (Y1+Fuc, core fucose)
    Y1Fuc,
    /// Peptide + 2 HexNAc (Y2, chitobiose core)
    Y2,
    /// Peptide + 2 HexNAc + 1 Hex (Y3)
    Y3,
    /// Trimannosyl core: Peptide + 2 HexNAc + 3 Hex (YCore)
    YCore,
    /// Fucosylated trimannosyl core: Peptide + 2 HexNAc + 3 Hex + 1 dHex (YCore+Fuc)
    YCoreFuc,
    /// Precursor minus neutral glycan loss
    GlycanNeutralLoss,
    /// Radical c-ion with intact glycan attached
    RadicalCWithGlycan,
    /// Radical z-ion with intact glycan attached
    RadicalZWithGlycan,
    /// Peptide backbone b-ion
    BackboneB,
    /// Peptide backbone y-ion
    BackboneY,
    /// Diagnostic carbohydrate oxonium ion
    Oxonium,
}

/// Theoretical glycopeptide fragment ion.
#[derive(Copy, Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GlycopeptideFragment {
    pub kind: GlycopeptideFragmentKind,
    pub mz: f64,
    pub charge: u8,
}

/// Convert 1/K0 [V*s/cm^2] to Collision Cross Section (CCS, Omega in A^2) in N2 drift gas.
pub fn calculate_ccs(inverse_k0: f64, charge: u8, mass: f64) -> f64 {
    if inverse_k0 <= 0.0 || charge == 0 || mass <= 0.0 {
        return 0.0;
    }
    let n2_mass = 28.0134;
    let reduced_mass = (mass * n2_mass) / (mass + n2_mass);
    let c = 108.862;
    c * (charge as f64) * (1.0 / reduced_mass.sqrt()) * inverse_k0 * 10.0
}

/// Indexed peptide entry optimized for O(log N) mass lookup in native Rust glycopeptide search.
#[derive(Clone, Debug)]
pub struct IndexedGlycoPeptide {
    pub mass: f64,
    pub sequence: String,
    pub proteins: String,
    pub decoy: bool,
    pub site_index: usize,
    pub is_junction_sequon: bool,
}

/// Merge semicolon-delimited protein accessions deterministically without losing shared mappings (`T20`).
pub(crate) fn merge_protein_lists(target: &mut String, extra: &str) {
    let set: std::collections::BTreeSet<String> = target
        .split(';')
        .chain(extra.split(';'))
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.to_string())
        .collect();
    if set.is_empty() {
        return;
    }
    let merged: Vec<String> = set.into_iter().collect();
    *target = merged.join(";");
}

/// Complete Intact Glycopeptide Peptide-Spectrum Match (PSM) record produced by the Rust engine.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GlycanRole {
    Target,
    Entrapment,
}

impl Default for GlycanRole {
    fn default() -> Self {
        Self::Target
    }
}

/// Embedded static built-in N+O glycan database TSV (647 entries: 635 GlyTouCan-annotated
/// N/O compositions plus 12 mannose-6-phosphate `Man3-8 HexNAc2 Pho1/Pho2` compositions).
pub const DEFAULT_GLYCAN_DATABASE_TSV: &str = include_str!("../data/default_glycan_database.tsv");
/// Embedded curated human serum glycan library TSV (344 target+entrapment entries).
pub const HUMAN_SERUM_TSV: &str = include_str!("../data/human_serum_glycans.tsv");

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct GlycanPSMRecord {
    pub scan: String,
    pub file: String,
    pub rt_min: f32,
    pub precursor_mz: f64,
    pub charge: u8,
    pub neutral_mass: f64,
    pub inverse_k0: f64,
    pub ccs_angstrom2: f64,
    pub peptide: String,
    pub proteins: String,
    pub glycan_composition: String,
    pub glycan_class: String,
    pub glycan_mass: f64,
    pub pep_mass: f64,
    pub delta_mass_da: f64,
    pub ppm_error: f64,
    pub oxonium_count: usize,
    pub peptide_score: f64,
    pub glycan_score: f64,
    pub decoy_glycan_score: f64,
    pub frag_score: f64,
    pub score: f64,
    pub delta_score: f64,
    pub discriminant_score: f64,
    pub dissociation_mode: String,
    pub fucosylation_isomer: String,
    pub oxonium_isomer_ratio: f64,
    pub hexnac_isomer: String,
    pub glycosite_pos: String,
    pub localization_prob: f64,
    pub localization_level: String,
    pub ms1_intensity: f64,
    pub is_decoy: bool,
    pub glycan_role: String,
    pub q_value: f64,
    pub glycan_q_value: f64,
    #[serde(default)]
    pub y_vote_count: u16,
    #[serde(default)]
    pub y_vote_intensity_fraction: f64,
    #[serde(default)]
    pub monoisotope_offset: i8,
    #[serde(default)]
    pub fragment_tol_used: String,
    #[serde(default)]
    pub sialic_loss_count: u8,
    #[serde(default)]
    pub hypothesis_class: String,
    #[serde(default)]
    pub matched_fraction: f64,
    #[serde(default)]
    pub by_matched_fraction: f64,
    #[serde(default)]
    pub cz_matched_fraction: f64,
    #[serde(default)]
    pub glytoucan_accession: String,
    #[serde(default)]
    pub ms1_envelope_available: bool,
    #[serde(default)]
    pub ms1_envelope_cosine: f64,
    #[serde(default = "default_max_glycans")]
    pub glycan_count: u8,
    #[serde(default)]
    pub site_glycan_assignments: String,
    #[serde(default)]
    pub site_pair_localization_prob: f64,
    #[serde(default)]
    pub site_pair_localization_level: String,
    #[serde(default)]
    pub glycan_entry_id: Option<usize>,
    #[serde(default = "default_definition_level_str")]
    pub definition_level: String,
    #[serde(default = "default_linkage_str")]
    pub linkage_class: String,
    #[serde(default)]
    pub pool_origin: String,
}

fn default_definition_level_str() -> String {
    "composition".to_string()
}

fn default_linkage_str() -> String {
    "both".to_string()
}

impl GlycanComposition {
    /// Format composition in canonical verbose notation `Hex(H)HexNAc(N)Fuc(F)NeuAc(S)NeuGc(G)`.
    pub fn to_verbose_string(&self) -> String {
        let mut s = format!("Hex({})HexNAc({})", self.hex, self.hexnac);
        if self.dhex > 0 {
            s.push_str(&format!("Fuc({})", self.dhex));
        }
        if self.neuac > 0 {
            s.push_str(&format!("NeuAc({})", self.neuac));
        }
        if self.neugc > 0 {
            s.push_str(&format!("NeuGc({})", self.neugc));
        }
        if self.xyl > 0 {
            s.push_str(&format!("Xyl({})", self.xyl));
        }
        if self.pho > 0 {
            s.push_str(&format!("Pho({})", self.pho));
        }
        if self.sulf > 0 {
            s.push_str(&format!("Sulf({})", self.sulf));
        }
        s
    }

    /// Classify the glycan composition into its structural biosynthetic class.
    pub fn classify_class(&self) -> &'static str {
        if self.hexnac == 2 && self.hex >= 5 && self.dhex == 0 && self.neuac == 0 && self.neugc == 0 {
            "High-Mannose"
        } else if self.neuac > 0 && self.dhex > 0 {
            "Sialofucosylated"
        } else if self.neuac > 0 {
            "Sialylated"
        } else if self.neugc > 0 {
            "NeuGc-Sialylated"
        } else if self.dhex > 0 {
            "Fucosylated"
        } else if self.hexnac == 3 && self.hex >= 4 {
            "Hybrid"
        } else {
            "Complex Neutral"
        }
    }
}

/// Precomputed bounded 2-glycan co-occupancy pair (`N+O` or `O+O`) for `max_glycans >= 2`.
#[derive(Clone, Debug)]
pub struct MultiGlycanPair {
    pub g1_idx: usize,
    pub g2_idx: usize,
    pub combined: GlycanComposition,
    pub total_mass: f64,
    pub is_n_plus_o: bool,
    pub label: String,
}

/// Native Rust Intact Glycopeptide Search Engine for Sage-Glycoproteomics.
/// Executes 18-plex oxonium triage, O(log N) peptide-glycan deconvolution, triangle-inequality
/// Y-ion screening, and multi-dissociation / timsTOF-PASEF 4D scoring across Rayon worker threads.
pub struct RustGlycoSearchEngine {
    pub params: GlycanSearchParameters,
    pub glycans: Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)>,
    pub glycan_linkages: Vec<library::LinkageClass>,
    pub glycan_entries: Vec<library::GlycanLibraryEntry>,
    pub peptides: Vec<IndexedGlycoPeptide>,
    pub o_peptides: Vec<IndexedGlycoPeptide>,
    #[allow(dead_code)]
    pub y_index: candidates::YComplementaryIndex,
    #[allow(dead_code)]
    pub glytoucan_map: std::collections::HashMap<String, String>,
    pub library_report: library::LibraryLoadReport,
    pub multi_pairs: Vec<MultiGlycanPair>,
}

impl RustGlycoSearchEngine {
    /// Build a new `RustGlycoSearchEngine` from `GlycanSearchParameters` and `IndexedDatabase`, failing loud on invalid libraries.
    pub fn try_from_database(
        params: GlycanSearchParameters,
        db: &crate::database::IndexedDatabase,
    ) -> Result<Self, String> {
        let (lib_entries, library_report) =
            library::resolve_library(&params).map_err(|e| e.to_string())?;
        let mut glytoucan_map = std::collections::HashMap::new();
        let mut glycan_entries = lib_entries;
        glycan_entries.sort_by(|a, b| {
            a.mass
                .total_cmp(&b.mass)
                .then_with(|| a.verbose.cmp(&b.verbose))
                .then_with(|| a.linkage_class.as_str().cmp(b.linkage_class.as_str()))
                .then_with(|| {
                    let ra = if a.role == GlycanRole::Entrapment { 1u8 } else { 0u8 };
                    let rb = if b.role == GlycanRole::Entrapment { 1u8 } else { 0u8 };
                    ra.cmp(&rb)
                })
        });
        let mut glycans: Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)> =
            Vec::with_capacity(glycan_entries.len());
        let mut glycan_linkages: Vec<library::LinkageClass> =
            Vec::with_capacity(glycan_entries.len());
        for e in &glycan_entries {
            if !e.glytoucan.is_empty() {
                glytoucan_map
                    .entry(e.verbose.clone())
                    .or_insert_with(|| e.glytoucan.clone());
            }
            glycans.push((e.composition, e.mass, e.verbose.clone(), e.glycan_class, e.role));
            glycan_linkages.push(e.linkage_class);
        }
        let mut cterm_nk_nr_sequons: std::collections::HashSet<(bool, Vec<u8>)> =
            std::collections::HashSet::new();
        if params.mode != GlycanMode::OLinked {
            for pep in &db.peptides {
                let b = &pep.sequence;
                if b.len() >= 3 {
                    for i in 0..(b.len() - 2) {
                        if !pep.decoy {
                            if b[i] == b'N'
                                && (b[i + 1] == b'K' || b[i + 1] == b'R')
                                && (b[i + 2] == b'S' || b[i + 2] == b'T' || b[i + 2] == b'C')
                            {
                                cterm_nk_nr_sequons.insert((false, b[..=i + 1].to_vec()));
                            }
                        } else if (b[i] == b'S' || b[i] == b'T' || b[i] == b'C')
                            && (b[i + 1] == b'K' || b[i + 1] == b'R')
                            && b[i + 2] == b'N'
                        {
                            cterm_nk_nr_sequons.insert((true, b[i + 1..].to_vec()));
                        }
                    }
                }
            }
        }
        let mut peptides = Vec::new();
        let mut o_peptides = Vec::new();

        for pep in &db.peptides {
            let seq = String::from_utf8_lossy(&pep.sequence).into_owned();
            let cterm_n_valid = params.mode != GlycanMode::OLinked
                && !cterm_nk_nr_sequons.is_empty()
                && cterm_nk_nr_sequons.contains(&(pep.decoy, pep.sequence.to_vec()));
            let n_valid = if pep.decoy {
                has_reversed_sequon(&seq) || cterm_n_valid
            } else {
                has_consensus_sequon(&seq) || cterm_n_valid
            };
            let o_valid = seq.contains('S') || seq.contains('T');
            let proteins = if (params.mode == GlycanMode::NLinked && n_valid)
                || (params.mode == GlycanMode::OLinked && o_valid)
                || (params.mode == GlycanMode::Both && (n_valid || o_valid))
            {
                pep.proteins(&db.decoy_tag, db.generate_decoys)
            } else {
                continue;
            };

            if params.mode == GlycanMode::Both {
                if n_valid {
                    let is_junction = cterm_n_valid && !has_consensus_sequon(&seq);
                    let mut site_index = Self::find_glycosylation_site(&seq, GlycanMode::NLinked);
                    if is_junction && seq.len() >= 2 {
                        site_index = if pep.decoy { 1 } else { seq.len() - 2 };
                    }
                    peptides.push(IndexedGlycoPeptide {
                        mass: pep.monoisotopic as f64,
                        sequence: seq.clone(),
                        proteins: proteins.clone(),
                        decoy: pep.decoy,
                        site_index,
                        is_junction_sequon: is_junction,
                    });
                }
                if o_valid {
                    let site_index = Self::find_glycosylation_site(&seq, GlycanMode::OLinked);
                    o_peptides.push(IndexedGlycoPeptide {
                        mass: pep.monoisotopic as f64,
                        sequence: seq,
                        proteins,
                        decoy: pep.decoy,
                        site_index,
                        is_junction_sequon: false,
                    });
                }
            } else {
                let is_junction = params.mode != GlycanMode::OLinked
                    && cterm_n_valid
                    && !has_consensus_sequon(&seq);
                let mut site_index = Self::find_glycosylation_site(&seq, params.mode);
                if is_junction && seq.len() >= 2 {
                    site_index = if pep.decoy { 1 } else { seq.len() - 2 };
                }
                peptides.push(IndexedGlycoPeptide {
                    mass: pep.monoisotopic as f64,
                    sequence: seq,
                    proteins,
                    decoy: pep.decoy,
                    site_index,
                    is_junction_sequon: is_junction,
                });
            }
        }

        let sort_dedup = |v: &mut Vec<IndexedGlycoPeptide>| {
            v.sort_by(|a, b| {
                a.mass
                    .total_cmp(&b.mass)
                    .then_with(|| a.decoy.cmp(&b.decoy))
                    .then_with(|| a.sequence.cmp(&b.sequence))
            });
            v.dedup_by(|a, b| {
                if a.decoy == b.decoy
                    && a.sequence == b.sequence
                    && (a.mass - b.mass).abs() < 1e-4
                {
                    // `dedup_by` drops `a` and retains `b`; preserve all shared protein mappings.
                    merge_protein_lists(&mut b.proteins, &a.proteins);
                    b.is_junction_sequon &= a.is_junction_sequon;
                    true
                } else {
                    false
                }
            });
        };
        sort_dedup(&mut peptides);
        sort_dedup(&mut o_peptides);

        let mut multi_pairs = Vec::new();
        if params.max_glycans >= 2 {
            log::warn!(
                "RustGlycoSearchEngine: max_glycans={} (>= 2) enabled [EXPERIMENTAL]; combinatorial multi-glycosite search will increase runtime.",
                params.max_glycans
            );
            let mut n_indices: Vec<usize> = Vec::new();
            let mut o_indices: Vec<usize> = Vec::new();
            for (idx, (_, _, _, _, role)) in glycans.iter().enumerate() {
                if *role != GlycanRole::Target {
                    continue;
                }
                let lc = glycan_linkages.get(idx).copied().unwrap_or(library::LinkageClass::Both);
                if lc != library::LinkageClass::O
                    && n_indices.len() < 60
                    && glycans[idx].0.hex >= 3
                    && glycans[idx].0.hexnac >= 2
                    && glycans[idx].0.neugc == 0
                    && glycans[idx].0.xyl == 0
                {
                    n_indices.push(idx);
                }
                if lc != library::LinkageClass::N
                    && o_indices.len() < 20
                    && glycans[idx].0.hexnac >= 1
                    && glycans[idx].0.hex <= 2
                    && glycans[idx].0.dhex <= 1
                    && glycans[idx].0.neugc == 0
                    && glycans[idx].0.xyl == 0
                {
                    o_indices.push(idx);
                }
            }
            let combine = |a: &GlycanComposition, b: &GlycanComposition| GlycanComposition {
                hex: a.hex.saturating_add(b.hex),
                hexnac: a.hexnac.saturating_add(b.hexnac),
                dhex: a.dhex.saturating_add(b.dhex),
                neuac: a.neuac.saturating_add(b.neuac),
                neugc: a.neugc.saturating_add(b.neugc),
                xyl: a.xyl.saturating_add(b.xyl),
                pho: a.pho.saturating_add(b.pho),
                sulf: a.sulf.saturating_add(b.sulf),
            };
            if params.mode != GlycanMode::OLinked {
                for &ni in &n_indices {
                    for &oi in &o_indices {
                        let c = combine(&glycans[ni].0, &glycans[oi].0);
                        multi_pairs.push(MultiGlycanPair {
                            g1_idx: ni,
                            g2_idx: oi,
                            combined: c,
                            total_mass: glycans[ni].1 + glycans[oi].1,
                            is_n_plus_o: true,
                            label: format!("{}+{}", glycans[ni].2, glycans[oi].2),
                        });
                    }
                }
            }
            if params.mode != GlycanMode::NLinked {
                for a in 0..o_indices.len() {
                    for b in a..o_indices.len() {
                        let (i1, i2) = (o_indices[a], o_indices[b]);
                        let c = combine(&glycans[i1].0, &glycans[i2].0);
                        multi_pairs.push(MultiGlycanPair {
                            g1_idx: i1,
                            g2_idx: i2,
                            combined: c,
                            total_mass: glycans[i1].1 + glycans[i2].1,
                            is_n_plus_o: false,
                            label: format!("{}+{}", glycans[i1].2, glycans[i2].2),
                        });
                    }
                }
            }
            multi_pairs.sort_by(|a, b| a.total_mass.total_cmp(&b.total_mass));
        }

        let y_index = candidates::YComplementaryIndex::build(&glycans);
        Ok(Self {
            params,
            glycans,
            glycan_linkages,
            glycan_entries,
            peptides,
            o_peptides,
            y_index,
            glytoucan_map,
            library_report,
            multi_pairs,
        })
    }

    /// Build a new `RustGlycoSearchEngine` from `GlycanSearchParameters` and `IndexedDatabase`.
    pub fn from_database(
        params: GlycanSearchParameters,
        db: &crate::database::IndexedDatabase,
    ) -> Self {
        Self::try_from_database(params, db).unwrap_or_else(|e| panic!("{e}"))
    }

    fn find_glycosylation_site(seq: &str, mode: GlycanMode) -> usize {
        let bytes = seq.as_bytes();
        if mode != GlycanMode::OLinked && bytes.len() >= 3 {
            for i in 0..(bytes.len() - 2) {
                if bytes[i] == b'N' && bytes[i + 1] != b'P' && (bytes[i + 2] == b'S' || bytes[i + 2] == b'T' || bytes[i + 2] == b'C') {
                    return i;
                }
            }
        }
        for (i, &b) in bytes.iter().enumerate() {
            if b == b'S' || b == b'T' || b == b'N' {
                return i;
            }
        }
        0
    }

    /// Parse a user-provided or embedded glycan library TSV (2-column Byonic/FragPipe or 8-column provenance).
    pub fn parse_glycan_library_tsv(
        tsv: &str,
        mode: GlycanMode,
        include_entrapment: bool,
    ) -> Result<Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)>, String> {
        let (entries, _report) =
            library::parse_library_tsv_with_report(tsv, "tsv", mode, include_entrapment)
                .map_err(|e| e.to_string())?;
        Ok(entries
            .into_iter()
            .map(|e| (e.composition, e.mass, e.verbose, e.glycan_class, e.role))
            .collect())
    }

    /// Generate the target+entrapment glycan composition library sorted by monoisotopic mass, failing loud on unknown presets.
    pub fn generate_glycan_library_strict(
        params: &GlycanSearchParameters,
    ) -> Result<Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)>, String> {
        let (entries, _report) = library::resolve_library(params).map_err(|e| e.to_string())?;
        let mut list: Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)> = entries
            .into_iter()
            .map(|e| (e.composition, e.mass, e.verbose, e.glycan_class, e.role))
            .collect();
        list.sort_by(|a, b| a.1.total_cmp(&b.1));
        list.dedup_by(|a, b| a.2 == b.2 && a.4 == b.4);
        Ok(list)
    }

    /// Generate the target glycan composition library sorted by monoisotopic mass.
    pub fn generate_glycan_library(
        params: &GlycanSearchParameters,
    ) -> Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)> {
        Self::generate_glycan_library_strict(params).unwrap_or_else(|e| panic!("Glycan library error: {}", e))
    }

    #[inline]
    fn max_intensity_in_window(peaks: &[(f64, f64)], target_mz: f64, tol_da: f64) -> f64 {
        let lo = target_mz - tol_da;
        let hi = target_mz + tol_da;
        let idx = peaks.partition_point(|&(mz, _)| mz < lo);
        let mut max_int = 0.0;
        for &(mz, intensity) in &peaks[idx..] {
            if mz > hi {
                break;
            }
            if intensity > max_int {
                max_int = intensity;
            }
        }
        max_int
    }

    /// FR-GS-16: Per-peak m/z-proportional fragment matching: `tol_da = max(0.002, target_mz * frag_ppm * 1e-6)`.
    #[inline]
    pub(crate) fn max_intensity_in_ppm_window(peaks: &[(f64, f64)], target_mz: f64, frag_ppm: f64) -> f64 {
        let tol_da = (target_mz * frag_ppm * 1e-6).max(0.002);
        Self::max_intensity_in_window(peaks, target_mz, tol_da)
    }

    /// Analyzer-aware fragment matching: honors absolute Da tolerance (e.g. ion-trap CID) when configured, else PPM.
    #[inline]
    fn max_intensity_in_frag_tol(
        peaks: &[(f64, f64)],
        target_mz: f64,
        frag_ppm: f64,
        frag_tol_da: Option<f64>,
    ) -> f64 {
        if let Some(da) = frag_tol_da {
            Self::max_intensity_in_window(peaks, target_mz, da)
        } else {
            Self::max_intensity_in_ppm_window(peaks, target_mz, frag_ppm)
        }
    }

    /// Score sequence-discriminating peptide backbone b and y ions (z=1 and z=2 for high-charge precursors) via binary search.
    #[inline]
    /// Enumerate all candidate glycosylation sites `(0-based index, residue char)` on `seq`.
    pub fn find_all_glycosylation_sites(seq: &str, mode: GlycanMode) -> Vec<(usize, char)> {
        localization::find_all_glycosylation_sites(seq, mode)
    }

    /// Compute stereochemical GlcNAc vs GalNAc oxonium ratio (FR-GS-14).
    pub fn compute_oxonium_isomer_ratio(peaks: &[(f64, f64)], frag_ppm: f64) -> (f64, &'static str) {
        localization::compute_oxonium_isomer_ratio(peaks, frag_ppm)
    }

    /// Compute unmodified monoisotopic neutral peptide mass (with static Carbamidomethyl Cys).
    #[inline]
    fn unmodified_peptide_mass(seq: &str) -> f64 {
        18.010564684 + seq.bytes().map(Self::aa_residue_mass).sum::<f64>()
    }

    /// Detect variable Methionine oxidation (+15.994915 Da) from `indexed_pep_mass - unmodified_peptide_mass`
    /// and return per-M mass shift (FR-GS-19).
    #[inline]
    pub(crate) fn ox_met_shift_per_m(seq: &str, indexed_pep_mass: f64) -> f64 {
        if indexed_pep_mass <= 0.0 {
            return 0.0;
        }
        let delta = indexed_pep_mass - Self::unmodified_peptide_mass(seq);
        if delta < 14.0 {
            return 0.0;
        }
        let m_count = seq.bytes().filter(|&b| b == b'M').count();
        if m_count == 0 {
            return 0.0;
        }
        let ox_mass = 15.994915_f64;
        let n_ox = (delta / ox_mass).round() as usize;
        if n_ox >= 1 && (delta - (n_ox as f64) * ox_mass).abs() < 0.05 {
            if n_ox >= m_count {
                ox_mass
            } else if m_count == 1 {
                ox_mass
            } else {
                0.0
            }
        } else {
            0.0
        }
    }

    /// Score peptide backbone `b`/`y` ions, HexNAc-retaining `b+HexNAc`/`y+HexNAc` ions (FR-GS-12),
    /// and (when `include_hex_hexnac` is true for O-linked/Both) Core-1 `b+HexHexNAc`/`y+HexHexNAc` ions (FR-GS-14),
    /// propagating variable M+15.994915 oxidation when present in `indexed_pep_mass` (FR-GS-19).
    /// Returns `(backbone_score, matched_ion_count)`.
    pub(crate) fn score_backbone_by_ions(
        seq: &str,
        peaks: &[(f64, f64)],
        frag_ppm: f64,
        base_intensity: f64,
        charge: u8,
        is_decoy: bool,
        site_index: usize,
        include_hex_hexnac: bool,
        indexed_pep_mass: f64,
    ) -> (f64, usize) {
        scoring::score_backbone_by_ions(
            seq,
            peaks,
            frag_ppm,
            base_intensity,
            charge,
            is_decoy,
            site_index,
            include_hex_hexnac,
            indexed_pep_mass,
        )
    }

    /// Compute site-specific localization with explicit `glycan_count` (di-O pairs only when `>= 2`).
    #[allow(clippy::too_many_arguments)]
    pub fn localize_glycosite_with_count(
        seq: &str,
        mode: GlycanMode,
        active_mode: DissociationMode,
        glycan: &GlycanComposition,
        peaks: &[(f64, f64)],
        frag_ppm: f64,
        base_intensity: f64,
        charge: u8,
        fallback_site: usize,
        glycan_count: u8,
    ) -> (String, f64, String, usize) {
        localization::localize_glycosite_with_count(
            seq,
            mode,
            active_mode,
            glycan,
            peaks,
            frag_ppm,
            base_intensity,
            charge,
            fallback_site,
            glycan_count,
        )
    }

    /// Compute site-specific localization score, posterior probability, and O-Pair-style Level (FR-GS-13).
    /// Returns `(best_site_label, best_prob, level_str, best_site_index)`.
    pub fn localize_glycosite(
        seq: &str,
        mode: GlycanMode,
        active_mode: DissociationMode,
        glycan: &GlycanComposition,
        peaks: &[(f64, f64)],
        frag_ppm: f64,
        base_intensity: f64,
        charge: u8,
        fallback_site: usize,
    ) -> (String, f64, String, usize) {
        localization::localize_glycosite(
            seq,
            mode,
            active_mode,
            glycan,
            peaks,
            frag_ppm,
            base_intensity,
            charge,
            fallback_site,
        )
    }
}

/// Single matched fragment ion entry for `results.sage_glycoproteomics.matched_ions.tsv`.
#[derive(Clone, Debug)]
pub struct MatchedIonRow {
    pub file: String,
    pub scan: String,
    pub peptide: String,
    pub glycan_composition: String,
    pub ion_series: &'static str,
    pub ion_label: String,
    pub charge: u8,
    pub theoretical_mz: f64,
    pub observed_mz: f64,
    pub ppm_error: f64,
    pub intensity: f64,
    pub relative_intensity: f64,
}

impl RustGlycoSearchEngine {
    /// Extract all matched oxonium, Y-core, peptide b/y (+HexNAc), and c/z (+glycan) ions for a passing PSM.
    pub fn extract_matched_ions_for_psm(
        &self,
        spec: &crate::spectrum::ProcessedSpectrum,
        psm: &GlycanPSMRecord,
    ) -> Vec<MatchedIonRow> {
        let mut rows = Vec::new();
        if spec.level != 2 || spec.masses.is_empty() {
            return rows;
        }
        let mut peaks: Vec<(f64, f64)> = Vec::with_capacity(spec.masses.len());
        let mut base_intensity = 0.0_f64;
        for i in 0..spec.masses.len() {
            let inten = spec.intensities[i] as f64;
            if inten > base_intensity {
                base_intensity = inten;
            }
            peaks.push((spec.peak_mz(i) as f64, inten));
        }
        if base_intensity <= 0.0 {
            return rows;
        }
        peaks.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

        let frag_ppm = self.params.fragment_tol_ppm;
        let frag_tol_da = self.params.fragment_tol_da;

        let find_best_peak = |theo_mz: f64| -> Option<(f64, f64)> {
            let tol = frag_tol_da.unwrap_or_else(|| theo_mz * frag_ppm * 1e-6).max(0.005);
            let idx = peaks.partition_point(|p| p.0 < theo_mz - tol);
            let mut best: Option<(f64, f64)> = None;
            for &(mz, inten) in &peaks[idx..] {
                if mz > theo_mz + tol {
                    break;
                }
                if best.map_or(true, |b| inten > b.1) {
                    best = Some((mz, inten));
                }
            }
            best
        };

        // 1. 18-plex diagnostic oxonium ions
        for &ox_mz in &DIAGNOSTIC_OXONIUM_IONS_18PLEX {
            if let Some((obs_mz, inten)) = find_best_peak(ox_mz) {
                let ppm_err = ((obs_mz - ox_mz) / ox_mz) * 1e6;
                rows.push(MatchedIonRow {
                    file: psm.file.clone(),
                    scan: psm.scan.clone(),
                    peptide: psm.peptide.clone(),
                    glycan_composition: psm.glycan_composition.clone(),
                    ion_series: "oxonium",
                    ion_label: format!("ox_{:.4}", ox_mz),
                    charge: 1,
                    theoretical_mz: ox_mz,
                    observed_mz: obs_mz,
                    ppm_error: ppm_err,
                    intensity: inten,
                    relative_intensity: inten / base_intensity,
                });
            }
        }

        // 2. Glycan Y-ions
        if let Some((glycan, _, _, _, _)) = self
            .glycans
            .iter()
            .find(|g| g.2 == psm.glycan_composition)
        {
            for frag in glycan.theoretical_y_ions(psm.pep_mass, psm.charge) {
                if let Some((obs_mz, inten)) = find_best_peak(frag.mz) {
                    let ppm_err = ((obs_mz - frag.mz) / frag.mz) * 1e6;
                    let lbl = match frag.kind {
                        GlycopeptideFragmentKind::Y0 => "Y0",
                        GlycopeptideFragmentKind::Y1 => "Y1",
                        GlycopeptideFragmentKind::Y1Fuc => "Y1+Fuc",
                        GlycopeptideFragmentKind::Y2 => "Y2",
                        GlycopeptideFragmentKind::Y3 => "Y3",
                        GlycopeptideFragmentKind::YCore => "Ycore",
                        GlycopeptideFragmentKind::YCoreFuc => "Ycore+Fuc",
                        _ => "Y",
                    };
                    rows.push(MatchedIonRow {
                        file: psm.file.clone(),
                        scan: psm.scan.clone(),
                        peptide: psm.peptide.clone(),
                        glycan_composition: psm.glycan_composition.clone(),
                        ion_series: "Y",
                        ion_label: format!("{}^{}", lbl, frag.charge),
                        charge: frag.charge,
                        theoretical_mz: frag.mz,
                        observed_mz: obs_mz,
                        ppm_error: ppm_err,
                        intensity: inten,
                        relative_intensity: inten / base_intensity,
                    });
                }
            }
        }

        // 3. Peptide b/y backbone ions (1+ and 2+)
        let bytes = psm.peptide.as_bytes();
        let n = bytes.len();
        let proton = 1.00727646677;
        let h2o = 18.010564684;
        let mut prefix = 0.0;
        for (i, &aa) in bytes[..n.saturating_sub(1)].iter().enumerate() {
            prefix += Self::aa_residue_mass(aa);
            for z in 1u8..=psm.charge.min(2) {
                let b_mz = (prefix + (z as f64) * proton) / (z as f64);
                if let Some((obs_mz, inten)) = find_best_peak(b_mz) {
                    rows.push(MatchedIonRow {
                        file: psm.file.clone(),
                        scan: psm.scan.clone(),
                        peptide: psm.peptide.clone(),
                        glycan_composition: psm.glycan_composition.clone(),
                        ion_series: "b",
                        ion_label: format!("b{}^{}", i + 1, z),
                        charge: z,
                        theoretical_mz: b_mz,
                        observed_mz: obs_mz,
                        ppm_error: ((obs_mz - b_mz) / b_mz) * 1e6,
                        intensity: inten,
                        relative_intensity: inten / base_intensity,
                    });
                }
            }
        }
        let mut suffix = h2o;
        for (rev_i, &aa) in bytes[1..].iter().rev().enumerate() {
            suffix += Self::aa_residue_mass(aa);
            for z in 1u8..=psm.charge.min(2) {
                let y_mz = (suffix + (z as f64) * proton) / (z as f64);
                if let Some((obs_mz, inten)) = find_best_peak(y_mz) {
                    rows.push(MatchedIonRow {
                        file: psm.file.clone(),
                        scan: psm.scan.clone(),
                        peptide: psm.peptide.clone(),
                        glycan_composition: psm.glycan_composition.clone(),
                        ion_series: "y",
                        ion_label: format!("y{}^{}", rev_i + 1, z),
                        charge: z,
                        theoretical_mz: y_mz,
                        observed_mz: obs_mz,
                        ppm_error: ((obs_mz - y_mz) / y_mz) * 1e6,
                        intensity: inten,
                        relative_intensity: inten / base_intensity,
                    });
                }
            }
        }

        // 4. Radical c / z_dot backbone ions (incl. intact-glycan c+G / z+G) for ETD/EThcD/ETciD/ai-ETD
        if matches!(
            psm.dissociation_mode.as_str(),
            "etd" | "ethcd" | "etcid" | "ai_etd"
        ) {
            let nh3_mass = 17.02654910;
            let z_dot_offset = 1.99184055; // H2O - NH2 radical offset for z_dot
            let glycan_mass_opt = GlycanComposition::parse_shorthand(&psm.glycan_composition)
                .map(|g| g.monoisotopic_mass());
            let site_idx_opt = psm
                .glycosite_pos
                .get(1..)
                .and_then(|s| s.parse::<usize>().ok())
                .map(|p| p.saturating_sub(1));

            let mut c_prefix = 0.0;
            for (i, &aa) in bytes[..n.saturating_sub(1)].iter().enumerate() {
                c_prefix += Self::aa_residue_mass(aa);
                let has_glycan = site_idx_opt.map_or(false, |si| i >= si);
                let (c_neutral, suffix_lbl) = if has_glycan {
                    match glycan_mass_opt {
                        Some(gm) => (c_prefix + nh3_mass + gm, "+G"),
                        None => continue,
                    }
                } else {
                    (c_prefix + nh3_mass, "")
                };
                let max_z = if has_glycan { psm.charge.min(3) } else { psm.charge.min(2) };
                for z in 1u8..=max_z {
                    let c_mz = (c_neutral + (z as f64) * proton) / (z as f64);
                    if let Some((obs_mz, inten)) = find_best_peak(c_mz) {
                        rows.push(MatchedIonRow {
                            file: psm.file.clone(),
                            scan: psm.scan.clone(),
                            peptide: psm.peptide.clone(),
                            glycan_composition: psm.glycan_composition.clone(),
                            ion_series: "c",
                            ion_label: format!("c{}{}^{}", i + 1, suffix_lbl, z),
                            charge: z,
                            theoretical_mz: c_mz,
                            observed_mz: obs_mz,
                            ppm_error: ((obs_mz - c_mz) / c_mz) * 1e6,
                            intensity: inten,
                            relative_intensity: inten / base_intensity,
                        });
                    }
                }
            }

            let mut z_suffix = 0.0;
            for (rev_i, &aa) in bytes[1..].iter().rev().enumerate() {
                let orig_idx = n - 1 - rev_i;
                z_suffix += Self::aa_residue_mass(aa);
                let has_glycan = site_idx_opt.map_or(false, |si| orig_idx <= si);
                let (z_neutral, suffix_lbl) = if has_glycan {
                    match glycan_mass_opt {
                        Some(gm) => (z_suffix + z_dot_offset + gm, "+G"),
                        None => continue,
                    }
                } else {
                    (z_suffix + z_dot_offset, "")
                };
                let max_z = if has_glycan { psm.charge.min(3) } else { psm.charge.min(2) };
                for z in 1u8..=max_z {
                    let z_mz = (z_neutral + (z as f64) * proton) / (z as f64);
                    if let Some((obs_mz, inten)) = find_best_peak(z_mz) {
                        rows.push(MatchedIonRow {
                            file: psm.file.clone(),
                            scan: psm.scan.clone(),
                            peptide: psm.peptide.clone(),
                            glycan_composition: psm.glycan_composition.clone(),
                            ion_series: "z",
                            ion_label: format!("z{}{}^{}", rev_i + 1, suffix_lbl, z),
                            charge: z,
                            theoretical_mz: z_mz,
                            observed_mz: obs_mz,
                            ppm_error: ((obs_mz - z_mz) / z_mz) * 1e6,
                            intensity: inten,
                            relative_intensity: inten / base_intensity,
                        });
                    }
                }
            }
        }

        rows
    }
}

impl RustGlycoSearchEngine {
    #[inline]
    pub(crate) fn aa_residue_mass(aa: u8) -> f64 {
        match aa {
            b'A' => 71.037114,
            b'R' => 156.101111,
            b'N' => 114.042927,
            b'D' => 115.026943,
            b'C' => 160.030649, // Carbamidomethyl Cys
            b'E' => 129.042593,
            b'Q' => 128.058578,
            b'G' => 57.021464,
            b'H' => 137.058912,
            b'I' | b'L' => 113.084064,
            b'K' => 128.094963,
            b'M' => 131.040485,
            b'F' => 147.068414,
            b'P' => 97.052764,
            b'S' => 87.032028,
            b'T' => 101.047679,
            b'W' => 186.079313,
            b'Y' => 163.063329,
            b'V' => 99.068414,
            _ => 110.0,
        }
    }

    /// Search a single `ProcessedSpectrum` in native Rust (without MS1 envelope data).
    /// Returns a [`unassigned::SpectrumOutcome`] with named gate status (`evidence: None` when list off).
    pub fn search_spectrum(
        &self,
        spec: &crate::spectrum::ProcessedSpectrum,
        filename: &str,
    ) -> unassigned::SpectrumOutcome {
        self.search_spectrum_with_ms1(spec, filename, None)
    }

    /// Search a single `ProcessedSpectrum` with optional MS1 precursor isotope envelope `[M..M+4]`.
    pub fn search_spectrum_with_ms1(
        &self,
        spec: &crate::spectrum::ProcessedSpectrum,
        filename: &str,
        ms1_env_opt: Option<[f64; 5]>,
    ) -> unassigned::SpectrumOutcome {
        let collect = self.params.unassigned_spectra;
        if spec.level != 2 {
            let gate = unassigned::EarlyGateOutcome::NotMs2;
            return if collect {
                unassigned::SpectrumOutcome::rejected_with_evidence(
                    false,
                    gate,
                    unassigned::UnassignedEvidence::from_early_gate(gate),
                )
            } else {
                unassigned::SpectrumOutcome::rejected(false, gate)
            };
        }
        if spec.masses.len() < 8 {
            let gate = unassigned::EarlyGateOutcome::TooFewPeaks;
            return if collect {
                unassigned::SpectrumOutcome::rejected_with_evidence(
                    false,
                    gate,
                    unassigned::UnassignedEvidence::from_early_gate(gate),
                )
            } else {
                unassigned::SpectrumOutcome::rejected(false, gate)
            };
        }
        let precursor = match spec.precursors.first() {
            Some(p) if p.mz > 100.0 => p,
            _ => {
                let gate = unassigned::EarlyGateOutcome::MissingPrecursor;
                return if collect {
                    unassigned::SpectrumOutcome::rejected_with_evidence(
                        false,
                        gate,
                        unassigned::UnassignedEvidence::from_early_gate(gate),
                    )
                } else {
                    unassigned::SpectrumOutcome::rejected(false, gate)
                };
            }
        };

        let mut peaks = Vec::with_capacity(spec.masses.len());
        let mut base_intensity = 0.0_f64;
        for i in 0..spec.masses.len() {
            let mz = spec.peak_mz(i) as f64;
            let inten = spec.intensities[i] as f64;
            if inten > base_intensity {
                base_intensity = inten;
            }
            peaks.push((mz, inten));
        }
        if base_intensity <= 0.0 {
            let gate = unassigned::EarlyGateOutcome::ZeroBaseIntensity;
            return if collect {
                unassigned::SpectrumOutcome::rejected_with_evidence(
                    false,
                    gate,
                    unassigned::UnassignedEvidence::from_early_gate(gate),
                )
            } else {
                unassigned::SpectrumOutcome::rejected(false, gate)
            };
        }
        peaks.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

        let inv_k0_opt = precursor.inverse_ion_mobility.map(|v| v as f64);
        let frag_tol_da_opt = self.params.fragment_tol_da;
        let init_frag_tol = frag_tol_da_opt
            .unwrap_or_else(|| (1000.0 * self.params.fragment_tol_ppm * 1e-6).max(0.005));
        let active_mode = resolve_dissociation_mode(
            self.params.fragmentation_mode,
            &peaks,
            base_intensity,
            init_frag_tol,
            inv_k0_opt.is_some(),
        );
        // FR-GS-22: timsTOF-PASEF 4D Calibration (auto-floor 15 ppm prec / 25 ppm frag / 0.4% oxonium)
        let is_timstof = active_mode == DissociationMode::TimsTofPasef;
        let z_pre = precursor.charge.unwrap_or(2).max(1);
        let neutral_mass_pre = ((precursor.mz as f64) - 1.00727646677) * (z_pre as f64);
        // Build top-N-per-100-Da windowed peak slice for Orbitrap HCD/sceHCD/EThcD b/y scoring
        let top_n_bin = match active_mode {
            DissociationMode::Ethcd => 18,
            _ => 10,
        };
        let use_windowed_peaks = matches!(
            active_mode,
            DissociationMode::Hcd | DissociationMode::SceHcd | DissociationMode::Ethcd
        );
        let backbone_peaks: Vec<(f64, f64)> = if use_windowed_peaks {
            let mut bins: std::collections::BTreeMap<i64, Vec<(f64, f64)>> = std::collections::BTreeMap::new();
            for &(mz, inten) in &peaks {
                let bin = (mz / 100.0).floor() as i64;
                bins.entry(bin).or_default().push((mz, inten));
            }
            let mut kept = Vec::with_capacity(peaks.len().min(256));
            for (_b, mut list) in bins {
                list.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.total_cmp(&b.0)));
                for (rank, &(mz, inten)) in list.iter().enumerate() {
                    if rank < top_n_bin || inten >= 0.05 * base_intensity {
                        kept.push((mz, inten));
                    }
                }
            }
            kept.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            if kept.is_empty() { peaks.clone() } else { kept }
        } else {
            peaks.clone()
        };
        // In ETD/EThcD/ETciD/AI-ETD, exclude unfragmented & charge-reduced precursors from c/z base_intensity
        let etd_base_intensity = if matches!(
            active_mode,
            DissociationMode::Etd
                | DissociationMode::Ethcd
                | DissociationMode::Etcid
                | DissociationMode::AiEtd
        ) {
            let mut max_frag = 0.0_f64;
            for &(mz, inten) in &peaks {
                let near_reduced = (1..=z_pre).any(|k| {
                    let red_mz = (neutral_mass_pre + (k as f64) * 1.00727646677) / (k as f64);
                    (mz - red_mz).abs() <= 3.5
                });
                if !near_reduced && inten > max_frag {
                    max_frag = inten;
                }
            }
            max_frag.max(base_intensity * 0.05)
        } else {
            base_intensity
        };
        let frag_ppm = if is_timstof {
            self.params.fragment_tol_ppm.max(25.0)
        } else {
            self.params.fragment_tol_ppm
        };
        let prec_ppm = if is_timstof {
            self.params.precursor_tol_ppm.max(15.0)
        } else {
            self.params.precursor_tol_ppm
        };
        let frag_tol = frag_tol_da_opt.unwrap_or_else(|| (1000.0 * frag_ppm * 1e-6).max(0.005));
        let backbone_frag_ppm = if let Some(da) = frag_tol_da_opt {
            if active_mode == DissociationMode::Cid {
                (da / 1000.0 * 1e6).max(frag_ppm)
            } else {
                (da.min(0.25) / 800.0 * 1e6).max(frag_ppm)
            }
        } else {
            frag_ppm
        };
        let min_ox_rel = self.params.min_oxonium_intensity;

        // 1. 18-plex oxonium ion triage via analyzer-aware tolerance (FR-GS-16 / R6 / Workstream D)
        let mut ox_count = 0usize;
        let mut ox_quiet_count = 0usize;
        let mut ox_int_sum = 0.0_f64;
        let total_tic: f64 = peaks.iter().map(|p| p.1).sum::<f64>().max(1e-12);
        let quiet_ox_rel = (min_ox_rel * 0.25).max(0.002);
        for &ox in &DIAGNOSTIC_OXONIUM_IONS_18PLEX {
            let inten = Self::max_intensity_in_frag_tol(&peaks, ox, frag_ppm, frag_tol_da_opt);
            let rel = inten / base_intensity;
            if rel >= min_ox_rel {
                ox_count += 1;
            }
            if rel >= quiet_ox_rel {
                ox_quiet_count += 1;
                ox_int_sum += inten;
            }
        }
        let ox_int_frac = ox_int_sum / total_tic;
        let ox512_int = Self::max_intensity_in_frag_tol(
            &peaks,
            OXONIUM_ANTENNA_LEWIS,
            frag_ppm,
            frag_tol_da_opt,
        );
        // Composition-conditional sialic acid oxoniums (NeuAc 292/274 vs NeuGc 308/290)
        let neuac_ox_rel = (Self::max_intensity_in_frag_tol(&peaks, 292.1027, frag_ppm, frag_tol_da_opt)
            + Self::max_intensity_in_frag_tol(&peaks, 274.0921, frag_ppm, frag_tol_da_opt))
            / base_intensity;
        let neugc_ox_rel = (Self::max_intensity_in_frag_tol(&peaks, 308.0976, frag_ppm, frag_tol_da_opt)
            + Self::max_intensity_in_frag_tol(&peaks, 290.0870, frag_ppm, frag_tol_da_opt))
            / base_intensity;

        let is_oxonium_positive = match active_mode {
            DissociationMode::Etd
            | DissociationMode::AiEtd
            | DissociationMode::Etcid
            | DissociationMode::Cid => true,
            DissociationMode::Ethcd => ox_quiet_count >= 1 || ox_int_frac >= 0.004,
            DissociationMode::Hcd => ox_count >= 1 || ox_quiet_count >= 2 || ox_int_frac >= 0.005,
            DissociationMode::TimsTofPasef => ox_count >= 1,
            _ => ox_count >= 2,
        };
        let ion_trap_cutoff =
            active_mode == DissociationMode::Cid && frag_tol_da_opt.is_some_and(|d| d >= 0.15);
        if self.params.oxonium_triage && !is_oxonium_positive {
            let gate = unassigned::EarlyGateOutcome::OxoniumTriageFailed;
            return if collect {
                unassigned::SpectrumOutcome::rejected_with_evidence(
                    false,
                    gate,
                    unassigned::evidence_from_triage_fail(
                        active_mode,
                        ion_trap_cutoff,
                        ox_count,
                        ox_quiet_count,
                    ),
                )
            } else {
                unassigned::SpectrumOutcome::rejected(false, gate)
            };
        }

        // Wide-tolerance CID grass suppression: keep top-6 peaks per 100 m/z bin so ±0.5 Da windows
        // do not saturate decoy/target scores on low-intensity baseline noise.
        if frag_tol_da_opt.is_some_and(|d| d >= 0.15) && peaks.len() > 48 {
            let mut binned: Vec<Vec<(f64, f64)>> = Vec::new();
            for &(mz, inten) in &peaks {
                let bin = (mz / 100.0).floor().max(0.0) as usize;
                if bin >= binned.len() {
                    binned.resize_with(bin + 1, Vec::new);
                }
                binned[bin].push((mz, inten));
            }
            let mut filtered = Vec::with_capacity(peaks.len().min(binned.len() * 6));
            for mut b in binned {
                if b.len() > 6 {
                    b.sort_unstable_by(|a, c| c.1.total_cmp(&a.1));
                    b.truncate(6);
                }
                filtered.extend(b);
            }
            filtered.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            peaks = filtered;
        }
        let ox_diag_mode = !matches!(
            active_mode,
            DissociationMode::Cid | DissociationMode::Etd | DissociationMode::Etcid
        );
        let (ox_iso_ratio_spec, ox_iso_lbl_spec) = Self::compute_oxonium_isomer_ratio(&peaks, frag_ppm);
        // In standalone o_linked mode on oxonium-diagnostic spectra, skip strongly GlcNAc-dominant
        // (N-linked) spectra so unclaimed N-glycopeptides do not flood the S/T target/decoy pool.
        if self.params.mode == GlycanMode::OLinked && ox_diag_mode && ox_iso_ratio_spec >= 3.0 {
            let gate = unassigned::EarlyGateOutcome::OLinkedGlcNacDominantSkip;
            return if collect {
                unassigned::SpectrumOutcome::rejected_with_evidence(
                    false,
                    gate,
                    unassigned::evidence_from_glcnac_skip(active_mode, ox_count),
                )
            } else {
                unassigned::SpectrumOutcome::rejected(false, gate)
            };
        }
        let mut trace = collect.then(|| {
            let mut tr =
                unassigned::SearchTrace::new(active_mode, ion_trap_cutoff, ox_count, ox_quiet_count);
            if self.params.unassigned_decoy_control {
                let null_hits = unassigned::count_shifted_oxonium_null(
                    &peaks,
                    base_intensity,
                    frag_ppm,
                    frag_tol_da_opt,
                    min_ox_rel,
                );
                tr.set_shifted_oxonium_positive(null_hits >= 2);
            }
            tr
        });

        // Candidate charges: if precursor charge is annotated and >= 2, use it; otherwise test z=2,3,4
        let candidate_charges: &[u8] = match precursor.charge {
            Some(2) => &[2],
            Some(3) => &[3],
            Some(4) => &[4],
            Some(5) => &[5],
            Some(6) => &[6],
            _ => &[2, 3, 4],
        };

        let prec_mz = precursor.mz as f64;
        let c13_delta = 1.003355;

        let mut best_psm: Option<GlycanPSMRecord> = None;
        let mut best_raw_score: f64 = 0.0;
        let mut second_best_score: f64 = 0.0;

        // Deterministic per-scan FNV-1a hash for Zeng et al. (2016) decoy glycan Y-ladder shift +[5.5, 30.0) Da
        // Starts at 5.5 Da to avoid colliding with 1xC13..5xC13 isotope ladders (2xC13 = 2.00671 Da).
        let mut scan_hash: u64 = 0xcbf29ce484222325;
        for b in spec.id.bytes() {
            scan_hash ^= b as u64;
            scan_hash = scan_hash.wrapping_mul(0x100000001b3);
        }
        let mut decoy_shift_da = 5.5 + ((scan_hash % 24500) as f64) / 1000.0;
        // Avoid accidental isobaric overlap (±0.05 Da) with common mod/adduct deltas
        const AVOID_DELTAS: [f64; 6] = [14.01565, 15.99491, 17.02655, 18.01056, 21.98194, 27.99491];
        for &d in &AVOID_DELTAS {
            if (decoy_shift_da - d).abs() < 0.05 {
                decoy_shift_da += 0.137;
            }
        }

        for &charge in candidate_charges {
            let neutral_mass = (prec_mz - crate::mass::PROTON as f64) * (charge as f64);
            if neutral_mass < 900.0 || neutral_mass > 7500.0 {
                continue;
            }
            let prec_tol_da = self
                .params
                .precursor_tol_da
                .unwrap_or_else(|| (neutral_mass * prec_ppm * 1e-6).max(0.005));
            let screen_tol = prec_tol_da + frag_tol;

            let y_charges: &[u8] = if charge >= 3 { &[1, 2, 3] } else { &[1, 2] };
            // Restrict monoisotope offsets to >= 0 across all regimes: allowing iso_rung = -1
            // caused systematic Fuc(2) (+1.0204 Da) <-> NeuAc(1) swaps in EThcD (93/168 PSMs in HGI_B).
            let eff_lo: i8 = 0;
            let eff_hi: i8 = if neutral_mass >= 2800.0 { 3 } else { 2 };
            let iso_pairs: Vec<(i8, f64)> = (eff_lo..=eff_hi)
                .map(|k| (k, (k as f64) * c13_delta))
                .collect();
            let y_votes = self.y_index.vote_spectrum(
                neutral_mass,
                &peaks,
                base_intensity,
                charge,
                screen_tol,
            );
            let y_vote_min: u16 = 1;
            let use_y_prefilter = !matches!(
                active_mode,
                DissociationMode::Cid
                    | DissociationMode::Etd
                    | DissociationMode::AiEtd
                    | DissociationMode::Ethcd
                    | DissociationMode::Etcid
            ) && y_votes.iter().any(|v| v.votes >= y_vote_min);

            for (glycan_idx, (glycan, glycan_mass, glycan_str, glycan_class, glycan_role)) in
                self.glycans.iter().enumerate()
            {
                let glycan_lc = self
                    .glycan_linkages
                    .get(glycan_idx)
                    .copied()
                    .unwrap_or(library::LinkageClass::Both);
                let o_bleed = composition::is_n_core_bleed_for_o_linked(glycan);
                if self.params.mode == GlycanMode::OLinked && o_bleed {
                    continue;
                }
                if (self.params.mode == GlycanMode::NLinked
                    || (self.params.mode == GlycanMode::Both
                        && glycan_lc == library::LinkageClass::N))
                    && !self.params.allow_truncated_n_core
                    && (glycan.hex < 1 || glycan.hexnac < 2)
                {
                    continue;
                }
                if use_y_prefilter && y_votes[glycan_idx].votes < y_vote_min {
                    continue;
                }
                if !self.params.allow_neugc && glycan.neugc > 0 {
                    continue;
                }
                // Diagnostic oxonium gate for NeuGc (308.098 / 290.087) in HCD/sceHCD/EThcD/timsTOF
                if ox_diag_mode && glycan.neugc > 0 && neugc_ox_rel < 0.005 {
                    continue;
                }
                let sialic_losses: &[u8] = if !self.params.allow_sialic_loss {
                    &[0]
                } else if glycan.neuac >= 2 && neuac_ox_rel >= 0.005 {
                    &[0, 1, 2]
                } else if glycan.neuac >= 1 && neuac_ox_rel >= 0.005 {
                    &[0, 1]
                } else {
                    &[0]
                };

                for &sialic_loss in sialic_losses {
                    let effective_glycan_mass = *glycan_mass - (sialic_loss as f64) * NEUAC_MASS;
                    let target_pep_mass = neutral_mass - effective_glycan_mass;
                    if target_pep_mass < 500.0 || target_pep_mass > 5000.0 {
                        continue;
                    }

                // Fast triangle-inequality Y-ion screen before peptide lookup (bypassed for ETD/AI-ETD/EThcD/ETciD or when require_core_fragments=false)
                let mut has_core_signal = !self.params.require_core_fragments
                    || matches!(
                        active_mode,
                        DissociationMode::Etd
                            | DissociationMode::AiEtd
                            | DissociationMode::Ethcd
                            | DissociationMode::Etcid
                    );
                if !has_core_signal {
                    for &(_iso_rung, iso_shift) in &iso_pairs {
                        let est_pep = target_pep_mass - iso_shift;
                        for &yc in y_charges {
                            let y0_mz = (est_pep + (yc as f64) * 1.00727647) / (yc as f64);
                            if Self::max_intensity_in_window(&peaks, y0_mz, screen_tol) > 0.0 {
                                has_core_signal = true;
                                break;
                            }
                            let y1_mz = (est_pep + HEXNAC_MASS + (yc as f64) * 1.00727647) / (yc as f64);
                            if Self::max_intensity_in_window(&peaks, y1_mz, screen_tol) > 0.0 {
                                has_core_signal = true;
                                break;
                            }
                            let y1f_mz = (est_pep + HEXNAC_MASS + DHEX_MASS + (yc as f64) * 1.00727647) / (yc as f64);
                            if Self::max_intensity_in_window(&peaks, y1f_mz, screen_tol) > 0.0 {
                                has_core_signal = true;
                                break;
                            }
                            let ycore_mz = (est_pep + 2.0 * HEXNAC_MASS + (yc as f64) * 1.00727647) / (yc as f64);
                            if Self::max_intensity_in_window(&peaks, ycore_mz, screen_tol) > 0.0 {
                                has_core_signal = true;
                                break;
                            }
                        }
                        if has_core_signal {
                            break;
                        }
                    }
                }

                // In CID mode, neutral losses from precursor (-Hex or -NeuAc) can dominate over low-m/z Y0/Y1
                if !has_core_signal && active_mode == DissociationMode::Cid {
                    let nl1_mz = (neutral_mass - HEX_MASS + (charge as f64) * 1.00727647) / (charge as f64);
                    let nl_neuac_mz = (neutral_mass - NEUAC_MASS + (charge as f64) * 1.00727647) / (charge as f64);
                    if Self::max_intensity_in_window(&peaks, nl1_mz, screen_tol) > 0.0
                        || Self::max_intensity_in_window(&peaks, nl_neuac_mz, screen_tol) > 0.0
                    {
                        has_core_signal = true;
                    }
                }

                if !has_core_signal {
                    continue;
                }
                if let Some(ref mut tr) = trace {
                    tr.observe_core_signal();
                }

                let o_pool: &[IndexedGlycoPeptide] = if o_bleed { &[] } else { &self.o_peptides };
                let pool_pairs: [(library::LinkageClass, &[IndexedGlycoPeptide]); 2] =
                    if self.params.mode == GlycanMode::Both {
                        match glycan_lc {
                            library::LinkageClass::N => {
                                [(library::LinkageClass::N, &self.peptides), (library::LinkageClass::O, &[])]
                            }
                            library::LinkageClass::O => {
                                [(library::LinkageClass::N, &[]), (library::LinkageClass::O, o_pool)]
                            }
                            library::LinkageClass::Both => {
                                [(library::LinkageClass::N, &self.peptides), (library::LinkageClass::O, o_pool)]
                            }
                        }
                    } else if self.params.mode == GlycanMode::OLinked {
                        [(library::LinkageClass::O, &self.peptides), (library::LinkageClass::N, &[])]
                    } else {
                        [(library::LinkageClass::N, &self.peptides), (library::LinkageClass::O, &[])]
                    };

                // Search monoisotopic (0) and multi-isotopologue (-1, +1, +2, +3 C13) offsets
                for &(iso_rung, iso_shift) in &iso_pairs {
                    let center_mass = target_pep_mass - iso_shift;
                    for (pool_tag, pool) in pool_pairs {
                        if pool.is_empty() {
                            continue;
                        }
                        let lo_idx = pool.partition_point(|p| p.mass < center_mass - prec_tol_da);

                        for pep in &pool[lo_idx..] {
                            if pep.mass > center_mass + prec_tol_da {
                                break;
                            }

                        // Score Y-ion ladder + dissociation-specific ions via fast binary search
                        let mut frag_score = 0.0;
                        let mut y1_int = 0.0_f32;
                        let mut y1_fuc_int = 0.0_f32;
                        let mut matched_y = 0usize;
                        let mut has_y0 = false;
                        let mut has_y1_or_y1fuc = false;

                        let y_base_mass = pep.mass;
                        glycan.for_each_theoretical_y_ion(y_base_mass, charge, |frag| {
                            let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                            if inten > 0.0 {
                                matched_y += 1;
                                let w = match frag.kind {
                                    GlycopeptideFragmentKind::Y0 | GlycopeptideFragmentKind::Y1 => 18.0,
                                    GlycopeptideFragmentKind::Y1Fuc | GlycopeptideFragmentKind::Y2 => {
                                        if active_mode == DissociationMode::SceHcd
                                            || active_mode == DissociationMode::TimsTofPasef
                                        {
                                            15.0
                                        } else {
                                            11.0
                                        }
                                    }
                                    GlycopeptideFragmentKind::YCore | GlycopeptideFragmentKind::YCoreFuc => 14.0,
                                    _ => 10.0,
                                };
                                frag_score += w * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                                match frag.kind {
                                    GlycopeptideFragmentKind::Y0 => has_y0 = true,
                                    GlycopeptideFragmentKind::Y1 => {
                                        has_y1_or_y1fuc = true;
                                        y1_int = y1_int.max(inten as f32);
                                    }
                                    GlycopeptideFragmentKind::Y1Fuc => {
                                        has_y1_or_y1fuc = true;
                                        y1_fuc_int = y1_fuc_int.max(inten as f32);
                                    }
                                    _ => {}
                                }
                            }
                        });
                        if has_y0 && has_y1_or_y1fuc && matched_y >= 2 {
                            frag_score += 25.0;
                        }

                        let mut cz_matched = 0usize;
                        let mut cz_score = 0.0_f64;
                        let mut cz_glyco_score = 0.0_f64;
                        let mut nl_matched_cid = 0usize;
                        if active_mode == DissociationMode::Cid {
                            let yv_cnt = y_votes.get(glycan_idx).map(|v| v.votes).unwrap_or(0) as f64;
                            if yv_cnt > 0.0 {
                                frag_score += 15.0 * yv_cnt;
                            }
                            glycan.for_each_theoretical_neutral_loss_ion(
                                pep.mass + *glycan_mass,
                                charge,
                                |frag| {
                                    let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                                    if inten > 0.0 {
                                        nl_matched_cid += 1;
                                        frag_score += 6.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                                    }
                                },
                            );
                        } else if matches!(
                            active_mode,
                            DissociationMode::Ethcd
                                | DissociationMode::Etcid
                                | DissociationMode::Etd
                                | DissociationMode::AiEtd
                        ) {
                            let cz_frags = glycan.theoretical_cz_glyco_ions(&pep.sequence, pep.site_index);
                            for frag in &cz_frags {
                                let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                                if inten > 0.0 {
                                    matched_y += 1;
                                    cz_matched += 1;
                                    // FR-GS-32: Boost c/z and c/z+HexNAc backbone weights under EThcD/ETciD/ETD/AI-ETD
                                    let inc = 18.0 * (1.0 + (inten / etd_base_intensity * 100.0).ln_1p());
                                    frag_score += inc;
                                    cz_score += inc;
                                    if matches!(
                                        frag.kind,
                                        GlycopeptideFragmentKind::RadicalCWithGlycan
                                            | GlycopeptideFragmentKind::RadicalZWithGlycan
                                    ) {
                                        cz_glyco_score += inc;
                                    }
                                }
                            }
                            if active_mode == DissociationMode::Etcid {
                                glycan.for_each_theoretical_neutral_loss_ion(
                                    pep.mass + *glycan_mass,
                                    charge,
                                    |frag| {
                                        let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                                        if inten > 0.0 {
                                            frag_score += 6.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                                        }
                                    },
                                );
                            }
                            if active_mode == DissociationMode::AiEtd {
                                frag_score *= 1.12;
                                cz_score *= 1.12;
                            }
                        }
                        // Composition-conditional oxonium scoring (NeuAc 292/274 vs NeuGc 308/290 & 512 Lewis fucose)
                        let mut oxonium_comp_adj = 0.0_f64;
                        if glycan.neugc > 0 {
                            if neugc_ox_rel >= 0.01 {
                                oxonium_comp_adj += 12.0 * (1.0 + (neugc_ox_rel * 100.0).ln_1p());
                            } else if ox_diag_mode {
                                oxonium_comp_adj -= 20.0 * (glycan.neugc as f64);
                                if neuac_ox_rel >= 0.01 {
                                    oxonium_comp_adj -= 15.0;
                                }
                            }
                        }
                        if glycan.neuac > 0 {
                            if neuac_ox_rel >= 0.01 {
                                oxonium_comp_adj += 10.0 * (1.0 + (neuac_ox_rel * 100.0).ln_1p());
                            } else if neugc_ox_rel >= 0.01 && ox_diag_mode {
                                oxonium_comp_adj -= 20.0 * (glycan.neuac as f64);
                            }
                        }
                        if glycan.dhex > 0 && ox512_int > 0.0 {
                            oxonium_comp_adj += 6.0 * (1.0 + (ox512_int / base_intensity * 100.0).ln_1p());
                        }
                        if is_timstof && self.params.mode != GlycanMode::NLinked && matched_y >= 1 {
                            let ox204_rel = Self::max_intensity_in_frag_tol(&peaks, OXONIUM_HEXNAC, frag_ppm, frag_tol_da_opt) / base_intensity;
                            let ox366_rel = Self::max_intensity_in_frag_tol(&peaks, OXONIUM_HEX_HEXNAC, frag_ppm, frag_tol_da_opt) / base_intensity;
                            if ox204_rel >= min_ox_rel && (neuac_ox_rel >= min_ox_rel * 0.5 || ox366_rel >= min_ox_rel * 0.5) {
                                oxonium_comp_adj += 12.0;
                            }
                        }
                        if self.params.mode == GlycanMode::OLinked && ox_diag_mode && ox_iso_ratio_spec > 0.0 {
                            if ox_iso_ratio_spec <= 1.0 {
                                oxonium_comp_adj += 20.0;
                            } else if ox_iso_ratio_spec <= 1.5 {
                                oxonium_comp_adj += 10.0;
                            }
                        }
                        // Phospho-hexose diagnostic ion (m/z 243.0269, Appendix B) & phosphate neutral losses.
                        // Strictly gated on glycan.pho > 0 so neutral glycans execute zero new arithmetic.
                        if glycan.pho > 0 {
                            if ox_diag_mode {
                                let phex_rel = Self::max_intensity_in_frag_tol(
                                    &peaks,
                                    triage::OXONIUM_PHOSPHO_HEX,
                                    frag_ppm,
                                    frag_tol_da_opt,
                                ) / base_intensity;
                                if phex_rel >= 0.005 {
                                    oxonium_comp_adj += 15.0 * (1.0 + (phex_rel * 100.0).ln_1p());
                                }
                            }
                            let hpo3_nl_mz = (neutral_mass - PHO_MASS
                                + (charge as f64) * crate::mass::PROTON as f64)
                                / (charge as f64);
                            let h3po4_nl_mz = (neutral_mass - (PHO_MASS + 18.010565)
                                + (charge as f64) * crate::mass::PROTON as f64)
                                / (charge as f64);
                            if Self::max_intensity_in_frag_tol(&peaks, hpo3_nl_mz, frag_ppm, frag_tol_da_opt) > 0.0
                                || Self::max_intensity_in_frag_tol(&peaks, h3po4_nl_mz, frag_ppm, frag_tol_da_opt) > 0.0
                            {
                                oxonium_comp_adj += 6.0;
                            }
                        }
                        let cz_glyco_credit = if matches!(
                            active_mode,
                            DissociationMode::Etd
                                | DissociationMode::Ethcd
                                | DissociationMode::Etcid
                                | DissociationMode::AiEtd
                        ) {
                            0.5 * cz_glyco_score
                        } else {
                            0.0
                        };
                        let glycan_comp_score = ((frag_score - cz_score) + cz_glyco_credit + (ox_count as f64) * 2.5 + oxonium_comp_adj).max(0.0);

                        if self.params.require_core_fragments
                            && matched_y == 0
                            && !(matches!(
                                active_mode,
                                DissociationMode::Etd
                                    | DissociationMode::Ethcd
                                    | DissociationMode::Etcid
                                    | DissociationMode::AiEtd
                            ) && cz_matched >= 2)
                        {
                            if let Some(ref mut tr) = trace {
                                let att = if self.params.mode == GlycanMode::OLinked {
                                    unassigned::AttachmentClass::O
                                } else {
                                    unassigned::AttachmentClass::N
                                };
                                tr.observe_rejection(
                                    unassigned::KillingGate::YCorePrefilter,
                                    &pep.sequence,
                                    glycan_str,
                                    frag_score,
                                    (neutral_mass - iso_shift) - (pep.mass + effective_glycan_mass),
                                    att,
                                    self.glycan_entries.get(glycan_idx).map(|e| e.glytoucan.as_str()),
                                    matched_y > 0,
                                    nl_matched_cid > 0,
                                    false,
                                    cz_matched > 0,
                                    cz_matched,
                                    pep.decoy,
                                    *glycan_role == GlycanRole::Entrapment,
                                );
                            }
                            continue;
                        }
                        if active_mode == DissociationMode::Cid && self.params.require_core_fragments {
                            let yv_cnt = y_votes.get(glycan_idx).map(|v| v.votes).unwrap_or(0);
                            if matched_y < 2 && yv_cnt < 2 && nl_matched_cid < 1 {
                                if let Some(ref mut tr) = trace {
                                    tr.observe_rejection(
                                        unassigned::KillingGate::YCorePrefilter,
                                        &pep.sequence,
                                        glycan_str,
                                        frag_score,
                                        (neutral_mass - iso_shift) - (pep.mass + effective_glycan_mass),
                                        unassigned::AttachmentClass::Unknown,
                                        self.glycan_entries.get(glycan_idx).map(|e| e.glytoucan.as_str()),
                                        matched_y > 0,
                                        nl_matched_cid > 0,
                                        false,
                                        cz_matched > 0,
                                        cz_matched,
                                        pep.decoy,
                                        *glycan_role == GlycanRole::Entrapment,
                                    );
                                }
                                continue;
                            }
                        }
                        if frag_score < self.params.min_fragment_score {
                            if let Some(ref mut tr) = trace {
                                tr.observe_rejection(
                                    unassigned::KillingGate::MinFragmentScore,
                                    &pep.sequence,
                                    glycan_str,
                                    frag_score,
                                    (neutral_mass - iso_shift) - (pep.mass + effective_glycan_mass),
                                    unassigned::AttachmentClass::Unknown,
                                    self.glycan_entries.get(glycan_idx).map(|e| e.glytoucan.as_str()),
                                    matched_y > 0,
                                    nl_matched_cid > 0,
                                    false,
                                    cz_matched > 0,
                                    cz_matched,
                                    pep.decoy,
                                    *glycan_role == GlycanRole::Entrapment,
                                );
                            }
                            continue;
                        }

                        // Score sequence-specific peptide backbone b/y, b/y+HexNAc (FR-GS-12),
                        // and pool-constrained O-linked Core-1 b/y+HexHexNAc ions (A5 / T17)
                        let include_hex_hexnac = pool_tag == library::LinkageClass::O
                            && glycan.hex >= 1
                            && glycan.hexnac >= 1;
                        let (by_score, by_matched) = Self::score_backbone_by_ions(
                            &pep.sequence,
                            &backbone_peaks,
                            backbone_frag_ppm,
                            base_intensity,
                            charge,
                            pep.decoy,
                            pep.site_index,
                            include_hex_hexnac,
                            pep.mass,
                        );
                        let backbone_matched = by_matched + cz_matched;
                        // Decoupled Peptide-Backbone Evidence Gate: require at least 1 sequence-specific
                        // backbone ion (or >=3 Y-core ladder ions, or >=2 Y-core ions with >=4 oxoniums)
                        // so pure noise cannot enter, while preserving oxonium-rich HCD/sceHCD/PASEF spectra.
                        let oxonium_supported_y = (matched_y >= 2 && ox_count >= 4)
                            || (matched_y >= 1
                                && ox_count >= 5
                                && matches!(active_mode, DissociationMode::SceHcd | DissociationMode::TimsTofPasef));
                        if backbone_matched == 0
                            && matched_y < 3
                            && !oxonium_supported_y
                            && active_mode != DissociationMode::Cid
                        {
                            if let Some(ref mut tr) = trace {
                                tr.observe_rejection(
                                    unassigned::KillingGate::BackboneGate,
                                    &pep.sequence,
                                    glycan_str,
                                    frag_score,
                                    (neutral_mass - iso_shift) - (pep.mass + effective_glycan_mass),
                                    unassigned::AttachmentClass::Unknown,
                                    self.glycan_entries.get(glycan_idx).map(|e| e.glytoucan.as_str()),
                                    matched_y > 0,
                                    nl_matched_cid > 0,
                                    by_matched > 0,
                                    cz_matched > 0,
                                    backbone_matched,
                                    pep.decoy,
                                    *glycan_role == GlycanRole::Entrapment,
                                );
                            }
                            continue;
                        }
                        let seq_len = (pep.sequence.len().max(10)) as f64;
                        let len_norm = if is_timstof {
                            ((pep.sequence.len() as f64) / 12.0).sqrt().max(1.0)
                        } else {
                            (seq_len / 14.0).sqrt()
                        };
                        let max_backbone_ions = (4.0 * (pep.sequence.len().max(6) as f64 - 1.0)).max(4.0);
                        let matched_fraction = ((backbone_matched as f64) / max_backbone_ions).min(1.0);
                        let by_matched_fraction = ((by_matched as f64) / max_backbone_ions).min(1.0);
                        let cz_matched_fraction = ((cz_matched as f64) / max_backbone_ions).min(1.0);
                        let mode_backbone_scale = if active_mode == DissociationMode::Ethcd {
                            0.85
                        } else if active_mode == DissociationMode::Cid {
                            0.75
                        } else {
                            1.0
                        };
                        let peptide_comp_score = (((by_score + cz_score) * mode_backbone_scale) + 12.0 * (backbone_matched as f64) * mode_backbone_scale) / len_norm
                            + 40.0 * matched_fraction * mode_backbone_scale;
                        let cz_norm_adj = if cz_score > 0.0
                            && matches!(active_mode, DissociationMode::Etd | DissociationMode::AiEtd)
                        {
                            cz_score * (1.0 / len_norm - 1.0)
                        } else {
                            0.0
                        };
                        frag_score += (by_score * mode_backbone_scale + 12.0 * (backbone_matched as f64) * mode_backbone_scale) / len_norm
                            + 40.0 * matched_fraction * mode_backbone_scale
                            + cz_norm_adj;
                        if matched_y >= 2 || backbone_matched >= 2 {
                            frag_score += 8.0 * ((matched_y + backbone_matched) as f64).ln_1p();
                        }

                        let inv_k0 = inv_k0_opt.unwrap_or(0.0);
                        let ccs = if inv_k0 > 0.0 {
                            calculate_ccs(
                                inv_k0,
                                charge,
                                pep.mass + *glycan_mass,
                            )
                        } else {
                            0.0
                        };

                        let delta_da = (neutral_mass - iso_shift) - (pep.mass + effective_glycan_mass);
                        let ppm_err = (delta_da / neutral_mass) * 1e6;
                        let iso_penalty = if iso_rung < 0 { 1.5 } else if iso_rung >= 2 { (iso_rung as f64 - 1.0) * 1.2 } else { 0.0 };
                        let sialic_loss_penalty = (sialic_loss as f64) * 2.5;
                        // FR-GS-20: Smooth Gaussian mass-accuracy discriminant (2.5 ppm Orbitrap, 4.0 ppm timsTOF/CID)
                        let ppm_sigma: f64 = if is_timstof || active_mode == DissociationMode::Cid { 4.0 } else { 2.5 };
                        let gaussian_mass_bonus = 60.0 * (-0.5 * (ppm_err / ppm_sigma).powi(2)).exp();
                        // FR-GS-33 / Workstream I: timsTOF-PASEF 4D CCS + tolerance_1_k0 consistency bonus
                        let ccs_bonus = if ccs > 0.0 {
                            let ccs_pred = 180.0 + 0.145 * (pep.mass + effective_glycan_mass) + 28.0 * ((charge.max(2) as f64) - 2.0);
                            let rel_ccs_err = (ccs - ccs_pred) / ccs_pred.max(100.0);
                            let expected_k0 = 0.62 + 0.00018 * (neutral_mass / (charge as f64));
                            let tol_k0 = self.params.tolerance_1_k0.max(1e-4);
                            let k0_adj = if (inv_k0 - expected_k0).abs() <= tol_k0 {
                                1.5
                            } else if (inv_k0 - expected_k0).abs() > 3.0 * tol_k0 {
                                -2.0
                            } else {
                                0.0
                            };
                            5.0 * (-0.5 * (rel_ccs_err / 0.08).powi(2)).exp() + k0_adj
                        } else {
                            0.0
                        };
                        let (env_avail, env_cos, env_bonus) = if let Some(obs_env) = ms1_env_opt {
                            let mut formula = composition::ElementalFormula::from_peptide(&pep.sequence);
                            formula.add(&composition::ElementalFormula::from_glycan(glycan));
                            let theo_env = formula.isotope_envelope_shifted(iso_rung as i32);
                            let c = composition::envelope_cosine_similarity(&obs_env, &theo_env);
                            (true, c, 15.0 * (c - 0.85).max(0.0))
                        } else {
                            (false, 0.0, 0.0)
                        };
                        let ppm_pen_w = if is_timstof {
                            0.15
                        } else if active_mode == DissociationMode::Cid {
                            if prec_ppm <= 15.0 { 2.5 } else { 0.5 }
                        } else {
                            4.0
                        };
                        let total_score = frag_score
                            + (ox_count as f64) * 2.5
                            + oxonium_comp_adj
                            + gaussian_mass_bonus
                            + ccs_bonus
                            + env_bonus
                            - ppm_err.abs() * ppm_pen_w
                            - iso_penalty
                            - sialic_loss_penalty;

                        if total_score < self.params.min_total_score {
                            if let Some(ref mut tr) = trace {
                                tr.observe_rejection(
                                    unassigned::KillingGate::MinTotalScore,
                                    &pep.sequence,
                                    glycan_str,
                                    total_score,
                                    delta_da,
                                    unassigned::AttachmentClass::Unknown,
                                    self.glycan_entries.get(glycan_idx).map(|e| e.glytoucan.as_str()),
                                    matched_y > 0,
                                    nl_matched_cid > 0,
                                    by_matched > 0,
                                    cz_matched > 0,
                                    backbone_matched,
                                    pep.decoy,
                                    *glycan_role == GlycanRole::Entrapment,
                                );
                            }
                            continue;
                        }

                        let replace = best_psm.is_none() || total_score > best_raw_score;
                        if !replace && total_score > second_best_score {
                            second_best_score = total_score;
                        }

                        if replace {
                            if best_psm.is_some() && best_raw_score > second_best_score {
                                second_best_score = best_raw_score;
                            }
                            best_raw_score = total_score;
                            let isomer = if glycan.dhex > 0 {
                                match assign_fucosylation_isomer(y1_int, y1_fuc_int, ox512_int as f32) {
                                    FucosylationIsomer::PureCore => "CoreFucose",
                                    FucosylationIsomer::PureAntenna => "AntennaLewX",
                                    FucosylationIsomer::Dual => "DualFucose",
                                    FucosylationIsomer::Unassigned => "Unassigned",
                                }
                            } else {
                                "NonFucosylated"
                            };

                            let loc_mode = if pool_tag == library::LinkageClass::O {
                                GlycanMode::OLinked
                            } else {
                                GlycanMode::NLinked
                            };
                            let (glycosite_pos, localization_prob, localization_level, _) =
                                Self::localize_glycosite_with_count(
                                    &pep.sequence,
                                    loc_mode,
                                    active_mode,
                                    glycan,
                                    &peaks,
                                    frag_ppm,
                                    base_intensity,
                                    charge,
                                    pep.site_index,
                                    1,
                                );
                            let (localization_prob, localization_level) = if pep.decoy {
                                (0.0, "Decoy".to_string())
                            } else if pep.is_junction_sequon && pool_tag == library::LinkageClass::N {
                                (0.0, "JunctionUnlocalized".to_string())
                            } else {
                                (localization_prob, localization_level)
                            };

                            let (oxonium_isomer_ratio, hexnac_isomer_lbl) =
                                (ox_iso_ratio_spec, ox_iso_lbl_spec);

                            // FR-GS-23: Per-scan non-isobaric mass-shifted decoy glycan Y-ladder score
                            let mut decoy_glycan_score = (ox_count as f64) * 2.5;
                            glycan.for_each_theoretical_y_ion(pep.mass + decoy_shift_da, charge, |frag| {
                                let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                                if inten > 0.0 {
                                    let w = match frag.kind {
                                        GlycopeptideFragmentKind::Y0 | GlycopeptideFragmentKind::Y1 => 18.0,
                                        GlycopeptideFragmentKind::Y1Fuc | GlycopeptideFragmentKind::Y2 => 13.0,
                                        GlycopeptideFragmentKind::YCore | GlycopeptideFragmentKind::YCoreFuc => 14.0,
                                        _ => 10.0,
                                    };
                                    decoy_glycan_score += w * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                                }
                            });

                            best_psm = Some(GlycanPSMRecord {
                                scan: spec.id.clone(),
                                file: filename.to_string(),
                                rt_min: spec.scan_start_time,
                                precursor_mz: (prec_mz * 1e5).round() / 1e5,
                                charge,
                                neutral_mass: (neutral_mass * 1e4).round() / 1e4,
                                inverse_k0: (inv_k0 * 1e4).round() / 1e4,
                                ccs_angstrom2: (ccs * 100.0).round() / 100.0,
                                peptide: pep.sequence.clone(),
                                proteins: pep.proteins.clone(),
                                glycan_composition: glycan_str.clone(),
                                glycan_class: (*glycan_class).to_string(),
                                glycan_role: match glycan_role {
                                    GlycanRole::Target => "target",
                                    GlycanRole::Entrapment => "entrapment",
                                }
                                .to_string(),
                                glycan_mass: (*glycan_mass * 1e4).round() / 1e4,
                                pep_mass: (pep.mass * 1e4).round() / 1e4,
                                delta_mass_da: (delta_da * 1e5).round() / 1e5,
                                ppm_error: (ppm_err * 100.0).round() / 100.0,
                                oxonium_count: ox_count,
                                peptide_score: (peptide_comp_score * 100.0).round() / 100.0,
                                glycan_score: (glycan_comp_score * 100.0).round() / 100.0,
                                decoy_glycan_score: (decoy_glycan_score * 100.0).round() / 100.0,
                                frag_score: (frag_score * 100.0).round() / 100.0,
                                score: (total_score * 100.0).round() / 100.0,
                                delta_score: 0.0,
                                discriminant_score: (total_score * 100.0).round() / 100.0,
                                dissociation_mode: active_mode.as_str().to_string(),
                                fucosylation_isomer: isomer.to_string(),
                                oxonium_isomer_ratio,
                                hexnac_isomer: hexnac_isomer_lbl.to_string(),
                                glycosite_pos: glycosite_pos.clone(),
                                localization_prob,
                                localization_level,
                                ms1_intensity: 0.0,
                                is_decoy: pep.decoy,
                                q_value: 0.0,
                                glycan_q_value: 0.0,
                                y_vote_count: y_votes.get(glycan_idx).map(|v| v.votes).unwrap_or(0),
                                y_vote_intensity_fraction: y_votes
                                    .get(glycan_idx)
                                    .map(|v| (v.intensity_fraction * 1000.0).round() / 1000.0)
                                    .unwrap_or(0.0),
                                monoisotope_offset: iso_rung,
                                fragment_tol_used: if let Some(da) = frag_tol_da_opt {
                                    format!("{da:.3}Da")
                                } else {
                                    format!("{frag_ppm:.1}ppm")
                                },
                                sialic_loss_count: sialic_loss,
                                hypothesis_class: if sialic_loss > 0 {
                                    "loss".to_string()
                                } else if iso_rung != 0 {
                                    "offset".to_string()
                                } else {
                                    "closed".to_string()
                                },
                                matched_fraction: (matched_fraction * 1000.0).round() / 1000.0,
                                by_matched_fraction: (by_matched_fraction * 1000.0).round() / 1000.0,
                                cz_matched_fraction: (cz_matched_fraction * 1000.0).round() / 1000.0,
                                glytoucan_accession: self
                                    .glycan_entries
                                    .get(glycan_idx)
                                    .map(|e| e.glytoucan.clone())
                                    .or_else(|| self.glytoucan_map.get(glycan_str).cloned())
                                    .unwrap_or_default(),
                                ms1_envelope_available: env_avail,
                                ms1_envelope_cosine: (env_cos * 10000.0).round() / 10000.0,
                                glycan_count: 1,
                                site_glycan_assignments: format!("{}:{}", glycosite_pos, glycan_str),
                                site_pair_localization_prob: localization_prob,
                                site_pair_localization_level: "SingleSite".to_string(),
                                glycan_entry_id: self
                                    .glycan_entries
                                    .get(glycan_idx)
                                    .map(|e| e.entry_id),
                                definition_level: self
                                    .glycan_entries
                                    .get(glycan_idx)
                                    .map(|e| e.definition_level.as_str().to_string())
                                    .unwrap_or_else(|| "composition".to_string()),
                                linkage_class: glycan_lc.as_str().to_string(),
                                pool_origin: pool_tag.as_str().to_string(),
                            });
                        }
                        }
                    }
                }
                }
            }

            // Bounded 2-glycan co-occupancy search (opt-in via max_glycans >= 2)
            // Runs on spectra without a confident single-glycan match (preserving single-site recall & speed)
            if self.params.max_glycans >= 2 && !self.multi_pairs.is_empty() && best_psm.is_none() {
                for pair in &self.multi_pairs {
                    if !self.params.allow_neugc && pair.combined.neugc > 0 {
                        continue;
                    }
                    if ox_diag_mode && pair.combined.neugc > 0 && neugc_ox_rel < 0.005 {
                        continue;
                    }
                    if ox_diag_mode && pair.combined.neuac > 0 && neuac_ox_rel < 0.003 {
                        continue;
                    }
                    let target_pep_mass = neutral_mass - pair.total_mass;
                    if target_pep_mass < 500.0 || target_pep_mass > 5000.0 {
                        continue;
                    }
                    let pool: &[IndexedGlycoPeptide] =
                        if pair.is_n_plus_o || self.params.mode == GlycanMode::OLinked {
                            &self.peptides
                        } else {
                            &self.o_peptides
                        };
                    if pool.is_empty() {
                        continue;
                    }
                    for &(iso_rung, iso_shift) in &iso_pairs {
                        let center_mass = target_pep_mass - iso_shift;
                        let lo_idx = pool.partition_point(|p| p.mass < center_mass - prec_tol_da);
                        let mut hi_idx = lo_idx;
                        while hi_idx < pool.len() && pool[hi_idx].mass <= center_mass + prec_tol_da {
                            hi_idx += 1;
                        }
                        for pep in &pool[lo_idx..hi_idx] {
                            let st_count = pep.sequence.bytes().filter(|&b| b == b'S' || b == b'T').count();
                            if (pair.is_n_plus_o && st_count < 1) || (!pair.is_n_plus_o && st_count < 2) {
                                continue;
                            }
                            let mut frag_score = 0.0_f64;
                            let mut matched_y = 0usize;
                            for frag in pair.combined.theoretical_y_ions(pep.mass, charge) {
                                let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                                if inten > 0.0 {
                                    matched_y += 1;
                                    frag_score += 14.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                                }
                            }
                            if matched_y < 1 && !matches!(active_mode, DissociationMode::Etd | DissociationMode::AiEtd | DissociationMode::Ethcd | DissociationMode::Etcid) {
                                continue;
                            }
                            let (by_score, by_matched) = Self::score_backbone_by_ions(
                                &pep.sequence,
                                &backbone_peaks,
                                backbone_frag_ppm,
                                base_intensity,
                                charge,
                                pep.decoy,
                                pep.site_index,
                                true,
                                pep.mass,
                            );
                            if by_matched == 0 && matched_y < 2 {
                                continue;
                            }
                            let delta_da = (neutral_mass - iso_shift) - (pep.mass + pair.total_mass);
                            let ppm_err = (delta_da / neutral_mass) * 1e6;
                            let ppm_sigma: f64 = if is_timstof || active_mode == DissociationMode::Cid { 4.0 } else { 2.5 };
                            let gaussian_mass_bonus = 60.0 * (-0.5 * (ppm_err / ppm_sigma).powi(2)).exp();
                            let total_score = frag_score + by_score + 12.0 * (by_matched as f64) + (ox_count as f64) * 2.5 + gaussian_mass_bonus - ppm_err.abs() * 2.0 - 6.0;
                            if total_score < self.params.min_total_score {
                                continue;
                            }
                            let replace = best_psm.is_none() || total_score > best_raw_score;
                            if replace {
                                best_raw_score = total_score;
                                let g1_str = &self.glycans[pair.g1_idx].2;
                                let g2_str = &self.glycans[pair.g2_idx].2;
                                let sites = localization::find_all_glycosylation_sites(&pep.sequence, self.params.mode);
                                let st_sites: Vec<(usize, char)> = pep.sequence.bytes().enumerate().filter(|&(_, b)| b == b'S' || b == b'T').map(|(i, b)| (i, b as char)).collect();
                                let (pos_str, assign_str, pair_prob, pair_lvl) = if pair.is_n_plus_o && !sites.is_empty() && !st_sites.is_empty() {
                                    let (ni, nch) = sites[0];
                                    let (si, sch) = st_sites
                                        .iter()
                                        .copied()
                                        .find(|&(idx, _)| idx != ni + 2)
                                        .unwrap_or(st_sites[0]);
                                    let lvl = if sites.len() == 1 && st_sites.len() == 1 {
                                        "Level1_SiteAndGlycanResolved"
                                    } else {
                                        "Level2_SitesResolved_GlycanAmbiguous"
                                    };
                                    let pr = if sites.len() == 1 && st_sites.len() == 1 { 1.0 } else { 0.65 };
                                    (format!("{}{},{}{}", nch, ni + 1, sch, si + 1), format!("{}{}:{};{}{}:{}", nch, ni + 1, g1_str, sch, si + 1, g2_str), pr, lvl)
                                } else if st_sites.len() >= 2 {
                                    let (s1, c1) = st_sites[0];
                                    let (s2, c2) = st_sites[1];
                                    (format!("{}{},{}{}", c1, s1 + 1, c2, s2 + 1), format!("{}{}:{};{}{}:{}", c1, s1 + 1, g1_str, c2, s2 + 1, g2_str), 0.5, "Level3_CompositionOnly_SiteAmbiguous")
                                } else {
                                    (format!("N{}", pep.site_index + 1), pair.label.clone(), 0.5, "Level3_CompositionOnly_SiteAmbiguous")
                                };
                                let mut decoy_glycan_score = (ox_count as f64) * 2.5;
                                for frag in pair.combined.theoretical_y_ions(pep.mass + decoy_shift_da, charge) {
                                    let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                                    if inten > 0.0 {
                                        decoy_glycan_score += 14.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                                    }
                                }
                                let inv_k0_val = inv_k0_opt.unwrap_or(0.0);
                                let ccs_val = if inv_k0_val > 0.0 {
                                    calculate_ccs(inv_k0_val, charge, pep.mass + pair.total_mass)
                                } else {
                                    0.0
                                };
                                best_psm = Some(GlycanPSMRecord {
                                    scan: spec.id.clone(),
                                    file: filename.to_string(),
                                    rt_min: spec.scan_start_time,
                                    precursor_mz: (prec_mz * 1e5).round() / 1e5,
                                    charge,
                                    neutral_mass: (neutral_mass * 1e4).round() / 1e4,
                                    inverse_k0: (inv_k0_val * 1e4).round() / 1e4,
                                    ccs_angstrom2: (ccs_val * 100.0).round() / 100.0,
                                    peptide: pep.sequence.clone(),
                                    proteins: pep.proteins.clone(),
                                    glycan_composition: pair.label.clone(),
                                    glycan_class: "Multi-Glycan".to_string(),
                                    glycan_role: "target".to_string(),
                                    glycan_mass: (pair.total_mass * 1e4).round() / 1e4,
                                    pep_mass: (pep.mass * 1e4).round() / 1e4,
                                    delta_mass_da: (delta_da * 1e5).round() / 1e5,
                                    ppm_error: (ppm_err * 100.0).round() / 100.0,
                                    oxonium_count: ox_count,
                                    peptide_score: (by_score * 100.0).round() / 100.0,
                                    glycan_score: (frag_score * 100.0).round() / 100.0,
                                    decoy_glycan_score: (decoy_glycan_score * 100.0).round() / 100.0,
                                    frag_score: ((frag_score + by_score) * 100.0).round() / 100.0,
                                    score: (total_score * 100.0).round() / 100.0,
                                    delta_score: 0.0,
                                    discriminant_score: (total_score * 100.0).round() / 100.0,
                                    dissociation_mode: active_mode.as_str().to_string(),
                                    fucosylation_isomer: "MultiGlycan".to_string(),
                                    oxonium_isomer_ratio: 0.0,
                                    hexnac_isomer: "Mixed".to_string(),
                                    glycosite_pos: pos_str,
                                    localization_prob: pair_prob,
                                    localization_level: pair_lvl.to_string(),
                                    ms1_intensity: 0.0,
                                    is_decoy: pep.decoy,
                                    q_value: 0.0,
                                    glycan_q_value: 0.0,
                                    y_vote_count: 0,
                                    y_vote_intensity_fraction: 0.0,
                                    monoisotope_offset: iso_rung,
                                    fragment_tol_used: if let Some(da) = frag_tol_da_opt { format!("{da:.3}Da") } else { format!("{frag_ppm:.1}ppm") },
                                    sialic_loss_count: 0,
                                    hypothesis_class: "multi_glycan".to_string(),
                                    matched_fraction: 0.0,
                                    by_matched_fraction: 0.0,
                                    cz_matched_fraction: 0.0,
                                    glytoucan_accession: String::new(),
                                    ms1_envelope_available: false,
                                    ms1_envelope_cosine: 0.0,
                                    glycan_count: 2,
                                    site_glycan_assignments: assign_str,
                                    site_pair_localization_prob: pair_prob,
                                    site_pair_localization_level: pair_lvl.to_string(),
                                    glycan_entry_id: None,
                                    definition_level: "composition".to_string(),
                                    linkage_class: "multi".to_string(),
                                    pool_origin: if pair.is_n_plus_o {
                                        "N+O".to_string()
                                    } else {
                                        "O+O".to_string()
                                    },
                                });
                            }
                        }
                    }
                }
            }
        }

        if let Some(ref mut psm) = best_psm {
            let ds = if second_best_score > 0.0 {
                (best_raw_score - second_best_score).max(0.0)
            } else {
                0.0
            };
            psm.delta_score = (ds * 100.0).round() / 100.0;
        }

        match best_psm {
            Some(psm) => unassigned::SpectrumOutcome::accepted(is_oxonium_positive, psm),
            None => {
                if let Some(tr) = trace {
                    unassigned::SpectrumOutcome::rejected_with_evidence(
                        is_oxonium_positive,
                        unassigned::EarlyGateOutcome::CandidateExhausted,
                        tr.finalize(),
                    )
                } else {
                    unassigned::SpectrumOutcome::rejected(
                        is_oxonium_positive,
                        unassigned::EarlyGateOutcome::CandidateExhausted,
                    )
                }
            }
        }
    }

    /// Compute Fisher Linear Discriminant rescoring (`FR-GS-24`), target-decoy `q_value`,
    /// and independent 2D decoy-glycan `glycan_q_value` (`FR-GS-23`) across `GlycanPSMRecord`s.
    pub fn compute_q_values(psms: &mut [GlycanPSMRecord]) {
        let _ = fdr::compute_q_values_with_audit(psms);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_glycan_mass_calculation() {
        // N4H5F1S1: Hex(5)HexNAc(4)Fuc(1)NeuAc(1)
        let comp = GlycanComposition::new(5, 4, 1, 1);
        let mass = comp.monoisotopic_mass();
        // 5*162.052824 + 4*203.079373 + 1*146.057909 + 1*291.095417 = 2059.7349
        assert!((mass - 2059.735).abs() < 0.01);
    }

    #[test]
    fn test_parse_concise_shorthand() {
        let comp = GlycanComposition::parse_shorthand("N4H5F1S1").expect("Failed to parse");
        assert_eq!(comp.hexnac, 4);
        assert_eq!(comp.hex, 5);
        assert_eq!(comp.dhex, 1);
        assert_eq!(comp.neuac, 1);
    }

    #[test]
    fn test_parse_verbose_shorthand() {
        let comp = GlycanComposition::parse_shorthand("Hex(5)HexNAc(4)Fuc(1)NeuAc(2)").expect("Failed to parse");
        assert_eq!(comp.hex, 5);
        assert_eq!(comp.hexnac, 4);
        assert_eq!(comp.dhex, 1);
        assert_eq!(comp.neuac, 2);
    }

    #[test]
    fn test_consensus_sequon() {
        assert!(has_consensus_sequon("GLTFQQNASSMCVPDQDTAIR")); // NAS
        assert!(has_consensus_sequon("NISDGFDGIPDNVDAALALPAHSYSGR")); // NIS
        assert!(!has_consensus_sequon("PEPTIDEWITHOUTSEQUON"));
        assert!(!has_consensus_sequon("NPT")); // Proline blocked

        // Test reversed consensus sequon for reverse-decoy symmetry
        assert!(has_consensus_or_reversed_sequon("RIATDQDPVMCSSANQQFTLG")); // Reversed NAS -> SAN
        assert!(has_consensus_or_reversed_sequon("RGSYHHAPLALAAADVNDPIGDFGDSIN")); // Reversed NIS -> SIN
        assert!(!has_consensus_or_reversed_sequon("PEPTIDEWITHOUTSEQUON"));
        assert!(!has_consensus_or_reversed_sequon("TPN")); // Reversed blocked proline
    }

    #[test]
    fn test_assign_fucosylation_isomer() {
        // Pure core: strong Y1+Fuc, no 512
        assert_eq!(
            assign_fucosylation_isomer(100.0, 45.0, 0.0),
            FucosylationIsomer::PureCore
        );

        // Pure antenna: negligible Y1+Fuc, prominent 512
        assert_eq!(
            assign_fucosylation_isomer(100.0, 1.0, 80.0),
            FucosylationIsomer::PureAntenna
        );

        // Dual: both present
        assert_eq!(
            assign_fucosylation_isomer(100.0, 30.0, 50.0),
            FucosylationIsomer::Dual
        );
    }

    #[test]
    fn test_o_glycan_core_classification() {
        // Tn antigen: HexNAc(1)
        let tn = OGlycanComposition::new(1, 0, 0, 0);
        assert_eq!(tn.core_type, OGlycanCoreType::Tn);
        assert!((tn.monoisotopic_mass() - 203.079373).abs() < 1e-4);

        // STn antigen: HexNAc(1)NeuAc(1)
        let stn = OGlycanComposition::new(1, 0, 0, 1);
        assert_eq!(stn.core_type, OGlycanCoreType::STn);
        assert!((stn.monoisotopic_mass() - (203.079373 + 291.095417)).abs() < 1e-4);

        // Core 1 (T antigen): Hex(1)HexNAc(1)
        let c1 = OGlycanComposition::new(1, 1, 0, 0);
        assert_eq!(c1.core_type, OGlycanCoreType::Core1);

        // Core 2: Hex(1)HexNAc(2)
        let c2 = OGlycanComposition::new(2, 1, 0, 0);
        assert_eq!(c2.core_type, OGlycanCoreType::Core2);

        // Core 3: HexNAc(2)
        let c3 = OGlycanComposition::new(2, 0, 0, 0);
        assert_eq!(c3.core_type, OGlycanCoreType::Core3);

        // Core 4: HexNAc(3)
        let c4 = OGlycanComposition::new(3, 0, 0, 0);
        assert_eq!(c4.core_type, OGlycanCoreType::Core4);
    }

    #[test]
    fn test_o_glycan_library_generation() {
        let lib = OGlycanLibraryGenerator::generate_canonical_library();
        assert!(!lib.is_empty());
        // Verify sorting by mass
        for i in 1..lib.len() {
            assert!(lib[i].monoisotopic_mass() >= lib[i - 1].monoisotopic_mass());
        }
    }

    #[test]
    fn test_glycan_search_parameters_defaults_and_serde() {
        let params = GlycanSearchParameters::default();
        assert_eq!(params.mode, GlycanMode::NLinked);
        assert_eq!(params.min_oxonium_intensity, 0.02);
        assert!(params.require_core_fragments);
        assert_eq!(params.min_fragment_score, 5.0);
        assert_eq!(params.min_total_score, 12.0);
        assert!(params.oxonium_triage);
        assert_eq!(params.fdr_threshold, 0.01);

        // Verify JSON roundtrip
        let json_str = serde_json::to_string(&params).expect("Failed to serialize");
        let parsed: GlycanSearchParameters = serde_json::from_str(&json_str).expect("Failed to deserialize");
        assert_eq!(params, parsed);
    }

    #[test]
    fn test_glycan_mode_serde() {
        assert_eq!(
            serde_json::to_string(&GlycanMode::NLinked).unwrap(),
            "\"n_linked\""
        );
        assert_eq!(
            serde_json::to_string(&GlycanMode::OLinked).unwrap(),
            "\"o_linked\""
        );
        assert_eq!(
            serde_json::to_string(&GlycanMode::Both).unwrap(),
            "\"both\""
        );
    }

    #[test]
    fn test_dissociation_mode_serde() {
        assert_eq!(serde_json::to_string(&DissociationMode::Hcd).unwrap(), "\"hcd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::SceHcd).unwrap(), "\"sce_hcd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::Cid).unwrap(), "\"cid\"");
        assert_eq!(serde_json::to_string(&DissociationMode::Etd).unwrap(), "\"etd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::AiEtd).unwrap(), "\"ai_etd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::Ethcd).unwrap(), "\"ethcd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::TimsTofPasef).unwrap(), "\"timstof_pasef\"");
        assert_eq!(serde_json::to_string(&DissociationMode::Auto).unwrap(), "\"auto\"");
        assert_eq!(DissociationMode::from_str_mode("timstof"), Some(DissociationMode::TimsTofPasef));
        assert_eq!(DissociationMode::from_str_mode("sce_hcd"), Some(DissociationMode::SceHcd));
        assert_eq!(DissociationMode::from_str_mode("ai_etd"), Some(DissociationMode::AiEtd));
    }

    #[test]
    fn test_theoretical_neutral_loss_and_cz_glyco_ions() {
        let comp = GlycanComposition::new(5, 4, 1, 1);
        let nl = comp.theoretical_neutral_loss_ions(3200.0, 2);
        assert!(!nl.is_empty());
        assert!(nl.iter().all(|f| f.kind == GlycopeptideFragmentKind::GlycanNeutralLoss));

        let cz = comp.theoretical_cz_glyco_ions("PEPNKTIDE", 3);
        assert!(!cz.is_empty());
        assert!(cz.iter().any(|f| f.kind == GlycopeptideFragmentKind::RadicalCWithGlycan));
        assert!(cz.iter().any(|f| f.kind == GlycopeptideFragmentKind::RadicalZWithGlycan));
    }

    #[test]
    fn test_theoretical_y_ions_generation() {
        // N4H5F1S1 complex glycan on 1200 Da peptide
        let comp = GlycanComposition::new(5, 4, 1, 1);
        let frags = comp.theoretical_y_ions(1200.0, 2);

        // Should include Y0, Y1, Y1Fuc, Y2, Y3, YCore, YCoreFuc in z=1 and z=2
        assert!(!frags.is_empty());
        let y0_1 = frags.iter().find(|f| f.kind == GlycopeptideFragmentKind::Y0 && f.charge == 1).unwrap();
        assert!((y0_1.mz - 1201.007).abs() < 0.02);

        let y1_1 = frags.iter().find(|f| f.kind == GlycopeptideFragmentKind::Y1 && f.charge == 1).unwrap();
        assert!((y1_1.mz - (1200.0 + 203.079 + 1.007)).abs() < 0.02);

        let ycore_fuc = frags.iter().find(|f| f.kind == GlycopeptideFragmentKind::YCoreFuc && f.charge == 1).unwrap();
        let expected_mass = 1200.0 + 2.0 * 203.079373 + 3.0 * 162.052824 + 146.057909 + 1.007276;
        assert!((ycore_fuc.mz - expected_mass).abs() < 0.05);
    }

    #[test]
    fn test_backbone_by_plus_hexnac() {
        // Peptide: EEQYNSTYR (N at 0-based index 4)
        let seq = "EEQYNSTYR";
        let proton = 1.00727646677;
        // b5 (EEQYN) + HexNAc: E(129.042593)*2 + Q(128.058578) + Y(163.063329) + N(114.042927)
        let b5_mass = 129.042593 * 2.0 + 128.058578 + 163.063329 + 114.042927;
        let b5_hexnac_mz = b5_mass + HEXNAC_MASS + proton;
        let y2_mz = 163.063329 + 156.101111 + 18.010564684 + proton; // YR
        let peaks = vec![(y2_mz, 5000.0), (b5_hexnac_mz, 8000.0)];

        let (score, matched) =
            RustGlycoSearchEngine::score_backbone_by_ions(seq, &peaks, 20.0, 10000.0, 2, false, 4, false, 0.0);
        assert_eq!(matched, 2);
        assert!(score > 30.0);
    }

    #[test]
    fn test_variable_ox_met_backbone_propagation() {
        // Peptide with single oxidized Methionine (M + 15.994915 Da): AMNSTKR
        let seq = "AMNSTKR";
        let ox_mass = 15.994915;
        let indexed_mass = RustGlycoSearchEngine::unmodified_peptide_mass(seq) + ox_mass;
        let proton = 1.00727646677;
        // b2 (AM[+ox]) = A(71.037114) + M(131.040485) + 15.994915
        let b2_ox_mz = 71.037114 + 131.040485 + ox_mass + proton;
        let y2_mz = 128.094963 + 156.101111 + 18.010564684 + proton; // KR
        let peaks = vec![(b2_ox_mz, 8000.0), (y2_mz, 7000.0)];

        let (score, matched) = RustGlycoSearchEngine::score_backbone_by_ions(
            seq,
            &peaks,
            20.0,
            10000.0,
            2,
            false,
            2,
            false,
            indexed_mass,
        );
        assert_eq!(matched, 2);
        assert!(score > 30.0);
    }

    #[test]
    fn test_o_linked_core1_hex_hexnac_and_oxonium_isomer() {
        // O-linked peptide with Thr at index 3 (VTVT) carrying Core-1 Hex(1)HexNAc(1)
        let seq = "VTVTGSK";
        let proton = 1.00727646677;
        // b4 (VTVT) + HexHexNAc (+365.132197 Da)
        let b4_mass = 99.068414 * 2.0 + 101.047679 * 2.0;
        let b4_core1_mz = b4_mass + HEXNAC_MASS + HEX_MASS + proton;
        // GalNAc-dominant oxonium signature: 144.0655 & 126.0550 >> 138.0550
        let peaks = vec![
            (126.0550, 4000.0),
            (138.0550, 1500.0),
            (144.0655, 6000.0),
            (168.0655, 500.0),
            (b4_core1_mz, 8500.0),
        ];

        let (score, matched) =
            RustGlycoSearchEngine::score_backbone_by_ions(seq, &peaks, 20.0, 10000.0, 2, false, 3, true, 0.0);
        assert_eq!(matched, 1);
        assert!(score > 20.0);

        let (ratio, label) = RustGlycoSearchEngine::compute_oxonium_isomer_ratio(&peaks, 20.0);
        assert!(ratio < 0.8);
        assert_eq!(label, "GalNAc_Dominant");

        // GlcNAc-dominant oxonium signature: 138.0550 & 168.0655 >> 144.0655
        let glcnac_peaks = vec![
            (126.0550, 500.0),
            (138.0550, 9000.0),
            (144.0655, 600.0),
            (168.0655, 3000.0),
        ];
        let (ratio_glc, label_glc) =
            RustGlycoSearchEngine::compute_oxonium_isomer_ratio(&glcnac_peaks, 20.0);
        assert!(ratio_glc >= 1.5);
        assert_eq!(label_glc, "GlcNAc_Dominant");
    }

    #[test]
    fn test_multi_sequon_localization_probability() {
        // Two sequons: N at index 1 (NAS) and N at index 6 (NST)
        let seq = "ANASGANSTKR";
        let proton = 1.00727646677;
        let comp = GlycanComposition::new(5, 2, 0, 0);
        // Site-determining b3 (ANA) + HexNAc exclusively supports N2 (0-based index 1)
        let b3_mass = 71.037114 * 2.0 + 114.042927;
        let b3_hexnac_mz = b3_mass + HEXNAC_MASS + proton;
        let b4_mass = b3_mass + 87.032028;
        let b4_hexnac_mz = b4_mass + HEXNAC_MASS + proton;
        let peaks = vec![(b3_hexnac_mz, 9000.0), (b4_hexnac_mz, 7500.0)];

        let (site_label, prob, level, best_idx) = RustGlycoSearchEngine::localize_glycosite(
            seq,
            GlycanMode::NLinked,
            DissociationMode::SceHcd,
            &comp,
            &peaks,
            20.0,
            10000.0,
            2,
            1,
        );
        assert_eq!(best_idx, 1);
        assert_eq!(site_label, "N2");
        assert!(prob >= 0.75);
        assert_eq!(level, "Level1");
    }

    #[test]
    fn test_pairwise_di_o_glycan_localization() {
        // Peptide with 3 Ser/Thr sites: T(1), S(4), T(6) -> ATGGSGTKR
        let seq = "ATGGSGTKR";
        let proton = 1.00727646677;
        let comp = GlycanComposition::new(2, 2, 0, 0); // 2x Core-1 (hexnac=2)
        // b2 (AT) + 1*HexNAc supports T2; b6 (ATGGSG) + 1*HexNAc (not 2*HexNAc!) supports S5 and excludes T7
        let b2_mass = 71.037114 + 101.047679;
        let b5_mass = b2_mass + 57.021464 * 2.0 + 87.032028;
        let peaks = vec![
            (b2_mass + HEXNAC_MASS + proton, 9000.0),
            (b5_mass + 2.0 * HEXNAC_MASS + proton, 8500.0),
        ];

        let (site_label, prob, level, _) = RustGlycoSearchEngine::localize_glycosite_with_count(
            seq,
            GlycanMode::OLinked,
            DissociationMode::SceHcd,
            &comp,
            &peaks,
            20.0,
            10000.0,
            2,
            1,
            2,
        );
        assert_eq!(site_label, "T2,S5");
        assert!(prob >= 0.75);
        assert_eq!(level, "Level1");

        // Single-glycan HexNAc>=2 must NOT fabricate a di-O pair (T17 / A5).
        let (single_label, _, _, _) = RustGlycoSearchEngine::localize_glycosite_with_count(
            seq,
            GlycanMode::OLinked,
            DissociationMode::SceHcd,
            &comp,
            &peaks,
            20.0,
            10000.0,
            2,
            1,
            1,
        );
        assert!(!single_label.contains(','), "single glycan fabricated pair: {single_label}");
    }

    #[test]
    fn test_lda_rescoring_and_2d_glycan_fdr() {
        let mut psms = Vec::new();
        for i in 0..110 {
            psms.push(GlycanPSMRecord {
                scan: format!("t_{}", i),
                file: "test.mzML".into(),
                rt_min: 10.0,
                precursor_mz: 1000.0,
                charge: 3,
                neutral_mass: 3000.0,
                inverse_k0: 0.0,
                ccs_angstrom2: 0.0,
                peptide: "QSVPAHFVALNGSK".into(),
                proteins: "P06681".into(),
                glycan_composition: "Hex(7)HexNAc(2)".into(),
                glycan_class: "High-Mannose".into(),
                glycan_role: "target".into(),
                glycan_mass: 1540.5,
                pep_mass: 1453.8,
                delta_mass_da: 0.002,
                ppm_error: 0.8,
                oxonium_count: 8,
                peptide_score: 500.0 + (i as f64) * 10.0,
                glycan_score: 400.0 + (i as f64) * 5.0,
                decoy_glycan_score: 80.0,
                frag_score: 900.0,
                score: 900.0,
                delta_score: 50.0,
                discriminant_score: 0.0,
                dissociation_mode: "scehcd".into(),
                fucosylation_isomer: "NonFucosylated".into(),
                oxonium_isomer_ratio: 3.5,
                hexnac_isomer: "GlcNAc_Dominant".into(),
                glycosite_pos: "N11".into(),
                localization_prob: 1.0,
                localization_level: "Level1".into(),
                ms1_intensity: 0.0,
                is_decoy: false,
                q_value: 0.0,
                glycan_q_value: 0.0,
                y_vote_count: 3,
                y_vote_intensity_fraction: 0.5,
                monoisotope_offset: 0,
                fragment_tol_used: "20.0ppm".to_string(),
                sialic_loss_count: 0,
                hypothesis_class: "closed".to_string(),
                matched_fraction: 0.5,
                by_matched_fraction: 0.5,
                cz_matched_fraction: 0.0,
                glytoucan_accession: String::new(),
                ms1_envelope_available: false,
                ms1_envelope_cosine: 0.0,
                glycan_count: 1,
                site_glycan_assignments: "N11:Hex(5)HexNAc(4)NeuAc(2)".to_string(),
                site_pair_localization_prob: 1.0,
                site_pair_localization_level: "SingleSite".to_string(),
                glycan_entry_id: None,
                definition_level: "composition".to_string(),
                linkage_class: "N".to_string(),
                pool_origin: "N".to_string(),
            });
        }
        for i in 0..6 {
            psms.push(GlycanPSMRecord {
                scan: format!("d_{}", i),
                file: "test.mzML".into(),
                rt_min: 10.0,
                precursor_mz: 1000.0,
                charge: 3,
                neutral_mass: 3000.0,
                inverse_k0: 0.0,
                ccs_angstrom2: 0.0,
                peptide: "DECOYPEPTIDE".into(),
                proteins: "rev_P00000".into(),
                glycan_composition: "Hex(7)HexNAc(2)".into(),
                glycan_class: "High-Mannose".into(),
                glycan_role: "target".into(),
                glycan_mass: 1540.5,
                pep_mass: 1453.8,
                delta_mass_da: 0.02,
                ppm_error: 8.5,
                oxonium_count: 3,
                peptide_score: 40.0 + (i as f64) * 5.0,
                glycan_score: 120.0,
                decoy_glycan_score: 80.0,
                frag_score: 160.0,
                score: 160.0,
                delta_score: 5.0,
                discriminant_score: 0.0,
                dissociation_mode: "scehcd".into(),
                fucosylation_isomer: "NonFucosylated".into(),
                oxonium_isomer_ratio: 1.0,
                hexnac_isomer: "Mixed".into(),
                glycosite_pos: "N1".into(),
                localization_prob: 1.0,
                localization_level: "Level1".into(),
                ms1_intensity: 0.0,
                is_decoy: true,
                q_value: 0.0,
                glycan_q_value: 0.0,
                y_vote_count: 0,
                y_vote_intensity_fraction: 0.0,
                monoisotope_offset: 0,
                fragment_tol_used: "20.0ppm".to_string(),
                sialic_loss_count: 0,
                hypothesis_class: "closed".to_string(),
                matched_fraction: 0.5,
                by_matched_fraction: 0.5,
                cz_matched_fraction: 0.0,
                glytoucan_accession: String::new(),
                ms1_envelope_available: false,
                ms1_envelope_cosine: 0.0,
                glycan_count: 1,
                site_glycan_assignments: "N1:Hex(7)HexNAc(2)".to_string(),
                site_pair_localization_prob: 1.0,
                site_pair_localization_level: "SingleSite".to_string(),
                glycan_entry_id: None,
                definition_level: "composition".to_string(),
                linkage_class: "N".to_string(),
                pool_origin: "N".to_string(),
            });
        }
        RustGlycoSearchEngine::compute_q_values(&mut psms);
        assert!(psms[0].discriminant_score > psms.last().unwrap().discriminant_score);
        assert!(psms[0].q_value >= 0.0 && psms[0].q_value <= 0.01);
        assert!(psms[0].glycan_q_value >= 0.0 && psms[0].glycan_q_value <= 0.01);
    }

    #[test]
    fn test_search_spectrum_hcd_identifies_target_glycopeptide() {
        let params = GlycanSearchParameters {
            mode: GlycanMode::NLinked,
            fragmentation_mode: DissociationMode::Hcd,
            min_oxonium_intensity: 0.02,
            require_core_fragments: true,
            min_fragment_score: 5.0,
            min_total_score: 12.0,
            oxonium_triage: true,
            fdr_threshold: 0.01,
            tolerance_1_k0: 0.05,
            precursor_tol_ppm: 15.0,
            fragment_tol_ppm: 25.0,
            ..Default::default()
        };
        let pep_seq = "AANASK";
        let pep_mass = pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let glycan = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = glycan.monoisotopic_mass();
        let precursor_mz = ((pep_mass + glycan_mass) / 2.0 + 1.00727646677) as f32;

        let engine = RustGlycoSearchEngine {
            params,
            glycans: vec![(glycan, glycan_mass, "Hex(5)HexNAc(2)".to_string(), "High-Mannose", GlycanRole::Target)],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            glycan_entries: Vec::new(),
            glycan_linkages: Default::default(),
            o_peptides: Default::default(),
            multi_pairs: Vec::new(),
            library_report: library::LibraryLoadReport::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
                is_junction_sequon: false,
            }],
        };

        let y0 = pep_mass + 1.00727646677;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677;
        let b2 = (71.03711 + 71.03711) + 1.00727646677;
        let b3 = (71.03711 + 71.03711 + 114.04293) + 1.00727646677;
        let y3 = (71.03711 + 87.03203 + 128.09496 + 18.010564684) + 1.00727646677;

        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=1".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses: vec![
                (138.0550 - 1.0072765) as f32,
                (186.0761 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b2 - 1.0072765) as f32,
                (b3 - 1.0072765) as f32,
                (y3 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
            ],
            intensities: vec![500.0, 250.0, 1000.0, 400.0, 300.0, 300.0, 350.0, 800.0, 900.0],
            charges: vec![1, 1, 1, 1, 1, 1, 1, 1, 1],
            mobilities: vec![],
        };

        let outcome = engine.search_spectrum(&spec, "test.mgf");
        let (ox_pos, psm_opt) = (outcome.is_oxonium_positive, outcome.psm);
        assert!(ox_pos);
        let psm = psm_opt.expect("expected target glycopeptide PSM");
        assert_eq!(psm.peptide, "AANASK");
        assert!(!psm.is_decoy);
        assert_eq!(psm.glycan_role, "target");
    }

    #[test]
    fn test_multi_glycans_co_occupancy_n_plus_o() {
        let pep_seq = "AANASKT";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let g_n = GlycanComposition::new(3, 2, 0, 0);
        let g_o = GlycanComposition::new(1, 1, 0, 0);
        let total_g_mass = g_n.monoisotopic_mass() + g_o.monoisotopic_mass();
        let precursor_mz = ((pep_mass + total_g_mass) / 2.0 + 1.00727646677) as f32;

        let y0 = pep_mass + 1.00727646677;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677;
        let b2 = (71.03711 + 71.03711) + 1.00727646677;
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=multi_1".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses: vec![
                (138.0550 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b2 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
                500.0,
                600.0,
            ],
            intensities: vec![400.0, 1000.0, 600.0, 400.0, 800.0, 900.0, 100.0, 100.0],
            charges: vec![1; 8],
            mobilities: vec![],
        };

        let combined = GlycanComposition::new(4, 3, 0, 0);
        let pair = MultiGlycanPair {
            g1_idx: 0,
            g2_idx: 1,
            combined,
            total_mass: total_g_mass,
            is_n_plus_o: true,
            label: "Hex(3)HexNAc(2)+Hex(1)HexNAc(1)".to_string(),
        };
        let engine = RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::Both,
                fragmentation_mode: DissociationMode::Hcd,
                min_oxonium_intensity: 0.02,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                oxonium_triage: true,
                precursor_tol_ppm: 15.0,
                fragment_tol_ppm: 25.0,
                max_glycans: 2,
                ..Default::default()
            },
            glycans: vec![
                (g_n, g_n.monoisotopic_mass(), g_n.to_verbose_string(), "N-Core", GlycanRole::Target),
                (g_o, g_o.monoisotopic_mass(), g_o.to_verbose_string(), "Core-1", GlycanRole::Target),
            ],
            glycan_linkages: vec![library::LinkageClass::N, library::LinkageClass::O],
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
                is_junction_sequon: false,
            }],
            o_peptides: Default::default(),
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            glycan_entries: Vec::new(),
            multi_pairs: vec![pair],
            library_report: library::LibraryLoadReport::default(),
        };

        let psm_opt = engine.search_spectrum(&spec, "multi.mzML").psm;
        let psm = psm_opt.expect("expected N+O Multi2 PSM");
        assert_eq!(psm.glycan_count, 2);
        assert!(
            psm.site_glycan_assignments.contains("N3:")
                && psm.site_glycan_assignments.contains("T7:")
                && !psm.site_glycan_assignments.contains("S5:"),
            "N+O pair should prefer non-sequon T7 over sequon S5: {}",
            psm.site_glycan_assignments
        );
    }

    #[test]
    fn test_parse_fragpipe_two_col_tsv() {
        let tsv = "Glycan\tIs_Decoy\nHexNAc(2)Hex(5)\t0\nHexNAc(4)Hex(5)Fuc(1)NeuAc(2)\t0\nHexNAc(4)Hex(5)NeuGc(1)\t1\n";
        let lib =
            RustGlycoSearchEngine::parse_glycan_library_tsv(tsv, GlycanMode::NLinked, true)
                .unwrap();
        assert_eq!(lib.len(), 3);
        let target_count = lib.iter().filter(|e| e.4 == GlycanRole::Target).count();
        let entrapment_count = lib.iter().filter(|e| e.4 == GlycanRole::Entrapment).count();
        assert_eq!(target_count, 2);
        assert_eq!(entrapment_count, 1);
    }

    #[test]
    fn test_sialylated_o_glyco_cz_ions() {
        let g = GlycanComposition::new(1, 1, 0, 1); // Hex(1)HexNAc(1)NeuAc(1) sialyl-Core1
        let frags = g.theoretical_cz_glyco_ions("TTVTPTPTG", 2);
        let has_glyco_c = frags.iter().any(|f| f.kind == GlycopeptideFragmentKind::RadicalCWithGlycan);
        let has_glyco_z = frags.iter().any(|f| f.kind == GlycopeptideFragmentKind::RadicalZWithGlycan);
        assert!(has_glyco_c && has_glyco_z, "Expected sialylated O-glyco c/z ions");
    }

    #[test]
    fn test_human_serum_preset_counts() {
        let mut params = GlycanSearchParameters {
            library: "human_serum".to_string(),
            mode: GlycanMode::NLinked,
            ..Default::default()
        };
        let lib_n = RustGlycoSearchEngine::generate_glycan_library_strict(&params).unwrap();
        assert_eq!(lib_n.len(), 287);

        params.mode = GlycanMode::OLinked;
        let lib_o = RustGlycoSearchEngine::generate_glycan_library_strict(&params).unwrap();
        assert_eq!(lib_o.len(), 78);

        params.mode = GlycanMode::Both;
        let lib_both = RustGlycoSearchEngine::generate_glycan_library_strict(&params).unwrap();
        assert_eq!(lib_both.len(), 344);
        let entrapment_both = lib_both
            .iter()
            .filter(|e| e.4 == GlycanRole::Entrapment)
            .count();
        assert_eq!(entrapment_both, 96);
    }

    #[test]
    fn test_glycan_library_tsv_errors_on_duplicate_and_unknown() {
        let dup_tsv = "HexNAc(2)Hex(5)\nHex(5)HexNAc(2)\n";
        assert!(
            RustGlycoSearchEngine::parse_glycan_library_tsv(dup_tsv, GlycanMode::NLinked, true)
                .is_err()
        );
        let unk_tsv = "HexNAc(2)Foo(1)\n";
        assert!(
            RustGlycoSearchEngine::parse_glycan_library_tsv(unk_tsv, GlycanMode::NLinked, true)
                .is_err()
        );
        let bad_params = GlycanSearchParameters {
            library: "nonexistent_preset_name".to_string(),
            mode: GlycanMode::NLinked,
            ..Default::default()
        };
        assert!(RustGlycoSearchEngine::generate_glycan_library_strict(&bad_params).is_err());
    }

    #[test]
    fn test_plant_xylose_composition_and_mass() {
        let comp = GlycanComposition::parse_shorthand("Hex(3)HexNAc(2)Fuc(1)Xyl(1)").unwrap();
        assert_eq!(comp.xyl, 1);
        assert_eq!(comp.dhex, 1);
        let expected_mass =
            3.0 * HEX_MASS + 2.0 * HEXNAC_MASS + 1.0 * DHEX_MASS + 1.0 * XYL_MASS;
        assert!((comp.monoisotopic_mass() - expected_mass).abs() < 1e-6);

        let plant_params = GlycanSearchParameters {
            library: "plant".to_string(),
            mode: GlycanMode::NLinked,
            ..Default::default()
        };
        let plant_lib =
            RustGlycoSearchEngine::generate_glycan_library_strict(&plant_params).unwrap();
        assert!(plant_lib.iter().any(|e| e.0.xyl > 0));
    }

    #[test]
    fn test_resolve_dissociation_mode_auto_dispatch() {
        let hcd_peaks = vec![
            (126.0550, 400.0),
            (138.0550, 900.0),
            (168.0655, 500.0),
            (186.0761, 450.0),
            (204.0867, 1000.0),
            (366.1395, 600.0),
        ];
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &hcd_peaks, 1000.0, 0.02, true),
            DissociationMode::TimsTofPasef
        );
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &hcd_peaks, 1000.0, 0.02, false),
            DissociationMode::SceHcd
        );
        let hcd2 = vec![(204.0867, 1000.0), (366.1395, 600.0)];
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &hcd2, 1000.0, 0.02, false),
            DissociationMode::Hcd
        );
        // Ion-trap CID: 0.5 Da tolerance
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &hcd2, 1000.0, 0.5, false),
            DissociationMode::Cid
        );
        // ETD: no oxonium ions, narrow tolerance, >= 8 peaks (with <180 m/z Orbitrap peaks)
        let mut etd_peaks = vec![(145.0, 50.0)];
        etd_peaks.extend((0..9).map(|i| (300.0 + (i as f64) * 80.0, 500.0)));
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &etd_peaks, 1000.0, 0.02, false),
            DissociationMode::Etd
        );
    }

    #[test]
    fn test_composition_conditional_neugc_vs_neuac_oxonium_gating() {
        let params = GlycanSearchParameters {
            mode: GlycanMode::NLinked,
            fragmentation_mode: DissociationMode::Hcd,
            min_oxonium_intensity: 0.02,
            require_core_fragments: true,
            min_fragment_score: 5.0,
            min_total_score: 10.0,
            oxonium_triage: true,
            fdr_threshold: 0.01,
            precursor_tol_ppm: 15.0,
            fragment_tol_ppm: 25.0,
            ..Default::default()
        };
        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let g_neuac = GlycanComposition::new(5, 4, 0, 1);
        let g_neugc = GlycanComposition {
            neugc: 1,
            ..GlycanComposition::new(5, 4, 0, 0)
        };
        // Precursor tuned to g_neugc so only the NeuGc oxonium gate distinguishes them if NeuGc lacks 308/290
        let precursor_mz_neuac =
            ((pep_mass + g_neuac.monoisotopic_mass()) / 2.0 + 1.00727646677) as f32;
        let engine = RustGlycoSearchEngine {
            params,
            glycans: vec![
                (
                    g_neuac,
                    g_neuac.monoisotopic_mass(),
                    g_neuac.to_verbose_string(),
                    "Sialylated",
                    GlycanRole::Target,
                ),
                (
                    g_neugc,
                    g_neugc.monoisotopic_mass(),
                    g_neugc.to_verbose_string(),
                    "Sialylated",
                    GlycanRole::Entrapment,
                ),
            ],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            glycan_entries: Vec::new(),
            glycan_linkages: Default::default(),
            o_peptides: Default::default(),
            multi_pairs: Vec::new(),
            library_report: library::LibraryLoadReport::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
                is_junction_sequon: false,
            }],
        };
        let y0 = pep_mass + 1.00727646677;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677;
        let b3 = (71.03711 + 71.03711 + 114.04293) + 1.00727646677;
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=2".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz_neuac,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses: vec![
                (138.0550 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (274.0921 - 1.0072765) as f32,
                (292.1027 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b3 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
            ],
            intensities: vec![400.0, 1000.0, 350.0, 600.0, 400.0, 300.0, 800.0, 900.0],
            charges: vec![1, 1, 1, 1, 1, 1, 1, 1],
            mobilities: vec![],
        };
        let psm_opt = engine.search_spectrum(&spec, "test.mgf").psm;
        let psm = psm_opt.expect("expected NeuAc PSM");
        assert_eq!(psm.glycan_role, "target");
    }

    #[test]
    fn test_search_spectrum_honors_da_fragment_tolerance() {
        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let glycan = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = glycan.monoisotopic_mass();
        let precursor_mz = ((pep_mass + glycan_mass) / 2.0 + 1.00727646677) as f32;

        // Shift Y0 and Y1 by +0.30 Da (typical low-res ion-trap CID offset, outside 20 ppm)
        let y0 = pep_mass + 1.00727646677 + 0.30;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677 + 0.30;
        let b2 = (71.03711 + 71.03711) + 1.00727646677 + 0.30;
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=3".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses: vec![
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b2 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
                500.0,
                600.0,
                700.0,
            ],
            intensities: vec![500.0, 400.0, 300.0, 800.0, 900.0, 100.0, 100.0, 100.0],
            charges: vec![1, 1, 1, 1, 1, 1, 1, 1],
            mobilities: vec![],
        };

        let make_engine = |da_opt: Option<f64>| RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::NLinked,
                fragmentation_mode: DissociationMode::Cid,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                oxonium_triage: false,
                fragment_tol_ppm: 20.0,
                fragment_tol_da: da_opt,
                ..Default::default()
            },
            glycans: vec![(
                glycan,
                glycan_mass,
                "Hex(5)HexNAc(2)".to_string(),
                "High-Mannose",
                GlycanRole::Target,
            )],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            glycan_entries: Vec::new(),
            glycan_linkages: Default::default(),
            o_peptides: Default::default(),
            multi_pairs: Vec::new(),
            library_report: library::LibraryLoadReport::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
                is_junction_sequon: false,
            }],
        };

        assert!(make_engine(None).search_spectrum(&spec, "cid.mgf").psm.is_none());
        assert!(make_engine(Some(0.5)).search_spectrum(&spec, "cid.mgf").psm.is_some());
    }

    #[test]
    fn test_etd_bypasses_y_core_prescreen() {
        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let glycan = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = glycan.monoisotopic_mass();
        let precursor_mz = ((pep_mass + glycan_mass) / 2.0 + 1.00727646677) as f32;

        let cz_frags = glycan.theoretical_cz_glyco_ions(pep_seq, 2);
        let mut masses: Vec<f32> = cz_frags
            .iter()
            .take(4)
            .map(|f| (f.mz - 1.0072765) as f32)
            .collect();
        while masses.len() < 8 {
            masses.push(400.0 + (masses.len() as f32) * 50.0);
        }
        masses.sort_by(|a, b| a.total_cmp(b));

        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=etd_1".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses,
            intensities: vec![900.0; 8],
            charges: vec![1; 8],
            mobilities: vec![],
        };

        let engine = RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::NLinked,
                fragmentation_mode: DissociationMode::Etd,
                oxonium_triage: true,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                precursor_tol_ppm: 15.0,
                fragment_tol_ppm: 25.0,
                ..Default::default()
            },
            glycans: vec![(
                glycan,
                glycan_mass,
                "Hex(5)HexNAc(2)".to_string(),
                "High-Mannose",
                GlycanRole::Target,
            )],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            glycan_entries: Vec::new(),
            glycan_linkages: Default::default(),
            o_peptides: Default::default(),
            multi_pairs: Vec::new(),
            library_report: library::LibraryLoadReport::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
                is_junction_sequon: false,
            }],
        };

        let psm_opt = engine.search_spectrum(&spec, "etd.mgf").psm;
        let psm = psm_opt.expect("ETD should match c/z glycopeptide without Y0/Y1 and without oxonium gate");
        assert_eq!(psm.peptide, "AANASK");
        assert!(psm.glycan_score > 0.0);
    }

    #[test]
    fn test_auto_dispatch_completeness() {
        let base = 1000.0;
        let tims = resolve_dissociation_mode(DissociationMode::Auto, &[(500.0, 1000.0)], base, 0.02, true);
        assert_eq!(tims, DissociationMode::TimsTofPasef);

        let cid = resolve_dissociation_mode(DissociationMode::Auto, &[(500.0, 1000.0)], base, 0.5, false);
        assert_eq!(cid, DissociationMode::Cid);

        let hcd_peaks = vec![(138.0550, 500.0), (204.0867, 1000.0), (500.0, 200.0)];
        let hcd = resolve_dissociation_mode(DissociationMode::Auto, &hcd_peaks, base, 0.02, false);
        assert_eq!(hcd, DissociationMode::Hcd);

        let sce_peaks = vec![
            (126.0550, 300.0),
            (138.0550, 500.0),
            (168.0655, 250.0),
            (204.0867, 1000.0),
            (366.1395, 400.0),
        ];
        let sce = resolve_dissociation_mode(DissociationMode::Auto, &sce_peaks, base, 0.02, false);
        assert_eq!(sce, DissociationMode::SceHcd);

        let etd_peaks = (0..10).map(|i| (120.0 + (i as f64) * 50.0, 500.0)).collect::<Vec<_>>();
        let etd = resolve_dissociation_mode(DissociationMode::Auto, &etd_peaks, base, 0.02, false);
        assert_eq!(etd, DissociationMode::Etd);
    }

    #[test]
    fn test_early_gate_outcomes_named_and_zero_alloc() {
        use crate::spectrum::{Precursor, ProcessedSpectrum};
        let base_engine = |mode: GlycanMode, ox_triage: bool| RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode,
                oxonium_triage: ox_triage,
                ..Default::default()
            },
            glycans: Vec::new(),
            glycan_linkages: Vec::new(),
            peptides: Vec::new(),
            o_peptides: Vec::new(),
            y_index: candidates::YComplementaryIndex::build(&[]),
            glytoucan_map: std::collections::HashMap::new(),
            glycan_entries: Vec::new(),
            library_report: library::LibraryLoadReport::default(),
            multi_pairs: Vec::new(),
        };
        let make_spec = |level: u8, n_peaks: usize, prec_mz: f32, inten: f32| ProcessedSpectrum {
            level,
            id: "s1".into(),
            file_id: 0,
            scan_start_time: 1.0,
            ion_injection_time: 1.0,
            precursors: if prec_mz > 0.0 {
                vec![Precursor {
                    mz: prec_mz,
                    charge: Some(2),
                    ..Default::default()
                }]
            } else {
                Vec::new()
            },
            masses: (0..n_peaks).map(|i| 200.0 + (i as f32) * 50.0).collect(),
            intensities: vec![inten; n_peaks],
            total_ion_current: inten * (n_peaks as f32),
            charges: vec![1; n_peaks],
            mobilities: Vec::new(),
        };

        let eng = base_engine(GlycanMode::NLinked, true);
        let o1 = eng.search_spectrum(&make_spec(1, 10, 800.0, 100.0), "t.mgf");
        assert_eq!(o1.gate, unassigned::EarlyGateOutcome::NotMs2);
        assert!(o1.evidence.is_none());

        let o2 = eng.search_spectrum(&make_spec(2, 5, 800.0, 100.0), "t.mgf");
        assert_eq!(o2.gate, unassigned::EarlyGateOutcome::TooFewPeaks);
        assert!(o2.evidence.is_none());

        let o3 = eng.search_spectrum(&make_spec(2, 10, 0.0, 100.0), "t.mgf");
        assert_eq!(o3.gate, unassigned::EarlyGateOutcome::MissingPrecursor);
        assert!(o3.evidence.is_none());

        let o4 = eng.search_spectrum(&make_spec(2, 10, 800.0, 0.0), "t.mgf");
        assert_eq!(o4.gate, unassigned::EarlyGateOutcome::ZeroBaseIntensity);
        assert!(o4.evidence.is_none());

        let o5 = eng.search_spectrum(&make_spec(2, 10, 800.0, 100.0), "t.mgf");
        assert_eq!(o5.gate, unassigned::EarlyGateOutcome::OxoniumTriageFailed);
        assert!(o5.evidence.is_none());

        // O-linked GlcNAc-dominant skip (138/144 ratio >= 3.0)
        let o_eng = base_engine(GlycanMode::OLinked, true);
        let mut glcnac_spec = make_spec(2, 10, 800.0, 100.0);
        let p = crate::mass::PROTON;
        glcnac_spec.masses = vec![138.0550 - p, 144.0655 - p, 204.0867 - p, 366.1395 - p, 500.0 - p, 600.0 - p, 700.0 - p, 800.0 - p];
        glcnac_spec.charges = vec![1; 8];
        glcnac_spec.intensities = vec![900.0, 100.0, 1000.0, 500.0, 100.0, 100.0, 100.0, 100.0];
        let o6 = o_eng.search_spectrum(&glcnac_spec, "t.mgf");
        assert_eq!(o6.gate, unassigned::EarlyGateOutcome::OLinkedGlcNacDominantSkip);
        assert!(o6.evidence.is_none());
    }

    #[test]
    fn test_etcid_identifies_cz_and_neutral_loss_without_oxonium() {
        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let glycan = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = glycan.monoisotopic_mass();
        let precursor_mz = ((pep_mass + glycan_mass) / 2.0 + 1.00727646677) as f32;

        let cz_frags = glycan.theoretical_cz_glyco_ions(pep_seq, 2);
        let nl_frags = glycan.theoretical_neutral_loss_ions(pep_mass + glycan_mass, 2);
        let mut masses: Vec<f32> = cz_frags
            .iter()
            .take(4)
            .chain(nl_frags.iter().take(2))
            .map(|f| (f.mz - 1.0072765) as f32)
            .collect();
        while masses.len() < 8 {
            masses.push(420.0 + (masses.len() as f32) * 55.0);
        }
        masses.sort_by(|a, b| a.total_cmp(b));

        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=etcid_1".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses,
            intensities: vec![900.0; 8],
            charges: vec![1; 8],
            mobilities: vec![],
        };

        let engine = RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::NLinked,
                fragmentation_mode: DissociationMode::Etcid,
                oxonium_triage: true,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                precursor_tol_ppm: 15.0,
                fragment_tol_ppm: 25.0,
                ..Default::default()
            },
            glycans: vec![(
                glycan,
                glycan_mass,
                "Hex(5)HexNAc(2)".to_string(),
                "High-Mannose",
                GlycanRole::Target,
            )],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            glycan_entries: Vec::new(),
            glycan_linkages: Default::default(),
            o_peptides: Default::default(),
            multi_pairs: Vec::new(),
            library_report: library::LibraryLoadReport::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
                is_junction_sequon: false,
            }],
        };

        let psm = engine
            .search_spectrum(&spec, "etcid.mgf")
            .psm
            .expect("ETciD should match c/z + neutral-loss glycopeptide without oxonium ions");
        assert_eq!(psm.dissociation_mode, "etcid");
        assert_eq!(psm.peptide, "AANASK");
    }

    #[test]
    fn test_t04_list_on_zero_feedback_and_captures_rejected_near_miss() {
        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let glycan = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = glycan.monoisotopic_mass();
        let precursor_mz = ((pep_mass + glycan_mass) / 2.0 + 1.00727646677) as f32;
        let y0 = pep_mass + 1.00727646677;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677;
        let b2 = (71.03711 + 71.03711) + 1.00727646677;
        let b3 = (71.03711 + 71.03711 + 114.04293) + 1.00727646677;
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=t04".to_string(),
            file_id: 0,
            scan_start_time: 5.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                ..Default::default()
            }],
            masses: vec![
                (138.0550 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b2 - 1.0072765) as f32,
                (b3 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
                700.0,
            ],
            intensities: vec![500.0, 1000.0, 500.0, 300.0, 300.0, 800.0, 900.0, 100.0],
            charges: vec![1; 8],
            mobilities: vec![],
        };

        let make_eng = |collect: bool, min_total_score: f64| RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::NLinked,
                fragmentation_mode: DissociationMode::Hcd,
                min_oxonium_intensity: 0.02,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score,
                oxonium_triage: true,
                precursor_tol_ppm: 15.0,
                fragment_tol_ppm: 25.0,
                unassigned_spectra: collect,
                ..Default::default()
            },
            glycans: vec![(
                glycan,
                glycan_mass,
                "Hex(5)HexNAc(2)".to_string(),
                "High-Mannose",
                GlycanRole::Target,
            )],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            glycan_entries: Vec::new(),
            glycan_linkages: Default::default(),
            o_peptides: Default::default(),
            multi_pairs: Vec::new(),
            library_report: library::LibraryLoadReport::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
                is_junction_sequon: false,
            }],
        };

        // Accepted spectrum: list-on PSM is identical to list-off (zero feedback).
        let off_acc = make_eng(false, 12.0).search_spectrum(&spec, "t.mgf");
        let on_acc = make_eng(true, 12.0).search_spectrum(&spec, "t.mgf");
        assert!(off_acc.evidence.is_none());
        assert!(on_acc.evidence.is_none());
        let p_off = off_acc.psm.expect("off PSM");
        let p_on = on_acc.psm.expect("on PSM");
        assert_eq!(p_off.peptide, p_on.peptide);
        assert_eq!(p_off.glycan_composition, p_on.glycan_composition);
        assert_eq!(p_off.score, p_on.score);
        assert_eq!(p_off.delta_score, p_on.delta_score);
        assert_eq!(p_off.glycan_score, p_on.glycan_score);
        assert_eq!(p_off.peptide_score, p_on.peptide_score);
        assert_eq!(p_off.frag_score, p_on.frag_score);

        // Rejected spectrum: list-off has no evidence; list-on records named killing gate + near-miss.
        let off_rej = make_eng(false, 99999.0).search_spectrum(&spec, "t.mgf");
        let on_rej = make_eng(true, 99999.0).search_spectrum(&spec, "t.mgf");
        assert!(off_rej.psm.is_none() && off_rej.evidence.is_none());
        assert!(on_rej.psm.is_none());
        let ev = on_rej.evidence.expect("list-on must capture evidence");
        assert_eq!(ev.killing_gate, unassigned::KillingGate::MinTotalScore);
        assert_eq!(ev.cause_code, unassigned::CauseCode::ScoreBelowThreshold);
        let nm = ev.near_miss.expect("near-miss candidate recorded");
        assert_eq!(nm.peptide.as_deref(), Some("AANASK"));
        assert_eq!(nm.composition.as_deref(), Some("Hex(5)HexNAc(2)"));
    }

    #[test]
    fn test_t17_both_mode_o_pool_never_bleeds_onto_n_sequon() {
        let pep_seq = "AANASSK"; // Has both N-sequon (N3) and S/T sites (S5, S6)
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let g_o = GlycanComposition::new(1, 1, 0, 0); // Core-1 O-glycan
        let g_mass = g_o.monoisotopic_mass();
        let precursor_mz = ((pep_mass + g_mass) / 2.0 + 1.00727646677) as f32;
        let y0 = pep_mass + 1.00727646677;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677;
        let b2 = (71.03711 + 71.03711) + 1.00727646677;
        let b3 = (71.03711 + 71.03711 + 114.04293) + 1.00727646677;
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=t17".to_string(),
            file_id: 0,
            scan_start_time: 5.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                ..Default::default()
            }],
            masses: vec![
                (138.0550 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b2 - 1.0072765) as f32,
                (b3 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
                700.0,
            ],
            intensities: vec![500.0, 1000.0, 500.0, 300.0, 350.0, 800.0, 900.0, 100.0],
            charges: vec![1; 8],
            mobilities: vec![],
        };

        let engine = RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::Both,
                fragmentation_mode: DissociationMode::Hcd,
                min_oxonium_intensity: 0.02,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                oxonium_triage: true,
                precursor_tol_ppm: 15.0,
                fragment_tol_ppm: 25.0,
                ..Default::default()
            },
            glycans: vec![(
                g_o,
                g_mass,
                g_o.to_verbose_string(),
                "Core-1",
                GlycanRole::Target,
            )],
            glycan_linkages: vec![library::LinkageClass::O],
            glycan_entries: Vec::new(),
            peptides: Vec::new(),
            o_peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 4,
                is_junction_sequon: false,
            }],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            library_report: library::LibraryLoadReport::default(),
            multi_pairs: Vec::new(),
        };

        let psm = engine.search_spectrum(&spec, "t17.mgf").psm.expect("expected O-pool PSM");
        assert_eq!(psm.linkage_class, "O");
        assert_eq!(psm.pool_origin, "O");
        assert!(
            matches!(psm.glycosite_pos.chars().next(), Some('S' | 'T')),
            "O-pool PSM bled onto N sequon: {}",
            psm.glycosite_pos
        );
    }

    #[test]
    fn test_t20_merge_protein_lists_and_decoy_junction_labels() {
        let mut p = "P3;P1".to_string();
        merge_protein_lists(&mut p, "P2;P1;");
        assert_eq!(p, "P1;P2;P3");

        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let glycan = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = glycan.monoisotopic_mass();
        let precursor_mz = ((pep_mass + glycan_mass) / 2.0 + 1.00727646677) as f32;
        let y0 = pep_mass + 1.00727646677;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677;
        let b3 = (71.03711 + 71.03711 + 114.04293) + 1.00727646677;
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=t20".to_string(),
            file_id: 0,
            scan_start_time: 5.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                ..Default::default()
            }],
            masses: vec![
                (138.0550 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b3 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
                600.0,
                700.0,
            ],
            intensities: vec![500.0, 1000.0, 500.0, 350.0, 800.0, 900.0, 100.0, 100.0],
            charges: vec![1; 8],
            mobilities: vec![],
        };

        let make_eng = |decoy: bool, junction: bool| RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::NLinked,
                fragmentation_mode: DissociationMode::Hcd,
                min_oxonium_intensity: 0.02,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                oxonium_triage: true,
                precursor_tol_ppm: 15.0,
                fragment_tol_ppm: 25.0,
                ..Default::default()
            },
            glycans: vec![(
                glycan,
                glycan_mass,
                glycan.to_verbose_string(),
                "High-Mannose",
                GlycanRole::Target,
            )],
            glycan_linkages: vec![library::LinkageClass::N],
            glycan_entries: Vec::new(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: if decoy { "rev_P1".to_string() } else { "P1".to_string() },
                decoy,
                site_index: 2,
                is_junction_sequon: junction,
            }],
            o_peptides: Vec::new(),
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            library_report: library::LibraryLoadReport::default(),
            multi_pairs: Vec::new(),
        };

        let decoy_psm = make_eng(true, false).search_spectrum(&spec, "t20.mgf").psm.expect("decoy PSM");
        assert_eq!(decoy_psm.localization_level, "Decoy");
        assert_eq!(decoy_psm.localization_prob, 0.0);

        let junc_psm = make_eng(false, true).search_spectrum(&spec, "t20.mgf").psm.expect("junction PSM");
        assert_eq!(junc_psm.localization_level, "JunctionUnlocalized");
        assert_eq!(junc_psm.localization_prob, 0.0);
    }

    #[test]
    fn test_t19_unassigned_fucose_preserved_and_o_only_oo_pair_uses_peptides_pool() {
        // 1. Fucosylated glycan with no Y1+Fuc and no m/z 512 must report "Unassigned"
        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let g_fuc = GlycanComposition::new(5, 2, 1, 0);
        let g_mass = g_fuc.monoisotopic_mass();
        let precursor_mz = ((pep_mass + g_mass) / 2.0 + 1.00727646677) as f32;
        let y0 = pep_mass + 1.00727646677;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677;
        let b3 = (71.03711 + 71.03711 + 114.04293) + 1.00727646677;
        let spec_fuc = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=t19_fuc".to_string(),
            file_id: 0,
            scan_start_time: 5.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                ..Default::default()
            }],
            masses: vec![
                (138.0550 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b3 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
                600.0,
                700.0,
            ],
            intensities: vec![500.0, 1000.0, 500.0, 350.0, 800.0, 900.0, 100.0, 100.0],
            charges: vec![1; 8],
            mobilities: vec![],
        };
        let eng_fuc = RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::NLinked,
                fragmentation_mode: DissociationMode::Hcd,
                min_oxonium_intensity: 0.02,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                oxonium_triage: true,
                precursor_tol_ppm: 15.0,
                fragment_tol_ppm: 25.0,
                ..Default::default()
            },
            glycans: vec![(
                g_fuc,
                g_mass,
                g_fuc.to_verbose_string(),
                "Fucosylated",
                GlycanRole::Target,
            )],
            glycan_linkages: vec![library::LinkageClass::N],
            glycan_entries: Vec::new(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "P1".to_string(),
                decoy: false,
                site_index: 2,
                is_junction_sequon: false,
            }],
            o_peptides: Vec::new(),
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            library_report: library::LibraryLoadReport::default(),
            multi_pairs: Vec::new(),
        };
        let psm_fuc = eng_fuc.search_spectrum(&spec_fuc, "t19.mgf").psm.expect("fuc PSM");
        assert_eq!(psm_fuc.fucosylation_isomer, "Unassigned");

        // 2. O-only mode with max_glycans=2 (O+O) searches self.peptides (not empty o_peptides)
        let o_seq = "ATGSGTKR";
        let o_mass =
            o_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let g_o = GlycanComposition::new(1, 1, 0, 0);
        let comb = GlycanComposition::new(2, 2, 0, 0);
        let tot_g = 2.0 * g_o.monoisotopic_mass();
        let o_prec_mz = ((o_mass + tot_g) / 2.0 + 1.00727646677) as f32;
        let oy0 = o_mass + 1.00727646677;
        let oy1 = o_mass + HEXNAC_MASS + 1.00727646677;
        let ob3 = (71.03711 + 101.047679 + 57.021464) + 1.00727646677;
        let spec_oo = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=t19_oo".to_string(),
            file_id: 0,
            scan_start_time: 5.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: o_prec_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                ..Default::default()
            }],
            masses: vec![
                (144.0655 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (ob3 - 1.0072765) as f32,
                (oy0 - 1.0072765) as f32,
                (oy1 - 1.0072765) as f32,
                600.0,
                700.0,
            ],
            intensities: vec![900.0, 1000.0, 500.0, 350.0, 800.0, 900.0, 100.0, 100.0],
            charges: vec![1; 8],
            mobilities: vec![],
        };
        let eng_oo = RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::OLinked,
                fragmentation_mode: DissociationMode::Hcd,
                min_oxonium_intensity: 0.02,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                oxonium_triage: true,
                precursor_tol_ppm: 15.0,
                fragment_tol_ppm: 25.0,
                max_glycans: 2,
                ..Default::default()
            },
            glycans: vec![(g_o, g_o.monoisotopic_mass(), g_o.to_verbose_string(), "Core-1", GlycanRole::Target)],
            glycan_linkages: vec![library::LinkageClass::O],
            glycan_entries: Vec::new(),
            peptides: vec![IndexedGlycoPeptide {
                mass: o_mass,
                sequence: o_seq.to_string(),
                proteins: "P2".to_string(),
                decoy: false,
                site_index: 1,
                is_junction_sequon: false,
            }],
            o_peptides: Vec::new(), // deliberately empty as in standalone OLinked mode
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            library_report: library::LibraryLoadReport::default(),
            multi_pairs: vec![MultiGlycanPair {
                g1_idx: 0,
                g2_idx: 0,
                combined: comb,
                total_mass: tot_g,
                is_n_plus_o: false,
                label: "Hex(1)HexNAc(1)+Hex(1)HexNAc(1)".to_string(),
            }],
        };
        let psm_oo = eng_oo.search_spectrum(&spec_oo, "t19_oo.mgf").psm.expect("O+O PSM");
        assert_eq!(psm_oo.glycan_count, 2);
        assert_eq!(psm_oo.pool_origin, "O+O");
    }

    #[test]
    fn test_experimental_features_default_off_and_reported() {
        let default_params = GlycanSearchParameters::default();
        assert!(
            default_params.experimental_features_active().is_empty(),
            "defaults must keep all experimental features off"
        );

        let all_on = GlycanSearchParameters {
            max_glycans: 2,
            open_delta_search: true,
            allow_sialic_loss: true,
            allow_truncated_n_core: true,
            include_unoccupied: true,
            fragmentation_mode: DissociationMode::TimsTofPasef,
            ..Default::default()
        };
        let active = all_on.experimental_features_active();
        for expected in [
            "max_glycans>=2",
            "open_delta_search",
            "allow_sialic_loss",
            "allow_truncated_n_core",
            "include_unoccupied",
            "fragmentation_mode:timstof_pasef",
        ] {
            assert!(active.contains(&expected), "missing {expected} in {active:?}");
        }

        let ai_etd = GlycanSearchParameters {
            fragmentation_mode: DissociationMode::AiEtd,
            ..Default::default()
        };
        assert_eq!(ai_etd.experimental_features_active(), vec!["fragmentation_mode:ai_etd"]);

        let auto_mode = GlycanSearchParameters {
            fragmentation_mode: DissociationMode::Auto,
            ..Default::default()
        };
        assert_eq!(auto_mode.experimental_features_active(), vec!["fragmentation_mode:auto"]);
    }

    #[test]
    fn test_oxonium_only_spectrum_rejected_without_core_or_backbone() {
        let comp = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = comp.monoisotopic_mass();
        let pep_seq = "PEPTIDENSSTLR";
        let pep_mass: f64 = pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let proton = crate::mass::PROTON as f64;
        let prec_mz = ((pep_mass + glycan_mass) / 2.0 + proton) as f32;
        let glycan_entry = vec![(comp, glycan_mass, comp.to_verbose_string(), "High-mannose", GlycanRole::Target)];
        let engine = RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::NLinked,
                fragmentation_mode: DissociationMode::Hcd,
                oxonium_triage: true,
                require_core_fragments: true,
                min_oxonium_intensity: 0.01,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                ..Default::default()
            },
            glycans: glycan_entry.clone(),
            glycan_linkages: vec![library::LinkageClass::N],
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "P00001".to_string(),
                decoy: false,
                site_index: 6,
                is_junction_sequon: false,
            }],
            o_peptides: Vec::new(),
            y_index: candidates::YComplementaryIndex::build(&glycan_entry),
            glytoucan_map: std::collections::HashMap::new(),
            glycan_entries: Vec::new(),
            library_report: library::LibraryLoadReport::default(),
            multi_pairs: Vec::new(),
        };
        // Intense oxonium-only spectrum (zero Y0/Y1 core ions and zero b/y backbone ions)
        let ox_mzs: [f64; 8] = [138.055, 168.066, 186.076, 204.0867, 274.092, 292.1027, 366.1395, 657.2349];
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "ox_only_1".into(),
            file_id: 0,
            scan_start_time: 1.0,
            ion_injection_time: 1.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: prec_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                ..Default::default()
            }],
            masses: ox_mzs.iter().map(|&mz| (mz - proton) as f32).collect(),
            intensities: vec![10000.0; ox_mzs.len()],
            total_ion_current: 80000.0,
            charges: vec![1; ox_mzs.len()],
            mobilities: Vec::new(),
        };
        let outcome = engine.search_spectrum(&spec, "ox_only.mgf");
        assert!(
            outcome.psm.is_none(),
            "oxonium-only spectrum must never produce a PSM without core Y or backbone evidence"
        );
    }

    #[test]
    fn test_extract_matched_ions_emits_c_and_z_for_ethcd() {
        let comp = GlycanComposition::new(1, 1, 0, 0);
        let pep_seq = "AASATPTK"; // O-site S at index 2 (1-based S3)
        let proton = crate::mass::PROTON as f64;
        let nh3 = 17.02654910;
        let z_dot_offset = 1.99184055;
        let gm = comp.monoisotopic_mass();

        // Bare c2 (AA + NH3) and glycan-retaining c3+G (AAS + NH3 + G)
        let c2_mz = RustGlycoSearchEngine::aa_residue_mass(b'A') * 2.0 + nh3 + proton;
        let c3g_mz = RustGlycoSearchEngine::aa_residue_mass(b'A') * 2.0
            + RustGlycoSearchEngine::aa_residue_mass(b'S')
            + nh3
            + gm
            + proton;
        // Bare z2 (TK + z_dot_offset)
        let z2_mz = RustGlycoSearchEngine::aa_residue_mass(b'T')
            + RustGlycoSearchEngine::aa_residue_mass(b'K')
            + z_dot_offset
            + proton;

        let engine = RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::OLinked,
                fragmentation_mode: DissociationMode::Ethcd,
                fragment_tol_ppm: 20.0,
                ..Default::default()
            },
            glycans: Vec::new(),
            glycan_linkages: Vec::new(),
            peptides: Vec::new(),
            o_peptides: Vec::new(),
            y_index: candidates::YComplementaryIndex::build(&[]),
            glytoucan_map: std::collections::HashMap::new(),
            glycan_entries: Vec::new(),
            library_report: library::LibraryLoadReport::default(),
            multi_pairs: Vec::new(),
        };
        let psm = GlycanPSMRecord {
            file: "ethcd.mzML".to_string(),
            scan: "100".to_string(),
            peptide: pep_seq.to_string(),
            glycan_composition: comp.to_verbose_string(),
            glycosite_pos: "S3".to_string(),
            charge: 2,
            dissociation_mode: "ethcd".to_string(),
            pep_mass: pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684,
            ..Default::default()
        };
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "100".into(),
            file_id: 0,
            scan_start_time: 1.0,
            ion_injection_time: 1.0,
            precursors: Vec::new(),
            masses: vec![(c2_mz - proton) as f32, (c3g_mz - proton) as f32, (z2_mz - proton) as f32],
            intensities: vec![500.0, 400.0, 600.0],
            total_ion_current: 1500.0,
            charges: vec![1, 1, 1],
            mobilities: Vec::new(),
        };
        let rows = engine.extract_matched_ions_for_psm(&spec, &psm);
        let labels: Vec<&str> = rows.iter().map(|r| r.ion_label.as_str()).collect();
        assert!(rows.iter().any(|r| r.ion_series == "c" && r.ion_label == "c2^1"), "missing c2^1 in {labels:?}");
        assert!(rows.iter().any(|r| r.ion_series == "c" && r.ion_label == "c3+G^1"), "missing c3+G^1 in {labels:?}");
        assert!(rows.iter().any(|r| r.ion_series == "z" && r.ion_label == "z2^1"), "missing z2^1 in {labels:?}");
    }
}
