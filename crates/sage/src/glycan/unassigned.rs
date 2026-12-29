//! Unassigned spectra outcome types, evidence tiers, pure classifier, and denominator accounting.
//!
//! Expands Wave 1 `T02` (`EarlyGateOutcome`, `SpectrumOutcome`) with Wave 2 `T03`:
//! - `UnassignedCategory`: 8 mutually exclusive primary categories (compiler-enforced enum).
//! - `GlycanTier` (`G0–G3`) / `PeptideTier` (`P0–P3`).
//! - `FragmentFamilies` with explicit `SignalObservability` (`observed` / `absent` / `not_observable`).
//! - Pure `classify(evidence, regime) -> Option<UnassignedCategory>` (no spectrum, engine, or I/O).
//! - `UnassignedRow::from_evidence` enforcing never-say rules (no site/protein/topology overclaiming).
//! - `DenominatorSummary` enforcing `identified + listed + no_evidence + unjudgeable == total_ms2`.
//!
//! When the unassigned spectra list is off, `SpectrumOutcome::evidence` is always `None` (zero allocation).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::{DissociationMode, GlycanPSMRecord};

/// Named outcome for every spectrum entering `search_spectrum_with_ms1`.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EarlyGateOutcome {
    NotMs2,
    TooFewPeaks,
    MissingPrecursor,
    ZeroBaseIntensity,
    OxoniumTriageFailed,
    OLinkedGlcNacDominantSkip,
    CandidateExhausted,
    Accepted,
}

impl EarlyGateOutcome {
    /// Canonical snake_case label for TSV and metadata output.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NotMs2 => "not_ms2",
            Self::TooFewPeaks => "too_few_peaks",
            Self::MissingPrecursor => "missing_precursor",
            Self::ZeroBaseIntensity => "zero_base_intensity",
            Self::OxoniumTriageFailed => "oxonium_triage_failed",
            Self::OLinkedGlcNacDominantSkip => "o_linked_glcnac_dominant_skip",
            Self::CandidateExhausted => "candidate_exhausted",
            Self::Accepted => "accepted",
        }
    }
}

/// Exactly one primary category per listed unassigned spectrum (compiler-enforced enum).
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum UnassignedCategory {
    GlycanEvidencePeptideMissing,
    CompositionSolvedPeptideMissing,
    PeptideEvidenceGlycanUnsolved,
    BothPartialNearMiss,
    LocalisationOnlyAmbiguous,
    NoPeptidePhysics,
    GateRemovedOrSkipped,
    LowQualityUnjudgeable,
}

impl UnassignedCategory {
    /// Canonical snake_case label for TSV and summary output.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::GlycanEvidencePeptideMissing => "glycan_evidence_peptide_missing",
            Self::CompositionSolvedPeptideMissing => "composition_solved_peptide_missing",
            Self::PeptideEvidenceGlycanUnsolved => "peptide_evidence_glycan_unsolved",
            Self::BothPartialNearMiss => "both_partial_near_miss",
            Self::LocalisationOnlyAmbiguous => "localisation_only_ambiguous",
            Self::NoPeptidePhysics => "no_peptide_physics",
            Self::GateRemovedOrSkipped => "gate_removed_or_skipped",
            Self::LowQualityUnjudgeable => "low_quality_unjudgeable",
        }
    }
}

/// Glycan evidence certainty tier (`G0` = none, `G3` = arithmetic/composition solved).
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum GlycanTier {
    #[default]
    G0,
    G1,
    G2,
    G3,
}

impl GlycanTier {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::G0 => "G0",
            Self::G1 => "G1",
            Self::G2 => "G2",
            Self::G3 => "G3",
        }
    }

    pub fn parse_str(raw: &str) -> Result<Self, String> {
        match raw.trim().to_ascii_uppercase().as_str() {
            "G0" => Ok(Self::G0),
            "G1" => Ok(Self::G1),
            "G2" => Ok(Self::G2),
            "G3" => Ok(Self::G3),
            other => Err(format!(
                "Invalid glycan tier '{other}'; expected one of G0, G1, G2, G3"
            )),
        }
    }
}

/// Peptide evidence proximity tier (`P0` = none, `P3` = strong sequence-resolved candidate).
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum PeptideTier {
    #[default]
    P0,
    P1,
    P2,
    P3,
}

impl PeptideTier {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::P0 => "P0",
            Self::P1 => "P1",
            Self::P2 => "P2",
            Self::P3 => "P3",
        }
    }
}

/// Explicit observability distinction: `NotObservable` must never be collapsed to `Absent`.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SignalObservability {
    Observed,
    Absent,
    #[default]
    NotObservable,
}

impl SignalObservability {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Observed => "observed",
            Self::Absent => "absent",
            Self::NotObservable => "not_observable",
        }
    }

    /// Empty field encodes `not_observable` per unassigned-spectra TSV schema.
    pub fn as_tsv_presence(self) -> &'static str {
        match self {
            Self::Observed => "1",
            Self::Absent => "0",
            Self::NotObservable => "",
        }
    }
}

/// Domon & Costello / peptide fragment families with regime-aware observability.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct FragmentFamilies {
    pub oxonium_b: SignalObservability,
    pub y0_y1_ladder: SignalObservability,
    pub neutral_losses: SignalObservability,
    pub peptide_by: SignalObservability,
    pub peptide_cz: SignalObservability,
    pub precursor_arithmetic: SignalObservability,
}

impl FragmentFamilies {
    /// Resolve raw boolean detections against the physical observability of `mode`.
    /// Never reports an unobservable family as `Absent`.
    #[allow(clippy::too_many_arguments)]
    pub fn resolve_for_regime(
        mode: DissociationMode,
        ion_trap_low_mass_cutoff: bool,
        raw_oxonium: bool,
        raw_y: bool,
        raw_nl: bool,
        raw_by: bool,
        raw_cz: bool,
        raw_prec_arith: bool,
    ) -> Self {
        let obs = |present: bool, observable: bool| -> SignalObservability {
            if present {
                SignalObservability::Observed
            } else if observable {
                SignalObservability::Absent
            } else {
                SignalObservability::NotObservable
            }
        };

        let oxonium_observable = match mode {
            DissociationMode::Etd | DissociationMode::AiEtd | DissociationMode::Etcid => false,
            DissociationMode::Cid => !ion_trap_low_mass_cutoff,
            DissociationMode::Hcd
            | DissociationMode::SceHcd
            | DissociationMode::Ethcd
            | DissociationMode::TimsTofPasef
            | DissociationMode::Auto => true,
        };
        let by_observable = match mode {
            DissociationMode::Etd | DissociationMode::AiEtd => false,
            DissociationMode::Hcd
            | DissociationMode::SceHcd
            | DissociationMode::Cid
            | DissociationMode::Ethcd
            | DissociationMode::Etcid
            | DissociationMode::TimsTofPasef
            | DissociationMode::Auto => true,
        };
        let cz_observable = matches!(
            mode,
            DissociationMode::Etd
                | DissociationMode::AiEtd
                | DissociationMode::Ethcd
                | DissociationMode::Etcid
                | DissociationMode::Auto
        );

        Self {
            oxonium_b: obs(raw_oxonium, oxonium_observable),
            y0_y1_ladder: obs(raw_y, true),
            neutral_losses: obs(raw_nl, true),
            peptide_by: obs(raw_by, by_observable),
            peptide_cz: obs(raw_cz, cz_observable),
            precursor_arithmetic: obs(raw_prec_arith, true),
        }
    }
}

/// Scaffold-agnostic attachment class reserved across glycoprotein and non-protein glycoconjugates.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AttachmentClass {
    N,
    O,
    Gpi,
    Lipid,
    Other,
    #[default]
    Unknown,
}

impl AttachmentClass {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::N => "N",
            Self::O => "O",
            Self::Gpi => "GPI",
            Self::Lipid => "lipid",
            Self::Other => "other",
            Self::Unknown => "unknown",
        }
    }
}

/// Named gate that stopped a spectrum from becoming an accepted glycopeptide PSM.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum KillingGate {
    #[default]
    None,
    NotMs2,
    TooFewPeaks,
    MissingPrecursor,
    ZeroBaseIntensity,
    OxoniumTriage,
    OLinkedGlcNacDominant,
    NoMassMatch,
    YCorePrefilter,
    BackboneGate,
    MinFragmentScore,
    MinTotalScore,
    FdrCut,
    LocalizationAmbiguous,
}

impl KillingGate {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::NotMs2 => "not_ms2",
            Self::TooFewPeaks => "too_few_peaks",
            Self::MissingPrecursor => "missing_precursor",
            Self::ZeroBaseIntensity => "zero_base_intensity",
            Self::OxoniumTriage => "oxonium_triage",
            Self::OLinkedGlcNacDominant => "o_linked_glcnac_dominant",
            Self::NoMassMatch => "no_mass_match",
            Self::YCorePrefilter => "y_core_prefilter",
            Self::BackboneGate => "backbone_gate",
            Self::MinFragmentScore => "min_fragment_score",
            Self::MinTotalScore => "min_total_score",
            Self::FdrCut => "fdr_cut",
            Self::LocalizationAmbiguous => "localization_ambiguous",
        }
    }
}

/// Secondary diagnostic cause code explaining why no identification was accepted.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CauseCode {
    #[default]
    Unresolved,
    InsufficientSpectralQuality,
    RegimeBlindToDecidingIons,
    GateFiltered,
    PeptideNotInDatabase,
    GlycanNotInLibrary,
    ScoreBelowThreshold,
    FailedFdr,
    SiteOrLinkageAmbiguous,
    NonPeptideGlycoconjugateCandidate,
}

impl CauseCode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Unresolved => "unresolved",
            Self::InsufficientSpectralQuality => "insufficient_spectral_quality",
            Self::RegimeBlindToDecidingIons => "regime_blind_to_deciding_ions",
            Self::GateFiltered => "gate_filtered",
            Self::PeptideNotInDatabase => "peptide_not_in_database",
            Self::GlycanNotInLibrary => "glycan_not_in_library",
            Self::ScoreBelowThreshold => "score_below_threshold",
            Self::FailedFdr => "failed_fdr",
            Self::SiteOrLinkageAmbiguous => "site_or_linkage_ambiguous",
            Self::NonPeptideGlycoconjugateCandidate => "non_peptide_glycoconjugate_candidate",
        }
    }
}

/// Best rejected candidate retained solely for diagnostic reporting (never fed back into scoring/FDR).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct NearMissCandidate {
    pub peptide: Option<String>,
    pub composition: Option<String>,
    pub score: Option<f64>,
    pub delta_mass_da: Option<f64>,
    pub attachment_class: AttachmentClass,
    pub glytoucan_accession: Option<String>,
}

/// Flag-gated evidence container (always `None` when the unassigned list is disabled).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct UnassignedEvidence {
    pub gate: Option<EarlyGateOutcome>,
    pub glycan_tier: GlycanTier,
    pub peptide_tier: PeptideTier,
    pub families: FragmentFamilies,
    pub composition_solved_by_arithmetic: bool,
    pub localization_only_ambiguous: bool,
    /// Number of independent non-peptide diagnostic evidence lines (e.g. glycan + ceramide/lipid).
    /// `NoPeptidePhysics` requires `>= 2`; oxonium alone is never sufficient.
    pub non_peptide_diagnostic_lines: u8,
    pub non_peptide_attachment_hint: AttachmentClass,
    pub killing_gate: KillingGate,
    pub cause_code: CauseCode,
    pub near_miss: Option<NearMissCandidate>,
    pub ion_trap_low_mass_cutoff: bool,
    pub near_miss_is_decoy: bool,
    pub near_miss_is_entrapment: bool,
    pub shifted_oxonium_positive: bool,
    pub oxonium_count: usize,
}

/// False-evidence control metrics reported beside every unassigned list count (`T06`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct FalseEvidenceControl {
    pub method: String,
    pub decoy_control_enabled: bool,
    pub shifted_oxonium_null_hits: usize,
    pub decoy_near_miss_count: usize,
    pub entrapment_near_miss_count: usize,
    pub decoy_psm_scans: usize,
    pub estimated_false_evidence_rate: f64,
    pub shifted_oxonium_null_rate: Option<f64>,
}

/// Jeffreys continuity-corrected rate `(k + 0.5) / (n + 0.5)` rounded UP at 5 decimal places.
/// Never emits exact `0.0`.
#[inline]
pub fn jeffreys_rate_ceil_5dp(hits: usize, denom: usize) -> f64 {
    let raw = ((hits as f64) + 0.5) / ((denom.max(1) as f64) + 0.5);
    let rounded = (raw * 100_000.0).ceil() / 100_000.0;
    rounded.clamp(0.00001, 1.0)
}

/// Compute per-file/regime false-evidence rate beside every list count (never bare counts).
pub fn compute_false_evidence_control(
    decoy_control_enabled: bool,
    total_ms2: usize,
    listed: usize,
    shifted_oxonium_null_hits: usize,
    decoy_near_miss_count: usize,
    entrapment_near_miss_count: usize,
    decoy_psm_scans: usize,
) -> FalseEvidenceControl {
    let reuse_hits = decoy_near_miss_count.saturating_add(entrapment_near_miss_count);
    let (method, control_hits, shifted_null_rate) = if decoy_control_enabled {
        (
            "shifted_oxonium_plus_entrapment_decoy_reuse".to_string(),
            reuse_hits.saturating_add(shifted_oxonium_null_hits),
            Some(jeffreys_rate_ceil_5dp(shifted_oxonium_null_hits, total_ms2)),
        )
    } else {
        (
            "entrapment_decoy_reuse_only".to_string(),
            reuse_hits,
            None,
        )
    };
    let estimated_false_evidence_rate = jeffreys_rate_ceil_5dp(control_hits, listed);
    FalseEvidenceControl {
        method,
        decoy_control_enabled,
        shifted_oxonium_null_hits,
        decoy_near_miss_count,
        entrapment_near_miss_count,
        decoy_psm_scans,
        estimated_false_evidence_rate,
        shifted_oxonium_null_rate: shifted_null_rate,
    }
}

/// Count empirical null oxonium hits using a non-biological `+11.0 Da` shift on the 18-plex panel.
pub fn count_shifted_oxonium_null(
    peaks: &[(f64, f64)],
    base_intensity: f64,
    frag_ppm: f64,
    frag_tol_da: Option<f64>,
    min_ox_rel: f64,
) -> usize {
    if peaks.is_empty() || base_intensity <= 0.0 {
        return 0;
    }
    const SHIFT_DA: f64 = 11.0;
    let mut hits = 0usize;
    for &ox in &super::triage::DIAGNOSTIC_OXONIUM_IONS_18PLEX {
        let target = ox + SHIFT_DA;
        let tol = frag_tol_da.unwrap_or_else(|| (target * frag_ppm * 1e-6).max(0.002));
        let lo = target - tol;
        let hi = target + tol;
        let idx = peaks.partition_point(|&(mz, _)| mz < lo);
        let mut max_i = 0.0_f64;
        for &(mz, inten) in &peaks[idx..] {
            if mz > hi {
                break;
            }
            if inten > max_i {
                max_i = inten;
            }
        }
        if (max_i / base_intensity) >= min_ox_rel {
            hits += 1;
        }
    }
    hits
}

impl UnassignedEvidence {
    /// Helper for lightweight early-gate evidence when list mode is active.
    pub fn from_early_gate(gate: EarlyGateOutcome) -> Self {
        let (killing_gate, cause_code) = match gate {
            EarlyGateOutcome::NotMs2 => {
                (KillingGate::NotMs2, CauseCode::InsufficientSpectralQuality)
            }
            EarlyGateOutcome::TooFewPeaks => {
                (KillingGate::TooFewPeaks, CauseCode::InsufficientSpectralQuality)
            }
            EarlyGateOutcome::MissingPrecursor => {
                (KillingGate::MissingPrecursor, CauseCode::InsufficientSpectralQuality)
            }
            EarlyGateOutcome::ZeroBaseIntensity => {
                (KillingGate::ZeroBaseIntensity, CauseCode::InsufficientSpectralQuality)
            }
            EarlyGateOutcome::OxoniumTriageFailed => {
                (KillingGate::OxoniumTriage, CauseCode::GateFiltered)
            }
            EarlyGateOutcome::OLinkedGlcNacDominantSkip => {
                (KillingGate::OLinkedGlcNacDominant, CauseCode::GateFiltered)
            }
            EarlyGateOutcome::CandidateExhausted => (KillingGate::NoMassMatch, CauseCode::Unresolved),
            EarlyGateOutcome::Accepted => (KillingGate::None, CauseCode::Unresolved),
        };
        Self {
            gate: Some(gate),
            killing_gate,
            cause_code,
            ..Default::default()
        }
    }
}

/// Pure, deterministic classifier mapping `UnassignedEvidence` and acquisition `regime`
/// to exactly one `UnassignedCategory`, or `None` when a spectrum has neither glycan
/// nor peptide evidence (denominator only — never emitted as a row).
pub fn classify(
    evidence: &UnassignedEvidence,
    regime: DissociationMode,
) -> Option<UnassignedCategory> {
    // 1. Quality / non-MS2 gates are always unjudgeable.
    if matches!(
        evidence.gate,
        Some(
            EarlyGateOutcome::NotMs2
                | EarlyGateOutcome::TooFewPeaks
                | EarlyGateOutcome::MissingPrecursor
                | EarlyGateOutcome::ZeroBaseIntensity
        )
    ) {
        return Some(UnassignedCategory::LowQualityUnjudgeable);
    }

    // Recompute oxonium observability cleanly so caller cannot accidentally turn
    // an electron / ion-trap cutoff non-observation into "absent".
    let resolved_ox = FragmentFamilies::resolve_for_regime(
        regime,
        evidence.ion_trap_low_mass_cutoff,
        evidence.families.oxonium_b == SignalObservability::Observed,
        evidence.families.y0_y1_ladder == SignalObservability::Observed,
        evidence.families.neutral_losses == SignalObservability::Observed,
        evidence.families.peptide_by == SignalObservability::Observed,
        evidence.families.peptide_cz == SignalObservability::Observed,
        evidence.families.precursor_arithmetic == SignalObservability::Observed,
    )
    .oxonium_b;

    // 2. Regime-blind triage skip (oxonium not observable and no other evidence).
    if resolved_ox == SignalObservability::NotObservable
        && evidence.glycan_tier == GlycanTier::G0
        && evidence.peptide_tier == PeptideTier::P0
        && (evidence.gate == Some(EarlyGateOutcome::OxoniumTriageFailed)
            || evidence.killing_gate == KillingGate::OxoniumTriage
            || evidence.cause_code == CauseCode::RegimeBlindToDecidingIons)
    {
        return Some(UnassignedCategory::LowQualityUnjudgeable);
    }

    // 3. Explicit non-noise gate removal.
    if evidence.gate == Some(EarlyGateOutcome::OLinkedGlcNacDominantSkip)
        || evidence.killing_gate == KillingGate::OLinkedGlcNacDominant
        || (evidence.cause_code == CauseCode::GateFiltered && evidence.glycan_tier >= GlycanTier::G1)
    {
        return Some(UnassignedCategory::GateRemovedOrSkipped);
    }

    // 4. Non-peptide physics requires >= 2 independent diagnostic lines (oxonium alone is insufficient).
    if evidence.non_peptide_diagnostic_lines >= 2 && evidence.peptide_tier == PeptideTier::P0 {
        return Some(UnassignedCategory::NoPeptidePhysics);
    }

    // 5. Localisation-only ambiguous (both peptide & composition credible).
    if evidence.localization_only_ambiguous
        && evidence.glycan_tier >= GlycanTier::G2
        && evidence.peptide_tier >= PeptideTier::P2
    {
        return Some(UnassignedCategory::LocalisationOnlyAmbiguous);
    }

    // 6. Both partial / near-miss.
    if evidence.glycan_tier >= GlycanTier::G1 && evidence.peptide_tier >= PeptideTier::P1 {
        return Some(UnassignedCategory::BothPartialNearMiss);
    }

    // 7. Composition solved by arithmetic / G3, peptide missing.
    if (evidence.glycan_tier >= GlycanTier::G3 || evidence.composition_solved_by_arithmetic)
        && evidence.peptide_tier == PeptideTier::P0
    {
        return Some(UnassignedCategory::CompositionSolvedPeptideMissing);
    }

    // 8. Glycan evidence present, peptide missing.
    if evidence.glycan_tier >= GlycanTier::G1 && evidence.peptide_tier == PeptideTier::P0 {
        return Some(UnassignedCategory::GlycanEvidencePeptideMissing);
    }

    // 9. Peptide evidence present, glycan unsolved.
    if evidence.peptide_tier >= PeptideTier::P1 && evidence.glycan_tier == GlycanTier::G0 {
        return Some(UnassignedCategory::PeptideEvidenceGlycanUnsolved);
    }

    // 10. Neither glycan nor peptide evidence -> denominator only (never emitted as a row).
    None
}

/// Flattened, never-say-sanitized row ready for streaming into `results.sage_glycoproteomics.unassigned_spectra.tsv`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct UnassignedRow {
    pub file: String,
    pub scan: String,
    pub regime: String,
    pub primary_category: UnassignedCategory,
    pub glycan_tier: GlycanTier,
    pub peptide_tier: PeptideTier,
    pub oxonium_b: SignalObservability,
    pub y0_y1_ladder: SignalObservability,
    pub neutral_losses: SignalObservability,
    pub peptide_by: SignalObservability,
    pub peptide_cz: SignalObservability,
    pub precursor_arithmetic: SignalObservability,
    pub killing_gate: KillingGate,
    pub cause_code: CauseCode,
    pub attachment_class: AttachmentClass,
    pub near_miss_peptide: String,
    pub near_miss_composition: String,
    pub near_miss_score: String,
    pub near_miss_delta_da: String,
    pub glytoucan_accession: String,
    pub definition_level: String,
    pub site_claim: String,
}

impl UnassignedRow {
    /// Construct a sanitized TSV row enforcing never-say rules:
    /// - No peptide claimed below `P2`.
    /// - No composition or GlyTouCan accession claimed below `G2`.
    /// - `definition_level` is strictly `"composition"` (>= `G2`) or `""` (never topology/structure).
    /// - `site_claim` is never emitted for `LocalisationOnlyAmbiguous` or unassigned spectra.
    pub fn from_evidence(
        file: &str,
        scan: &str,
        regime: DissociationMode,
        regime_label: &str,
        category: UnassignedCategory,
        evidence: &UnassignedEvidence,
    ) -> Self {
        let families = FragmentFamilies::resolve_for_regime(
            regime,
            evidence.ion_trap_low_mass_cutoff,
            evidence.families.oxonium_b == SignalObservability::Observed,
            evidence.families.y0_y1_ladder == SignalObservability::Observed,
            evidence.families.neutral_losses == SignalObservability::Observed,
            evidence.families.peptide_by == SignalObservability::Observed,
            evidence.families.peptide_cz == SignalObservability::Observed,
            evidence.families.precursor_arithmetic == SignalObservability::Observed,
        );

        let near_miss = evidence.near_miss.as_ref();
        let allow_peptide = evidence.peptide_tier >= PeptideTier::P2;
        let allow_glycan = evidence.glycan_tier >= GlycanTier::G2;

        let near_miss_peptide = if allow_peptide {
            near_miss
                .and_then(|n| n.peptide.clone())
                .unwrap_or_default()
        } else {
            String::new()
        };
        let near_miss_composition = if allow_glycan {
            near_miss
                .and_then(|n| n.composition.clone())
                .unwrap_or_default()
        } else {
            String::new()
        };
        let glytoucan_accession = if allow_glycan {
            near_miss
                .and_then(|n| n.glytoucan_accession.clone())
                .unwrap_or_default()
        } else {
            String::new()
        };
        let near_miss_score = near_miss
            .and_then(|n| n.score)
            .map(|s| format!("{s:.2}"))
            .unwrap_or_default();
        let near_miss_delta_da = near_miss
            .and_then(|n| n.delta_mass_da)
            .map(|d| format!("{d:.5}"))
            .unwrap_or_default();
        let attachment_class = if category == UnassignedCategory::NoPeptidePhysics {
            evidence.non_peptide_attachment_hint
        } else {
            near_miss
                .map(|n| n.attachment_class)
                .unwrap_or(AttachmentClass::Unknown)
        };
        let definition_level = if allow_glycan {
            "composition".to_string()
        } else {
            String::new()
        };
        // Unassigned rows never claim a localized residue site (especially when localisation-ambiguous).
        let site_claim = String::new();

        Self {
            file: file.to_string(),
            scan: scan.to_string(),
            regime: regime_label.to_string(),
            primary_category: category,
            glycan_tier: evidence.glycan_tier,
            peptide_tier: evidence.peptide_tier,
            oxonium_b: families.oxonium_b,
            y0_y1_ladder: families.y0_y1_ladder,
            neutral_losses: families.neutral_losses,
            peptide_by: families.peptide_by,
            peptide_cz: families.peptide_cz,
            precursor_arithmetic: families.precursor_arithmetic,
            killing_gate: evidence.killing_gate,
            cause_code: evidence.cause_code,
            attachment_class,
            near_miss_peptide,
            near_miss_composition,
            near_miss_score,
            near_miss_delta_da,
            glytoucan_accession,
            definition_level,
            site_claim,
        }
    }
}

/// Mutually exclusive denominator partition for every MS2 spectrum in a file/regime.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DenominatorBucket {
    Identified,
    Listed,
    NoEvidence,
    Unjudgeable,
}

/// Exact per-file/regime denominator ledger enforcing:
/// `identified + listed + no_evidence + unjudgeable == total_ms2`.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct DenominatorSummary {
    pub total_ms2: usize,
    pub identified: usize,
    pub listed: usize,
    pub no_evidence: usize,
    pub unjudgeable: usize,
    pub category_counts: BTreeMap<String, usize>,
}

impl DenominatorSummary {
    /// Account for a single MS2 spectrum outcome and return its assigned bucket/category.
    pub fn record_outcome(
        &mut self,
        is_identified: bool,
        evidence: Option<&UnassignedEvidence>,
        regime: DissociationMode,
    ) -> (DenominatorBucket, Option<UnassignedCategory>) {
        self.total_ms2 += 1;
        if is_identified {
            self.identified += 1;
            return (DenominatorBucket::Identified, None);
        }
        let Some(ev) = evidence else {
            self.no_evidence += 1;
            return (DenominatorBucket::NoEvidence, None);
        };
        match classify(ev, regime) {
            Some(UnassignedCategory::LowQualityUnjudgeable) => {
                self.unjudgeable += 1;
                (
                    DenominatorBucket::Unjudgeable,
                    Some(UnassignedCategory::LowQualityUnjudgeable),
                )
            }
            Some(cat) => {
                self.listed += 1;
                *self
                    .category_counts
                    .entry(cat.as_str().to_string())
                    .or_insert(0) += 1;
                (DenominatorBucket::Listed, Some(cat))
            }
            None => {
                self.no_evidence += 1;
                (DenominatorBucket::NoEvidence, None)
            }
        }
    }

    /// True iff buckets sum exactly to `total_ms2` and listed category counts sum exactly to `listed`.
    pub fn is_balanced(&self) -> bool {
        let bucket_sum = self.identified + self.listed + self.no_evidence + self.unjudgeable;
        let cat_sum: usize = self.category_counts.values().sum();
        bucket_sum == self.total_ms2 && cat_sum == self.listed
    }
}

/// Return value of `search_spectrum` / `search_spectrum_with_ms1`.
#[derive(Clone, Debug)]
pub struct SpectrumOutcome {
    pub is_oxonium_positive: bool,
    pub psm: Option<GlycanPSMRecord>,
    pub gate: EarlyGateOutcome,
    pub evidence: Option<UnassignedEvidence>,
}

impl SpectrumOutcome {
    /// Construct a rejected outcome with zero heap allocation.
    pub fn rejected(is_oxonium_positive: bool, gate: EarlyGateOutcome) -> Self {
        Self {
            is_oxonium_positive,
            psm: None,
            gate,
            evidence: None,
        }
    }

    /// Construct a rejected outcome carrying flag-gated `UnassignedEvidence`.
    pub fn rejected_with_evidence(
        is_oxonium_positive: bool,
        gate: EarlyGateOutcome,
        evidence: UnassignedEvidence,
    ) -> Self {
        Self {
            is_oxonium_positive,
            psm: None,
            gate,
            evidence: Some(evidence),
        }
    }

    /// Construct an accepted outcome carrying the winning glycopeptide PSM.
    pub fn accepted(is_oxonium_positive: bool, psm: GlycanPSMRecord) -> Self {
        Self {
            is_oxonium_positive,
            psm: Some(psm),
            gate: EarlyGateOutcome::Accepted,
            evidence: None,
        }
    }
}

/// Lightweight per-spectrum evidence accumulator used solely when `unassigned_spectra == true`.
/// All tier/cause classification logic lives here (never inside `glycan.rs`).
#[derive(Clone, Debug)]
pub struct SearchTrace {
    mode: DissociationMode,
    ion_trap_low_mass_cutoff: bool,
    raw_oxonium: bool,
    ox_count: usize,
    raw_y: bool,
    raw_nl: bool,
    raw_by: bool,
    raw_cz: bool,
    raw_prec_arith: bool,
    saw_mass_match: bool,
    saw_core_signal: bool,
    shifted_oxonium_positive: bool,
    best_rejected: Option<(KillingGate, NearMissCandidate, usize, bool, bool)>,
}

impl SearchTrace {
    /// Initialize trace from oxonium triage counters computed at spectrum entry.
    pub fn new(
        mode: DissociationMode,
        ion_trap_low_mass_cutoff: bool,
        ox_count: usize,
        ox_quiet_count: usize,
    ) -> Self {
        let raw_oxonium = match mode {
            DissociationMode::Ethcd => ox_quiet_count >= 1,
            DissociationMode::TimsTofPasef => ox_count >= 1,
            _ => ox_count >= 2,
        };
        Self {
            mode,
            ion_trap_low_mass_cutoff,
            raw_oxonium,
            ox_count,
            raw_y: false,
            raw_nl: false,
            raw_by: false,
            raw_cz: false,
            raw_prec_arith: false,
            saw_mass_match: false,
            saw_core_signal: false,
            shifted_oxonium_positive: false,
            best_rejected: None,
        }
    }

    pub fn set_shifted_oxonium_positive(&mut self, positive: bool) {
        self.shifted_oxonium_positive = positive;
    }

    pub fn observe_mass_match(&mut self) {
        self.saw_mass_match = true;
    }

    pub fn observe_core_signal(&mut self) {
        self.saw_core_signal = true;
        self.raw_y = true;
    }

    #[allow(clippy::too_many_arguments)]
    pub fn observe_rejection(
        &mut self,
        gate: KillingGate,
        peptide: &str,
        composition: &str,
        score: f64,
        delta_da: f64,
        attachment: AttachmentClass,
        glytoucan: Option<&str>,
        has_y: bool,
        has_nl: bool,
        has_by: bool,
        has_cz: bool,
        backbone_matched: usize,
        is_decoy: bool,
        is_entrapment: bool,
    ) {
        self.saw_mass_match = true;
        self.raw_y |= has_y;
        self.raw_nl |= has_nl;
        self.raw_by |= has_by;
        self.raw_cz |= has_cz;
        self.raw_prec_arith = true;

        let replace = match &self.best_rejected {
            None => true,
            Some((_, prev, _, _, _)) => score > prev.score.unwrap_or(f64::NEG_INFINITY),
        };
        if replace {
            self.best_rejected = Some((
                gate,
                NearMissCandidate {
                    peptide: Some(peptide.to_string()),
                    composition: Some(composition.to_string()),
                    score: Some((score * 100.0).round() / 100.0),
                    delta_mass_da: Some((delta_da * 1e5).round() / 1e5),
                    attachment_class: attachment,
                    glytoucan_accession: glytoucan.filter(|s| !s.is_empty()).map(|s| s.to_string()),
                },
                backbone_matched,
                is_decoy,
                is_entrapment,
            ));
        }
    }

    /// Collapse accumulated observations into a final `UnassignedEvidence` snapshot.
    pub fn finalize(self) -> UnassignedEvidence {
        let families = FragmentFamilies::resolve_for_regime(
            self.mode,
            self.ion_trap_low_mass_cutoff,
            self.raw_oxonium,
            self.raw_y,
            self.raw_nl,
            self.raw_by,
            self.raw_cz,
            self.raw_prec_arith,
        );

        let (killing_gate, near_miss, bb_matched, near_miss_is_decoy, near_miss_is_entrapment) =
            match self.best_rejected {
                Some((gate, nm, bb, is_d, is_e)) => (gate, Some(nm), bb, is_d, is_e),
                None => {
                    let g = if self.saw_mass_match && !self.saw_core_signal {
                        KillingGate::YCorePrefilter
                    } else {
                        KillingGate::NoMassMatch
                    };
                    (g, None, 0, false, false)
                }
            };

        let glycan_tier = if self.saw_mass_match && (self.raw_y || self.raw_nl) {
            GlycanTier::G2
        } else if self.raw_oxonium || self.raw_y || self.raw_nl {
            GlycanTier::G1
        } else {
            GlycanTier::G0
        };

        let peptide_tier = if bb_matched >= 3 {
            PeptideTier::P2
        } else if bb_matched >= 1 || self.raw_by || self.raw_cz {
            PeptideTier::P1
        } else {
            PeptideTier::P0
        };

        let cause_code = match killing_gate {
            KillingGate::MinFragmentScore | KillingGate::MinTotalScore => {
                CauseCode::ScoreBelowThreshold
            }
            KillingGate::BackboneGate | KillingGate::YCorePrefilter => {
                CauseCode::PeptideNotInDatabase
            }
            KillingGate::FdrCut => CauseCode::FailedFdr,
            KillingGate::NoMassMatch => {
                if glycan_tier >= GlycanTier::G1 {
                    CauseCode::PeptideNotInDatabase
                } else {
                    CauseCode::Unresolved
                }
            }
            KillingGate::OxoniumTriage | KillingGate::OLinkedGlcNacDominant => {
                CauseCode::GateFiltered
            }
            _ => CauseCode::Unresolved,
        };

        UnassignedEvidence {
            gate: Some(EarlyGateOutcome::CandidateExhausted),
            glycan_tier,
            peptide_tier,
            families,
            composition_solved_by_arithmetic: false,
            localization_only_ambiguous: false,
            non_peptide_diagnostic_lines: 0,
            non_peptide_attachment_hint: AttachmentClass::Unknown,
            killing_gate,
            cause_code,
            near_miss,
            ion_trap_low_mass_cutoff: self.ion_trap_low_mass_cutoff,
            near_miss_is_decoy,
            near_miss_is_entrapment,
            shifted_oxonium_positive: self.shifted_oxonium_positive,
            oxonium_count: self.ox_count,
        }
    }
}

/// Pure evidence builder for spectra stopped at oxonium triage.
pub fn evidence_from_triage_fail(
    mode: DissociationMode,
    ion_trap_low_mass_cutoff: bool,
    ox_count: usize,
    ox_quiet_count: usize,
) -> UnassignedEvidence {
    let raw_ox = ox_count > 0 || ox_quiet_count > 0;
    let families = FragmentFamilies::resolve_for_regime(
        mode,
        ion_trap_low_mass_cutoff,
        raw_ox,
        false,
        false,
        false,
        false,
        false,
    );
    let blind = families.oxonium_b == SignalObservability::NotObservable && !raw_ox;
    UnassignedEvidence {
        gate: Some(EarlyGateOutcome::OxoniumTriageFailed),
        glycan_tier: if raw_ox { GlycanTier::G1 } else { GlycanTier::G0 },
        peptide_tier: PeptideTier::P0,
        families,
        killing_gate: KillingGate::OxoniumTriage,
        cause_code: if blind {
            CauseCode::RegimeBlindToDecidingIons
        } else {
            CauseCode::GateFiltered
        },
        ion_trap_low_mass_cutoff,
        oxonium_count: ox_count,
        ..Default::default()
    }
}

/// Pure evidence builder for spectra skipped by the O-linked GlcNAc-dominant filter.
pub fn evidence_from_glcnac_skip(mode: DissociationMode, ox_count: usize) -> UnassignedEvidence {
    let families =
        FragmentFamilies::resolve_for_regime(mode, false, ox_count > 0, false, false, false, false, false);
    UnassignedEvidence {
        gate: Some(EarlyGateOutcome::OLinkedGlcNacDominantSkip),
        glycan_tier: if ox_count > 0 { GlycanTier::G1 } else { GlycanTier::G0 },
        peptide_tier: PeptideTier::P0,
        families,
        killing_gate: KillingGate::OLinkedGlcNacDominant,
        cause_code: CauseCode::GateFiltered,
        oxonium_count: ox_count,
        ..Default::default()
    }
}

/// Pure evidence builder for target candidate PSMs rejected at the FDR q-value cut.
pub fn evidence_from_fdr_rejection(
    psm: &GlycanPSMRecord,
    regime: DissociationMode,
) -> UnassignedEvidence {
    let families = FragmentFamilies::resolve_for_regime(
        regime,
        false,
        psm.oxonium_count > 0,
        psm.y_vote_count > 0 || psm.glycan_score > 0.0,
        false,
        psm.by_matched_fraction > 0.0,
        psm.cz_matched_fraction > 0.0,
        true,
    );
    let attachment = if matches!(psm.glycosite_pos.chars().next(), Some('S' | 'T')) {
        AttachmentClass::O
    } else {
        AttachmentClass::N
    };
    UnassignedEvidence {
        gate: Some(EarlyGateOutcome::Accepted),
        glycan_tier: GlycanTier::G2,
        peptide_tier: PeptideTier::P2,
        families,
        killing_gate: KillingGate::FdrCut,
        cause_code: CauseCode::FailedFdr,
        near_miss: Some(NearMissCandidate {
            peptide: Some(psm.peptide.clone()),
            composition: Some(psm.glycan_composition.clone()),
            score: Some(psm.score),
            delta_mass_da: Some(psm.delta_mass_da),
            attachment_class: attachment,
            glytoucan_accession: (!psm.glytoucan_accession.is_empty())
                .then(|| psm.glytoucan_accession.clone()),
        }),
        oxonium_count: psm.oxonium_count,
        ..Default::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn obs_families(ox: bool, y: bool, by: bool, cz: bool, prec: bool) -> FragmentFamilies {
        FragmentFamilies::resolve_for_regime(DissociationMode::Hcd, false, ox, y, false, by, cz, prec)
    }

    #[test]
    fn test_classify_all_eight_categories() {
        // 1. glycan_evidence_peptide_missing
        let ev1 = UnassignedEvidence {
            glycan_tier: GlycanTier::G1,
            peptide_tier: PeptideTier::P0,
            families: obs_families(true, false, false, false, false),
            ..Default::default()
        };
        assert_eq!(
            classify(&ev1, DissociationMode::Hcd),
            Some(UnassignedCategory::GlycanEvidencePeptideMissing)
        );

        // 2. composition_solved_peptide_missing
        let ev2 = UnassignedEvidence {
            glycan_tier: GlycanTier::G3,
            peptide_tier: PeptideTier::P0,
            composition_solved_by_arithmetic: true,
            families: obs_families(true, true, false, false, true),
            ..Default::default()
        };
        assert_eq!(
            classify(&ev2, DissociationMode::Hcd),
            Some(UnassignedCategory::CompositionSolvedPeptideMissing)
        );

        // 3. peptide_evidence_glycan_unsolved
        let ev3 = UnassignedEvidence {
            glycan_tier: GlycanTier::G0,
            peptide_tier: PeptideTier::P2,
            families: obs_families(false, false, true, false, false),
            ..Default::default()
        };
        assert_eq!(
            classify(&ev3, DissociationMode::Hcd),
            Some(UnassignedCategory::PeptideEvidenceGlycanUnsolved)
        );

        // 4. both_partial_near_miss
        let ev4 = UnassignedEvidence {
            glycan_tier: GlycanTier::G2,
            peptide_tier: PeptideTier::P1,
            killing_gate: KillingGate::MinTotalScore,
            cause_code: CauseCode::ScoreBelowThreshold,
            ..Default::default()
        };
        assert_eq!(
            classify(&ev4, DissociationMode::Hcd),
            Some(UnassignedCategory::BothPartialNearMiss)
        );

        // 5. localisation_only_ambiguous
        let ev5 = UnassignedEvidence {
            glycan_tier: GlycanTier::G2,
            peptide_tier: PeptideTier::P2,
            localization_only_ambiguous: true,
            killing_gate: KillingGate::LocalizationAmbiguous,
            cause_code: CauseCode::SiteOrLinkageAmbiguous,
            ..Default::default()
        };
        assert_eq!(
            classify(&ev5, DissociationMode::Hcd),
            Some(UnassignedCategory::LocalisationOnlyAmbiguous)
        );

        // 6. no_peptide_physics (requires >= 2 independent diagnostic lines)
        let ev6 = UnassignedEvidence {
            glycan_tier: GlycanTier::G1,
            peptide_tier: PeptideTier::P0,
            non_peptide_diagnostic_lines: 2,
            non_peptide_attachment_hint: AttachmentClass::Lipid,
            cause_code: CauseCode::NonPeptideGlycoconjugateCandidate,
            ..Default::default()
        };
        assert_eq!(
            classify(&ev6, DissociationMode::Hcd),
            Some(UnassignedCategory::NoPeptidePhysics)
        );

        // 7. gate_removed_or_skipped
        let ev7 = UnassignedEvidence {
            gate: Some(EarlyGateOutcome::OLinkedGlcNacDominantSkip),
            glycan_tier: GlycanTier::G1,
            peptide_tier: PeptideTier::P0,
            killing_gate: KillingGate::OLinkedGlcNacDominant,
            cause_code: CauseCode::GateFiltered,
            ..Default::default()
        };
        assert_eq!(
            classify(&ev7, DissociationMode::Hcd),
            Some(UnassignedCategory::GateRemovedOrSkipped)
        );

        // 8. low_quality_unjudgeable
        let ev8 = UnassignedEvidence::from_early_gate(EarlyGateOutcome::TooFewPeaks);
        assert_eq!(
            classify(&ev8, DissociationMode::Hcd),
            Some(UnassignedCategory::LowQualityUnjudgeable)
        );
    }

    #[test]
    fn test_no_peptide_physics_requires_two_independent_lines() {
        let single_line = UnassignedEvidence {
            glycan_tier: GlycanTier::G1,
            peptide_tier: PeptideTier::P0,
            non_peptide_diagnostic_lines: 1,
            non_peptide_attachment_hint: AttachmentClass::Lipid,
            ..Default::default()
        };
        assert_eq!(
            classify(&single_line, DissociationMode::Hcd),
            Some(UnassignedCategory::GlycanEvidencePeptideMissing)
        );
    }

    #[test]
    fn test_neither_evidence_is_denominator_only() {
        let empty = UnassignedEvidence {
            gate: Some(EarlyGateOutcome::CandidateExhausted),
            glycan_tier: GlycanTier::G0,
            peptide_tier: PeptideTier::P0,
            ..Default::default()
        };
        assert_eq!(classify(&empty, DissociationMode::Hcd), None);
    }

    #[test]
    fn test_electron_regime_not_observable_never_absent() {
        let fams =
            FragmentFamilies::resolve_for_regime(DissociationMode::Etd, false, false, false, false, false, true, false);
        assert_eq!(fams.oxonium_b, SignalObservability::NotObservable);
        assert_eq!(fams.oxonium_b.as_tsv_presence(), "");
        assert_eq!(fams.peptide_by, SignalObservability::NotObservable);
        assert_eq!(fams.peptide_cz, SignalObservability::Observed);

        // Ion-trap CID with low-mass cutoff also marks oxonium not_observable
        let cid_fams =
            FragmentFamilies::resolve_for_regime(DissociationMode::Cid, true, false, true, false, true, false, false);
        assert_eq!(cid_fams.oxonium_b, SignalObservability::NotObservable);
        assert_eq!(cid_fams.peptide_by, SignalObservability::Observed);

        // HCD marks absent oxonium explicitly as Absent
        let hcd_fams =
            FragmentFamilies::resolve_for_regime(DissociationMode::Hcd, false, false, false, false, false, false, false);
        assert_eq!(hcd_fams.oxonium_b, SignalObservability::Absent);
        assert_eq!(hcd_fams.oxonium_b.as_tsv_presence(), "0");
        assert_eq!(hcd_fams.peptide_cz, SignalObservability::NotObservable);

        // Regime-blind triage skip on ETD -> LowQualityUnjudgeable (never Absent)
        let ev = UnassignedEvidence {
            gate: Some(EarlyGateOutcome::OxoniumTriageFailed),
            glycan_tier: GlycanTier::G0,
            peptide_tier: PeptideTier::P0,
            families: fams,
            killing_gate: KillingGate::OxoniumTriage,
            cause_code: CauseCode::RegimeBlindToDecidingIons,
            ..Default::default()
        };
        assert_eq!(
            classify(&ev, DissociationMode::Etd),
            Some(UnassignedCategory::LowQualityUnjudgeable)
        );
    }

    #[test]
    fn test_never_say_sanitization_on_row() {
        let ev = UnassignedEvidence {
            glycan_tier: GlycanTier::G1,
            peptide_tier: PeptideTier::P1,
            near_miss: Some(NearMissCandidate {
                peptide: Some("PEPTIDEP1".to_string()),
                composition: Some("Hex(5)HexNAc(2)".to_string()),
                score: Some(9.5),
                delta_mass_da: Some(0.01234),
                attachment_class: AttachmentClass::N,
                glytoucan_accession: Some("G12345AB".to_string()),
            }),
            ..Default::default()
        };
        let row = UnassignedRow::from_evidence(
            "a.mgf",
            "scan=1",
            DissociationMode::Hcd,
            "hcd",
            UnassignedCategory::BothPartialNearMiss,
            &ev,
        );
        // Below P2 and G2: no peptide, composition, accession, definition_level, or site claim
        assert_eq!(row.near_miss_peptide, "");
        assert_eq!(row.near_miss_composition, "");
        assert_eq!(row.glytoucan_accession, "");
        assert_eq!(row.definition_level, "");
        assert_eq!(row.site_claim, "");

        // At G2 + P2 + LocalisationOnlyAmbiguous: composition only, never site claim
        let ev_hi = UnassignedEvidence {
            glycan_tier: GlycanTier::G2,
            peptide_tier: PeptideTier::P2,
            localization_only_ambiguous: true,
            near_miss: ev.near_miss.clone(),
            ..Default::default()
        };
        let row_hi = UnassignedRow::from_evidence(
            "a.mgf",
            "scan=2",
            DissociationMode::Hcd,
            "hcd",
            UnassignedCategory::LocalisationOnlyAmbiguous,
            &ev_hi,
        );
        assert_eq!(row_hi.near_miss_peptide, "PEPTIDEP1");
        assert_eq!(row_hi.near_miss_composition, "Hex(5)HexNAc(2)");
        assert_eq!(row_hi.glytoucan_accession, "G12345AB");
        assert_eq!(row_hi.definition_level, "composition");
        assert_eq!(row_hi.site_claim, "");
    }

    #[test]
    fn test_denominator_summary_balances_exactly() {
        let mut sum = DenominatorSummary::default();
        assert_eq!(sum.record_outcome(true, None, DissociationMode::Hcd).0, DenominatorBucket::Identified);
        assert_eq!(sum.record_outcome(false, None, DissociationMode::Hcd).0, DenominatorBucket::NoEvidence);
        let ev_none = UnassignedEvidence::default();
        assert_eq!(sum.record_outcome(false, Some(&ev_none), DissociationMode::Hcd).0, DenominatorBucket::NoEvidence);
        let ev_low = UnassignedEvidence::from_early_gate(EarlyGateOutcome::ZeroBaseIntensity);
        assert_eq!(sum.record_outcome(false, Some(&ev_low), DissociationMode::Hcd).0, DenominatorBucket::Unjudgeable);
        let ev_g1 = UnassignedEvidence {
            glycan_tier: GlycanTier::G1,
            peptide_tier: PeptideTier::P0,
            ..Default::default()
        };
        assert_eq!(
            sum.record_outcome(false, Some(&ev_g1), DissociationMode::Hcd),
            (DenominatorBucket::Listed, Some(UnassignedCategory::GlycanEvidencePeptideMissing))
        );
        let ev_p1 = UnassignedEvidence {
            glycan_tier: GlycanTier::G0,
            peptide_tier: PeptideTier::P1,
            ..Default::default()
        };
        assert_eq!(
            sum.record_outcome(false, Some(&ev_p1), DissociationMode::Hcd),
            (DenominatorBucket::Listed, Some(UnassignedCategory::PeptideEvidenceGlycanUnsolved))
        );

        assert_eq!(sum.total_ms2, 6);
        assert_eq!(sum.identified, 1);
        assert_eq!(sum.listed, 2);
        assert_eq!(sum.no_evidence, 2);
        assert_eq!(sum.unjudgeable, 1);
        assert!(sum.is_balanced());
    }

    #[test]
    fn test_glycan_tier_parse_str() {
        assert_eq!(GlycanTier::parse_str("g1").unwrap(), GlycanTier::G1);
        assert_eq!(GlycanTier::parse_str("G3").unwrap(), GlycanTier::G3);
        assert!(GlycanTier::parse_str("G9").is_err());
    }

    #[test]
    fn test_etcid_observability_marks_oxonium_not_observable() {
        let fams = FragmentFamilies::resolve_for_regime(
            DissociationMode::Etcid,
            false,
            false,
            false,
            true,
            false,
            true,
            false,
        );
        assert_eq!(fams.oxonium_b, SignalObservability::NotObservable);
        assert_eq!(fams.oxonium_b.as_tsv_presence(), "");
        assert_eq!(fams.peptide_by, SignalObservability::Absent);
        assert_eq!(fams.peptide_cz, SignalObservability::Observed);
        assert_eq!(fams.neutral_losses, SignalObservability::Observed);
    }

    #[test]
    fn test_evidence_from_fdr_rejection_classifies_both_partial_near_miss() {
        let psm = GlycanPSMRecord {
            scan: "s1".to_string(),
            file: "a.mgf".to_string(),
            rt_min: 1.0,
            precursor_mz: 900.0,
            charge: 2,
            neutral_mass: 1800.0,
            inverse_k0: 0.0,
            ccs_angstrom2: 0.0,
            peptide: "ANSTKR".to_string(),
            proteins: "P1".to_string(),
            glycan_composition: "Hex(5)HexNAc(2)".to_string(),
            glycan_class: "High-Mannose".to_string(),
            glycan_mass: 1216.4,
            pep_mass: 583.6,
            delta_mass_da: 0.001,
            ppm_error: 0.5,
            oxonium_count: 5,
            peptide_score: 50.0,
            glycan_score: 40.0,
            decoy_glycan_score: 10.0,
            frag_score: 90.0,
            score: 110.0,
            delta_score: 5.0,
            discriminant_score: 1.2,
            dissociation_mode: "hcd".to_string(),
            fucosylation_isomer: "NonFucosylated".to_string(),
            oxonium_isomer_ratio: 2.0,
            hexnac_isomer: "GlcNAc_Dominant".to_string(),
            glycosite_pos: "N2".to_string(),
            localization_prob: 1.0,
            localization_level: "Level1".to_string(),
            ms1_intensity: 0.0,
            is_decoy: false,
            glycan_role: "target".to_string(),
            q_value: 0.05,
            glycan_q_value: 0.04,
            y_vote_count: 2,
            y_vote_intensity_fraction: 0.2,
            monoisotope_offset: 0,
            fragment_tol_used: "20.0ppm".to_string(),
            sialic_loss_count: 0,
            hypothesis_class: "closed".to_string(),
            matched_fraction: 0.4,
            by_matched_fraction: 0.4,
            cz_matched_fraction: 0.0,
            glytoucan_accession: "G00001AA".to_string(),
            ms1_envelope_available: false,
            ms1_envelope_cosine: 0.0,
            glycan_count: 1,
            site_glycan_assignments: "N2:Hex(5)HexNAc(2)".to_string(),
            site_pair_localization_prob: 1.0,
            site_pair_localization_level: "SingleSite".to_string(),
            glycan_entry_id: Some(0),
            definition_level: "composition".to_string(),
            linkage_class: "N".to_string(),
            pool_origin: "N".to_string(),
        };
        let ev = evidence_from_fdr_rejection(&psm, DissociationMode::Hcd);
        assert_eq!(ev.killing_gate, KillingGate::FdrCut);
        assert_eq!(ev.cause_code, CauseCode::FailedFdr);
        assert_eq!(
            classify(&ev, DissociationMode::Hcd),
            Some(UnassignedCategory::BothPartialNearMiss)
        );
    }

    #[test]
    fn test_false_evidence_control_never_zero_and_reflects_toggle() {
        let c_off = compute_false_evidence_control(false, 1000, 100, 5, 0, 0, 10);
        assert_eq!(c_off.method, "entrapment_decoy_reuse_only");
        assert!(c_off.shifted_oxonium_null_rate.is_none());
        assert!(c_off.estimated_false_evidence_rate > 0.0);

        let c_on = compute_false_evidence_control(true, 1000, 100, 5, 2, 1, 10);
        assert_eq!(c_on.method, "shifted_oxonium_plus_entrapment_decoy_reuse");
        assert!(c_on.shifted_oxonium_null_rate.unwrap() > 0.0);
        assert!(c_on.estimated_false_evidence_rate > c_off.estimated_false_evidence_rate);
    }
}
