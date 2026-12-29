//! Unassigned spectra outcome types (Wave 1 `T02` keystone).
//!
//! `SpectrumOutcome` replaces the bare `(bool, Option<GlycanPSMRecord>)` return from
//! `search_spectrum_with_ms1` so every early return carries a named gate reason.
//! Pure category classification (`classify()`) and evidence structs expand in Wave 2 (`T03`).
//! When the unassigned spectra list is off, `evidence` is always `None` (zero allocation).

use serde::{Deserialize, Serialize};

use super::GlycanPSMRecord;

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

/// Flag-gated evidence container (always `None` when the unassigned list is disabled).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct UnassignedEvidence {
    pub gate: Option<EarlyGateOutcome>,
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
