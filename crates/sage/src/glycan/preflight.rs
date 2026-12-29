//! Pre-flight digestion and memory budget estimation (`T11`).
//!
//! Pure functions over `ProteomeStats`, `database::Parameters`, and `GlycanSearchParameters`
//! that estimate digested peptide count and peak RSS *before* allocating peptide/fragment arrays,
//! refusing predicted-OOM or unrepresentable enzyme explosions (e.g. `semi_enzymatic` OgpA
//! approximations like `PXD047517`) in a single clear diagnostic line.

use serde::{Deserialize, Serialize};

use crate::database::Parameters;
use crate::fasta::Fasta;

use super::{GlycanMode, GlycanSearchParameters};

/// Lightweight sequence statistics scanned from a loaded `Fasta` without digesting it.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProteomeStats {
    pub protein_count: usize,
    pub total_residues: usize,
    pub n_sequon_count: usize,
    pub st_residue_count: usize,
}

impl ProteomeStats {
    /// Scan protein count, residue length, canonical N-sequons (`N-[!P]-[S|T|C]`), and `S/T` counts.
    pub fn from_fasta(fasta: &Fasta) -> Self {
        let mut total_residues = 0usize;
        let mut n_sequon_count = 0usize;
        let mut st_residue_count = 0usize;

        for (_, seq) in &fasta.targets {
            let b = seq.as_bytes();
            total_residues += b.len();
            st_residue_count += b.iter().filter(|&&c| c == b'S' || c == b'T').count();
            if b.len() >= 3 {
                for i in 0..(b.len() - 2) {
                    if b[i] == b'N'
                        && b[i + 1] != b'P'
                        && matches!(b[i + 2], b'S' | b'T' | b'C')
                    {
                        n_sequon_count += 1;
                    }
                }
            }
        }

        Self {
            protein_count: fasta.targets.len(),
            total_residues,
            n_sequon_count,
            st_residue_count,
        }
    }
}

/// Pre-flight budget verdict evaluated prior to digestion and index allocation.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PreflightVerdict {
    Pass,
    Warn,
    Refuse,
}

/// Structured pre-flight estimate echoed into `run_metadata.json`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PreflightEstimate {
    pub verdict: PreflightVerdict,
    pub protein_count: usize,
    pub total_residues: usize,
    pub estimated_digested_peptides: u64,
    pub estimated_glyco_peptides_n: u64,
    pub estimated_glyco_peptides_o: u64,
    pub estimated_peak_rss_mb: u64,
    pub memory_budget_mb: u64,
    pub semi_enzymatic: bool,
    pub glycan_mode: String,
    pub reason: Option<String>,
}

/// Estimate digested peptide count, glycopeptide pool sizes, and peak RSS prior to allocation.
///
/// Pure function: performs no I/O and allocates nothing proportional to the proteome.
pub fn estimate_search_budget(
    stats: &ProteomeStats,
    db_params: &Parameters,
    glycan_params: &GlycanSearchParameters,
    memory_budget_mb: u64,
) -> PreflightEstimate {
    let min_len = db_params.enzyme.min_len.unwrap_or(5);
    let max_len = db_params.enzyme.max_len.unwrap_or(50);
    let missed = db_params.enzyme.missed_cleavages.unwrap_or(1) as f64;
    let semi_enzymatic = db_params.enzyme.semi_enzymatic.unwrap_or(false);
    let cleave_at = db_params.enzyme.cleave_at.as_deref().unwrap_or("KR");
    let unspecific = cleave_at.is_empty() || cleave_at == "$";

    let base_sites = if unspecific {
        stats.total_residues as f64
    } else {
        // Specific protease average cleavage spacing (~11 aa for KR/trypsin-like)
        (stats.total_residues as f64) / 11.0
    };
    let missed_factor = missed + 1.0;
    let length_survival = 0.70_f64;
    let semi_factor = if semi_enzymatic {
        (max_len.saturating_sub(min_len).clamp(8, 25)) as f64
    } else {
        1.0
    };
    let decoy_factor = if db_params.generate_decoys { 2.0 } else { 1.0 };

    let n_var = db_params.modifications.variable_mods.len().min(4) as f64;
    let max_var = db_params.max_variable_mods.clamp(1, 3) as f64;
    let raw_mod_factor = if n_var == 0.0 {
        1.0
    } else {
        1.0 + 0.35 * n_var * max_var
    };
    let mod_factor = match db_params.max_combinations {
        Some(cap) => raw_mod_factor.min(cap.max(1) as f64),
        None => raw_mod_factor,
    };

    let estimated_digested_peptides = (base_sites
        * missed_factor
        * length_survival
        * semi_factor
        * decoy_factor
        * mod_factor)
        .round()
        .max(0.0) as u64;

    let n_pool_raw = ((stats.n_sequon_count as f64)
        * missed_factor
        * semi_factor
        * decoy_factor
        * mod_factor)
        .round()
        .max(0.0) as u64;
    let estimated_glyco_peptides_n = match glycan_params.mode {
        GlycanMode::NLinked | GlycanMode::Both => n_pool_raw.min(estimated_digested_peptides),
        GlycanMode::OLinked => 0,
    };
    let estimated_glyco_peptides_o = match glycan_params.mode {
        GlycanMode::OLinked | GlycanMode::Both => {
            ((estimated_digested_peptides as f64) * 0.85).round().max(0.0) as u64
        }
        GlycanMode::NLinked => 0,
    };

    let db_bytes = estimated_digested_peptides.saturating_mul(240);
    let glyco_bytes = estimated_glyco_peptides_n
        .saturating_add(estimated_glyco_peptides_o)
        .saturating_mul(180);
    let frag_index_bytes = if glycan_params.include_unoccupied {
        estimated_digested_peptides.saturating_mul(1800)
    } else {
        0
    };
    let runtime_baseline_bytes = 256_u64 * 1024 * 1024;
    let estimated_peak_rss_mb = db_bytes
        .saturating_add(glyco_bytes)
        .saturating_add(frag_index_bytes)
        .saturating_add(runtime_baseline_bytes)
        / (1024 * 1024);

    let glycan_mode = match glycan_params.mode {
        GlycanMode::NLinked => "n_linked",
        GlycanMode::OLinked => "o_linked",
        GlycanMode::Both => "both",
    }
    .to_string();

    let warn_threshold_mb = memory_budget_mb.saturating_mul(75) / 100;
    let (verdict, reason) = if estimated_peak_rss_mb > memory_budget_mb {
        let msg = if semi_enzymatic {
            format!(
                "Pre-flight refusal: semi_enzymatic=true on {} proteins ({} residues) estimates ~{} peptides (~{} MB peak RSS > {} MB budget). Dual-terminus enzymes (e.g. OgpA) cannot be safely approximated with semi_enzymatic digestion.",
                stats.protein_count,
                stats.total_residues,
                estimated_digested_peptides,
                estimated_peak_rss_mb,
                memory_budget_mb
            )
        } else if glycan_params.mode == GlycanMode::Both {
            format!(
                "Pre-flight refusal: mode=both on {} proteins ({} residues) estimates ~{} peptides (~{} MB peak RSS > {} MB budget). Split into separate n_linked and o_linked runs or increase memory budget.",
                stats.protein_count,
                stats.total_residues,
                estimated_digested_peptides,
                estimated_peak_rss_mb,
                memory_budget_mb
            )
        } else {
            format!(
                "Pre-flight refusal: mode={} on {} proteins ({} residues) estimates ~{} peptides (~{} MB peak RSS > {} MB budget). Reduce missed_cleavages/variable_mods or increase memory budget.",
                glycan_mode,
                stats.protein_count,
                stats.total_residues,
                estimated_digested_peptides,
                estimated_peak_rss_mb,
                memory_budget_mb
            )
        };
        (PreflightVerdict::Refuse, Some(msg))
    } else if estimated_peak_rss_mb > warn_threshold_mb {
        let msg = format!(
            "Pre-flight warning: mode={} on {} proteins estimates ~{} peptides (~{} MB peak RSS, >75% of {} MB budget).",
            glycan_mode,
            stats.protein_count,
            estimated_digested_peptides,
            estimated_peak_rss_mb,
            memory_budget_mb
        );
        (PreflightVerdict::Warn, Some(msg))
    } else {
        (PreflightVerdict::Pass, None)
    };

    PreflightEstimate {
        verdict,
        protein_count: stats.protein_count,
        total_residues: stats.total_residues,
        estimated_digested_peptides,
        estimated_glyco_peptides_n,
        estimated_glyco_peptides_o,
        estimated_peak_rss_mb,
        memory_budget_mb,
        semi_enzymatic,
        glycan_mode,
        reason,
    }
}

/// Warn about static/variable modifications not propagated by glycan fragment ion generators (`T20`).
/// Glycan backbone/c/z/localization generators currently propagate only static CAM-Cys (+57.0215 Da)
/// and variable Met-Ox (+15.9949 Da).
pub fn check_unsupported_glycan_modifications(db_params: &Parameters) -> Vec<String> {
    use crate::modification::ModificationSpecificity;
    let mut warnings = Vec::new();
    for (spec, id) in &db_params.modifications.static_mods {
        let mass = db_params.modifications.registry.mass(Some(*id)) as f64;
        let is_cam_cys =
            matches!(spec, ModificationSpecificity::Residue(b'C')) && (mass - 57.021464).abs() <= 0.02;
        if !is_cam_cys {
            warnings.push(format!(
                "Unsupported static modification '{spec}' ({mass:+.4} Da) in glycan mode: fragment ion generators only propagate static CAM-Cys (+57.0215 Da)."
            ));
        }
    }
    for (spec, id, _limit) in &db_params.modifications.variable_mods {
        let mass = db_params.modifications.registry.mass(Some(*id)) as f64;
        let is_met_ox =
            matches!(spec, ModificationSpecificity::Residue(b'M')) && (mass - 15.994915).abs() <= 0.02;
        if !is_met_ox {
            warnings.push(format!(
                "Unsupported variable modification '{spec}' ({mass:+.4} Da) in glycan mode: fragment ion generators only propagate variable Met-Ox (+15.9949 Da)."
            ));
        }
    }
    warnings
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::database::Builder;

    fn make_db_params(semi_enzymatic: bool, missed_cleavages: u8) -> Parameters {
        let builder: Builder = serde_json::from_value(serde_json::json!({
            "enzyme": {
                "missed_cleavages": missed_cleavages,
                "min_len": 5,
                "max_len": 50,
                "cleave_at": "KR",
                "restrict": "P",
                "c_terminal": true,
                "semi_enzymatic": semi_enzymatic
            },
            "static_mods": {"C": 57.021464},
            "variable_mods": {"M": [15.994915]},
            "max_variable_mods": 1,
            "generate_decoys": true,
            "fasta": "test.fasta"
        }))
        .unwrap();
        builder.make_parameters().unwrap()
    }

    #[test]
    fn test_human_hgi_both_mode_passes() {
        let stats = ProteomeStats {
            protein_count: 20_201,
            total_residues: 11_300_000,
            n_sequon_count: 160_000,
            st_residue_count: 1_500_000,
        };
        let db = make_db_params(false, 2);
        let gly = GlycanSearchParameters {
            mode: GlycanMode::Both,
            ..Default::default()
        };
        let est = estimate_search_budget(&stats, &db, &gly, 8192);
        assert_eq!(est.verdict, PreflightVerdict::Pass, "est={est:?}");
        assert!(est.reason.is_none());
    }

    #[test]
    fn test_pxd047517_semi_enzymatic_refused_pre_flight() {
        let stats = ProteomeStats {
            protein_count: 17_000,
            total_residues: 9_500_000,
            n_sequon_count: 130_000,
            st_residue_count: 1_300_000,
        };
        let db = make_db_params(true, 2);
        let gly = GlycanSearchParameters {
            mode: GlycanMode::Both,
            ..Default::default()
        };
        let est = estimate_search_budget(&stats, &db, &gly, 8192);
        assert_eq!(est.verdict, PreflightVerdict::Refuse, "est={est:?}");
        let reason = est.reason.expect("refusal must include named reason");
        assert!(reason.contains("semi_enzymatic"), "{reason}");
        assert!(reason.contains("OgpA"), "{reason}");
    }

    #[test]
    fn test_maize_scale_both_mode_refuses_and_n_linked_is_smaller() {
        let stats = ProteomeStats {
            protein_count: 63_237,
            total_residues: 26_000_000,
            n_sequon_count: 250_000,
            st_residue_count: 3_600_000,
        };
        let db = make_db_params(false, 2);
        let gly_both = GlycanSearchParameters {
            mode: GlycanMode::Both,
            ..Default::default()
        };
        let gly_n = GlycanSearchParameters {
            mode: GlycanMode::NLinked,
            ..Default::default()
        };
        let est_both = estimate_search_budget(&stats, &db, &gly_both, 4096);
        let est_n = estimate_search_budget(&stats, &db, &gly_n, 4096);
        assert_eq!(est_both.verdict, PreflightVerdict::Refuse, "est_both={est_both:?}");
        let reason = est_both.reason.expect("must explain both-mode split");
        assert!(reason.contains("n_linked") && reason.contains("o_linked"), "{reason}");
        assert!(est_n.estimated_peak_rss_mb < est_both.estimated_peak_rss_mb);
    }

    #[test]
    fn test_check_unsupported_glycan_modifications() {
        let ok_db = make_db_params(false, 2);
        assert!(check_unsupported_glycan_modifications(&ok_db).is_empty());

        let bad_builder: Builder = serde_json::from_value(serde_json::json!({
            "static_mods": {"C": 57.021464},
            "variable_mods": {
                "M": [15.994915],
                "S": [79.966331],
                "^": [42.010565]
            },
            "max_variable_mods": 2,
            "fasta": "test.fasta"
        }))
        .unwrap();
        let bad_db = bad_builder.make_parameters().unwrap();
        let warns = check_unsupported_glycan_modifications(&bad_db);
        assert_eq!(warns.len(), 2, "{warns:?}");
        assert!(warns.iter().any(|w| w.contains("'S'")));
        assert!(warns.iter().any(|w| w.contains("'^'")));
    }
}
