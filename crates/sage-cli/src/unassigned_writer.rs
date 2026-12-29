//! Streaming, deterministic writer for `results.sage_glycoproteomics.unassigned_spectra.tsv` and `results.sage_glycoproteomics.unassigned_summary.json` (`T05`).
//!
//! Enforces strict per-file/regime stratification (never merging across regimes), exact
//! denominator accounting (`identified + listed + no_evidence + unjudgeable == total_ms2`),
//! and explicit `not_observable` encoding (empty TSV field) for electron / ion-trap cutoffs.

use std::collections::BTreeMap;
use std::io::BufWriter;

use sage_cloudpath::Url;
use sage_core::glycan::unassigned::{
    classify, compute_false_evidence_control, DenominatorSummary, FalseEvidenceControl, GlycanTier,
    PeptideTier, UnassignedCategory, UnassignedEvidence, UnassignedRow,
};
use sage_core::glycan::DissociationMode;
use serde::{Deserialize, Serialize};

pub const UNASSIGNED_TSV_NAME: &str = "results.sage_glycoproteomics.unassigned_spectra.tsv";
pub const UNASSIGNED_SUMMARY_NAME: &str = "results.sage_glycoproteomics.unassigned_summary.json";

/// Compact per-MS2 input record passed from the runner after FDR resolution.
#[derive(Clone, Debug)]
pub struct UnassignedRecordInput {
    pub file: String,
    pub scan: String,
    pub rt_min: f32,
    pub precursor_mz: f64,
    pub charge: u8,
    pub neutral_mass: f64,
    pub inverse_k0: f64,
    pub ccs_angstrom2: f64,
    pub oxonium_count: usize,
    pub regime: DissociationMode,
    pub is_identified: bool,
    pub is_decoy_psm: bool,
    pub evidence: Option<UnassignedEvidence>,
}

/// Per-file/regime denominator summary emitted inside `results.sage_glycoproteomics.unassigned_summary.json`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct PerFileRegimeSummary {
    pub file: String,
    pub regime: String,
    pub total_ms2: usize,
    pub identified: usize,
    pub listed: usize,
    pub no_evidence: usize,
    pub unjudgeable: usize,
    pub below_min_tier_excluded: usize,
    pub balanced: bool,
    pub category_counts: BTreeMap<String, usize>,
    pub false_evidence_control: FalseEvidenceControl,
    pub summary_line: String,
}

/// Top-level `results.sage_glycoproteomics.unassigned_summary.json` report.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct UnassignedSummaryReport {
    pub schema: String,
    pub experimental: bool,
    pub min_tier: String,
    pub decoy_control_enabled: bool,
    pub empty_field_meaning: String,
    pub per_file_regime: BTreeMap<String, PerFileRegimeSummary>,
}

const TSV_HEADERS: [&str; 29] = [
    "scan",
    "file",
    "rt_min",
    "precursor_mz",
    "charge",
    "neutral_mass",
    "inverse_k0",
    "ccs_angstrom2",
    "oxonium_count",
    "regime",
    "primary_category",
    "glycan_tier",
    "peptide_tier",
    "oxonium_b",
    "y0_y1_ladder",
    "neutral_losses",
    "peptide_by",
    "peptide_cz",
    "precursor_arithmetic",
    "killing_gate",
    "cause_code",
    "attachment_class",
    "near_miss_peptide",
    "near_miss_composition",
    "near_miss_score",
    "near_miss_delta_da",
    "glytoucan_accession",
    "definition_level",
    "site_claim",
];

fn write_row<W: std::io::Write>(
    wtr: &mut csv::Writer<W>,
    rec: &UnassignedRecordInput,
    row: &UnassignedRow,
) -> anyhow::Result<()> {
    let rt_s = format!("{:.3}", rec.rt_min);
    let mz_s = format!("{:.5}", rec.precursor_mz);
    let z_s = rec.charge.to_string();
    let nm_s = format!("{:.4}", rec.neutral_mass);
    let k0_s = format!("{:.4}", rec.inverse_k0);
    let ccs_s = format!("{:.2}", rec.ccs_angstrom2);
    let ox_s = rec.oxonium_count.to_string();
    wtr.write_record([
        row.scan.as_str(),
        row.file.as_str(),
        rt_s.as_str(),
        mz_s.as_str(),
        z_s.as_str(),
        nm_s.as_str(),
        k0_s.as_str(),
        ccs_s.as_str(),
        ox_s.as_str(),
        row.regime.as_str(),
        row.primary_category.as_str(),
        row.glycan_tier.as_str(),
        row.peptide_tier.as_str(),
        row.oxonium_b.as_tsv_presence(),
        row.y0_y1_ladder.as_tsv_presence(),
        row.neutral_losses.as_tsv_presence(),
        row.peptide_by.as_tsv_presence(),
        row.peptide_cz.as_tsv_presence(),
        row.precursor_arithmetic.as_tsv_presence(),
        row.killing_gate.as_str(),
        row.cause_code.as_str(),
        row.attachment_class.as_str(),
        row.near_miss_peptide.as_str(),
        row.near_miss_composition.as_str(),
        row.near_miss_score.as_str(),
        row.near_miss_delta_da.as_str(),
        row.glytoucan_accession.as_str(),
        row.definition_level.as_str(),
        row.site_claim.as_str(),
    ])?;
    Ok(())
}

/// Stream scan-sorted `results.sage_glycoproteomics.unassigned_spectra.tsv` and write per-file/regime `results.sage_glycoproteomics.unassigned_summary.json`.
pub fn write_unassigned_outputs(
    output_directory: &Url,
    min_tier: GlycanTier,
    decoy_control_enabled: bool,
    records: Vec<UnassignedRecordInput>,
) -> anyhow::Result<(Url, Url, UnassignedSummaryReport)> {
    let tsv_url = output_directory.join(UNASSIGNED_TSV_NAME)?;
    let summary_url = output_directory.join(UNASSIGNED_SUMMARY_NAME)?;

    // Group strictly by (file, regime) so regimes are never merged.
    let mut groups: BTreeMap<(String, String), Vec<UnassignedRecordInput>> = BTreeMap::new();
    for rec in records {
        let key = (rec.file.clone(), rec.regime.as_str().to_string());
        groups.entry(key).or_default().push(rec);
    }

    let mut per_file_regime: BTreeMap<String, PerFileRegimeSummary> = BTreeMap::new();

    if tsv_url.scheme() == "file" {
        let local_path = tsv_url
            .to_file_path()
            .map_err(|_| anyhow::anyhow!("Invalid local output path for {UNASSIGNED_TSV_NAME}"))?;
        let file = std::fs::File::create(&local_path)?;
        let mut wtr = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(BufWriter::new(file));
        wtr.write_record(TSV_HEADERS)?;
        stream_groups(
            &mut wtr,
            groups,
            min_tier,
            decoy_control_enabled,
            &mut per_file_regime,
        )?;
        wtr.flush()?;
    } else {
        let mut wtr = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(Vec::<u8>::new());
        wtr.write_record(TSV_HEADERS)?;
        stream_groups(
            &mut wtr,
            groups,
            min_tier,
            decoy_control_enabled,
            &mut per_file_regime,
        )?;
        wtr.flush()?;
        let bytes = wtr.into_inner()?;
        sage_cloudpath::write_bytes_sync(&tsv_url, bytes)?;
    }

    let report = UnassignedSummaryReport {
        schema: "sage_glycoproteomics.unassigned_summary.v1".to_string(),
        experimental: true,
        min_tier: min_tier.as_str().to_string(),
        decoy_control_enabled,
        empty_field_meaning: "not_observable".to_string(),
        per_file_regime,
    };
    let summary_bytes = serde_json::to_vec_pretty(&report)?;
    sage_cloudpath::write_bytes_sync(&summary_url, summary_bytes)?;

    Ok((tsv_url, summary_url, report))
}

fn stream_groups<W: std::io::Write>(
    wtr: &mut csv::Writer<W>,
    groups: BTreeMap<(String, String), Vec<UnassignedRecordInput>>,
    min_tier: GlycanTier,
    decoy_control_enabled: bool,
    out_summary: &mut BTreeMap<String, PerFileRegimeSummary>,
) -> anyhow::Result<()> {
    for ((file, regime_label), mut bucket) in groups {
        // Deterministic ordering independent of Rayon thread scheduling.
        bucket.sort_by(|a, b| a.scan.cmp(&b.scan));

        let mut denom = DenominatorSummary::default();
        let mut below_min_tier_excluded = 0usize;
        let mut shifted_null_hits = 0usize;
        let mut decoy_near_miss_count = 0usize;
        let mut entrapment_near_miss_count = 0usize;
        let mut decoy_psm_scans = 0usize;

        for rec in bucket {
            if rec.is_identified {
                denom.record_outcome(true, None, rec.regime);
                continue;
            }
            let Some(ref ev) = rec.evidence else {
                if rec.is_decoy_psm {
                    decoy_psm_scans += 1;
                }
                denom.record_outcome(false, None, rec.regime);
                continue;
            };
            if ev.shifted_oxonium_positive {
                shifted_null_hits += 1;
            }
            match classify(ev, rec.regime) {
                Some(UnassignedCategory::LowQualityUnjudgeable) => {
                    denom.record_outcome(false, Some(ev), rec.regime);
                }
                Some(cat) => {
                    let drop_for_tier = ev.glycan_tier < min_tier
                        && ev.peptide_tier == PeptideTier::P0
                        && cat != UnassignedCategory::GateRemovedOrSkipped;
                    if drop_for_tier {
                        below_min_tier_excluded += 1;
                        denom.record_outcome(false, None, rec.regime);
                    } else {
                        if ev.near_miss_is_decoy {
                            decoy_near_miss_count += 1;
                        }
                        if ev.near_miss_is_entrapment {
                            entrapment_near_miss_count += 1;
                        }
                        let row = UnassignedRow::from_evidence(
                            &file,
                            &rec.scan,
                            rec.regime,
                            &regime_label,
                            cat,
                            ev,
                        );
                        write_row(wtr, &rec, &row)?;
                        denom.record_outcome(false, Some(ev), rec.regime);
                    }
                }
                None => {
                    denom.record_outcome(false, None, rec.regime);
                }
            }
        }

        let fec = compute_false_evidence_control(
            decoy_control_enabled,
            denom.total_ms2,
            denom.listed,
            shifted_null_hits,
            decoy_near_miss_count,
            entrapment_near_miss_count,
            decoy_psm_scans,
        );
        let summary_line = format!(
            "{file} | {regime_label}: identified={} listed={} (false_evidence_rate={:.5}) no_evidence={} unjudgeable={} / total_ms2={}",
            denom.identified,
            denom.listed,
            fec.estimated_false_evidence_rate,
            denom.no_evidence,
            denom.unjudgeable,
            denom.total_ms2
        );
        log::info!("[unassigned] {summary_line}");

        let key = format!("{file}|{regime_label}");
        let summary = PerFileRegimeSummary {
            file,
            regime: regime_label,
            total_ms2: denom.total_ms2,
            identified: denom.identified,
            listed: denom.listed,
            no_evidence: denom.no_evidence,
            unjudgeable: denom.unjudgeable,
            below_min_tier_excluded,
            balanced: denom.is_balanced(),
            category_counts: denom.category_counts,
            false_evidence_control: fec,
            summary_line,
        };
        out_summary.insert(key, summary);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use sage_core::glycan::unassigned::{EarlyGateOutcome, FragmentFamilies};

    #[test]
    fn test_streaming_writer_sorts_balances_and_marks_not_observable() {
        let dir = std::env::temp_dir().join(format!(
            "sage_t05_writer_{}",
            std::process::id()
        ));
        let _ = std::fs::create_dir_all(&dir);
        let url = Url::from_directory_path(&dir).unwrap();

        let rec_etd = UnassignedRecordInput {
            file: "b.mgf".to_string(),
            scan: "scan=02".to_string(),
            rt_min: 12.345,
            precursor_mz: 812.34567,
            charge: 3,
            neutral_mass: 2434.0152,
            inverse_k0: 1.1234,
            ccs_angstrom2: 678.91,
            oxonium_count: 2,
            regime: DissociationMode::Etcid,
            is_identified: false,
            is_decoy_psm: false,
            evidence: Some(UnassignedEvidence {
                glycan_tier: GlycanTier::G1,
                peptide_tier: PeptideTier::P0,
                families: FragmentFamilies::resolve_for_regime(
                    DissociationMode::Etcid,
                    false,
                    false,
                    true,
                    false,
                    false,
                    false,
                    false,
                ),
                ..Default::default()
            }),
        };
        let rec_hcd_listed = UnassignedRecordInput {
            file: "a.mgf".to_string(),
            scan: "scan=10".to_string(),
            rt_min: 20.5,
            precursor_mz: 1001.5,
            charge: 2,
            neutral_mass: 2000.9854,
            inverse_k0: 0.0,
            ccs_angstrom2: 0.0,
            oxonium_count: 4,
            regime: DissociationMode::Hcd,
            is_identified: false,
            is_decoy_psm: false,
            evidence: Some(UnassignedEvidence {
                glycan_tier: GlycanTier::G1,
                peptide_tier: PeptideTier::P0,
                ..Default::default()
            }),
        };
        let rec_hcd_id = UnassignedRecordInput {
            file: "a.mgf".to_string(),
            scan: "scan=01".to_string(),
            rt_min: 1.0,
            precursor_mz: 500.0,
            charge: 2,
            neutral_mass: 997.9854,
            inverse_k0: 0.0,
            ccs_angstrom2: 0.0,
            oxonium_count: 3,
            regime: DissociationMode::Hcd,
            is_identified: true,
            is_decoy_psm: false,
            evidence: None,
        };
        let rec_hcd_low = UnassignedRecordInput {
            file: "a.mgf".to_string(),
            scan: "scan=05".to_string(),
            rt_min: 5.0,
            precursor_mz: 600.0,
            charge: 2,
            neutral_mass: 1197.9854,
            inverse_k0: 0.0,
            ccs_angstrom2: 0.0,
            oxonium_count: 0,
            regime: DissociationMode::Hcd,
            is_identified: false,
            is_decoy_psm: false,
            evidence: Some(UnassignedEvidence::from_early_gate(
                EarlyGateOutcome::TooFewPeaks,
            )),
        };
        let rec_hcd_none = UnassignedRecordInput {
            file: "a.mgf".to_string(),
            scan: "scan=09".to_string(),
            rt_min: 9.0,
            precursor_mz: 700.0,
            charge: 2,
            neutral_mass: 1397.9854,
            inverse_k0: 0.0,
            ccs_angstrom2: 0.0,
            oxonium_count: 0,
            regime: DissociationMode::Hcd,
            is_identified: false,
            is_decoy_psm: true,
            evidence: None,
        };

        let (tsv_url, summary_url, report) = write_unassigned_outputs(
            &url,
            GlycanTier::G1,
            true,
            vec![rec_hcd_listed, rec_etd, rec_hcd_id, rec_hcd_low, rec_hcd_none],
        )
        .unwrap();

        assert!(tsv_url.as_str().ends_with("results.sage_glycoproteomics.unassigned_spectra.tsv"));
        assert!(summary_url.as_str().ends_with("results.sage_glycoproteomics.unassigned_summary.json"));

        let tsv_txt = std::fs::read_to_string(tsv_url.to_file_path().unwrap()).unwrap();
        let lines: Vec<&str> = tsv_txt.lines().collect();
        assert_eq!(lines.len(), 3); // header + 2 listed rows
        assert!(lines[1].starts_with("scan=10\ta.mgf\t20.500\t1001.50000\t2\t2000.9854\t0.0000\t0.00\t4\thcd\t"));
        assert!(lines[2].starts_with("scan=02\tb.mgf\t12.345\t812.34567\t3\t2434.0152\t1.1234\t678.91\t2\tetcid\t"));
        // oxonium_b column (index 13) must be empty for ETciD (not_observable)
        let etcid_cols: Vec<&str> = lines[2].split('\t').collect();
        assert_eq!(etcid_cols.len(), 29);
        assert_eq!(etcid_cols[13], "");

        assert!(summary_url.to_file_path().unwrap().exists());
        let a_sum = &report.per_file_regime["a.mgf|hcd"];
        assert!(a_sum.balanced);
        assert_eq!(a_sum.total_ms2, 4);
        assert_eq!(a_sum.identified, 1);
        assert_eq!(a_sum.listed, 1);
        assert_eq!(a_sum.no_evidence, 1);
        assert_eq!(a_sum.unjudgeable, 1);
        assert!(a_sum.false_evidence_control.estimated_false_evidence_rate > 0.0);
        assert!(a_sum.summary_line.contains("false_evidence_rate="));
        assert!(a_sum.summary_line.contains("total_ms2=4"));
        assert_eq!(a_sum.false_evidence_control.decoy_psm_scans, 1);

        let b_sum = &report.per_file_regime["b.mgf|etcid"];
        assert!(b_sum.balanced);
        assert_eq!(b_sum.total_ms2, 1);
        assert_eq!(b_sum.listed, 1);

        let _ = std::fs::remove_dir_all(&dir);
    }
}
