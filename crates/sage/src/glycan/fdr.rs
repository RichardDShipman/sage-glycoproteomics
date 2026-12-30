//! Workstream H (`T08` + small-n decoy tail): Error control — L2-regularized 10-feature diagonal
//! Fisher discriminant, stratified 2D peptide+glycan FDR (`dissociation_mode x linkage x occupancy_class`),
//! Jeffreys continuity correction `(D+0.5)/(T+0.5)` paired with a conservative Gumbel decoy-tail
//! estimator in the `D == 0 && T < 50` upper tail (never emitting `q = 0.0`), tie-block scoring,
//! and full per-stratum audit for MIRAGE `run_metadata.json`.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::GlycanPSMRecord;

pub const FDR_ESTIMATOR_NAME: &str =
    "jeffreys_(D+0.5)/(T+0.5)_with_conservative_gumbel_decoy_tail_small_n";

/// Conservative Gumbel right-tail fit over a stratum's decoy score distribution.
#[derive(Clone, Debug, PartialEq)]
pub struct GumbelDecoyTail {
    pub mu: f64,
    pub beta: f64,
    pub max_decoy: f64,
    pub n_decoys: usize,
}

impl GumbelDecoyTail {
    /// Right-tail survival probability `P(S >= s)` computed without cancellation.
    #[inline]
    pub fn survival(&self, s: f64) -> f64 {
        let z = (s - self.mu) / self.beta;
        if z > 700.0 {
            0.0
        } else if z > 35.0 {
            (-z).exp()
        } else {
            (-(-(-z).exp()).exp_m1()).clamp(0.0, 1.0)
        }
    }

    /// Expected decoy count at or above score `s`.
    #[inline]
    pub fn expected_decoys(&self, s: f64) -> f64 {
        (self.n_decoys as f64) * self.survival(s)
    }
}

/// Fit a conservative Gumbel upper-tail null model from decoy scores (`n >= 50`).
/// Anchors `beta` to the larger of method-of-moments and empirical `q95 - q50`,
/// and anchors `mu` on `q95` (robust against a single extreme decoy outlier).
pub fn fit_conservative_gumbel_tail(decoy_scores: &[f64]) -> Option<GumbelDecoyTail> {
    let n = decoy_scores.len();
    if n < 50 {
        return None;
    }
    let mut sorted: Vec<f64> = decoy_scores
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .collect();
    if sorted.len() < 50 {
        return None;
    }
    let n_eff = sorted.len();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let mean = sorted.iter().sum::<f64>() / (n_eff as f64);
    let var = sorted
        .iter()
        .map(|&x| {
            let d = x - mean;
            d * d
        })
        .sum::<f64>()
        / (n_eff as f64);
    let std = var.sqrt();
    let q50 = sorted[n_eff / 2];
    let q95 = sorted[((n_eff - 1) * 95) / 100];
    let max_decoy = sorted[n_eff - 1];

    let beta_mom = (6.0_f64.sqrt() / std::f64::consts::PI) * std;
    let mu_mom = mean - 0.577_215_664_9 * beta_mom;
    // Gumbel quantiles: z_95 = 2.970195, z_50 = 0.366513, diff = 2.603682.
    let beta_tail = (q95 - q50) / 2.603_68;
    let beta = beta_mom.max(beta_tail).max(1e-6);
    let mu = mu_mom.max(q95 - 2.970_195 * beta);

    Some(GumbelDecoyTail {
        mu,
        beta,
        max_decoy,
        n_decoys: n_eff,
    })
}

/// Per-stratum FDR and small-n diagnostic summary recorded inside `FdrAuditReport`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct FdrStratumAudit {
    pub stratum_key: String,
    pub dissociation_mode: String,
    pub linkage: String,
    pub occupancy_class: String,
    pub n_targets: usize,
    pub n_decoys: usize,
    pub min_achievable_q: f64,
    pub small_n_insufficient_decoys: bool,
    pub pass_joint_1pct: usize,
    pub q0_count: usize,
    pub entrapment_count: usize,
    #[serde(default)]
    pub decoy_tail_used: bool,
    #[serde(default)]
    pub decoy_tail_mu: Option<f64>,
    #[serde(default)]
    pub decoy_tail_beta: Option<f64>,
}

/// Summary of FDR, entrapment, hypothesis-class mixture, and localization FLR for MIRAGE `run_metadata.json`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct FdrAuditReport {
    pub estimator: String,
    pub lda_used: bool,
    pub lda_features: Vec<String>,
    pub n_targets: usize,
    pub n_decoys: usize,
    pub pass_joint_1pct: usize,
    pub q0_target_fraction: f64,
    pub neugc_entrapment_count: usize,
    pub neugc_entrapment_rate: f64,
    pub hypothesis_class_counts: BTreeMap<String, usize>,
    pub localization_level_counts: BTreeMap<String, usize>,
    #[serde(default)]
    pub strata: Vec<FdrStratumAudit>,
}

fn default_lda_features() -> Vec<String> {
    vec![
        "score".to_string(),
        "peptide_score".to_string(),
        "glycan_score".to_string(),
        "ppm_gaussian_4ppm".to_string(),
        "delta_score".to_string(),
        "y_vote_count".to_string(),
        "matched_fraction".to_string(),
        "by_matched_fraction".to_string(),
        "cz_matched_fraction".to_string(),
        "ms1_envelope_cosine".to_string(),
    ]
}

fn linkage_stratum(psm: &GlycanPSMRecord) -> &'static str {
    match psm.pool_origin.as_str() {
        "O" | "O+O" => "O",
        "N" | "N+O" => "N",
        _ => {
            if matches!(psm.glycosite_pos.chars().next(), Some('S' | 'T')) {
                "O"
            } else {
                "N"
            }
        }
    }
}

/// Perform L2-regularized 10-feature diagonal Fisher discriminant scoring and stratified
/// 2D (peptide + glycan) Jeffreys continuity-corrected target-decoy q-value estimation.
/// Every sub-stratum audit is preserved inside `report.strata`.
pub fn compute_q_values_with_audit(psms: &mut [GlycanPSMRecord]) -> FdrAuditReport {
    let mut report = FdrAuditReport {
        estimator: FDR_ESTIMATOR_NAME.to_string(),
        lda_features: default_lda_features(),
        ..Default::default()
    };
    if psms.is_empty() {
        return report;
    }

    // Partition by (dissociation_mode, linkage_stratum) so one regime or linkage never
    // perturbs another stratum's discriminant weights or q-values (A1 / T08).
    let mut groups: BTreeMap<(String, &'static str), Vec<usize>> = BTreeMap::new();
    for (idx, p) in psms.iter().enumerate() {
        groups
            .entry((p.dissociation_mode.clone(), linkage_stratum(p)))
            .or_default()
            .push(idx);
    }

    let mut total_q0 = 0usize;
    for ((mode, linkage), indices) in groups {
        let mut sub: Vec<GlycanPSMRecord> = indices.iter().map(|&i| psms[i].clone()).collect();
        let n_multi_t = sub.iter().filter(|p| p.glycan_count >= 2 && !p.is_decoy).count();
        let n_multi_d = sub.iter().filter(|p| p.glycan_count >= 2 && p.is_decoy).count();
        let occupancy_batches: Vec<(&str, Vec<usize>)> =
            if n_multi_t >= 100 && n_multi_d >= 5 && (n_multi_t + n_multi_d) < sub.len() {
                let single_idx: Vec<usize> =
                    (0..sub.len()).filter(|&i| sub[i].glycan_count < 2).collect();
                let multi_idx: Vec<usize> =
                    (0..sub.len()).filter(|&i| sub[i].glycan_count >= 2).collect();
                vec![("single", single_idx), ("multi_2plus", multi_idx)]
            } else {
                vec![("pooled", (0..sub.len()).collect())]
            };

        for (occ_cls, local_indices) in occupancy_batches {
            if local_indices.is_empty() {
                continue;
            }
            let mut batch: Vec<GlycanPSMRecord> =
                local_indices.iter().map(|&i| sub[i].clone()).collect();
            let sub_rep = compute_single_stratum_q_values(&mut batch, &mode, linkage, occ_cls);
            for (&local_i, updated) in local_indices.iter().zip(batch.into_iter()) {
                sub[local_i] = updated;
            }
            report.lda_used |= sub_rep.lda_used;
            report.n_targets += sub_rep.n_targets;
            report.n_decoys += sub_rep.n_decoys;
            report.pass_joint_1pct += sub_rep.pass_joint_1pct;
            report.neugc_entrapment_count += sub_rep.neugc_entrapment_count;
            total_q0 += sub_rep.strata.iter().map(|s| s.q0_count).sum::<usize>();
            for (k, v) in sub_rep.hypothesis_class_counts {
                *report.hypothesis_class_counts.entry(k).or_insert(0) += v;
            }
            for (k, v) in sub_rep.localization_level_counts {
                *report.localization_level_counts.entry(k).or_insert(0) += v;
            }
            report.strata.extend(sub_rep.strata);
        }

        for (&orig_i, updated) in indices.iter().zip(sub.into_iter()) {
            psms[orig_i] = updated;
        }
    }

    if report.pass_joint_1pct > 0 {
        report.q0_target_fraction = (total_q0 as f64) / (report.pass_joint_1pct as f64);
        report.neugc_entrapment_rate =
            (report.neugc_entrapment_count as f64) / (report.pass_joint_1pct as f64);
    }
    report
}

fn compute_single_stratum_q_values(
    psms: &mut [GlycanPSMRecord],
    dissociation_mode: &str,
    linkage: &str,
    occupancy_class: &str,
) -> FdrAuditReport {
    let mut report = FdrAuditReport {
        estimator: FDR_ESTIMATOR_NAME.to_string(),
        lda_features: default_lda_features(),
        ..Default::default()
    };
    if psms.is_empty() {
        return report;
    }

    let n_t = psms.iter().filter(|p| !p.is_decoy).count();
    let n_d = psms.iter().filter(|p| p.is_decoy).count();
    report.n_targets = n_t;
    report.n_decoys = n_d;

    if n_t >= 10 && n_d >= 5 {
        let mut target_scores: Vec<f64> =
            psms.iter().filter(|p| !p.is_decoy).map(|p| p.score).collect();
        target_scores.sort_by(|a, b| b.total_cmp(a));
        let mut decoy_scores: Vec<f64> =
            psms.iter().filter(|p| p.is_decoy).map(|p| p.score).collect();
        decoy_scores.sort_by(|a, b| b.total_cmp(a));
        let decoy_p99 = if decoy_scores.len() >= 20 {
            decoy_scores[(decoy_scores.len() / 100).min(decoy_scores.len() - 1)]
        } else {
            decoy_scores[0]
        };
        let n_t_above_p99 = target_scores.iter().filter(|&&s| s > decoy_p99).count();
        let n_d_above_p99 = decoy_scores.iter().filter(|&&s| s > decoy_p99).count();
        let excess_above_p99 = n_t_above_p99.saturating_sub(n_d_above_p99);
        let max_ppm_off = if matches!(dissociation_mode, "timstof_pasef" | "cid") {
            12.0
        } else {
            5.0
        };
        let has_cz = psms.iter().any(|p| p.cz_matched_fraction > 0.0);
        let has_ms1 = psms.iter().any(|p| p.ms1_envelope_available);

        // Estimate run-level mass calibration offset & empirical ppm spread only from clean targets
        // above the 99th-pct decoy score; fall back to neutral (0.0, 6.0) on sparse/noisy strata.
        let (ppm_offset, ppm_sigma) = if excess_above_p99 >= 15 && n_t_above_p99 >= 10 {
            let mut ppms: Vec<f64> = psms
                .iter()
                .filter(|p| !p.is_decoy && p.score > decoy_p99)
                .map(|p| p.ppm_error)
                .collect();
            ppms.sort_by(|a, b| a.total_cmp(b));
            let med = ppms[ppms.len() / 2];
            let ppm_offset = if med.abs() >= 1.5 {
                med.clamp(-max_ppm_off, max_ppm_off)
            } else {
                0.0
            };
            let mut devs: Vec<f64> = ppms.iter().map(|&x| (x - ppm_offset).abs()).collect();
            devs.sort_by(|a, b| a.total_cmp(b));
            let sigma = (devs[devs.len() / 2] * 1.4826).clamp(2.5, 6.0);
            (ppm_offset, sigma)
        } else {
            (0.0, 6.0)
        };
        let raw_feat = |p: &GlycanPSMRecord| -> [f64; 10] {
            [
                p.score,
                p.peptide_score,
                p.glycan_score,
                (-0.5 * ((p.ppm_error - ppm_offset) / ppm_sigma).powi(2)).exp(),
                p.delta_score,
                p.y_vote_count as f64,
                p.matched_fraction,
                p.by_matched_fraction,
                p.cz_matched_fraction,
                if p.ms1_envelope_available { p.ms1_envelope_cosine } else { 0.0 },
            ]
        };
        let n_all = psms.len() as f64;
        let mut g_sum = [0.0_f64; 10];
        for p in psms.iter() {
            let r = raw_feat(p);
            for i in 0..10 {
                g_sum[i] += r[i];
            }
        }
        let mut g_mean = [0.0_f64; 10];
        for i in 0..10 {
            g_mean[i] = g_sum[i] / n_all;
        }
        let mut g_var = [0.0_f64; 10];
        for p in psms.iter() {
            let r = raw_feat(p);
            for i in 0..10 {
                let d = r[i] - g_mean[i];
                g_var[i] += d * d;
            }
        }
        let mut g_std = [1.0_f64; 10];
        for i in 0..10 {
            g_std[i] = ((g_var[i] / n_all) + 1e-6).sqrt();
        }
        let feat = |p: &GlycanPSMRecord| -> [f64; 10] {
            let r = raw_feat(p);
            [
                (r[0] - g_mean[0]) / g_std[0],
                (r[1] - g_mean[1]) / g_std[1],
                (r[2] - g_mean[2]) / g_std[2],
                (r[3] - g_mean[3]) / g_std[3],
                (r[4] - g_mean[4]) / g_std[4],
                (r[5] - g_mean[5]) / g_std[5],
                (r[6] - g_mean[6]) / g_std[6],
                (r[7] - g_mean[7]) / g_std[7],
                (r[8] - g_mean[8]) / g_std[8],
                (r[9] - g_mean[9]) / g_std[9],
            ]
        };
        let is_sparse_o = linkage == "O"
            && !(excess_above_p99 >= 20 && n_t_above_p99 >= 2 * n_d_above_p99.max(1));
        if is_sparse_o {
            // Physics-grounded standardized O-linked discriminant for sparse strata (zero label leakage):
            // peptide_score + delta_score lead; glycan_score z is capped by peptide support so N-bleed
            // decoys (low pep, huge gly) cannot enter the upper tail.
            report.lda_used = false;
            for p in psms.iter_mut() {
                let f = feat(p);
                let gly_z_capped = f[2].min(f[1].max(0.0));
                let ds = 0.48 * f[1]
                    + 0.40 * f[4]
                    + 0.08 * gly_z_capped
                    + if has_cz { 0.04 * f[8] } else { 0.0 }
                    + if has_ms1 { 0.04 * f[9] } else { 0.0 };
                p.discriminant_score = (ds * 100.0).round() / 100.0;
            }
        } else {
            // Two-pass Percolator-style positive set: targets above 98th-pct decoy (capped at top 12.5%)
            let decoy_p98 = if decoy_scores.len() >= 20 {
                decoy_scores[(decoy_scores.len() / 50).min(decoy_scores.len() - 1)]
            } else {
                f64::NEG_INFINITY
            };
            let pos_cutoff = if target_scores.len() >= 80 {
                let pct_cut = target_scores[(target_scores.len() / 8).max(15).min(target_scores.len() - 1)];
                let floor_cut = target_scores[19.min(target_scores.len() - 1)];
                pct_cut.max(decoy_p98).min(floor_cut)
            } else {
                f64::NEG_INFINITY
            };

            let fit_lda = |items: &[GlycanPSMRecord], is_pos: &dyn Fn(&GlycanPSMRecord) -> bool| -> Option<[f64; 10]> {
                let mut sum_t = [0.0_f64; 10];
                let mut sum_d = [0.0_f64; 10];
                let mut n_t_pos = 0usize;
                for p in items.iter() {
                    let f = feat(p);
                    if p.is_decoy {
                        for i in 0..10 {
                            sum_d[i] += f[i];
                        }
                    } else if is_pos(p) {
                        n_t_pos += 1;
                        for i in 0..10 {
                            sum_t[i] += f[i];
                        }
                    }
                }
                if n_t_pos < 5 {
                    return None;
                }
                let n_t_eff = n_t_pos.max(1);
                let mut mu_t = [0.0_f64; 10];
                let mut mu_d = [0.0_f64; 10];
                for i in 0..10 {
                    mu_t[i] = sum_t[i] / (n_t_eff as f64);
                    mu_d[i] = sum_d[i] / (n_d as f64);
                }
                let mut var_t = [0.0_f64; 10];
                let mut var_d = [0.0_f64; 10];
                for p in items.iter() {
                    let f = feat(p);
                    if p.is_decoy {
                        for i in 0..10 {
                            let d = f[i] - mu_d[i];
                            var_d[i] += d * d;
                        }
                    } else if is_pos(p) {
                        for i in 0..10 {
                            let d = f[i] - mu_t[i];
                            var_t[i] += d * d;
                        }
                    }
                }
                let mut w = [0.0_f64; 10];
                let mut norm2 = 0.0_f64;
                for i in 0..10 {
                    // Eliminate matched_fraction == by_matched_fraction double-count when cz == 0.
                    if i == 6 && !has_cz {
                        w[i] = 0.0;
                        continue;
                    }
                    let vt = var_t[i] / (n_t_eff as f64);
                    let vd = var_d[i] / (n_d as f64);
                    let raw = ((mu_t[i] - mu_d[i]) / (vt + vd + 1.0)).max(0.0);
                    w[i] = raw;
                    norm2 += raw * raw;
                }
                let norm = norm2.sqrt();
                if norm > 1e-9 {
                    for i in 0..10 {
                        w[i] /= norm;
                    }
                    Some(w)
                } else {
                    None
                }
            };

            let n_t_pos_init = psms.iter().filter(|p| !p.is_decoy && p.score >= pos_cutoff).count();
            if let Some(mut w) = fit_lda(psms, &|p| p.score >= pos_cutoff) {
                report.lda_used = true;
                let ds_alpha = if n_t_pos_init >= 60 { 0.25 } else { 0.70 };
                for p in psms.iter_mut() {
                    let f = feat(p);
                    let lda_z: f64 = (0..10).map(|i| w[i] * f[i]).sum();
                    let ds = ds_alpha * f[0] + (1.0 - ds_alpha) * lda_z;
                    p.discriminant_score = (ds * 100.0).round() / 100.0;
                }
                // Pass 2 refinement on preliminary q <= 0.05 targets when sufficient positives exist
                if n_t >= 40 && n_d >= 10 {
                    let mut order: Vec<usize> = (0..psms.len()).collect();
                    order.sort_by(|&a, &b| psms[b].discriminant_score.total_cmp(&psms[a].discriminant_score));
                    let mut t_cnt = 0usize;
                    let mut d_cnt = 0usize;
                    let mut pass1_q = vec![1.0_f64; psms.len()];
                    for &idx in &order {
                        if psms[idx].is_decoy {
                            d_cnt += 1;
                        } else {
                            t_cnt += 1;
                        }
                        pass1_q[idx] = if t_cnt > 0 { ((d_cnt as f64) / (t_cnt as f64)).min(1.0) } else { 1.0 };
                    }
                    let mut min_q = 1.0_f64;
                    for &idx in order.iter().rev() {
                        if pass1_q[idx] < min_q {
                            min_q = pass1_q[idx];
                        } else {
                            pass1_q[idx] = min_q;
                        }
                    }
                    let mut pos_ids: std::collections::HashSet<String> = std::collections::HashSet::new();
                    for (idx, p) in psms.iter().enumerate() {
                        if !p.is_decoy && pass1_q[idx] <= 0.05 {
                            pos_ids.insert(p.scan.clone());
                        }
                    }
                    if pos_ids.len() >= 15 {
                        if let Some(w2) = fit_lda(psms, &|p| pos_ids.contains(&p.scan)) {
                            w = w2;
                            let ds_alpha2 = if pos_ids.len() >= 30 { 0.20 } else { 0.60 };
                            for p in psms.iter_mut() {
                                let f = feat(p);
                                let lda_z: f64 = (0..10).map(|i| w[i] * f[i]).sum();
                                let ds = ds_alpha2 * f[0] + (1.0 - ds_alpha2) * lda_z;
                                p.discriminant_score = (ds * 100.0).round() / 100.0;
                            }
                        }
                    }
                }
            } else {
                for p in psms.iter_mut() {
                    p.discriminant_score = ((0.85 * p.score
                        + 0.15 * p.delta_score
                        + 10.0 * (-0.5 * (p.ppm_error / 4.0).powi(2)).exp())
                        * 100.0)
                        .round()
                        / 100.0;
                }
            }
        }
    } else {
        for p in psms.iter_mut() {
            p.discriminant_score = ((0.85 * p.score
                + 0.15 * p.delta_score
                + 10.0 * (-0.5 * (p.ppm_error / 4.0).powi(2)).exp())
                * 100.0)
                .round()
                / 100.0;
        }
    }

    // Primary Target-Decoy q-value ranked by `discriminant_score` with tie blocks.
    // Uses Jeffreys `(D + 0.5) / (T + 0.5)` whenever the clean upper tail has `>= 50` targets.
    // Only when `t_clean < 50` (small-n strata such as serum/plasma O-linked) does it pair with
    // a conservative Gumbel decoy-tail estimate for `D == 0 && score > max_decoy` (floor 0.00001).
    let decoy_ds: Vec<f64> = psms
        .iter()
        .filter(|p| p.is_decoy)
        .map(|p| p.discriminant_score)
        .collect();
    let pep_tail = fit_conservative_gumbel_tail(&decoy_ds);
    let t_clean_pep = pep_tail
        .as_ref()
        .map(|tail| {
            psms.iter()
                .filter(|p| !p.is_decoy && p.discriminant_score > tail.max_decoy)
                .count()
        })
        .unwrap_or(usize::MAX);
    let use_pep_tail = t_clean_pep > 0 && t_clean_pep < 50;
    let mut decoy_tail_used = false;

    psms.sort_by(|a, b| b.discriminant_score.total_cmp(&a.discriminant_score));
    let mut targets = 0usize;
    let mut decoys = 0usize;
    let mut i = 0usize;
    while i < psms.len() {
        let block_score = psms[i].discriminant_score;
        let mut j = i;
        while j < psms.len() && psms[j].discriminant_score == block_score {
            if psms[j].is_decoy {
                decoys += 1;
            } else {
                targets += 1;
            }
            j += 1;
        }
        let jeffreys = if targets == 0 {
            1.0
        } else {
            (((decoys as f64) + 0.5) / ((targets as f64) + 0.5)).min(1.0)
        };
        let fdr = if targets == 0 {
            1.0
        } else if use_pep_tail && decoys == 0 {
            if let Some(ref tail) = pep_tail {
                if block_score > tail.max_decoy {
                    let d_hat = tail.expected_decoys(block_score);
                    let tail_fdr = (d_hat / (targets as f64)).clamp(0.00001, 1.0);
                    if tail_fdr < jeffreys {
                        decoy_tail_used = true;
                        tail_fdr
                    } else {
                        jeffreys
                    }
                } else {
                    jeffreys
                }
            } else {
                jeffreys
            }
        } else {
            jeffreys
        };
        for psm in &mut psms[i..j] {
            psm.q_value = fdr;
        }
        i = j;
    }
    let mut min_q = 1.0_f64;
    for psm in psms.iter_mut().rev() {
        if psm.q_value < min_q {
            min_q = psm.q_value;
        } else {
            psm.q_value = min_q;
        }
        psm.q_value = ((psm.q_value * 100000.0).ceil() / 100000.0).clamp(0.00001, 1.0);
    }

    // Empirical 2D Glycan-Axis FDR using paired random-shift glycan decoys (FR-GS-23/28)
    // with Jeffreys continuity correction, conservative small-n Gumbel decoy tail, and
    // tie-block reverse monotone sweep (low glycan scores never inherit high-score q-values).
    let mut target_glycan_scores: Vec<f64> = psms
        .iter()
        .filter(|p| !p.is_decoy)
        .map(|p| p.glycan_score)
        .collect();
    let mut decoy_glycan_scores: Vec<f64> = psms
        .iter()
        .filter(|p| !p.is_decoy)
        .map(|p| p.decoy_glycan_score)
        .collect();
    target_glycan_scores.sort_by(|a, b| a.total_cmp(b));
    decoy_glycan_scores.sort_by(|a, b| a.total_cmp(b));
    let gly_tail = fit_conservative_gumbel_tail(&decoy_glycan_scores);
    let t_clean_gly = gly_tail
        .as_ref()
        .map(|tail| {
            target_glycan_scores
                .iter()
                .filter(|&&s| s > tail.max_decoy)
                .count()
        })
        .unwrap_or(usize::MAX);
    let use_gly_tail = t_clean_gly > 0 && t_clean_gly < 50;

    if !decoy_glycan_scores.is_empty() && !target_glycan_scores.is_empty() {
        for psm in psms.iter_mut() {
            let d_above = decoy_glycan_scores.len()
                - decoy_glycan_scores.partition_point(|&s| s < psm.glycan_score);
            let t_above = (target_glycan_scores.len()
                - target_glycan_scores.partition_point(|&s| s < psm.glycan_score))
            .max(1);
            let jeffreys = (((d_above as f64) + 0.5) / ((t_above as f64) + 0.5)).min(1.0);
            let gfdr = if use_gly_tail && d_above == 0 {
                if let Some(ref tail) = gly_tail {
                    if psm.glycan_score > tail.max_decoy {
                        let d_hat = tail.expected_decoys(psm.glycan_score);
                        let tail_fdr = (d_hat / (t_above as f64)).clamp(0.00001, 1.0);
                        if tail_fdr < jeffreys {
                            decoy_tail_used = true;
                            tail_fdr
                        } else {
                            jeffreys
                        }
                    } else {
                        jeffreys
                    }
                } else {
                    jeffreys
                }
            } else {
                jeffreys
            };
            psm.glycan_q_value = ((gfdr * 1e5).ceil() / 1e5).clamp(0.00001, 1.0);
        }
        let mut order: Vec<usize> = (0..psms.len()).collect();
        order.sort_by(|&a, &b| psms[b].glycan_score.total_cmp(&psms[a].glycan_score));
        // Pure tie-block reverse monotone sweep (lowest glycan_score -> highest glycan_score).
        let mut rev_min = 1.0_f64;
        let mut ri = order.len();
        while ri > 0 {
            let block_gscore = psms[order[ri - 1]].glycan_score;
            let mut rj = ri;
            let mut block_raw_min = rev_min;
            while rj > 0 && psms[order[rj - 1]].glycan_score == block_gscore {
                let q = psms[order[rj - 1]].glycan_q_value;
                if q < block_raw_min {
                    block_raw_min = q;
                }
                rj -= 1;
            }
            for &idx in &order[rj..ri] {
                psms[idx].glycan_q_value = block_raw_min;
            }
            rev_min = block_raw_min;
            ri = rj;
        }
    } else {
        for psm in psms.iter_mut() {
            psm.glycan_q_value = 1.0;
        }
    }

    // Populate audit metrics at joint 1% FDR
    let mut q0_count = 0usize;
    for p in psms.iter() {
        if !p.is_decoy && p.q_value <= 0.01 && p.glycan_q_value <= 0.01 {
            report.pass_joint_1pct += 1;
            if p.q_value == 0.0 || p.glycan_q_value == 0.0 {
                q0_count += 1;
            }
            if p.glycan_role == "entrapment" {
                report.neugc_entrapment_count += 1;
            }
            *report
                .hypothesis_class_counts
                .entry(p.hypothesis_class.clone())
                .or_insert(0) += 1;
            *report
                .localization_level_counts
                .entry(p.localization_level.clone())
                .or_insert(0) += 1;
        }
    }
    if report.pass_joint_1pct > 0 {
        report.q0_target_fraction =
            (q0_count as f64) / (report.pass_joint_1pct as f64);
        report.neugc_entrapment_rate =
            (report.neugc_entrapment_count as f64) / (report.pass_joint_1pct as f64);
    }
    let min_achievable_q = if n_t > 0 {
        ((0.5 / ((n_t as f64) + 0.5)) * 1e5).ceil() / 1e5
    } else {
        1.0
    };
    report.strata.push(FdrStratumAudit {
        stratum_key: format!("{dissociation_mode}:{linkage}:{occupancy_class}"),
        dissociation_mode: dissociation_mode.to_string(),
        linkage: linkage.to_string(),
        occupancy_class: occupancy_class.to_string(),
        n_targets: n_t,
        n_decoys: n_d,
        min_achievable_q,
        small_n_insufficient_decoys: n_t < 50 || n_d == 0,
        pass_joint_1pct: report.pass_joint_1pct,
        q0_count,
        entrapment_count: report.neugc_entrapment_count,
        decoy_tail_used,
        decoy_tail_mu: pep_tail.as_ref().map(|t| (t.mu * 100.0).round() / 100.0),
        decoy_tail_beta: pep_tail.as_ref().map(|t| (t.beta * 100.0).round() / 100.0),
    });
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_psm(
        scan: &str,
        mode: &str,
        site: &str,
        score: f64,
        glycan_score: f64,
        decoy_glycan_score: f64,
        is_decoy: bool,
        glycan_count: u8,
    ) -> GlycanPSMRecord {
        GlycanPSMRecord {
            scan: scan.to_string(),
            file: "t.mgf".to_string(),
            rt_min: 1.0,
            precursor_mz: 800.0,
            charge: 2,
            neutral_mass: 1600.0,
            inverse_k0: 0.0,
            ccs_angstrom2: 0.0,
            peptide: "ANSTKR".to_string(),
            proteins: "P1".to_string(),
            glycan_composition: "Hex(5)HexNAc(2)".to_string(),
            glytoucan_accession: String::new(),
            glycan_class: "High-Mannose".to_string(),
            glycan_role: "target".to_string(),
            glycan_mass: 1216.0,
            pep_mass: 600.0,
            delta_mass_da: 0.0,
            ppm_error: 0.5,
            oxonium_count: 5,
            peptide_score: score * 0.5,
            glycan_score,
            decoy_glycan_score,
            frag_score: score * 0.8,
            score,
            delta_score: 10.0,
            discriminant_score: score,
            dissociation_mode: mode.to_string(),
            fucosylation_isomer: "NonFucosylated".to_string(),
            oxonium_isomer_ratio: 0.0,
            hexnac_isomer: "GlcNAc".to_string(),
            glycosite_pos: site.to_string(),
            localization_prob: 1.0,
            localization_level: "Site".to_string(),
            ms1_intensity: 0.0,
            is_decoy,
            q_value: 0.0,
            glycan_q_value: 0.0,
            y_vote_count: 2,
            y_vote_intensity_fraction: 0.1,
            monoisotope_offset: 0,
            fragment_tol_used: "20.0ppm".to_string(),
            sialic_loss_count: 0,
            hypothesis_class: "closed".to_string(),
            matched_fraction: 0.5,
            by_matched_fraction: 0.5,
            cz_matched_fraction: 0.0,
            ms1_envelope_available: false,
            ms1_envelope_cosine: 0.0,
            glycan_count,
            site_glycan_assignments: format!("{site}:Hex(5)HexNAc(2)"),
            site_pair_localization_prob: 1.0,
            site_pair_localization_level: "SingleSite".to_string(),
            glycan_entry_id: None,
            definition_level: "composition".to_string(),
            linkage_class: "both".to_string(),
            pool_origin: String::new(),
        }
    }

    #[test]
    fn test_small_n_cid_never_emits_q_zero() {
        let mut psms: Vec<GlycanPSMRecord> = (0..31)
            .map(|i| make_psm(&format!("s{i}"), "cid", "N2", 200.0 + i as f64, 150.0, 10.0, false, 1))
            .collect();
        let rep = compute_q_values_with_audit(&mut psms);
        assert!(psms.iter().all(|p| p.q_value > 0.0 && p.glycan_q_value > 0.0));
        assert_eq!(rep.pass_joint_1pct, 0);
        assert_eq!(rep.strata.len(), 1);
        assert!(rep.strata[0].small_n_insufficient_decoys);
        assert_eq!(rep.estimator, FDR_ESTIMATOR_NAME);
    }

    #[test]
    fn test_linkage_stratum_prefers_explicit_pool_origin() {
        let mut p = make_psm("s1", "hcd", "N2", 200.0, 150.0, 10.0, false, 1);
        p.pool_origin = "O".to_string();
        assert_eq!(linkage_stratum(&p), "O");
        p.pool_origin = "O+O".to_string();
        assert_eq!(linkage_stratum(&p), "O");
        p.pool_origin = "N".to_string();
        p.glycosite_pos = "S5".to_string();
        assert_eq!(linkage_stratum(&p), "N");
    }

    #[test]
    fn test_small_n_o_linked_never_emits_q_zero() {
        let mut psms: Vec<GlycanPSMRecord> = (0..12)
            .map(|i| make_psm(&format!("s{i}"), "hcd", "S3", 300.0 + i as f64, 200.0, 20.0, false, 1))
            .collect();
        let rep = compute_q_values_with_audit(&mut psms);
        assert!(psms.iter().all(|p| p.q_value > 0.0 && p.glycan_q_value > 0.0));
        assert_eq!(rep.strata[0].linkage, "O");
        assert!(rep.strata[0].small_n_insufficient_decoys);
    }

    #[test]
    fn test_tie_blocks_receive_identical_q_values() {
        let mut psms = vec![
            make_psm("t1", "hcd", "N2", 200.0, 100.0, 10.0, false, 1),
            make_psm("t2", "hcd", "N2", 200.0, 100.0, 10.0, false, 1),
            make_psm("d1", "hcd", "N2", 200.0, 100.0, 10.0, true, 1),
        ];
        compute_q_values_with_audit(&mut psms);
        assert_eq!(psms[0].q_value, psms[1].q_value);
        assert_eq!(psms[0].q_value, psms[2].q_value);
        assert!(psms[0].q_value > 0.0);
    }

    #[test]
    fn test_single_cid_psm_does_not_perturb_hcd_stratum() {
        let mut hcd_only: Vec<GlycanPSMRecord> = (0..60)
            .map(|i| make_psm(&format!("h{i}"), "hcd", "N2", 400.0 + i as f64, 250.0, 20.0, false, 1))
            .collect();
        compute_q_values_with_audit(&mut hcd_only);

        let mut with_cid = hcd_only.clone();
        with_cid.push(make_psm("c1", "cid", "N2", 900.0, 300.0, 10.0, false, 1));
        let rep = compute_q_values_with_audit(&mut with_cid);

        assert_eq!(rep.strata.len(), 2);
        for orig in &hcd_only {
            let after = with_cid.iter().find(|p| p.scan == orig.scan).unwrap();
            assert_eq!(orig.q_value, after.q_value);
            assert_eq!(orig.glycan_q_value, after.glycan_q_value);
        }
    }

    #[test]
    fn test_multi_glycan_audit_not_discarded() {
        let mut psms: Vec<GlycanPSMRecord> = Vec::new();
        for i in 0..105 {
            psms.push(make_psm(&format!("m_t{i}"), "hcd", "N2", 400.0 + i as f64, 200.0, 10.0, false, 2));
        }
        for i in 0..6 {
            psms.push(make_psm(&format!("m_d{i}"), "hcd", "N2", 50.0 + i as f64, 10.0, 10.0, true, 2));
        }
        for i in 0..60 {
            psms.push(make_psm(&format!("s_t{i}"), "hcd", "N2", 400.0 + i as f64, 200.0, 10.0, false, 1));
        }
        let rep = compute_q_values_with_audit(&mut psms);
        let keys: Vec<&str> = rep.strata.iter().map(|s| s.stratum_key.as_str()).collect();
        assert!(keys.contains(&"hcd:N:single"), "missing single stratum: {keys:?}");
        assert!(keys.contains(&"hcd:N:multi_2plus"), "missing multi_2plus stratum: {keys:?}");
        assert_eq!(rep.n_targets, 165);
        assert_eq!(rep.n_decoys, 6);
    }

    #[test]
    fn test_gumbel_decoy_tail_recovers_small_n_high_sigma_without_q_zero() {
        let mut psms: Vec<GlycanPSMRecord> = Vec::new();
        // 400 decoys spanning [100..300] (mean ~200, std ~58)
        for i in 0..400 {
            let ds = 100.0 + (i as f64) * 0.5;
            psms.push(make_psm(&format!("d{i}"), "hcd", "S4", ds, 50.0, 20.0 + (i % 40) as f64, true, 1));
        }
        // 8 genuine O-linked outliers well above decoy tail (scores 950..1200)
        for i in 0..8 {
            let ds = 950.0 + (i as f64) * 35.0;
            psms.push(make_psm(&format!("t{i}"), "hcd", "S4", ds, 400.0, 30.0, false, 1));
        }
        // 60 background targets inside the decoy bulk so decoy_glycan_scores.len() >= 50
        for i in 0..60 {
            let ds = 120.0 + (i as f64) * 2.0;
            psms.push(make_psm(&format!("b{i}"), "hcd", "S4", ds, 35.0, 20.0 + (i % 30) as f64, false, 1));
        }
        let rep = compute_q_values_with_audit(&mut psms);
        let passing: Vec<&GlycanPSMRecord> = psms
            .iter()
            .filter(|p| !p.is_decoy && p.q_value <= 0.01 && p.glycan_q_value <= 0.01)
            .collect();
        assert_eq!(passing.len(), 8, "expected all 8 high-sigma O targets to pass, got {}", passing.len());
        assert!(passing.iter().all(|p| p.q_value >= 0.00001 && p.glycan_q_value >= 0.00001));
        assert!(rep.strata[0].decoy_tail_used);
        assert_eq!(rep.strata[0].q0_count, 0);
    }

    #[test]
    fn test_gumbel_decoy_tail_rejects_overlapping_noise() {
        let mut psms: Vec<GlycanPSMRecord> = Vec::new();
        for i in 0..400 {
            let ds = 100.0 + (i as f64) * 0.5; // max_decoy = 299.5, std ~57.8
            psms.push(make_psm(&format!("d{i}"), "cid", "N2", ds, 50.0, 40.0, true, 1));
        }
        // 10 noise targets, max target barely above max_decoy (~0.2 * sigma)
        for i in 0..10 {
            let ds = 220.0 + (i as f64) * 10.0; // max = 310.0
            psms.push(make_psm(&format!("n{i}"), "cid", "N2", ds, 52.0, 42.0, false, 1));
        }
        let rep = compute_q_values_with_audit(&mut psms);
        assert_eq!(rep.pass_joint_1pct, 0, "overlapping noise must not pass 1% FDR");
        assert!(psms.iter().all(|p| p.q_value >= 0.00001 && p.glycan_q_value >= 0.00001));
    }

    #[test]
    fn test_large_n_matches_jeffreys() {
        let mut psms: Vec<GlycanPSMRecord> = Vec::new();
        for i in 0..100 {
            psms.push(make_psm(&format!("d{i}"), "hcd", "N2", 50.0 + (i as f64), 30.0, 10.0, true, 1));
        }
        for i in 0..80 {
            psms.push(make_psm(&format!("t{i}"), "hcd", "N2", 500.0 + (i as f64) * 2.0, 200.0, 15.0, false, 1));
        }
        compute_q_values_with_audit(&mut psms);
        let expected = ((0.5_f64 / 80.5_f64) * 1e5).ceil() / 1e5;
        let top = psms.iter().find(|p| p.scan == "t79").unwrap();
        assert_eq!(top.q_value, expected);
    }

    #[test]
    fn test_glycan_axis_reverse_monotone_sweep() {
        let mut psms: Vec<GlycanPSMRecord> = Vec::new();
        // 60 targets with high glycan score (250) and 10 targets with very low glycan score (5)
        for i in 0..60 {
            psms.push(make_psm(&format!("hi{i}"), "hcd", "N2", 600.0 + (i as f64), 250.0, 20.0, false, 1));
        }
        for i in 0..10 {
            psms.push(make_psm(&format!("lo{i}"), "hcd", "N2", 500.0 + (i as f64), 5.0, 50.0, false, 1));
        }
        compute_q_values_with_audit(&mut psms);
        let hi_q = psms.iter().find(|p| p.scan == "hi0").unwrap().glycan_q_value;
        let lo_q = psms.iter().find(|p| p.scan == "lo0").unwrap().glycan_q_value;
        assert!(hi_q <= 0.01, "expected high glycan score to pass, got {hi_q}");
        assert!(lo_q > hi_q && lo_q > 0.1, "low glycan score must not inherit hi_q: lo_q={lo_q}, hi_q={hi_q}");
    }

    #[test]
    fn test_sparse_o_linked_blocks_high_glycan_score_decoy_bleed() {
        let mut psms: Vec<GlycanPSMRecord> = Vec::new();
        for i in 0..295 {
            let mut p = make_psm(&format!("tn{i}"), "hcd", "S5", 450.0, 200.0, 20.0, false, 1);
            p.pool_origin = "O".to_string();
            p.peptide_score = 180.0 + (i % 60) as f64;
            p.glycan_score = 120.0 + (i % 40) as f64;
            p.delta_score = 10.0 + (i % 30) as f64;
            psms.push(p);
        }
        for i in 0..5 {
            let mut p = make_psm(&format!("real{i}"), "hcd", "S5", 1100.0 + (i as f64) * 50.0, 140.0, 15.0, false, 1);
            p.pool_origin = "O".to_string();
            p.peptide_score = 800.0 + (i as f64) * 120.0;
            p.glycan_score = 140.0;
            p.delta_score = 500.0 + (i as f64) * 100.0;
            psms.push(p);
        }
        for i in 0..290 {
            let mut p = make_psm(&format!("dn{i}"), "hcd", "S5", 450.0, 200.0, 20.0, true, 1);
            p.pool_origin = "O".to_string();
            p.peptide_score = 180.0 + (i % 60) as f64;
            p.glycan_score = 120.0 + (i % 40) as f64;
            p.delta_score = 10.0 + (i % 30) as f64;
            psms.push(p);
        }
        for i in 0..10 {
            let mut p = make_psm(&format!("bleed{i}"), "hcd", "S5", 750.0, 540.0, 20.0, true, 1);
            p.pool_origin = "O".to_string();
            p.peptide_score = 180.0;
            p.glycan_score = 540.0;
            p.delta_score = 15.0;
            psms.push(p);
        }
        let rep = compute_q_values_with_audit(&mut psms);
        assert!(!rep.lda_used, "sparse O stratum must not run underdetermined LDA");
        assert!(rep.strata[0].decoy_tail_used, "expected Gumbel decoy tail on sparse O");
        let passed_real = psms
            .iter()
            .filter(|p| p.scan.starts_with("real") && p.q_value <= 0.01 && p.q_value > 0.0)
            .count();
        let passed_decoy = psms.iter().filter(|p| p.is_decoy && p.q_value <= 0.01).count();
        assert_eq!(passed_real, 5, "all 5 genuine O-glycopeptides must pass");
        assert_eq!(passed_decoy, 0, "no decoy must pass");
    }

    #[test]
    fn test_sparse_o_linked_timstof_uncalibrated_ppm_and_short_decoy() {
        let mut psms: Vec<GlycanPSMRecord> = Vec::new();
        for i in 0..396 {
            let mut p = make_psm(&format!("tn{i}"), "timstof_pasef", "S4", 1200.0, 180.0, 10.0, false, 1);
            p.pool_origin = "O".to_string();
            p.peptide_score = 900.0 + (i % 150) as f64;
            p.glycan_score = 180.0;
            p.delta_score = 20.0 + (i % 40) as f64;
            p.by_matched_fraction = 0.45;
            p.matched_fraction = 0.45;
            p.ppm_error = ((i % 20) as f64) - 10.0;
            psms.push(p);
        }
        for i in 0..4 {
            let mut p = make_psm(&format!("real{i}"), "timstof_pasef", "S4", 1700.0 + (i as f64) * 20.0, 260.0, 10.0, false, 1);
            p.pool_origin = "O".to_string();
            p.peptide_score = 1450.0 + (i as f64) * 20.0;
            p.glycan_score = 260.0;
            p.delta_score = 650.0 + (i as f64) * 30.0;
            p.by_matched_fraction = 0.45;
            p.matched_fraction = 0.45;
            p.ppm_error = -9.0;
            psms.push(p);
        }
        for i in 0..390 {
            let mut p = make_psm(&format!("dn{i}"), "timstof_pasef", "S4", 1200.0, 180.0, 10.0, true, 1);
            p.pool_origin = "O".to_string();
            p.peptide_score = 900.0 + (i % 150) as f64;
            p.glycan_score = 180.0;
            p.delta_score = 20.0 + (i % 40) as f64;
            p.by_matched_fraction = 0.45;
            p.matched_fraction = 0.45;
            p.ppm_error = ((i % 20) as f64) - 10.0;
            psms.push(p);
        }
        for i in 0..10 {
            let mut p = make_psm(&format!("shortd{i}"), "timstof_pasef", "S4", 1620.0, 240.0, 10.0, true, 1);
            p.pool_origin = "O".to_string();
            p.peptide_score = 1300.0;
            p.glycan_score = 240.0;
            p.delta_score = 70.0;
            p.by_matched_fraction = 0.78;
            p.matched_fraction = 0.78;
            p.ppm_error = 1.0;
            psms.push(p);
        }
        compute_q_values_with_audit(&mut psms);
        let max_decoy_ds = psms
            .iter()
            .filter(|p| p.is_decoy)
            .map(|p| p.discriminant_score)
            .fold(f64::NEG_INFINITY, f64::max);
        for i in 0..4 {
            let r = psms.iter().find(|p| p.scan == format!("real{i}")).unwrap();
            assert!(r.discriminant_score > max_decoy_ds, "real{i} ({}) must beat decoy ({max_decoy_ds})", r.discriminant_score);
            assert!(r.q_value <= 0.01 && r.q_value > 0.0, "real{i} q={}", r.q_value);
        }
    }

    #[test]
    fn test_sparse_o_linked_pure_noise_zero_false_positives() {
        let mut psms: Vec<GlycanPSMRecord> = Vec::new();
        for i in 0..300 {
            for is_dec in [false, true] {
                let mut p = make_psm(&format!("{}_{i}", if is_dec { "d" } else { "t" }), "hcd", "S3", 500.0 + (i as f64), 150.0 + ((i % 40) as f64), 20.0, is_dec, 1);
                p.pool_origin = "O".to_string();
                p.peptide_score = 300.0 + ((i % 80) as f64);
                p.delta_score = (i % 50) as f64;
                psms.push(p);
            }
        }
        let rep = compute_q_values_with_audit(&mut psms);
        assert_eq!(rep.pass_joint_1pct, 0, "pure null O stratum must emit 0 hits at 1% FDR");
    }
}
