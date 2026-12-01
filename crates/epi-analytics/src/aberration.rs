// Copyright (C) 2026 CRV Science Network (https://crvscience.com)
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>.

use epi_core::EpiError;
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AberrationMethod {
    FarringtonQuasiPoisson,
    EarsC1,
    EarsC2,
    EarsC3Cusum,
}

impl AberrationMethod {
    pub fn label(&self) -> &'static str {
        match self {
            Self::FarringtonQuasiPoisson => "Farrington Quasi-Poisson",
            Self::EarsC1 => "CDC EARS C1 (0-Wk Guard)",
            Self::EarsC2 => "CDC EARS C2 (2-Wk Guard)",
            Self::EarsC3Cusum => "CDC EARS C3 (3-Wk CUSUM)",
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct AberrationConfig {
    pub method: AberrationMethod,
    pub z_alpha: f64,
    pub history_weeks: usize,
    pub guard_weeks: usize,
}

impl Default for AberrationConfig {
    fn default() -> Self {
        Self {
            method: AberrationMethod::FarringtonQuasiPoisson,
            z_alpha: 2.58,
            history_weeks: 52,
            guard_weeks: 3,
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct AberrationPoint {
    pub expected_baseline: Option<f64>,
    pub upper_threshold: Option<f64>,
    pub score_or_ratio: Option<f64>,
    pub is_alert: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AberrationSeries {
    pub points: Vec<AberrationPoint>,
    pub total_alerts: usize,
}

/// Evaluate Farrington Flexible-inspired Quasi-Poisson GLM (PMC3692796) or CDC EARS C1/C2/C3 (PMC10576884).
pub fn compute_aberrations(counts: &[f64], cfg: &AberrationConfig) -> AberrationSeries {
    let n = counts.len();
    let mut points = vec![
        AberrationPoint {
            expected_baseline: None,
            upper_threshold: None,
            score_or_ratio: None,
            is_alert: false,
        };
        n
    ];

    match cfg.method {
        AberrationMethod::FarringtonQuasiPoisson => {
            let guard = cfg.guard_weeks.max(1);
            let hist = cfg.history_weeks.max(8);

            for t in (guard + 5)..n {
                let end_idx = t - guard;
                let start_idx = end_idx.saturating_sub(hist - 1);
                let indices: Vec<usize> = (start_idx..=end_idx).collect();
                if indices.len() < 5 {
                    continue;
                }

                // Boost seasonal phase matches (+/- 4 weeks mod 52)
                let mut weights: Vec<f64> = indices
                    .iter()
                    .map(|&i| {
                        let lag = (t - i) % 52;
                        let dist = lag.min(52 - lag);
                        if dist <= 4 { 2.2 } else { 1.0 }
                    })
                    .collect();

                let mut beta0 = 0.0;
                let mut beta1 = 0.0;

                // Two-step weighted log-linear fit with past-aberration residual downweighting
                for iter in 0..2 {
                    let mut sw = 0.0;
                    let mut sx = 0.0;
                    let mut sy = 0.0;
                    let mut sxx = 0.0;
                    let mut sxy = 0.0;

                    for (&i, &w) in indices.iter().zip(weights.iter()) {
                        let x = (i - start_idx) as f64;
                        let y_log = (counts[i].max(0.0) + 0.5).ln();
                        sw += w;
                        sx += w * x;
                        sy += w * y_log;
                        sxx += w * x * x;
                        sxy += w * x * y_log;
                    }

                    let denom = sw * sxx - sx * sx;
                    if denom.abs() > 1e-8 {
                        beta1 = ((sw * sxy - sx * sy) / denom).clamp(-0.06, 0.06);
                        beta0 = (sy - beta1 * sx) / sw;
                    } else {
                        beta1 = 0.0;
                        beta0 = sy / sw.max(1e-6);
                    }

                    if iter == 0 {
                        for (&i, w) in indices.iter().zip(weights.iter_mut()) {
                            let mu_i = (beta0 + beta1 * ((i - start_idx) as f64)).exp().max(0.25);
                            let pearson_r = (counts[i].max(0.0) - mu_i) / mu_i.sqrt();
                            if pearson_r > 2.58 {
                                *w *= (2.58 / pearson_r).powi(2);
                            }
                        }
                    }
                }

                let mu_hat = (beta0 + beta1 * ((t - start_idx) as f64)).exp().max(0.30);
                let mut disp_sum = 0.0;
                let mut w_sum = 0.0;
                for (&i, &w) in indices.iter().zip(weights.iter()) {
                    let mu_i = (beta0 + beta1 * ((i - start_idx) as f64)).exp().max(0.30);
                    disp_sum += w * (counts[i].max(0.0) - mu_i).powi(2) / mu_i;
                    w_sum += w;
                }
                let phi = (disp_sum / (w_sum - 2.0).max(1.0)).max(1.0);

                // Farrington 2/3-power skewness transformation upper prediction bound
                let inner = (1.0 + (2.0 / 3.0) * cfg.z_alpha * (phi / mu_hat).sqrt()).max(0.0);
                let u_bound = (mu_hat * inner.powf(1.5)).max(1.0);
                let obs = counts[t].max(0.0);
                let is_alert = obs > u_bound && obs >= 2.0;

                points[t] = AberrationPoint {
                    expected_baseline: Some(mu_hat),
                    upper_threshold: Some(u_bound),
                    score_or_ratio: Some(obs / u_bound),
                    is_alert,
                };
            }
        }
        AberrationMethod::EarsC1 | AberrationMethod::EarsC2 | AberrationMethod::EarsC3Cusum => {
            let guard = if cfg.method == AberrationMethod::EarsC1 {
                0
            } else {
                2
            };
            let win = 7usize;
            let mut z_scores = vec![0.0; n];

            for t in (win + guard)..n {
                let slice = &counts[t - guard - win..t - guard];
                let mean = slice.iter().copied().sum::<f64>() / (win as f64);
                let var = slice.iter().map(|&v| (v - mean).powi(2)).sum::<f64>()
                    / ((win - 1).max(1) as f64);
                let sd = var.sqrt().max(0.5);
                let obs = counts[t].max(0.0);
                let z = (obs - mean) / sd;
                z_scores[t] = z;

                if cfg.method == AberrationMethod::EarsC3Cusum {
                    let start_c = t.saturating_sub(2).max(win + guard);
                    let cusum: f64 = z_scores[start_c..=t]
                        .iter()
                        .map(|&zv| (zv - 1.0).max(0.0))
                        .sum();
                    let prior_cusum: f64 = if t > start_c {
                        z_scores[start_c..t]
                            .iter()
                            .map(|&zv| (zv - 1.0).max(0.0))
                            .sum()
                    } else {
                        0.0
                    };
                    let needed_z = (cfg.z_alpha - prior_cusum).max(0.0) + 1.0;
                    let u_bound = mean + needed_z * sd;
                    points[t] = AberrationPoint {
                        expected_baseline: Some(mean),
                        upper_threshold: Some(u_bound),
                        score_or_ratio: Some(cusum),
                        is_alert: cusum > cfg.z_alpha && obs >= 2.0,
                    };
                } else {
                    let u_bound = mean + cfg.z_alpha * sd;
                    points[t] = AberrationPoint {
                        expected_baseline: Some(mean),
                        upper_threshold: Some(u_bound),
                        score_or_ratio: Some(z),
                        is_alert: z > cfg.z_alpha && obs >= 2.0,
                    };
                }
            }
        }
    }

    let total_alerts = points.iter().filter(|p| p.is_alert).count();
    AberrationSeries {
        points,
        total_alerts,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ConsensusTier {
    Quiet,
    WatchSingle,
    WarningDual,
    CriticalConsensus3Plus,
}

impl ConsensusTier {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Quiet => "Quiet (0/4)",
            Self::WatchSingle => "Watch (1/4)",
            Self::WarningDual => "Warning (2/4)",
            Self::CriticalConsensus3Plus => "Critical Consensus (3-4/4)",
        }
    }

    pub fn from_votes(votes: u8) -> Self {
        match votes {
            0 => Self::Quiet,
            1 => Self::WatchSingle,
            2 => Self::WarningDual,
            _ => Self::CriticalConsensus3Plus,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AberrationConsensusPoint {
    pub week_index: usize,
    pub date_label: String,
    pub observed_count: f64,
    pub farrington_expected: Option<f64>,
    pub farrington_upper: Option<f64>,
    pub ears_c2_upper: Option<f64>,
    pub farrington_alert: bool,
    pub ears_c1_alert: bool,
    pub ears_c2_alert: bool,
    pub ears_c3_alert: bool,
    pub vote_count: u8,
    pub max_exceedance_ratio: Option<f64>,
    pub tier: ConsensusTier,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AberrationConsensusReport {
    pub weeks_observed: usize,
    pub z_alpha: f64,
    pub farrington_alerts: usize,
    pub ears_c1_alerts: usize,
    pub ears_c2_alerts: usize,
    pub ears_c3_alerts: usize,
    pub consensus_3plus_weeks: usize,
    pub dual_plus_weeks: usize,
    pub farrington_ears_c2_jaccard: f64,
    pub latest_4wk_max_votes: u8,
    pub latest_tier: ConsensusTier,
    pub points: Vec<AberrationConsensusPoint>,
}

fn json_escape(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len() + 4);
    for ch in raw.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out
}

fn csv_escape(raw: &str) -> String {
    if raw.contains(',') || raw.contains('"') || raw.contains('\n') || raw.contains('\r') {
        format!("\"{}\"", raw.replace('"', "\"\""))
    } else {
        raw.to_string()
    }
}

/// Evaluates all 4 aberration algorithms simultaneously (Farrington Quasi-Poisson + CDC EARS C1/C2/C3),
/// producing per-week consensus vote counts (0..=4), escalation tiers, and Farrington-vs-C2 Jaccard concordance.
pub fn compute_aberration_consensus(
    counts: &[f64],
    date_labels: &[String],
    z_alpha: f64,
) -> AberrationConsensusReport {
    let z = z_alpha.clamp(1.28, 4.50);
    let farrington = compute_aberrations(
        counts,
        &AberrationConfig {
            method: AberrationMethod::FarringtonQuasiPoisson,
            z_alpha: z,
            ..Default::default()
        },
    );
    let c1 = compute_aberrations(
        counts,
        &AberrationConfig {
            method: AberrationMethod::EarsC1,
            z_alpha: z,
            ..Default::default()
        },
    );
    let c2 = compute_aberrations(
        counts,
        &AberrationConfig {
            method: AberrationMethod::EarsC2,
            z_alpha: z,
            ..Default::default()
        },
    );
    let c3 = compute_aberrations(
        counts,
        &AberrationConfig {
            method: AberrationMethod::EarsC3Cusum,
            z_alpha: z,
            ..Default::default()
        },
    );

    let n = counts.len();
    let mut points = Vec::with_capacity(n);
    let mut consensus_3plus_weeks = 0usize;
    let mut dual_plus_weeks = 0usize;
    let mut far_c2_union = 0usize;
    let mut far_c2_inter = 0usize;

    for i in 0..n {
        let fp = farrington.points[i];
        let p1 = c1.points[i];
        let p2 = c2.points[i];
        let p3 = c3.points[i];

        let votes = u8::from(fp.is_alert)
            + u8::from(p1.is_alert)
            + u8::from(p2.is_alert)
            + u8::from(p3.is_alert);
        if votes >= 3 {
            consensus_3plus_weeks += 1;
        }
        if votes >= 2 {
            dual_plus_weeks += 1;
        }
        if fp.is_alert || p2.is_alert {
            far_c2_union += 1;
        }
        if fp.is_alert && p2.is_alert {
            far_c2_inter += 1;
        }

        let obs = counts[i].max(0.0);
        let mut max_ratio: Option<f64> = None;
        for thr in [fp.upper_threshold, p1.upper_threshold, p2.upper_threshold, p3.upper_threshold]
            .into_iter()
            .flatten()
        {
            if thr > 1e-9 {
                let r = obs / thr;
                max_ratio = Some(max_ratio.map_or(r, |cur| cur.max(r)));
            }
        }

        let lbl = date_labels
            .get(i)
            .cloned()
            .unwrap_or_else(|| format!("W{i}"));

        points.push(AberrationConsensusPoint {
            week_index: i,
            date_label: lbl,
            observed_count: obs,
            farrington_expected: fp.expected_baseline,
            farrington_upper: fp.upper_threshold,
            ears_c2_upper: p2.upper_threshold,
            farrington_alert: fp.is_alert,
            ears_c1_alert: p1.is_alert,
            ears_c2_alert: p2.is_alert,
            ears_c3_alert: p3.is_alert,
            vote_count: votes,
            max_exceedance_ratio: max_ratio,
            tier: ConsensusTier::from_votes(votes),
        });
    }

    let farrington_ears_c2_jaccard = if far_c2_union > 0 {
        far_c2_inter as f64 / far_c2_union as f64
    } else {
        1.0
    };
    let latest_4wk_max_votes = points
        .iter()
        .rev()
        .take(4)
        .map(|p| p.vote_count)
        .max()
        .unwrap_or(0);
    let latest_tier = points
        .last()
        .map(|p| p.tier)
        .unwrap_or(ConsensusTier::Quiet);

    AberrationConsensusReport {
        weeks_observed: n,
        z_alpha: z,
        farrington_alerts: farrington.total_alerts,
        ears_c1_alerts: c1.total_alerts,
        ears_c2_alerts: c2.total_alerts,
        ears_c3_alerts: c3.total_alerts,
        consensus_3plus_weeks,
        dual_plus_weeks,
        farrington_ears_c2_jaccard,
        latest_4wk_max_votes,
        latest_tier,
        points,
    }
}

pub fn format_aberration_consensus_csv(report: &AberrationConsensusReport) -> String {
    let fmt_opt = |v: Option<f64>, prec: usize| -> String {
        match v {
            Some(x) if x.is_finite() => format!("{x:.prec$}"),
            _ => String::new(),
        }
    };
    let mut out = String::with_capacity(report.points.len() * 72 + 160);
    out.push_str(
        "week_index,date_label,observed_count,farrington_expected,farrington_upper,ears_c2_upper,farrington_alert,ears_c1_alert,ears_c2_alert,ears_c3_alert,vote_count,max_exceedance_ratio,consensus_tier\n",
    );
    for p in &report.points {
        let _ = writeln!(
            out,
            "{},{},{:.2},{},{},{},{},{},{},{},{},{},{}",
            p.week_index,
            csv_escape(&p.date_label),
            p.observed_count,
            fmt_opt(p.farrington_expected, 2),
            fmt_opt(p.farrington_upper, 2),
            fmt_opt(p.ears_c2_upper, 2),
            p.farrington_alert,
            p.ears_c1_alert,
            p.ears_c2_alert,
            p.ears_c3_alert,
            p.vote_count,
            fmt_opt(p.max_exceedance_ratio, 4),
            csv_escape(p.tier.label()),
        );
    }
    out
}

pub fn format_aberration_consensus_json(report: &AberrationConsensusReport) -> String {
    let fmt_opt = |v: Option<f64>, prec: usize| -> String {
        match v {
            Some(x) if x.is_finite() => format!("{x:.prec$}"),
            _ => "null".to_string(),
        }
    };
    let mut out = String::with_capacity(2048);
    out.push_str("{\n");
    let _ = writeln!(out, "  \"weeks_observed\": {},", report.weeks_observed);
    let _ = writeln!(out, "  \"z_alpha\": {:.3},", report.z_alpha);
    let _ = writeln!(out, "  \"farrington_alerts\": {},", report.farrington_alerts);
    let _ = writeln!(out, "  \"ears_c1_alerts\": {},", report.ears_c1_alerts);
    let _ = writeln!(out, "  \"ears_c2_alerts\": {},", report.ears_c2_alerts);
    let _ = writeln!(out, "  \"ears_c3_alerts\": {},", report.ears_c3_alerts);
    let _ = writeln!(out, "  \"consensus_3plus_weeks\": {},", report.consensus_3plus_weeks);
    let _ = writeln!(out, "  \"dual_plus_weeks\": {},", report.dual_plus_weeks);
    let _ = writeln!(
        out,
        "  \"farrington_ears_c2_jaccard\": {:.4},",
        report.farrington_ears_c2_jaccard
    );
    let _ = writeln!(out, "  \"latest_4wk_max_votes\": {},", report.latest_4wk_max_votes);
    let _ = writeln!(
        out,
        "  \"latest_tier\": \"{}\",",
        json_escape(report.latest_tier.label())
    );
    out.push_str("  \"points\": [\n");
    for (idx, p) in report.points.iter().enumerate() {
        let comma = if idx + 1 < report.points.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"week_index\": {}, \"date_label\": \"{}\", \"observed_count\": {:.2}, \"farrington_expected\": {}, \"farrington_upper\": {}, \"ears_c2_upper\": {}, \"farrington_alert\": {}, \"ears_c1_alert\": {}, \"ears_c2_alert\": {}, \"ears_c3_alert\": {}, \"vote_count\": {}, \"max_exceedance_ratio\": {}, \"tier\": \"{}\"}}{}",
            p.week_index,
            json_escape(&p.date_label),
            p.observed_count,
            fmt_opt(p.farrington_expected, 2),
            fmt_opt(p.farrington_upper, 2),
            fmt_opt(p.ears_c2_upper, 2),
            p.farrington_alert,
            p.ears_c1_alert,
            p.ears_c2_alert,
            p.ears_c3_alert,
            p.vote_count,
            fmt_opt(p.max_exceedance_ratio, 4),
            json_escape(p.tier.label()),
            comma
        );
    }
    out.push_str("  ]\n}\n");
    out
}

pub fn export_aberration_consensus_json(
    report: &AberrationConsensusReport,
    path: &Path,
) -> Result<(), EpiError> {
    let json = format_aberration_consensus_json(report);
    std::fs::write(path, json)?;
    Ok(())
}

pub fn export_aberration_consensus_csv(
    report: &AberrationConsensusReport,
    path: &Path,
) -> Result<(), EpiError> {
    let csv = format_aberration_consensus_csv(report);
    std::fs::write(path, csv)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_four_method_aberration_consensus_detects_surge_and_exports_valid_json_csv() {
        let mut counts = vec![12.0; 60];
        for (idx, c) in counts.iter_mut().enumerate() {
            if idx % 2 == 0 {
                *c += 1.0;
            }
        }
        // Inject sharp multi-week outbreak surge at weeks 60..63
        counts.extend_from_slice(&[55.0, 72.0, 88.0]);
        let labels: Vec<String> = (0..counts.len()).map(|i| format!("2026-W{i:02}")).collect();

        let report = compute_aberration_consensus(&counts, &labels, 2.58);
        assert_eq!(report.weeks_observed, 63);
        assert!(report.consensus_3plus_weeks >= 1);
        assert!(report.latest_4wk_max_votes >= 3);
        assert!(report.farrington_ears_c2_jaccard >= 0.0 && report.farrington_ears_c2_jaccard <= 1.0);
        let tail = report.points.last().unwrap();
        assert!(tail.vote_count >= 2);

        let tmp = std::env::temp_dir().join("epiledger_ab_consensus_test");
        let _ = std::fs::create_dir_all(&tmp);
        let jp = tmp.join("consensus.json");
        let cp = tmp.join("consensus.csv");
        export_aberration_consensus_json(&report, &jp).expect("json write");
        export_aberration_consensus_csv(&report, &cp).expect("csv write");

        let parsed: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(&jp).expect("read json"))
                .expect("valid RFC 8259 JSON");
        assert_eq!(parsed["weeks_observed"], 63);
        let csv_raw = std::fs::read_to_string(&cp).expect("read csv");
        assert!(csv_raw.contains("vote_count,max_exceedance_ratio,consensus_tier"));
        let _ = std::fs::remove_dir_all(&tmp);
    }
}
