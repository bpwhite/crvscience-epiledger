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

use crate::math::{gamma_pdf, gamma_quantile, regularized_gamma_p};
use crate::nowcast::{nowcast_parametric_delay, ParametricNowcastConfig};
use epi_core::EpiError;
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::path::Path;

/// Minimum sliding-window incident cases required by Cori et al. (2013, *Am J Epidemiol*
/// / *EpiEstim*) to keep the posterior coefficient of variation CV <= 0.30 (`>= 12` cases).
pub const CORI_MIN_WINDOW_CASES: f64 = 12.0;

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct CoriRtConfig {
    pub si_mean_days: f64,
    pub si_sd_days: f64,
    pub tau_weeks: usize,
    pub prior_a: f64,
    pub prior_b: f64,
}

impl Default for CoriRtConfig {
    fn default() -> Self {
        Self {
            si_mean_days: 11.7,
            si_sd_days: 2.0,
            tau_weeks: 3,
            prior_a: 1.0,
            prior_b: 5.0,
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct CoriRtEstimate {
    pub mean: f64,
    pub median: f64,
    pub cri_low_95: f64,
    pub cri_high_95: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CoriRtSeries {
    pub estimates: Vec<Option<CoriRtEstimate>>,
    pub discrete_kernel: Vec<(String, f64)>,
    pub used_daily_em_disaggregation: bool,
}

/// Build normalized discrete Gamma serial interval weights `w(1..=max_steps)` (`w(0) = 0`)
/// using Cori et al. (2013, *Am J Epidemiol* / `EpiEstim::discr_si`) shifted triangular-tent integration:
/// `w_s = int_{s-1}^{s+1} (1 - |u - s|) * f_Gamma(u) du`, capturing `[0, 0.5]` mass cleanly.
pub fn build_discrete_gamma_si(
    mean_days: f64,
    sd_days: f64,
    step_days: f64,
    max_steps: usize,
) -> Vec<f64> {
    let mu = (mean_days / step_days).max(0.20);
    let sigma = (sd_days / step_days).max(0.10);
    let shape = (mu * mu) / (sigma * sigma);
    let rate = mu / (sigma * sigma);

    let mut weights = vec![0.0; max_steps + 1];
    let sub = 24usize;
    let mut sum = 0.0;

    for s in 1..=max_steps {
        let s_f = s as f64;
        // Left half [s - 1, s] with linear weight (u - (s - 1))
        let lo1 = (s_f - 1.0).max(1e-5);
        let hi1 = s_f;
        let h1 = (hi1 - lo1) / (sub as f64);
        let tent_left = |u: f64| (u - (s_f - 1.0)).max(0.0) * gamma_pdf(u, shape, rate);
        let mut area1 = 0.5 * (tent_left(lo1) + tent_left(hi1));
        for k in 1..sub {
            area1 += tent_left(lo1 + (k as f64) * h1);
        }
        // Right half [s, s + 1] with linear weight ((s + 1) - u)
        let lo2 = s_f;
        let hi2 = s_f + 1.0;
        let h2 = (hi2 - lo2) / (sub as f64);
        let tent_right = |u: f64| ((s_f + 1.0) - u).max(0.0) * gamma_pdf(u, shape, rate);
        let mut area2 = 0.5 * (tent_right(lo2) + tent_right(hi2));
        for k in 1..sub {
            area2 += tent_right(lo2 + (k as f64) * h2);
        }
        let w = area1 * h1 + area2 * h2;
        weights[s] = w;
        sum += w;
    }

    if sum > 0.0 {
        for w in weights.iter_mut().skip(1) {
            *w /= sum;
        }
    } else if max_steps >= 1 {
        weights[1] = 1.0;
    }
    weights
}

/// Estimate time-varying reproduction number `Rt` via Cori et al. (`EpiEstim`, PMC3816335).
/// When `si_mean_days < 7.0` on weekly series, reconstructs daily incidence via mass-conserving
/// EM-inspired smoothing before evaluating the daily renewal equation (Nash et al., PMC10491397).
pub fn compute_cori_rt(weekly_counts: &[f64], cfg: &CoriRtConfig) -> CoriRtSeries {
    compute_cori_rt_with_probs(weekly_counts, cfg).0
}

fn compute_cori_rt_with_probs(
    weekly_counts: &[f64],
    cfg: &CoriRtConfig,
) -> (CoriRtSeries, Vec<Option<f64>>) {
    let n = weekly_counts.len();
    if n == 0 {
        return (
            CoriRtSeries {
                estimates: Vec::new(),
                discrete_kernel: Vec::new(),
                used_daily_em_disaggregation: false,
            },
            Vec::new(),
        );
    }

    let tau = cfg.tau_weeks.max(1);
    if cfg.si_mean_days >= 7.0 {
        let max_lag = 10usize;
        let w = build_discrete_gamma_si(cfg.si_mean_days, cfg.si_sd_days, 7.0, max_lag);
        let mut lambda = vec![0.0; n];
        for t in 0..n {
            let mut inf = 0.0;
            for s in 1..=max_lag {
                if t >= s {
                    inf += weekly_counts[t - s].max(0.0) * w[s];
                }
            }
            lambda[t] = inf;
        }

        let mut estimates = vec![None; n];
        let mut probs = vec![None; n];
        for t in 1..n {
            let start = t.saturating_sub(tau - 1).max(1);
            let mut sum_i = 0.0;
            let mut sum_l = 0.0;
            for u in start..=t {
                sum_i += weekly_counts[u].max(0.0);
                sum_l += lambda[u];
            }
            if sum_l > 0.05 && sum_i + 1e-9 >= CORI_MIN_WINDOW_CASES {
                let a_post = cfg.prior_a + sum_i;
                let b_post = (1.0 / cfg.prior_b) + sum_l;
                estimates[t] = Some(CoriRtEstimate {
                    mean: a_post / b_post,
                    median: gamma_quantile(0.50, a_post, b_post),
                    cri_low_95: gamma_quantile(0.025, a_post, b_post),
                    cri_high_95: gamma_quantile(0.975, a_post, b_post),
                });
                probs[t] = Some((1.0 - regularized_gamma_p(a_post, b_post)).clamp(0.0, 1.0));
            }
        }

        let discrete_kernel = w
            .iter()
            .enumerate()
            .skip(1)
            .map(|(s, &val)| (format!("Wk +{s}"), val))
            .collect();

        (
            CoriRtSeries {
                estimates,
                discrete_kernel,
                used_daily_em_disaggregation: false,
            },
            probs,
        )
    } else {
        // Mass-conserving daily reconstruction preserving exact weekly totals
        let daily_len = n * 7;
        let mut daily = vec![0.0; daily_len];
        for (wk, &c) in weekly_counts.iter().enumerate() {
            let per_day = c.max(0.0) / 7.0;
            for d in 0..7 {
                daily[wk * 7 + d] = per_day;
            }
        }

        for _ in 0..3 {
            let mut smoothed = daily.clone();
            for i in 3..daily_len.saturating_sub(3) {
                let win_sum: f64 = daily[i - 3..=i + 3].iter().sum();
                smoothed[i] = win_sum / 7.0;
            }
            for (wk, &c) in weekly_counts.iter().enumerate() {
                let wk_sum: f64 = smoothed[wk * 7..wk * 7 + 7].iter().sum();
                let scale = if wk_sum > 1e-9 { c.max(0.0) / wk_sum } else { 0.0 };
                for d in 0..7 {
                    daily[wk * 7 + d] = smoothed[wk * 7 + d] * scale;
                }
            }
        }

        let max_day_lag = 28usize;
        let w_day = build_discrete_gamma_si(cfg.si_mean_days, cfg.si_sd_days, 1.0, max_day_lag);
        let mut lambda_day = vec![0.0; daily_len];
        for d in 0..daily_len {
            let mut inf = 0.0;
            for s in 1..=max_day_lag {
                if d >= s {
                    inf += daily[d - s] * w_day[s];
                }
            }
            lambda_day[d] = inf;
        }

        let tau_days = tau * 7;
        let mut estimates = vec![None; n];
        let mut probs = vec![None; n];
        for wk in 1..n {
            let end_d = wk * 7 + 6;
            let start_d = end_d.saturating_sub(tau_days - 1).max(1);
            let sum_i: f64 = daily[start_d..=end_d].iter().sum();
            let sum_l: f64 = lambda_day[start_d..=end_d].iter().sum();
            if sum_l > 0.05 && sum_i + 1e-9 >= CORI_MIN_WINDOW_CASES {
                let a_post = cfg.prior_a + sum_i;
                let b_post = (1.0 / cfg.prior_b) + sum_l;
                estimates[wk] = Some(CoriRtEstimate {
                    mean: a_post / b_post,
                    median: gamma_quantile(0.50, a_post, b_post),
                    cri_low_95: gamma_quantile(0.025, a_post, b_post),
                    cri_high_95: gamma_quantile(0.975, a_post, b_post),
                });
                probs[wk] = Some((1.0 - regularized_gamma_p(a_post, b_post)).clamp(0.0, 1.0));
            }
        }

        let discrete_kernel = w_day
            .iter()
            .enumerate()
            .skip(1)
            .take(14)
            .map(|(s, &val)| (format!("d+{s}"), val))
            .collect();

        (
            CoriRtSeries {
                estimates,
                discrete_kernel,
                used_daily_em_disaggregation: true,
            },
            probs,
        )
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct DelayAdjustedRtPoint {
    pub week_index: usize,
    pub raw_count: f64,
    pub nowcast_mean: f64,
    pub completeness_fraction: f64,
    pub raw_rt_mean: Option<f64>,
    pub delay_adj_rt_mean: Option<f64>,
    pub delay_adj_rt_low_95: Option<f64>,
    pub delay_adj_rt_high_95: Option<f64>,
    pub prob_rt_gt_1: Option<f64>,
    pub growth_rate_per_week: Option<f64>,
    pub growth_rate_ci_low: Option<f64>,
    pub growth_rate_ci_high: Option<f64>,
    pub doubling_time_days: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DelayAdjustedRtReport {
    pub weeks_observed: usize,
    pub growth_window_weeks: usize,
    pub delay_mean_weeks: f64,
    pub total_imputed_unreported: f64,
    pub latest_raw_rt: Option<f64>,
    pub latest_delay_adj_rt: Option<f64>,
    pub latest_prob_rt_gt_1: Option<f64>,
    pub latest_growth_rate_per_week: Option<f64>,
    pub latest_doubling_time_days: Option<f64>,
    pub series: Vec<DelayAdjustedRtPoint>,
}

/// Joint reporting-delay-adjusted Cori `R_t`, exact Gamma posterior supercriticality
/// probability `P(R_t > 1)`, sliding-window log-linear exponential growth rate `r(t)` (`wk^-1`),
/// and epidemic doubling/halving time `T_d = 7 * ln(2) / r(t)` (days).
pub fn compute_delay_adjusted_rt_and_growth(
    weekly_counts: &[f64],
    rt_cfg: &CoriRtConfig,
    nowcast_cfg: &ParametricNowcastConfig,
    growth_window_weeks: usize,
) -> DelayAdjustedRtReport {
    let n = weekly_counts.len();
    let win = growth_window_weeks.clamp(3, 12);
    if n == 0 {
        return DelayAdjustedRtReport {
            weeks_observed: 0,
            growth_window_weeks: win,
            delay_mean_weeks: nowcast_cfg.delay_mean_weeks,
            total_imputed_unreported: 0.0,
            latest_raw_rt: None,
            latest_delay_adj_rt: None,
            latest_prob_rt_gt_1: None,
            latest_growth_rate_per_week: None,
            latest_doubling_time_days: None,
            series: Vec::new(),
        };
    }

    let nowcast = nowcast_parametric_delay(weekly_counts, nowcast_cfg);
    let adj_counts: Vec<f64> = nowcast.points.iter().map(|p| p.nowcast_mean).collect();
    let raw_rt = compute_cori_rt(weekly_counts, rt_cfg);
    let (adj_rt, adj_probs) = compute_cori_rt_with_probs(&adj_counts, rt_cfg);

    let mut series = Vec::with_capacity(n);
    for t in 0..n {
        let nc = &nowcast.points[t];
        let raw_est = raw_rt.estimates[t];
        let adj_est = adj_rt.estimates[t];
        let prob = adj_probs[t];

        // Sliding-window log-linear OLS on ln(nowcast_mean + 0.5)
        let (r_opt, r_lo_opt, r_hi_opt, td_opt) = if t + 1 >= win {
            let start = t + 1 - win;
            let m = win as f64;
            let mean_x = (m - 1.0) * 0.5;
            let ys: Vec<f64> = (start..=t).map(|k| (adj_counts[k].max(0.0) + 0.5).ln()).collect();
            let mean_y = ys.iter().sum::<f64>() / m;
            let mut sxx = 0.0;
            let mut sxy = 0.0;
            for (idx, &y) in ys.iter().enumerate() {
                let dx = (idx as f64) - mean_x;
                sxx += dx * dx;
                sxy += dx * (y - mean_y);
            }
            let slope = if sxx > 1e-12 { sxy / sxx } else { 0.0 };
            let mut rss = 0.0;
            for (idx, &y) in ys.iter().enumerate() {
                let dx = (idx as f64) - mean_x;
                let pred = mean_y + slope * dx;
                rss += (y - pred) * (y - pred);
            }
            let dof = (win.saturating_sub(2)).max(1) as f64;
            let se_slope = ((rss / dof) / sxx.max(1e-12)).sqrt();
            let half_ci = 1.96 * se_slope;
            let td = if slope.abs() >= 1e-3 {
                Some((7.0 * std::f64::consts::LN_2) / slope)
            } else {
                None
            };
            (Some(slope), Some(slope - half_ci), Some(slope + half_ci), td)
        } else {
            (None, None, None, None)
        };

        series.push(DelayAdjustedRtPoint {
            week_index: t,
            raw_count: weekly_counts[t].max(0.0),
            nowcast_mean: nc.nowcast_mean,
            completeness_fraction: nc.completeness_fraction,
            raw_rt_mean: raw_est.map(|e| e.mean),
            delay_adj_rt_mean: adj_est.map(|e| e.mean),
            delay_adj_rt_low_95: adj_est.map(|e| e.cri_low_95),
            delay_adj_rt_high_95: adj_est.map(|e| e.cri_high_95),
            prob_rt_gt_1: prob,
            growth_rate_per_week: r_opt,
            growth_rate_ci_low: r_lo_opt,
            growth_rate_ci_high: r_hi_opt,
            doubling_time_days: td_opt,
        });
    }

    let last = series.last().copied();
    DelayAdjustedRtReport {
        weeks_observed: n,
        growth_window_weeks: win,
        delay_mean_weeks: nowcast_cfg.delay_mean_weeks,
        total_imputed_unreported: nowcast.total_imputed_unreported,
        latest_raw_rt: last.and_then(|p| p.raw_rt_mean),
        latest_delay_adj_rt: last.and_then(|p| p.delay_adj_rt_mean),
        latest_prob_rt_gt_1: last.and_then(|p| p.prob_rt_gt_1),
        latest_growth_rate_per_week: last.and_then(|p| p.growth_rate_per_week),
        latest_doubling_time_days: last.and_then(|p| p.doubling_time_days),
        series,
    }
}

pub fn format_rt_growth_csv(report: &DelayAdjustedRtReport) -> String {
    let mut out = String::from(
        "week_index,raw_count,nowcast_mean,completeness_fraction,raw_rt_mean,delay_adj_rt_mean,delay_adj_rt_low_95,delay_adj_rt_high_95,prob_rt_gt_1,growth_rate_per_week,growth_rate_ci_low,growth_rate_ci_high,doubling_time_days\n",
    );
    let fmt_opt = |v: Option<f64>, prec: usize| -> String {
        match v {
            Some(x) if x.is_finite() => format!("{x:.prec$}"),
            _ => String::new(),
        }
    };
    for p in &report.series {
        let _ = writeln!(
            out,
            "{},{:.2},{:.2},{:.4},{},{},{},{},{},{},{},{},{}",
            p.week_index,
            p.raw_count,
            p.nowcast_mean,
            p.completeness_fraction,
            fmt_opt(p.raw_rt_mean, 4),
            fmt_opt(p.delay_adj_rt_mean, 4),
            fmt_opt(p.delay_adj_rt_low_95, 4),
            fmt_opt(p.delay_adj_rt_high_95, 4),
            fmt_opt(p.prob_rt_gt_1, 4),
            fmt_opt(p.growth_rate_per_week, 5),
            fmt_opt(p.growth_rate_ci_low, 5),
            fmt_opt(p.growth_rate_ci_high, 5),
            fmt_opt(p.doubling_time_days, 2),
        );
    }
    out
}

pub fn format_rt_growth_json(report: &DelayAdjustedRtReport) -> String {
    let fmt_opt = |v: Option<f64>, prec: usize| -> String {
        match v {
            Some(x) if x.is_finite() => format!("{x:.prec$}"),
            _ => "null".to_string(),
        }
    };
    let mut out = String::with_capacity(2048);
    out.push_str("{\n");
    let _ = writeln!(out, "  \"weeks_observed\": {},", report.weeks_observed);
    let _ = writeln!(out, "  \"growth_window_weeks\": {},", report.growth_window_weeks);
    let _ = writeln!(out, "  \"delay_mean_weeks\": {:.4},", report.delay_mean_weeks);
    let _ = writeln!(
        out,
        "  \"total_imputed_unreported\": {:.4},",
        report.total_imputed_unreported
    );
    let _ = writeln!(out, "  \"latest_raw_rt\": {},", fmt_opt(report.latest_raw_rt, 4));
    let _ = writeln!(
        out,
        "  \"latest_delay_adj_rt\": {},",
        fmt_opt(report.latest_delay_adj_rt, 4)
    );
    let _ = writeln!(
        out,
        "  \"latest_prob_rt_gt_1\": {},",
        fmt_opt(report.latest_prob_rt_gt_1, 4)
    );
    let _ = writeln!(
        out,
        "  \"latest_growth_rate_per_week\": {},",
        fmt_opt(report.latest_growth_rate_per_week, 5)
    );
    let _ = writeln!(
        out,
        "  \"latest_doubling_time_days\": {},",
        fmt_opt(report.latest_doubling_time_days, 2)
    );
    out.push_str("  \"series\": [\n");
    for (idx, p) in report.series.iter().enumerate() {
        let comma = if idx + 1 < report.series.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"week_index\": {}, \"raw_count\": {:.2}, \"nowcast_mean\": {:.2}, \"completeness_fraction\": {:.4}, \"raw_rt_mean\": {}, \"delay_adj_rt_mean\": {}, \"delay_adj_rt_low_95\": {}, \"delay_adj_rt_high_95\": {}, \"prob_rt_gt_1\": {}, \"growth_rate_per_week\": {}, \"growth_rate_ci_low\": {}, \"growth_rate_ci_high\": {}, \"doubling_time_days\": {}}}{}",
            p.week_index,
            p.raw_count,
            p.nowcast_mean,
            p.completeness_fraction,
            fmt_opt(p.raw_rt_mean, 4),
            fmt_opt(p.delay_adj_rt_mean, 4),
            fmt_opt(p.delay_adj_rt_low_95, 4),
            fmt_opt(p.delay_adj_rt_high_95, 4),
            fmt_opt(p.prob_rt_gt_1, 4),
            fmt_opt(p.growth_rate_per_week, 5),
            fmt_opt(p.growth_rate_ci_low, 5),
            fmt_opt(p.growth_rate_ci_high, 5),
            fmt_opt(p.doubling_time_days, 2),
            comma
        );
    }
    out.push_str("  ]\n}\n");
    out
}

pub fn export_rt_growth_json(report: &DelayAdjustedRtReport, path: &Path) -> Result<(), EpiError> {
    let json = format_rt_growth_json(report);
    std::fs::write(path, json)?;
    Ok(())
}

pub fn export_rt_growth_csv(report: &DelayAdjustedRtReport, path: &Path) -> Result<(), EpiError> {
    let csv = format_rt_growth_csv(report);
    std::fs::write(path, csv)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cori_rt_expanding_vs_declining() {
        let growing = vec![2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0];
        let cfg = CoriRtConfig::default();
        let res = compute_cori_rt(&growing, &cfg);
        let last = res.estimates.last().unwrap().unwrap();
        assert!(last.mean > 1.3);

        let shrinking = vec![128.0, 64.0, 32.0, 16.0, 8.0, 4.0, 2.0];
        let res_down = compute_cori_rt(&shrinking, &cfg);
        let last_down = res_down.estimates.last().unwrap().unwrap();
        assert!(last_down.mean < 0.8);
    }

    #[test]
    fn test_cori_rt_gates_below_12_cases_weekly() {
        let cfg = CoriRtConfig {
            si_mean_days: 11.7,
            si_sd_days: 2.0,
            tau_weeks: 3,
            prior_a: 1.0,
            prior_b: 5.0,
        };
        // Window sums: [1..=3] = 2+4+5 = 11 (<12 => None), [2..=4] = 4+5+3 = 12 (>=12 => Some)
        let counts = vec![5.0, 2.0, 4.0, 5.0, 3.0];
        let res = compute_cori_rt(&counts, &cfg);
        assert!(res.estimates[3].is_none(), "sum_i=11 must be gated");
        assert!(res.estimates[4].is_some(), "sum_i=12 must be emitted");
    }

    #[test]
    fn test_cori_rt_gates_below_12_cases_daily_em() {
        let cfg = CoriRtConfig {
            si_mean_days: 4.2,
            si_sd_days: 1.9,
            tau_weeks: 2,
            prior_a: 1.0,
            prior_b: 5.0,
        };
        assert!(cfg.si_mean_days < 7.0);
        // Week 2 sum: 5 + 6 = 11 (<12 => None); Week 3 sum: 6 + 6 = 12 (>=12 => Some)
        let counts = vec![4.0, 5.0, 6.0, 6.0];
        let res = compute_cori_rt(&counts, &cfg);
        assert!(res.used_daily_em_disaggregation);
        assert!(res.estimates[2].is_none(), "daily-EM sum_i=11 must be gated");
        assert!(res.estimates[3].is_some(), "daily-EM exact sum_i=12 must pass");
    }

    #[test]
    fn test_cori_rt_mid_series_trough_gated_and_reemerges() {
        let cfg = CoriRtConfig::default();
        let counts = vec![
            10.0, 14.0, 18.0, 20.0, // wave 1 (>=12)
            1.0, 1.0, 0.0, 1.0, 1.0, // quiet trough (<12)
            8.0, 10.0, 16.0, 24.0, // wave 2 (>=12)
        ];
        let res = compute_cori_rt(&counts, &cfg);
        assert!(res.estimates[3].is_some());
        assert!(res.estimates[7].is_none());
        assert!(res.estimates[8].is_none());
        assert!(res.estimates[12].is_some());
    }

    #[test]
    fn test_cori_shifted_si_captures_sub_half_step_mass() {
        // Mean 0.25 steps (e.g., 1.75 days on a 7-day grid) places substantial mass in [0, 0.5].
        let w = build_discrete_gamma_si(1.75, 0.70, 7.0, 6);
        assert_eq!(w[0], 0.0);
        assert!(
            w[1] > 0.90,
            "Cori (2013) triangular SI should capture [0, 0.5] mass into w[1], got {:?}",
            w
        );
        let total: f64 = w.iter().skip(1).sum();
        assert!((total - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_delay_adjusted_rt_growth_and_doubling_time() {
        // Exponentially doubling outbreak (r = ln(2) per week -> T_d = 7.0 days)
        let growing = vec![10.0, 20.0, 40.0, 80.0, 160.0, 320.0, 640.0];
        let rt_cfg = CoriRtConfig::default();
        let no_delay = ParametricNowcastConfig {
            delay_mean_weeks: 0.0,
            delay_sd_weeks: 0.2,
            max_delay_weeks: 1,
            overdispersion_phi: 1.0,
            smooth_prior_window: 3,
        };
        let rep = compute_delay_adjusted_rt_and_growth(&growing, &rt_cfg, &no_delay, 4);
        let prob = rep.latest_prob_rt_gt_1.expect("prob present");
        assert!(prob > 0.99, "Expected P(Rt>1) > 0.99, got {prob}");
        let r = rep.latest_growth_rate_per_week.expect("growth rate present");
        assert!((r - std::f64::consts::LN_2).abs() < 0.05, "got r={r}");
        let td = rep.latest_doubling_time_days.expect("doubling time present");
        assert!((td - 7.0).abs() < 0.5, "Expected ~7 day doubling time, got {td}");

        // Right-truncated tail dip: delay-adjusted Rt must exceed raw Rt
        let truncated = vec![60.0, 75.0, 90.0, 110.0, 130.0, 145.0, 115.0, 70.0];
        let rep_trunc = compute_delay_adjusted_rt_and_growth(
            &truncated,
            &rt_cfg,
            &ParametricNowcastConfig::default(),
            4,
        );
        let raw_last = rep_trunc.latest_raw_rt.expect("raw rt");
        let adj_last = rep_trunc.latest_delay_adj_rt.expect("adj rt");
        assert!(
            adj_last > raw_last,
            "Delay-adjusted Rt ({adj_last}) should exceed truncated raw Rt ({raw_last})"
        );
        assert!(rep_trunc.total_imputed_unreported > 10.0);

        let tmp = std::env::temp_dir().join("epiledger_rt_growth_test");
        let _ = std::fs::create_dir_all(&tmp);
        let jp = tmp.join("rt_growth.json");
        let cp = tmp.join("rt_growth.csv");
        export_rt_growth_json(&rep_trunc, &jp).expect("json");
        export_rt_growth_csv(&rep_trunc, &cp).expect("csv");
        let parsed: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(&jp).expect("read json"))
                .expect("valid RFC 8259 JSON");
        assert_eq!(parsed["weeks_observed"], 8);
        let csv_raw = std::fs::read_to_string(&cp).expect("read csv");
        assert!(csv_raw.contains("doubling_time_days"));
        assert!(csv_raw.contains("prob_rt_gt_1"));
        let _ = std::fs::remove_dir_all(&tmp);
    }
}
