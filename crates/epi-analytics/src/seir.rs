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

use crate::nowcast::{nowcast_parametric_delay, ParametricNowcastConfig};
use crate::renewal_rt::{compute_cori_rt, CoriRtConfig};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SeirPathogenPreset {
    pub id: &'static str,
    pub label: &'static str,
    pub r0_default: f64,
    pub latent_days: f64,
    pub infectious_days: f64,
    pub waning_days: f64, // 0.0 = lifelong immunity (SEIR); >0.0 = waning immunity (SEIRS)
    pub default_immune_fraction: f64,
    pub reporting_fraction: f64,
}

pub fn seir_pathogen_presets() -> Vec<SeirPathogenPreset> {
    vec![
        SeirPathogenPreset {
            id: "measles",
            label: "Measles (SEIR: Latent 8d, Inf 5d)",
            r0_default: 14.0,
            latent_days: 8.0,
            infectious_days: 5.0,
            waning_days: 0.0,
            default_immune_fraction: 0.91,
            reporting_fraction: 0.75,
        },
        SeirPathogenPreset {
            id: "pertussis",
            label: "Pertussis (SEIRS: Latent 7d, Inf 14d, Waning 5y)",
            r0_default: 12.0,
            latent_days: 7.0,
            infectious_days: 14.0,
            waning_days: 1825.0,
            default_immune_fraction: 0.88,
            reporting_fraction: 0.25,
        },
        SeirPathogenPreset {
            id: "sarscov2",
            label: "SARS-CoV-2 (SEIRS: Latent 3d, Inf 5d, Waning 240d)",
            r0_default: 3.2,
            latent_days: 3.0,
            infectious_days: 5.0,
            waning_days: 240.0,
            default_immune_fraction: 0.60,
            reporting_fraction: 0.15,
        },
        SeirPathogenPreset {
            id: "influenza",
            label: "Seasonal Influenza A (SEIRS: Latent 1.8d, Inf 3.2d)",
            r0_default: 1.65,
            latent_days: 1.8,
            infectious_days: 3.2,
            waning_days: 365.0,
            default_immune_fraction: 0.35,
            reporting_fraction: 0.12,
        },
    ]
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct SeirConfig {
    pub population: f64,
    pub initial_immune_fraction: f64,
    pub r0: f64,
    pub latent_days: f64,
    pub infectious_days: f64,
    /// `0.0` = permanent immunity (`SEIR`); `> 0.0` = mean immunity duration in days (`SEIRS`).
    pub waning_days: f64,
    /// Daily vaccination rate moving `S -> R` (`0.0..=0.05`).
    pub daily_vaccination_rate: f64,
    /// Fraction of true incident infections captured by surveillance (`0.01..=1.0`).
    pub reporting_fraction: f64,
    /// Fractional reduction in transmission rate `beta` from interventions (`0.0..=0.90`).
    pub contact_reduction: f64,
    /// Forward projection horizon in MMWR weeks (`1..=104`).
    pub horizon_weeks: usize,
    /// Number of stochastic tau-leaping ensemble trajectories (`10..=2000`, parallelized via `std::thread::scope`).
    pub ensemble_runs: usize,
    /// Whether to calibrate initial `R_eff` and `(E0, I0)` from the Cori `Rt` estimate of the series.
    pub auto_calibrate_r0_from_rt: bool,
}

impl Default for SeirConfig {
    fn default() -> Self {
        Self {
            population: 341_784_857.0,
            initial_immune_fraction: 0.91,
            r0: 14.0,
            latent_days: 8.0,
            infectious_days: 5.0,
            waning_days: 0.0,
            daily_vaccination_rate: 0.0,
            reporting_fraction: 0.75,
            contact_reduction: 0.0,
            horizon_weeks: 16,
            ensemble_runs: 120,
            auto_calibrate_r0_from_rt: true,
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct SeirWeeklyStep {
    pub week_offset: usize,
    pub susceptible: f64,
    pub exposed: f64,
    pub infectious: f64,
    pub recovered: f64,
    pub true_weekly_infections: f64,
    pub reported_weekly_mean: f64,
    pub reported_pi_low_95: f64,
    pub reported_pi_median: f64,
    pub reported_pi_high_95: f64,
    pub effective_rt: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SeirForecastResult {
    pub steps: Vec<SeirWeeklyStep>,
    pub calibrated_r0: f64,
    pub initial_r_eff: f64,
    pub peak_week_offset: usize,
    pub peak_reported_weekly: f64,
    pub cumulative_projected_reported: f64,
    pub cumulative_pi_low_95: f64,
    pub cumulative_pi_high_95: f64,
}

#[derive(Clone, Copy)]
struct StateVec {
    s: f64,
    e: f64,
    i: f64,
    r: f64,
    cum_inf: f64,
}

impl StateVec {
    fn add_scaled(self, deriv: StateVec, dt: f64) -> Self {
        Self {
            s: (self.s + deriv.s * dt).max(0.0),
            e: (self.e + deriv.e * dt).max(0.0),
            i: (self.i + deriv.i * dt).max(0.0),
            r: (self.r + deriv.r * dt).max(0.0),
            cum_inf: (self.cum_inf + deriv.cum_inf * dt).max(0.0),
        }
    }
}

fn seir_derivatives(
    st: StateVec,
    pop: f64,
    beta_eff: f64,
    sigma: f64,
    gamma: f64,
    omega: f64,
    nu: f64,
) -> StateVec {
    let n_safe = pop.max(1.0);
    let force_of_infection = beta_eff * (st.i / n_safe);
    let new_exposed = force_of_infection * st.s;
    let new_infectious = sigma * st.e;
    let new_recovered = gamma * st.i;
    let waned = omega * st.r;
    let vaccinated = nu * st.s;

    StateVec {
        s: -new_exposed - vaccinated + waned,
        e: new_exposed - new_infectious,
        i: new_infectious - new_recovered,
        r: new_recovered + vaccinated - waned,
        cum_inf: new_infectious,
    }
}

fn splitmix64_traj_seed(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    let out = z ^ (z >> 31);
    if out == 0 {
        0xCAFE_BABE_1234_5678
    } else {
        out
    }
}

/// Calibrate initial `(S0, E0, I0, R0)` and optionally `R0` from a weekly incidence series,
/// then integrate forward using 4th-order Runge-Kutta (`dt = 1/14` day) + multi-threaded `std::thread::scope`
/// stochastic tau-leaping ensemble (deterministic per-trajectory SplitMix64 seeding).
pub fn calibrate_and_project_seir(
    weekly_counts: &[f64],
    use_nowcast_tail: bool,
    nowcast_cfg: Option<&ParametricNowcastConfig>,
    cfg: &SeirConfig,
) -> SeirForecastResult {
    let effective_series: Vec<f64> = if use_nowcast_tail && !weekly_counts.is_empty() {
        let nc = nowcast_parametric_delay(
            weekly_counts,
            nowcast_cfg.unwrap_or(&ParametricNowcastConfig::default()),
        );
        nc.points.into_iter().map(|p| p.nowcast_mean).collect()
    } else {
        weekly_counts.iter().map(|&v| v.max(0.0)).collect()
    };

    let pop = cfg.population.max(100.0);
    let rep_frac = cfg.reporting_fraction.clamp(0.01, 1.0);
    let latent_d = cfg.latent_days.max(0.5);
    let inf_d = cfg.infectious_days.max(0.5);
    let sigma = 1.0 / latent_d;
    let gamma = 1.0 / inf_d;
    let omega = if cfg.waning_days > 1.0 {
        1.0 / cfg.waning_days
    } else {
        0.0
    };
    let nu = cfg.daily_vaccination_rate.clamp(0.0, 0.05);

    let si_mean = (latent_d + 0.5 * inf_d).max(1.5);
    let si_sd = (0.35 * si_mean).max(0.8);
    let rt_out = compute_cori_rt(
        &effective_series,
        &CoriRtConfig {
            si_mean_days: si_mean,
            si_sd_days: si_sd,
            tau_weeks: 3,
            prior_a: 1.0,
            prior_b: 5.0,
        },
    );
    let recent_rt = rt_out
        .estimates
        .iter()
        .rev()
        .flatten()
        .next()
        .map(|e| e.mean.clamp(0.2, 12.0))
        .unwrap_or(1.15);

    let last_weekly_obs = effective_series.last().copied().unwrap_or(10.0).max(1.0);
    let true_daily_inc = (last_weekly_obs / rep_frac) / 7.0;

    let i0 = (true_daily_inc * inf_d).clamp(1.0, pop * 0.25);
    let e0 = (true_daily_inc * latent_d * recent_rt.powf(0.5)).clamp(1.0, pop * 0.25);
    let susc_frac = (1.0 - cfg.initial_immune_fraction.clamp(0.0, 0.995)).max(0.002);
    let s0 = ((pop - e0 - i0) * susc_frac).max(1.0);
    let r0_comp = (pop - s0 - e0 - i0).max(0.0);

    let calibrated_r0 = if cfg.auto_calibrate_r0_from_rt {
        (recent_rt / (s0 / pop).max(0.001)).clamp(0.3, 35.0)
    } else {
        cfg.r0.max(0.1)
    };

    let beta_eff = calibrated_r0 * gamma * (1.0 - cfg.contact_reduction.clamp(0.0, 0.95));
    let horizon = cfg.horizon_weeks.clamp(1, 104);

    // 1. Deterministic RK4 integration (sub_steps = 14 per day -> dt = 1/14 day)
    let sub_steps_per_day = 14usize;
    let dt = 1.0 / (sub_steps_per_day as f64);
    let mut st = StateVec {
        s: s0,
        e: e0,
        i: i0,
        r: r0_comp,
        cum_inf: 0.0,
    };

    let mut det_steps = Vec::with_capacity(horizon);
    let mut prev_cum = 0.0;

    for wk in 1..=horizon {
        for _ in 0..(7 * sub_steps_per_day) {
            let k1 = seir_derivatives(st, pop, beta_eff, sigma, gamma, omega, nu);
            let k2 = seir_derivatives(
                st.add_scaled(k1, 0.5 * dt),
                pop,
                beta_eff,
                sigma,
                gamma,
                omega,
                nu,
            );
            let k3 = seir_derivatives(
                st.add_scaled(k2, 0.5 * dt),
                pop,
                beta_eff,
                sigma,
                gamma,
                omega,
                nu,
            );
            let k4 = seir_derivatives(
                st.add_scaled(k3, dt),
                pop,
                beta_eff,
                sigma,
                gamma,
                omega,
                nu,
            );

            st.s = (st.s + (dt / 6.0) * (k1.s + 2.0 * k2.s + 2.0 * k3.s + k4.s)).max(0.0);
            st.e = (st.e + (dt / 6.0) * (k1.e + 2.0 * k2.e + 2.0 * k3.e + k4.e)).max(0.0);
            st.i = (st.i + (dt / 6.0) * (k1.i + 2.0 * k2.i + 2.0 * k3.i + k4.i)).max(0.0);
            st.r = (st.r + (dt / 6.0) * (k1.r + 2.0 * k2.r + 2.0 * k3.r + k4.r)).max(0.0);
            st.cum_inf +=
                (dt / 6.0) * (k1.cum_inf + 2.0 * k2.cum_inf + 2.0 * k3.cum_inf + k4.cum_inf);
        }

        let true_wk = (st.cum_inf - prev_cum).max(0.0);
        prev_cum = st.cum_inf;
        let rep_wk = true_wk * rep_frac;
        let r_eff_wk = (beta_eff / gamma) * (st.s / pop);

        det_steps.push(SeirWeeklyStep {
            week_offset: wk,
            susceptible: st.s,
            exposed: st.e,
            infectious: st.i,
            recovered: st.r,
            true_weekly_infections: true_wk,
            reported_weekly_mean: rep_wk,
            reported_pi_low_95: rep_wk,
            reported_pi_median: rep_wk,
            reported_pi_high_95: rep_wk,
            effective_rt: r_eff_wk,
        });
    }

    // 2. Parallel Stochastic Tau-Leaping Ensemble via std::thread::scope
    let runs = cfg.ensemble_runs.clamp(10, 2_000);
    let base_seed = 0x9E37_79B9_7F4A_7C15_u64 ^ last_weekly_obs.to_bits();

    let num_workers = if runs < 64 {
        1
    } else {
        std::thread::available_parallelism()
            .map(|p| p.get())
            .unwrap_or(4)
            .clamp(1, 16)
            .min(runs)
    };
    let chunk_size = runs.div_ceil(num_workers);

    let traj_outputs: Vec<(Vec<f64>, f64)> = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(num_workers);
        for w_id in 0..num_workers {
            let r_start = w_id * chunk_size;
            let r_end = ((w_id + 1) * chunk_size).min(runs);
            if r_start >= r_end {
                continue;
            }
            handles.push(scope.spawn(move || {
                let mut local_trajs = Vec::with_capacity(r_end - r_start);
                let tau = 0.5_f64;
                for run_idx in r_start..r_end {
                    let mut rng =
                        XorShift64::new(splitmix64_traj_seed(base_seed ^ (run_idx as u64)));
                    let beta_noise = (1.0 + 0.12 * rng.standard_normal()).clamp(0.65, 1.45);
                    let b_run = beta_eff * beta_noise;

                    let mut s = s0;
                    let mut e = e0;
                    let mut i = i0;
                    let mut r = r0_comp;
                    let mut run_cum_rep = 0.0;
                    let mut wk_draws = Vec::with_capacity(horizon);

                    for _wk in 0..horizon {
                        let mut wk_inf = 0.0;
                        for _ in 0..14 {
                            let inf_rate = b_run * (i / pop) * s * tau;
                            let n_se = rng.poisson_approx(inf_rate).min(s);
                            let n_ei = rng.poisson_approx(sigma * e * tau).min(e);
                            let n_ir = rng.poisson_approx(gamma * i * tau).min(i);
                            let n_rs = rng.poisson_approx(omega * r * tau).min(r);
                            let n_vac = (nu * s * tau).min(s - n_se);

                            s = (s - n_se - n_vac + n_rs).max(0.0);
                            e = (e + n_se - n_ei).max(0.0);
                            i = (i + n_ei - n_ir).max(0.0);
                            r = (r + n_ir + n_vac - n_rs).max(0.0);
                            wk_inf += n_ei;
                        }
                        let wk_inf_int = wk_inf.round().max(0.0) as u64;
                        let rep_draw = rng.binomial(wk_inf_int, rep_frac);
                        wk_draws.push(rep_draw);
                        run_cum_rep += rep_draw;
                    }
                    local_trajs.push((wk_draws, run_cum_rep));
                }
                local_trajs
            }));
        }

        let mut all = Vec::with_capacity(runs);
        for h in handles {
            if let Ok(part) = h.join() {
                all.extend(part);
            }
        }
        all
    });

    let mut weekly_samples: Vec<Vec<f64>> = vec![Vec::with_capacity(runs); horizon];
    let mut cum_samples: Vec<f64> = Vec::with_capacity(runs);
    for (wk_draws, c_rep) in traj_outputs {
        for (wk, v) in wk_draws.into_iter().enumerate() {
            weekly_samples[wk].push(v);
        }
        cum_samples.push(c_rep);
    }

    for (wk, step) in det_steps.iter_mut().enumerate() {
        let slice = &mut weekly_samples[wk];
        slice.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        step.reported_pi_low_95 = percentile_sorted(slice, 0.025);
        step.reported_pi_median = percentile_sorted(slice, 0.50);
        step.reported_pi_high_95 = percentile_sorted(slice, 0.975);
    }

    cum_samples.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let cum_low = percentile_sorted(&cum_samples, 0.025);
    let cum_high = percentile_sorted(&cum_samples, 0.975);

    let (peak_week_offset, peak_reported_weekly) =
        det_steps
            .iter()
            .fold((1usize, 0.0_f64), |(best_w, best_v), s| {
                if s.reported_weekly_mean > best_v {
                    (s.week_offset, s.reported_weekly_mean)
                } else {
                    (best_w, best_v)
                }
            });

    let cumulative_projected_reported: f64 =
        det_steps.iter().map(|s| s.reported_weekly_mean).sum();
    let initial_r_eff = (beta_eff / gamma) * (s0 / pop);

    SeirForecastResult {
        steps: det_steps,
        calibrated_r0,
        initial_r_eff,
        peak_week_offset,
        peak_reported_weekly,
        cumulative_projected_reported,
        cumulative_pi_low_95: cum_low,
        cumulative_pi_high_95: cum_high,
    }
}

fn percentile_sorted(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let pos = q.clamp(0.0, 1.0) * ((sorted.len() - 1) as f64);
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    if lo == hi {
        sorted[lo]
    } else {
        let frac = pos - (lo as f64);
        sorted[lo] * (1.0 - frac) + sorted[hi] * frac
    }
}

struct XorShift64 {
    state: u64,
}

impl XorShift64 {
    fn new(seed: u64) -> Self {
        Self {
            state: if seed == 0 { 0xCAFE_BABE_1234_5678 } else { seed },
        }
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    fn next_f64_open01(&mut self) -> f64 {
        let u = (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
        u.clamp(1e-12, 1.0 - 1e-12)
    }

    fn standard_normal(&mut self) -> f64 {
        let u1 = self.next_f64_open01();
        let u2 = self.next_f64_open01();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }

    fn poisson_approx(&mut self, lambda: f64) -> f64 {
        if lambda <= 0.0 || !lambda.is_finite() {
            return 0.0;
        }
        if lambda < 30.0 {
            let l = (-lambda).exp();
            let mut k = 0u32;
            let mut p = 1.0;
            loop {
                k += 1;
                p *= self.next_f64_open01();
                if p <= l || k > 500 {
                    break;
                }
            }
            f64::from(k - 1)
        } else {
            (lambda + lambda.sqrt() * self.standard_normal())
                .round()
                .max(0.0)
        }
    }

    fn binomial(&mut self, n_trials: u64, p: f64) -> f64 {
        let p_clamped = p.clamp(0.0, 1.0);
        if n_trials == 0 || p_clamped <= 0.0 || !p_clamped.is_finite() {
            return 0.0;
        }
        if p_clamped >= 1.0 {
            return n_trials as f64;
        }
        if n_trials <= 128 {
            let mut hits = 0u64;
            for _ in 0..n_trials {
                if self.next_f64_open01() < p_clamped {
                    hits += 1;
                }
            }
            return hits as f64;
        }
        let flip = p_clamped > 0.5;
        let p_eff = if flip { 1.0 - p_clamped } else { p_clamped };
        let n_f = n_trials as f64;
        if n_f * p_eff < 25.0 {
            // Exact Devroye waiting-time geometric Binomial sampler
            let log_q = (1.0 - p_eff).ln();
            let mut x = 0u64;
            let mut sum = 0u64;
            loop {
                let u = self.next_f64_open01();
                let geom = (u.ln() / log_q).floor() as u64 + 1;
                sum = sum.saturating_add(geom);
                if sum > n_trials {
                    break;
                }
                x += 1;
            }
            let drawn = if flip { n_trials - x } else { x };
            return drawn as f64;
        }
        let mean = n_f * p_clamped;
        let sd = (n_f * p_clamped * (1.0 - p_clamped)).sqrt();
        (mean + sd * self.standard_normal()).round().clamp(0.0, n_f)
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SeirInterventionPoint {
    pub contact_reduction_pct: f64,
    pub effective_r_initial: f64,
    pub peak_week_offset: usize,
    pub peak_reported_weekly: f64,
    pub cumulative_reported_cases: f64,
    pub cumulative_true_infections: f64,
    pub peak_reduction_pct_vs_baseline: f64,
    pub cumulative_averted_cases: f64,
    pub cumulative_averted_pct: f64,
    pub achieves_suppression: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SeirInterventionFrontier {
    pub schema_version: String,
    pub horizon_weeks: usize,
    pub population: f64,
    pub calibrated_r0: f64,
    pub baseline_initial_r_eff: f64,
    pub initial_immune_fraction: f64,
    /// Analytical critical herd-immunity threshold p_c = max(0, 1 - 1 / R0).
    pub herd_immunity_threshold_pct: f64,
    /// Remaining immunization gap max(0, p_c - p_imm) as % of total population.
    pub herd_immunity_deficit_pct: f64,
    /// Estimated additional immune individuals required to achieve R_eff <= 1.0 without NPIs.
    pub vaccinations_needed_for_herd_immunity: f64,
    /// Analytical minimum contact-reduction % required to drive R_eff <= 1.0 immediately: max(0, 1 - 1 / R_eff).
    pub critical_contact_reduction_pct: f64,
    /// Exact SEIR Jacobian initial exponential growth rate r0 (per day): (-(sigma+gamma) + sqrt((sigma-gamma)^2 + 4*sigma*gamma*R_eff))/2.
    pub initial_growth_rate_per_day: f64,
    /// Implied initial doubling time (>0) or halving time (<0) in days: ln(2) / r0.
    pub initial_doubling_time_days: Option<f64>,
    pub baseline_peak_reported_weekly: f64,
    pub baseline_cumulative_reported: f64,
    pub points: Vec<SeirInterventionPoint>,
}

/// Evaluates an analytical herd-immunity & control-effort audit plus a multi-level deterministic
/// SEIR/SEIRS contact-reduction intervention frontier (`0%` to `60%` by default).
pub fn compute_seir_intervention_frontier(
    observed_weekly: &[f64],
    apply_nowcast: bool,
    nowcast_cfg: Option<&ParametricNowcastConfig>,
    base_cfg: &SeirConfig,
    contact_levels: &[f64],
) -> SeirInterventionFrontier {
    let default_levels = [0.0, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60];
    let levels: &[f64] = if contact_levels.is_empty() {
        &default_levels
    } else {
        contact_levels
    };

    // Baseline (contact_reduction = 0.0) calibration & RK4 projection
    let mut baseline_cfg = *base_cfg;
    baseline_cfg.contact_reduction = 0.0;
    baseline_cfg.ensemble_runs = 10;
    let baseline =
        calibrate_and_project_seir(observed_weekly, apply_nowcast, nowcast_cfg, &baseline_cfg);

    let r0 = baseline.calibrated_r0.max(0.0);
    let r_eff_0 = baseline.initial_r_eff.max(0.0);
    let p_imm = base_cfg.initial_immune_fraction.clamp(0.0, 1.0);
    let p_c = if r0 > 1.0 { 1.0 - 1.0 / r0 } else { 0.0 };
    let deficit = (p_c - p_imm).max(0.0);
    let vax_needed = deficit * base_cfg.population.max(0.0);
    let crit_c = if r_eff_0 > 1.0 {
        1.0 - 1.0 / r_eff_0
    } else {
        0.0
    };

    // Exact SEIR linearized eigenvalue growth rate r0 (per day)
    let sigma = 1.0 / base_cfg.latent_days.max(0.25);
    let gamma = 1.0 / base_cfg.infectious_days.max(0.25);
    let disc = ((sigma - gamma) * (sigma - gamma) + 4.0 * sigma * gamma * r_eff_0).max(0.0);
    let r_daily = 0.5 * (-(sigma + gamma) + disc.sqrt());
    let doubling_days = if r_daily.abs() > 1e-6 {
        Some(std::f64::consts::LN_2 / r_daily)
    } else {
        None
    };

    let base_peak = baseline.peak_reported_weekly.max(0.0);
    let base_cum_rep: f64 = baseline.steps.iter().map(|s| s.reported_weekly_mean).sum();

    let mut points = Vec::with_capacity(levels.len());
    for &c_raw in levels {
        let c = c_raw.clamp(0.0, 0.90);
        let mut cfg_c = baseline_cfg;
        cfg_c.contact_reduction = c;
        let sim = calibrate_and_project_seir(observed_weekly, apply_nowcast, nowcast_cfg, &cfg_c);
        let cum_rep: f64 = sim.steps.iter().map(|s| s.reported_weekly_mean).sum();
        let cum_true: f64 = sim.steps.iter().map(|s| s.true_weekly_infections).sum();
        let peak_red_pct = if base_peak > 1e-9 {
            100.0 * (base_peak - sim.peak_reported_weekly) / base_peak
        } else {
            0.0
        };
        let averted = (base_cum_rep - cum_rep).max(0.0);
        let averted_pct = if base_cum_rep > 1e-9 {
            100.0 * averted / base_cum_rep
        } else {
            0.0
        };
        points.push(SeirInterventionPoint {
            contact_reduction_pct: c * 100.0,
            effective_r_initial: sim.initial_r_eff,
            peak_week_offset: sim.peak_week_offset,
            peak_reported_weekly: sim.peak_reported_weekly,
            cumulative_reported_cases: cum_rep,
            cumulative_true_infections: cum_true,
            peak_reduction_pct_vs_baseline: peak_red_pct,
            cumulative_averted_cases: averted,
            cumulative_averted_pct: averted_pct,
            achieves_suppression: sim.initial_r_eff <= 1.0,
        });
    }

    SeirInterventionFrontier {
        schema_version: "1.0.0".to_string(),
        horizon_weeks: base_cfg.horizon_weeks,
        population: base_cfg.population,
        calibrated_r0: r0,
        baseline_initial_r_eff: r_eff_0,
        initial_immune_fraction: p_imm,
        herd_immunity_threshold_pct: p_c * 100.0,
        herd_immunity_deficit_pct: deficit * 100.0,
        vaccinations_needed_for_herd_immunity: vax_needed,
        critical_contact_reduction_pct: crit_c * 100.0,
        initial_growth_rate_per_day: r_daily,
        initial_doubling_time_days: doubling_days,
        baseline_peak_reported_weekly: base_peak,
        baseline_cumulative_reported: base_cum_rep,
        points,
    }
}

pub fn format_seir_intervention_frontier_csv(frontier: &SeirInterventionFrontier) -> String {
    let mut out = String::from(
        "contact_reduction_pct,effective_r_initial,peak_week_offset,peak_reported_weekly,cumulative_reported_cases,cumulative_true_infections,peak_reduction_pct_vs_baseline,cumulative_averted_cases,cumulative_averted_pct,achieves_suppression\n",
    );
    for p in &frontier.points {
        out.push_str(&format!(
            "{:.1},{:.4},{},{:.2},{:.2},{:.2},{:.2},{:.2},{:.2},{}\n",
            p.contact_reduction_pct,
            p.effective_r_initial,
            p.peak_week_offset,
            p.peak_reported_weekly,
            p.cumulative_reported_cases,
            p.cumulative_true_infections,
            p.peak_reduction_pct_vs_baseline,
            p.cumulative_averted_cases,
            p.cumulative_averted_pct,
            p.achieves_suppression,
        ));
    }
    out
}

pub fn format_seir_intervention_frontier_json(frontier: &SeirInterventionFrontier) -> String {
    use std::fmt::Write as _;
    let mut out = String::from("{\n");
    let _ = writeln!(out, "  \"schema_version\": \"{}\",", frontier.schema_version);
    let _ = writeln!(out, "  \"horizon_weeks\": {},", frontier.horizon_weeks);
    let _ = writeln!(out, "  \"population\": {:.2},", frontier.population);
    let _ = writeln!(out, "  \"calibrated_r0\": {:.4},", frontier.calibrated_r0);
    let _ = writeln!(out, "  \"baseline_initial_r_eff\": {:.4},", frontier.baseline_initial_r_eff);
    let _ = writeln!(out, "  \"initial_immune_fraction\": {:.4},", frontier.initial_immune_fraction);
    let _ = writeln!(out, "  \"herd_immunity_threshold_pct\": {:.4},", frontier.herd_immunity_threshold_pct);
    let _ = writeln!(out, "  \"herd_immunity_deficit_pct\": {:.4},", frontier.herd_immunity_deficit_pct);
    let _ = writeln!(out, "  \"vaccinations_needed_for_herd_immunity\": {:.2},", frontier.vaccinations_needed_for_herd_immunity);
    let _ = writeln!(out, "  \"critical_contact_reduction_pct\": {:.4},", frontier.critical_contact_reduction_pct);
    let _ = writeln!(out, "  \"initial_growth_rate_per_day\": {:.6},", frontier.initial_growth_rate_per_day);
    match frontier.initial_doubling_time_days {
        Some(td) if td.is_finite() => {
            let _ = writeln!(out, "  \"initial_doubling_time_days\": {:.4},", td);
        }
        _ => {
            let _ = writeln!(out, "  \"initial_doubling_time_days\": null,");
        }
    }
    let _ = writeln!(out, "  \"baseline_peak_reported_weekly\": {:.2},", frontier.baseline_peak_reported_weekly);
    let _ = writeln!(out, "  \"baseline_cumulative_reported\": {:.2},", frontier.baseline_cumulative_reported);
    let _ = writeln!(out, "  \"points\": [");
    for (idx, p) in frontier.points.iter().enumerate() {
        let comma = if idx + 1 < frontier.points.len() { "," } else { "" };
        let _ = writeln!(
            out,
            "    {{\"contact_reduction_pct\": {:.2}, \"effective_r_initial\": {:.4}, \"peak_week_offset\": {}, \"peak_reported_weekly\": {:.2}, \"cumulative_reported_cases\": {:.2}, \"cumulative_true_infections\": {:.2}, \"peak_reduction_pct_vs_baseline\": {:.2}, \"cumulative_averted_cases\": {:.2}, \"cumulative_averted_pct\": {:.2}, \"achieves_suppression\": {}}}{}",
            p.contact_reduction_pct,
            p.effective_r_initial,
            p.peak_week_offset,
            p.peak_reported_weekly,
            p.cumulative_reported_cases,
            p.cumulative_true_infections,
            p.peak_reduction_pct_vs_baseline,
            p.cumulative_averted_cases,
            p.cumulative_averted_pct,
            p.achieves_suppression,
            comma
        );
    }
    let _ = writeln!(out, "  ]");
    out.push_str("}\n");
    out
}

pub fn export_seir_intervention_frontier_json(
    frontier: &SeirInterventionFrontier,
    path: &std::path::Path,
) -> Result<(), String> {
    std::fs::write(path, format_seir_intervention_frontier_json(frontier))
        .map_err(|e| format!("Failed to write {}: {e}", path.display()))
}

pub fn export_seir_intervention_frontier_csv(
    frontier: &SeirInterventionFrontier,
    path: &std::path::Path,
) -> Result<(), String> {
    std::fs::write(path, format_seir_intervention_frontier_csv(frontier))
        .map_err(|e| format!("Failed to write {}: {e}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_seir_parallel_reproducibility_and_conservation() {
        let history = vec![15.0, 22.0, 34.0, 52.0, 78.0, 110.0];
        let base_cfg = SeirConfig {
            population: 1_000_000.0,
            initial_immune_fraction: 0.80,
            r0: 10.0,
            auto_calibrate_r0_from_rt: false,
            contact_reduction: 0.0,
            horizon_weeks: 12,
            ensemble_runs: 240,
            ..Default::default()
        };
        let r1 = calibrate_and_project_seir(&history, true, None, &base_cfg);
        let r2 = calibrate_and_project_seir(&history, true, None, &base_cfg);
        assert!((r1.cumulative_pi_high_95 - r2.cumulative_pi_high_95).abs() < 1e-12);

        for step in &r1.steps {
            let sum_pop = step.susceptible + step.exposed + step.infectious + step.recovered;
            assert!((sum_pop - 1_000_000.0).abs() < 1.0);
        }
    }

    #[test]
    fn test_seir_binomial_reporting_never_exceeds_true_infections() {
        let mut rng = XorShift64::new(2026_09);
        for &n_inf in &[0u64, 1, 5, 18, 120, 500, 10_000] {
            for &p in &[0.0, 0.15, 0.50, 0.75, 0.99, 1.0] {
                for _ in 0..40 {
                    let drawn = rng.binomial(n_inf, p);
                    assert!(
                        drawn >= 0.0 && drawn <= (n_inf as f64),
                        "Binomial({n_inf}, {p}) drew {drawn} > {n_inf}"
                    );
                }
            }
        }

        let history = vec![6.0, 10.0, 14.0, 20.0, 28.0, 35.0];
        let cfg = SeirConfig {
            population: 100_000.0,
            initial_immune_fraction: 0.50,
            r0: 3.5,
            reporting_fraction: 0.75,
            auto_calibrate_r0_from_rt: false,
            horizon_weeks: 8,
            ensemble_runs: 120,
            ..Default::default()
        };
        let res = calibrate_and_project_seir(&history, false, None, &cfg);
        for s in &res.steps {
            assert!(
                s.reported_weekly_mean <= s.true_weekly_infections + 1e-9,
                "reported mean {} exceeded true infections {}",
                s.reported_weekly_mean,
                s.true_weekly_infections
            );
        }
    }

    #[test]
    fn test_seir_intervention_frontier_monotonic_and_thresholds() {
        let history = vec![12.0, 18.0, 26.0, 39.0, 58.0, 84.0];
        let cfg = SeirConfig {
            population: 1_000_000.0,
            initial_immune_fraction: 0.50,
            r0: 4.0,
            latent_days: 4.0,
            infectious_days: 6.0,
            auto_calibrate_r0_from_rt: false,
            horizon_weeks: 16,
            ensemble_runs: 20,
            ..Default::default()
        };
        let frontier = compute_seir_intervention_frontier(&history, false, None, &cfg, &[]);
        // R0 = 4.0 => p_c = 75%, p_imm = 50% => deficit = 25% (250,000 vaccinations)
        assert!((frontier.herd_immunity_threshold_pct - 75.0).abs() < 1e-6);
        assert!((frontier.herd_immunity_deficit_pct - 25.0).abs() < 1e-6);
        assert!((frontier.vaccinations_needed_for_herd_immunity - 250_000.0).abs() < 1.0);
        // R_eff = 4.0 * 0.50 = 2.0 => critical contact reduction = 50%
        assert!((frontier.critical_contact_reduction_pct - 50.0).abs() < 1.0);
        assert!(frontier.initial_growth_rate_per_day > 0.0);
        assert!(frontier.initial_doubling_time_days.is_some());
        assert_eq!(frontier.points.len(), 7);

        // Monotonic cumulative case reduction as contact reduction increases
        for w in frontier.points.windows(2) {
            assert!(
                w[1].cumulative_reported_cases <= w[0].cumulative_reported_cases + 1e-6,
                "Expected monotonic suppression: {} > {}",
                w[1].cumulative_reported_cases,
                w[0].cumulative_reported_cases
            );
        }
        assert!(frontier.points.last().is_some_and(|p| p.achieves_suppression));

        let csv = format_seir_intervention_frontier_csv(&frontier);
        assert!(csv.starts_with("contact_reduction_pct,effective_r_initial,"));
        assert_eq!(csv.lines().count(), 8);
    }
}
