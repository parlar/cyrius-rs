use crate::stats::python_round3;
use crate::types::{CnCall, GmmEvidence, GmmGate, GmmParameter, GmmStateEvidence};
use statrs::distribution::{ContinuousCDF, Continuous, Normal};

const SIGMA_CN0: f64 = 0.032;
const PV_CUTOFF: f64 = 1e-3;
const POSTERIOR_CUTOFF: f64 = 0.95;
const DEFAULT_GMM_NSTATE: usize = 11;

/// Gaussian Mixture Model for copy number calling.
pub struct Gmm {
    pub mu_state: Vec<f64>,
    pub sigma_state: Vec<f64>,
    pub prior_state: Vec<f64>,
    pub value_shift: f64,
    pub nstate: usize,
}

impl Default for Gmm {
    fn default() -> Self {
        Self::new()
    }
}

impl Gmm {
    pub fn new() -> Self {
        Gmm {
            mu_state: Vec::new(),
            sigma_state: Vec::new(),
            prior_state: Vec::new(),
            value_shift: 1.0,
            nstate: DEFAULT_GMM_NSTATE,
        }
    }

    /// Set GMM parameters from the parameter dictionary for a specific variant ID.
    pub fn set_gmm_par(&mut self, dpar_tmp: &GmmParameter, svid: &str) {
        let gmm_parameter = dpar_tmp
            .get(svid)
            .unwrap_or_else(|| panic!("Variant id {} is not recognized.", svid));

        self.value_shift = gmm_parameter["shift"][0].parse::<f64>().unwrap();

        // Means: modeled as 0, 0.5, 1, 1.5, 2, 2.5, etc.
        let mean_cn2: f64 = gmm_parameter["mean"][0].parse().unwrap();
        let mean_cn3: f64 = gmm_parameter["mean"][1].parse().unwrap();
        self.mu_state = vec![0.0, 0.5, mean_cn2, mean_cn3];
        let mu_width = mean_cn3 - mean_cn2;
        for i in 4..self.nstate {
            self.mu_state.push(1.0 + mu_width * (i as f64 - 2.0));
        }

        // Priors
        let prior_values: Vec<f64> = gmm_parameter["prior"]
            .iter()
            .map(|s| s.parse::<f64>().unwrap())
            .collect();
        let sum_prior: f64 = prior_values.iter().sum();
        if sum_prior >= 1.0 {
            panic!("Sum of priors is larger than 1.");
        }
        self.prior_state = Vec::new();
        for i in 0..self.nstate {
            if i < prior_values.len() {
                self.prior_state.push(prior_values[i]);
            } else {
                // Reached only when prior_values.len() < nstate, so the
                // denominator is >= 1; `.max(1)` is defensive insurance.
                let remaining = self.nstate.saturating_sub(prior_values.len()).max(1);
                let prior_value = (1.0 - sum_prior) / remaining as f64;
                self.prior_state.push(prior_value);
            }
        }

        // Standard deviations
        let sd_cn2: f64 = gmm_parameter["sd"][0].parse().unwrap();
        self.sigma_state = vec![SIGMA_CN0];
        for i in 1..self.nstate {
            let sigma_value = sd_cn2 * (i as f64 / 2.0).sqrt();
            self.sigma_state.push(sigma_value);
        }
    }

    /// Return the final copy number call.
    pub fn gmm_call(&self, val: f64) -> CnCall {
        let val_new = (val / 2.0) / self.value_shift;
        let fcall = self.call_post_prob(val_new, POSTERIOR_CUTOFF);

        let fcall = if let Some(cn) = fcall {
            let (_, gauss_p_value) =
                self.get_gauss_pmf_cdf(val_new, self.mu_state[cn], self.sigma_state[cn]);
            if gauss_p_value < PV_CUTOFF {
                None
            } else {
                Some(cn)
            }
        } else {
            None
        };

        CnCall {
            cn: fcall.map(|c| c as u32),
            depth_value: python_round3(val / self.value_shift),
        }
    }

    /// Return the (pdf, p_value) of a gaussian distribution.
    fn get_gauss_pmf_cdf(&self, test_value: f64, gauss_mean: f64, gauss_sd: f64) -> (f64, f64) {
        let test_stats = (test_value - gauss_mean) / gauss_sd;
        let standard_normal = Normal::new(0.0, 1.0).unwrap();
        let pdf = standard_normal.pdf(test_stats) / gauss_sd;
        let cdf_val = standard_normal.cdf(test_stats);
        let p_value = cdf_val.min(1.0 - cdf_val);
        (pdf, p_value)
    }

    /// Return the copy number call based on gaussian mixture model.
    fn call_post_prob(&self, val: f64, post_cutoff: f64) -> Option<usize> {
        let number_state = self.prior_state.len();
        let mut prob = Vec::with_capacity(number_state);
        for i in 0..number_state {
            let (gauss_pmf, _) =
                self.get_gauss_pmf_cdf(val, self.mu_state[i], self.sigma_state[i]);
            prob.push(gauss_pmf * self.prior_state[i]);
        }
        let sum_prob: f64 = prob.iter().sum();
        // If every weighted pmf underflowed to 0 (val far from all means), the
        // posterior would be all-NaN. Bail out with a no-call instead.
        if !sum_prob.is_finite() || sum_prob <= 0.0 {
            return None;
        }
        let post_prob: Vec<f64> = prob.iter().map(|&a| a / sum_prob).collect();
        // Track the argmax by index during the fold rather than relying on an
        // exact float-equality `position` lookup (which can fail on ties/NaN).
        let mut best_idx = 0usize;
        let mut max_prob = f64::NEG_INFINITY;
        for (i, &p) in post_prob.iter().enumerate() {
            if p > max_prob {
                max_prob = p;
                best_idx = i;
            }
        }
        if max_prob >= post_cutoff {
            Some(best_idx)
        } else {
            None
        }
    }

    /// The numbers behind `gmm_call` for one depth value: every state with its
    /// posterior, the best state, and the test (if any) that kept it from
    /// being called. It repeats the arithmetic of `call_post_prob` and the two
    /// tests of `gmm_call`. It is written to the output and decides nothing.
    /// The pin test below ties it to `gmm_call`.
    pub fn posteriors(&self, val: f64) -> GmmEvidence {
        let val_new = (val / 2.0) / self.value_shift;
        let number_state = self.prior_state.len();
        let mut prob = Vec::with_capacity(number_state);
        let mut states = Vec::with_capacity(number_state);
        for i in 0..number_state {
            let (gauss_pmf, _) =
                self.get_gauss_pmf_cdf(val_new, self.mu_state[i], self.sigma_state[i]);
            prob.push(gauss_pmf * self.prior_state[i]);
            states.push(GmmStateEvidence {
                cn: i,
                mu: self.mu_state[i],
                sd: self.sigma_state[i],
                prior: self.prior_state[i],
                posterior: None,
            });
        }
        let mut evidence = GmmEvidence {
            raw_value: python_round3(val / self.value_shift),
            scaled_value: val_new,
            value_shift: self.value_shift,
            posterior_cutoff: POSTERIOR_CUTOFF,
            p_value_cutoff: PV_CUTOFF,
            best_state: None,
            best_posterior: None,
            best_tail_p: None,
            gate: Some(GmmGate::Underflow),
            states,
        };
        let sum_prob: f64 = prob.iter().sum();
        // The same guard as `call_post_prob`, before any division.
        if !sum_prob.is_finite() || sum_prob <= 0.0 {
            return evidence;
        }
        let mut best_idx = 0usize;
        let mut max_prob = f64::NEG_INFINITY;
        for (i, &a) in prob.iter().enumerate() {
            let p = a / sum_prob;
            evidence.states[i].posterior = Some(p);
            if p > max_prob {
                max_prob = p;
                best_idx = i;
            }
        }
        let (_, tail_p) =
            self.get_gauss_pmf_cdf(val_new, self.mu_state[best_idx], self.sigma_state[best_idx]);
        evidence.best_state = Some(best_idx);
        evidence.best_posterior = Some(max_prob);
        evidence.best_tail_p = Some(tail_p);
        evidence.gate = if max_prob >= POSTERIOR_CUTOFF {
            if tail_p < PV_CUTOFF {
                Some(GmmGate::TailPBelowCutoff)
            } else {
                None
            }
        } else {
            Some(GmmGate::PosteriorBelowCutoff)
        };
        evidence
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::depth_calling::utilities::parse_gmm_file;

    /// A mixture with the caller's own parameters: `d67` (total) or `spacer`.
    fn real_gmm(svid: &str) -> Gmm {
        let mut gmm = Gmm::new();
        gmm.set_gmm_par(&parse_gmm_file(crate::data::GMM_PARAMS), svid);
        gmm
    }

    /// Point `k` of the grid: 12,501 depth values from -0.5 to 12.0 in steps of 0.001.
    const GRID_POINTS: usize = 12_501;
    fn grid(k: usize) -> f64 {
        -0.5 + k as f64 * 0.001
    }

    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum Class {
        Called,
        DroppedByPosterior,
        DroppedByTailP,
        Underflow,
    }

    /// The two rules of `gmm_call`, written here a second time with their two
    /// numbers. This shares nothing with `posteriors`.
    fn class_by_the_rules(e: &GmmEvidence) -> Class {
        match (e.best_state, e.best_posterior, e.best_tail_p) {
            (Some(_), Some(posterior), Some(tail_p)) => {
                if posterior >= 0.95 {
                    if tail_p < 0.001 {
                        Class::DroppedByTailP
                    } else {
                        Class::Called
                    }
                } else {
                    Class::DroppedByPosterior
                }
            }
            _ => Class::Underflow,
        }
    }

    fn same_number(a: f64, b: f64) -> bool {
        a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
    }

    /// The class of a depth value by the old functions alone: `call_post_prob`
    /// with a cutoff of 0 for the underflow, `call_post_prob` with the real
    /// cutoff for the posterior test, and `gmm_call` for the tail test.
    fn old_class(gmm: &Gmm, v: f64) -> Class {
        let scaled = (v / 2.0) / gmm.value_shift;
        if gmm.call_post_prob(scaled, 0.0).is_none() {
            Class::Underflow
        } else if gmm.call_post_prob(scaled, POSTERIOR_CUTOFF).is_none() {
            Class::DroppedByPosterior
        } else if gmm.gmm_call(v).cn.is_none() {
            Class::DroppedByTailP
        } else {
            Class::Called
        }
    }

    /// The pin check at one depth value: the old functions of `gmm` against
    /// the evidence that `new` gives. `Ok` holds the class of the point.
    fn check_point(gmm: &Gmm, new: &dyn Fn(f64) -> GmmEvidence, v: f64) -> Result<Class, String> {
        let old = gmm.gmm_call(v);
        let e = new(v);
        let class = class_by_the_rules(&e);
        // 1. The old call equals the call worked out from the new numbers.
        let call_from_new = match class {
            Class::Called => e.best_state.map(|s| s as u32),
            _ => None,
        };
        if old.cn != call_from_new {
            return Err(format!("depth {v}: gmm_call gives {:?}, the new numbers give {:?}", old.cn, call_from_new));
        }
        // 2. The best state equals the answer of `call_post_prob` with a cutoff of 0.
        let scaled = (v / 2.0) / gmm.value_shift;
        let old_best = gmm.call_post_prob(scaled, 0.0);
        if old_best != e.best_state {
            return Err(format!("depth {v}: call_post_prob gives best state {:?}, the new function {:?}", old_best, e.best_state));
        }
        // 3. The gate that the new function names is the one the rules give,
        // and the old functions alone give the same class.
        let gate_by_the_rules = match class {
            Class::Called => None,
            Class::DroppedByPosterior => Some(GmmGate::PosteriorBelowCutoff),
            Class::DroppedByTailP => Some(GmmGate::TailPBelowCutoff),
            Class::Underflow => Some(GmmGate::Underflow),
        };
        if e.gate != gate_by_the_rules {
            return Err(format!("depth {v}: gate {:?}, the rules give {:?}", e.gate, gate_by_the_rules));
        }
        let by_old = old_class(gmm, v);
        if class != by_old {
            return Err(format!("depth {v}: the new numbers give {class:?}, the old functions give {by_old:?}"));
        }
        // 4. The raw value is the number that `gmm_call` writes. The scaled
        // value and the shift are the ones the caller uses.
        if !same_number(old.depth_value, e.raw_value) {
            return Err(format!("depth {v}: raw value {} against {}", e.raw_value, old.depth_value));
        }
        if !same_number(scaled, e.scaled_value) || !same_number(gmm.value_shift, e.value_shift) {
            return Err(format!("depth {v}: scaled value {} or shift {} is not the caller's", e.scaled_value, e.value_shift));
        }
        // 5. Every state is there, in order. The posteriors sum to 1, or are all absent on underflow.
        if e.states.len() != gmm.prior_state.len() || e.states.iter().enumerate().any(|(i, s)| s.cn != i) {
            return Err(format!("depth {v}: the list of states is not 0..{}", gmm.prior_state.len()));
        }
        if class == Class::Underflow {
            if e.best_state.is_some() || e.best_posterior.is_some() || e.best_tail_p.is_some()
                || e.states.iter().any(|s| s.posterior.is_some())
            {
                return Err(format!("depth {v}: underflow, but a number is filled in"));
            }
        } else {
            let mut sum = 0.0;
            for s in &e.states {
                sum += s.posterior.ok_or_else(|| format!("depth {v}: state {} has no posterior", s.cn))?;
            }
            if (sum - 1.0).abs() > 1e-9 {
                return Err(format!("depth {v}: the posteriors sum to {sum}"));
            }
            // The best state: its posterior is the one in the list, and its tail
            // p-value is the one the old code works out for that state.
            if let (Some(best), Some(tail_p)) = (e.best_state, e.best_tail_p) {
                if e.states[best].posterior != e.best_posterior {
                    return Err(format!("depth {v}: the best posterior is not the posterior of state {best}"));
                }
                let (_, old_tail_p) = gmm.get_gauss_pmf_cdf(scaled, gmm.mu_state[best], gmm.sigma_state[best]);
                if !same_number(old_tail_p, tail_p) {
                    return Err(format!("depth {v}: tail p-value {tail_p} against {old_tail_p}"));
                }
            }
            // Each posterior against the normal density written out here by hand.
            let weights: Vec<f64> = (0..gmm.prior_state.len())
                .map(|i| {
                    let z = (scaled - gmm.mu_state[i]) / gmm.sigma_state[i];
                    gmm.prior_state[i] * (-0.5 * z * z).exp() / (gmm.sigma_state[i] * (2.0 * std::f64::consts::PI).sqrt())
                })
                .collect();
            let total: f64 = weights.iter().sum();
            for (s, w) in e.states.iter().zip(&weights) {
                let diff = (s.posterior.unwrap_or(f64::NAN) - w / total).abs();
                if diff.is_nan() || diff > 1e-12 {
                    return Err(format!("depth {v}: the posterior of state {} is {:?}, by hand {}", s.cn, s.posterior, w / total));
                }
            }
        }
        Ok(class)
    }

    /// The neighbouring floating-point number of `x`, upwards or downwards.
    fn neighbour(x: f64, up: bool) -> f64 {
        if x == 0.0 {
            return if up { f64::from_bits(1) } else { -f64::from_bits(1) };
        }
        let bits = x.to_bits();
        f64::from_bits(if (x > 0.0) == up { bits + 1 } else { bits - 1 })
    }

    /// Every place where the old result changes between two grid points: the
    /// call of `gmm_call`, or the reason for no call. Each is narrowed by
    /// bisection on the old functions to two neighbouring numbers.
    fn flips(gmm: &Gmm) -> Vec<(f64, f64)> {
        let old = |v: f64| (gmm.gmm_call(v).cn, old_class(gmm, v));
        let mut out = Vec::new();
        for k in 0..GRID_POINTS - 1 {
            let (mut lo, mut hi) = (grid(k), grid(k + 1));
            let at_lo = old(lo);
            if at_lo == old(hi) {
                continue;
            }
            loop {
                let mid = lo + (hi - lo) / 2.0;
                if mid <= lo || mid >= hi {
                    break;
                }
                if old(mid) == at_lo {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            out.push((lo, hi));
        }
        out
    }

    /// The whole pin check for one mixture. `Err` names the first point that fails.
    fn pin_check(gmm: &Gmm, new: &dyn Fn(f64) -> GmmEvidence) -> Result<(), String> {
        // The grid, with a count of each class.
        let (mut called, mut by_posterior, mut by_tail_p) = (0usize, 0usize, 0usize);
        let mut called_states = std::collections::BTreeSet::new();
        for k in 0..GRID_POINTS {
            match check_point(gmm, new, grid(k))? {
                Class::Called => {
                    called += 1;
                    called_states.insert(gmm.gmm_call(grid(k)).cn);
                }
                Class::DroppedByPosterior => by_posterior += 1,
                Class::DroppedByTailP => by_tail_p += 1,
                Class::Underflow => {}
            }
        }
        if called == 0 || by_posterior == 0 || by_tail_p == 0 {
            return Err(format!(
                "a class of grid points is empty: called {called}, dropped by the posterior {by_posterior}, dropped by the tail p-value {by_tail_p}"
            ));
        }
        // The edges: where the old result flips, the nearest numbers on both sides.
        let edges = flips(gmm);
        for state in &called_states {
            let into = edges.iter().any(|&(lo, hi)| gmm.gmm_call(lo).cn != *state && gmm.gmm_call(hi).cn == *state);
            let out_of = edges.iter().any(|&(lo, hi)| gmm.gmm_call(lo).cn == *state && gmm.gmm_call(hi).cn != *state);
            if !into || !out_of {
                return Err(format!("state {state:?}: no edge found on one of its sides"));
            }
        }
        for &(lo, hi) in &edges {
            let (mut below, mut above) = (lo, hi);
            for _ in 0..4 {
                check_point(gmm, new, below)?;
                check_point(gmm, new, above)?;
                below = neighbour(below, false);
                above = neighbour(above, true);
            }
        }
        // One value far out, given by hand: the grid does not reach the underflow case.
        if check_point(gmm, new, 1000.0)? != Class::Underflow {
            return Err("depth 1000 is not an underflow".to_string());
        }
        // Values that must come back without a crash.
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e9] {
            check_point(gmm, new, v)?;
        }
        Ok(())
    }

    #[test]
    fn posteriors_agree_with_gmm_call_on_the_grid_at_the_edges_and_far_out() {
        for svid in ["d67", "spacer"] {
            let gmm = real_gmm(svid);
            assert_eq!(gmm.prior_state.len(), 11, "{svid}");
            if let Err(e) = pin_check(&gmm, &|v| gmm.posteriors(v)) {
                panic!("{svid}: {e}");
            }
        }
    }

    #[test]
    fn the_far_out_value_is_an_underflow_with_no_number_filled_in() {
        for svid in ["d67", "spacer"] {
            let gmm = real_gmm(svid);
            let e = gmm.posteriors(1000.0);
            assert_eq!(e.gate, Some(GmmGate::Underflow), "{svid}");
            assert_eq!((e.best_state, e.best_posterior, e.best_tail_p), (None, None, None), "{svid}");
            assert_eq!(e.states.len(), 11, "{svid}");
            assert!(e.states.iter().all(|s| s.posterior.is_none()), "{svid}");
            assert_eq!(gmm.gmm_call(1000.0).cn, None, "{svid}");
        }
    }

    #[test]
    fn the_evidence_copies_the_constants_and_the_parameters() {
        let gmm = real_gmm("d67");
        let e = gmm.posteriors(4.0);
        assert_eq!(e.posterior_cutoff, POSTERIOR_CUTOFF);
        assert_eq!(e.p_value_cutoff, PV_CUTOFF);
        assert_eq!(e.value_shift, gmm.value_shift);
        assert_eq!(e.scaled_value, (4.0 / 2.0) / gmm.value_shift);
        for (i, s) in e.states.iter().enumerate() {
            assert_eq!((s.mu, s.sd, s.prior), (gmm.mu_state[i], gmm.sigma_state[i], gmm.prior_state[i]));
        }
        // By hand, from the `d67` lines of data/CYP2D6_gmm.txt.
        assert_eq!(e.value_shift, 0.985);
        assert_eq!((e.states[0].mu, e.states[0].sd, e.states[0].prior), (0.0, 0.032, 0.001));
        assert_eq!((e.states[2].mu, e.states[2].sd, e.states[2].prior), (1.0, 0.056, 0.005));
        assert_eq!((e.states[4].mu, e.states[4].sd, e.states[4].prior), (2.0, 0.056 * 2.0_f64.sqrt(), 0.79));
        // States 7 to 10 are not in the file. They share what the listed priors leave: (1 - 0.997) / 4.
        for s in &e.states[7..] {
            assert!((s.prior - 0.00075).abs() < 1e-12, "state {}: prior {}", s.cn, s.prior);
        }
    }

    // Three broken versions, test only. The pin check must fail on each.

    /// The gate worked out with a posterior cutoff of 0.9.
    fn posteriors_with_cutoff_090(gmm: &Gmm, v: f64) -> GmmEvidence {
        let mut e = gmm.posteriors(v);
        if let (Some(posterior), Some(tail_p)) = (e.best_posterior, e.best_tail_p) {
            e.gate = if posterior >= 0.9 {
                if tail_p < PV_CUTOFF {
                    Some(GmmGate::TailPBelowCutoff)
                } else {
                    None
                }
            } else {
                Some(GmmGate::PosteriorBelowCutoff)
            };
        }
        e
    }

    /// The gate worked out without the tail p-value test.
    fn posteriors_without_the_tail_test(gmm: &Gmm, v: f64) -> GmmEvidence {
        let mut e = gmm.posteriors(v);
        if let Some(posterior) = e.best_posterior {
            e.gate = if posterior >= POSTERIOR_CUTOFF { None } else { Some(GmmGate::PosteriorBelowCutoff) };
        }
        e
    }

    /// Every standard deviation a quarter too wide.
    fn posteriors_with_a_wrong_sd(gmm: &Gmm, v: f64) -> GmmEvidence {
        let wide = Gmm {
            mu_state: gmm.mu_state.clone(),
            sigma_state: gmm.sigma_state.iter().map(|s| s * 1.25).collect(),
            prior_state: gmm.prior_state.clone(),
            value_shift: gmm.value_shift,
            nstate: gmm.nstate,
        };
        wide.posteriors(v)
    }

    #[test]
    fn the_pin_check_fails_on_each_of_three_broken_versions() {
        for svid in ["d67", "spacer"] {
            let gmm = real_gmm(svid);
            assert!(pin_check(&gmm, &|v| posteriors_with_cutoff_090(&gmm, v)).is_err(), "{svid}: cutoff 0.9 not caught");
            assert!(pin_check(&gmm, &|v| posteriors_without_the_tail_test(&gmm, v)).is_err(), "{svid}: no tail test not caught");
            assert!(pin_check(&gmm, &|v| posteriors_with_a_wrong_sd(&gmm, v)).is_err(), "{svid}: wrong sd not caught");
        }
    }
}
