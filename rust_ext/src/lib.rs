//! InferMix compiled analytical backend.
//!
//! Author: Moses Kalule
//!
//! This crate exposes the numerical routines used by the Python web application,
//! including deterministic population statistics, locus-observation preparation,
//! grid-based posterior evaluation, and helper functions shared with the full PG engine.

mod pg_full;

use pyo3::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};

use statrs::function::gamma::ln_gamma;

type AlleleFreqs = HashMap<String, HashMap<String, f64>>;
type LocusObservation = (Vec<String>, Vec<f64>, Vec<f64>, Vec<Vec<f64>>);
type GridPosteriorRow = HashMap<String, f64>;
type Genotype = (String, String);
type PgLocusState = (
    Vec<f64>,
    Vec<Vec<f64>>,
    Vec<f64>,
    Vec<Vec<f64>>,
    Vec<Vec<f64>>,
    Vec<Vec<f64>>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
);

fn normalize(v: &[f64]) -> Vec<f64> {
    let sum: f64 = v.iter().sum();
    if sum > 0.0 {
        v.iter().map(|x| x / sum).collect()
    } else if v.is_empty() {
        Vec::new()
    } else {
        let fill = 1.0 / (v.len() as f64);
        vec![fill; v.len()]
    }
}

fn clamp_probability(value: f64, eps: f64) -> f64 {
    value.max(eps).min(1.0 - eps)
}

fn expit(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

fn as_int_or_none(a: &str) -> Option<i64> {
    a.parse::<f64>().ok().and_then(|value| {
        let rounded = value.round();
        if (value - rounded).abs() < 1e-9 {
            Some(rounded as i64)
        } else {
            None
        }
    })
}

fn allele_freq(allele_freqs: &AlleleFreqs, locus: &str, allele: &str) -> f64 {
    allele_freqs
        .get(locus)
        .and_then(|freqs| freqs.get(allele))
        .copied()
        .unwrap_or(1e-6)
}

fn hw_prior_native(a: &str, b: &str, freqs: &HashMap<String, f64>, theta: f64) -> f64 {
    let p = freqs.get(a).copied().unwrap_or(1e-6);
    let q = freqs.get(b).copied().unwrap_or(1e-6);
    if a == b {
        (p * (theta.max(0.0) + (1.0 - theta.max(0.0)) * p)).max(1e-12)
    } else {
        (2.0 * p * q * (1.0 - theta.max(0.0))).max(1e-12)
    }
}

fn locus_rmp_two_alleles(allele_freqs: &AlleleFreqs, locus: &str, a1: &str, a2: &str, theta: f64) -> f64 {
    let p = allele_freq(allele_freqs, locus, a1);
    let q = allele_freq(allele_freqs, locus, a2);
    if a1 == a2 {
        let freqs = allele_freqs.get(locus).cloned().unwrap_or_default();
        return hw_prior_native(a1, a2, &freqs, theta);
    }
    let t = theta.max(0.0).min(1.0);
    2.0 * p * q * (1.0 - t)
}

fn suspect_genotype_from_mixture(group: &[(String, f64)]) -> Option<(String, String)> {
    let mut sorted = group.to_vec();
    sorted.sort_by(|left, right| {
        right.1
            .partial_cmp(&left.1)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| left.0.cmp(&right.0))
    });

    if sorted.is_empty() {
        return None;
    }

    let top = sorted[0].0.clone();
    if sorted.len() == 1 {
        Some((top.clone(), top))
    } else {
        Some((top, sorted[1].0.clone()))
    }
}

fn compute_bp_length_native(
    allele: &str,
    locus: &str,
    frag_mode: &str,
    bp_table: Option<&HashMap<String, HashMap<String, f64>>>,
) -> f64 {
    let rep = allele.parse::<f64>().unwrap_or(10.0);
    match frag_mode {
        "repeat" => rep,
        "repeat4" => rep * 4.0,
        "repeat10" => rep * 10.0,
        "custom" => bp_table
            .and_then(|table| table.get(locus))
            .and_then(|row| row.get(allele))
            .copied()
            .unwrap_or(rep * 10.0),
        _ => rep * 10.0,
    }
}

fn gamma_loglik_native(y: &[f64], mu: &[f64], kappa: f64) -> PyResult<f64> {
    if kappa <= 0.0 {
        return Err(pyo3::exceptions::PyValueError::new_err("kappa must be > 0"));
    }
    if y.len() != mu.len() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "y and mu must have the same length",
        ));
    }

    let mut total = 0.0;
    for (yy, mm) in y.iter().zip(mu.iter()) {
        let mu_clamped = mm.max(1e-9);
        total += kappa * kappa.ln()
            - kappa * mu_clamped.ln()
            + (kappa - 1.0) * (yy + 1e-12).ln()
            - (kappa * yy / mu_clamped)
            - ln_gamma(kappa);
    }
    Ok(total)
}

fn genotype_indicator_native(alleles: &[String], genotype: &(String, String)) -> Vec<f64> {
    let (a1, a2) = genotype;
    let mut out = vec![0.0; alleles.len()];
    if a1 == a2 {
        if let Some(index) = alleles.iter().position(|allele| allele == a1) {
            out[index] += 1.0;
        }
        return out;
    }

    if let Some(index) = alleles.iter().position(|allele| allele == a1) {
        out[index] += 0.5;
    }
    if let Some(index) = alleles.iter().position(|allele| allele == a2) {
        out[index] += 0.5;
    }
    out
}

fn genotype_copy_number_native(alleles: &[String], genotype: &(String, String)) -> Vec<f64> {
    let (a1, a2) = genotype;
    let mut out = vec![0.0; alleles.len()];
    if let Some(index) = alleles.iter().position(|allele| allele == a1) {
        out[index] += 1.0;
    }
    if let Some(index) = alleles.iter().position(|allele| allele == a2) {
        out[index] += 1.0;
    }
    out
}

fn stutter_matrix_native(alleles: &[String]) -> Vec<Vec<f64>> {
    let ints: Vec<Option<i64>> = alleles.iter().map(|allele| as_int_or_none(allele)).collect();
    let mut out = vec![vec![0.0; alleles.len()]; alleles.len()];
    for (j, aj) in ints.iter().enumerate() {
        for (k, ak) in ints.iter().enumerate() {
            if let (Some(left), Some(right)) = (aj, ak) {
                if *left == *right - 1 {
                    out[j][k] = 1.0;
                }
            }
        }
    }
    out
}

fn mat_vec_mul(matrix: &[Vec<f64>], vector: &[f64]) -> Vec<f64> {
    matrix
        .iter()
        .map(|row| row.iter().zip(vector.iter()).map(|(a, b)| *a * *b).sum())
        .collect()
}

fn validate_observation_shapes(
    alleles: &[String],
    y: &[f64],
    f: &[f64],
    s: &[Vec<f64>],
    locus: &str,
) -> PyResult<()> {
    let n = alleles.len();
    if n == 0 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "Locus {locus} has no alleles"
        )));
    }
    if y.len() != n {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "Locus {locus} has mismatched coverage vector shape"
        )));
    }
    if f.len() != n {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "Locus {locus} has mismatched frequency vector shape"
        )));
    }
    if s.len() != n || s.iter().any(|row| row.len() != n) {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "Locus {locus} has mismatched stutter matrix shape"
        )));
    }
    if y.iter().any(|value| *value < 0.0) {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "Locus {locus} has negative coverage values"
        )));
    }
    if f.iter().any(|value| *value < 0.0) {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "Locus {locus} has negative allele frequencies"
        )));
    }
    Ok(())
}

fn grid_posterior_native(
    alleles: &[String],
    y: &[f64],
    f: &[f64],
    s: &[Vec<f64>],
    locus: &str,
    frag_mode: &str,
    bp_table: Option<&HashMap<String, HashMap<String, f64>>>,
    grid_rho: &[f64],
    grid_d: &[f64],
    grid_rin: &[f64],
    grid_delta: &[f64],
    kappa: f64,
) -> PyResult<Vec<GridPosteriorRow>> {
    if kappa <= 0.0 {
        return Err(pyo3::exceptions::PyValueError::new_err("kappa must be > 0"));
    }

    validate_observation_shapes(alleles, y, f, s, locus)?;

    let lengths: Vec<f64> = alleles
        .iter()
        .map(|allele| compute_bp_length_native(allele, locus, frag_mode, bp_table))
        .collect();

    let mut results = Vec::new();
    let has_stutter = s.iter().flatten().any(|value| *value != 0.0);

    for rho in grid_rho {
        for d in grid_d {
            for rin in grid_rin {
                for delta in grid_delta {
                    let base: Vec<f64> = f.iter().map(|value| (1.0 - *d) * *value).collect();
                    let degr: Vec<f64> = lengths.iter().map(|length| (-*delta * *length).exp()).collect();
                    let mut mu: Vec<f64> = base
                        .iter()
                        .zip(degr.iter())
                        .map(|(base_value, degr_value)| *base_value * *degr_value)
                        .collect();

                    if has_stutter {
                        let stutter = mat_vec_mul(s, &mu);
                        for (idx, stutter_value) in stutter.iter().enumerate() {
                            mu[idx] += *rho * *stutter_value;
                        }
                    }

                    for (idx, value) in f.iter().enumerate() {
                        mu[idx] += *rin * *value;
                        mu[idx] = mu[idx].max(1e-9);
                    }

                    let ll = gamma_loglik_native(y, &mu, kappa)?;
                    let mut row = HashMap::new();
                    row.insert("rho".to_string(), *rho);
                    row.insert("d".to_string(), *d);
                    row.insert("r_in".to_string(), *rin);
                    row.insert("delta".to_string(), *delta);
                    row.insert("loglik".to_string(), ll);
                    results.push(row);
                }
            }
        }
    }

    if results.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "Locus {locus} produced no grid results"
        )));
    }

    let max_loglik = results
        .iter()
        .filter_map(|row| row.get("loglik").copied())
        .fold(f64::NEG_INFINITY, f64::max);
    let weights: Vec<f64> = results
        .iter()
        .map(|row| (row.get("loglik").copied().unwrap_or(max_loglik) - max_loglik).exp())
        .collect();
    let weight_sum: f64 = weights.iter().sum();

    for (row, weight) in results.iter_mut().zip(weights.iter()) {
        row.insert(
            "posterior".to_string(),
            if weight_sum > 0.0 { *weight / weight_sum } else { 0.0 },
        );
    }

    Ok(results)
}

#[pyfunction]
#[pyo3(signature = (allele, locus, frag_mode, bp_table=None))]
fn compute_bp_length(
    allele: String,
    locus: String,
    frag_mode: String,
    bp_table: Option<HashMap<String, HashMap<String, f64>>>,
) -> f64 {
    compute_bp_length_native(&allele, &locus, &frag_mode, bp_table.as_ref())
}

#[pyfunction]
fn gamma_loglik(y: Vec<f64>, mu: Vec<f64>, kappa: f64) -> PyResult<f64> {
    gamma_loglik_native(&y, &mu, kappa)
}

#[pyfunction]
fn genotype_indicator(alleles: Vec<String>, genotype: Genotype) -> Vec<f64> {
    genotype_indicator_native(&alleles, &genotype)
}

#[pyfunction]
fn genotype_copy_number(alleles: Vec<String>, genotype: Genotype) -> Vec<f64> {
    genotype_copy_number_native(&alleles, &genotype)
}

#[pyfunction]
fn stutter_matrix(alleles: Vec<String>) -> Vec<Vec<f64>> {
    stutter_matrix_native(&alleles)
}

#[pyfunction]
fn prior_any_contributor_match(
    allele_freqs: AlleleFreqs,
    locus: String,
    genotype: Genotype,
    theta: f64,
    k: usize,
) -> (f64, f64) {
    let freqs = allele_freqs.get(&locus).cloned().unwrap_or_default();
    let prior_single = clamp_probability(hw_prior_native(&genotype.0, &genotype.1, &freqs, theta), 1e-12);
    let prior_any = 1.0 - (1.0 - prior_single).powi(k.max(1) as i32);
    (prior_single, clamp_probability(prior_any, 1e-12))
}

#[pyfunction]
fn prepare_pg_observations(
    records: Vec<(String, String, f64)>,
    allele_freqs: AlleleFreqs,
) -> HashMap<String, LocusObservation> {
    let mut grouped: BTreeMap<String, BTreeMap<String, f64>> = BTreeMap::new();
    for (locus, allele, coverage) in records {
        let locus_map = grouped.entry(locus).or_default();
        let entry = locus_map.entry(allele).or_insert(0.0);
        *entry += coverage.max(0.0);
    }

    let mut out = HashMap::new();
    for (locus, allele_map) in grouped {
        let alleles: Vec<String> = allele_map.keys().cloned().collect();
        let y: Vec<f64> = allele_map.values().copied().collect();
        let freq_row = allele_freqs.get(&locus).cloned().unwrap_or_default();
        let fvec_raw: Vec<f64> = alleles
            .iter()
            .map(|allele| freq_row.get(allele).copied().unwrap_or(0.0).max(1e-6))
            .collect();
        let fvec = normalize(&fvec_raw);
        let s = stutter_matrix_native(&alleles);
        out.insert(locus, (alleles, y, fvec, s));
    }
    out
}

#[pyfunction]
fn random_match_probability(
    records: Vec<(String, String, f64)>,
    allele_freqs: AlleleFreqs,
    theta: f64,
) -> (f64, f64, f64) {
    let mut grouped: BTreeMap<String, Vec<(String, f64)>> = BTreeMap::new();
    for (locus, allele, coverage) in records {
        grouped.entry(locus).or_default().push((allele, coverage.max(0.0)));
    }

    let mut rmp_log = 0.0_f64;
    let mut cpi_exclude_prod = 1.0_f64;
    let mut used_loci = 0_usize;

    for (locus, group) in grouped {
        if let Some((a1, a2)) = suspect_genotype_from_mixture(&group) {
            let p_locus = locus_rmp_two_alleles(&allele_freqs, &locus, &a1, &a2, theta)
                .max(1e-30)
                .min(1.0);
            rmp_log += p_locus.ln();
            used_loci += 1;

            let observed: BTreeSet<String> = group.into_iter().map(|(allele, _)| allele).collect();
            let pi_locus = observed
                .iter()
                .map(|allele| allele_freq(&allele_freqs, &locus, allele))
                .sum::<f64>()
                .max(0.0)
                .min(1.0);
            cpi_exclude_prod *= 1.0 - pi_locus;
        }
    }

    let rmp = if used_loci > 0 { rmp_log.exp() } else { 1.0 };
    let cpi = 1.0 - cpi_exclude_prod;
    let lr_proxy = if rmp == 0.0 { f64::INFINITY } else { 1.0 / rmp };
    (rmp, cpi, lr_proxy)
}

#[pyfunction]
#[pyo3(signature = (locus_obs, frag_mode, grid_rho, grid_d, grid_rin, grid_delta, kappa=15.0, bp_table=None))]
fn run_grid_pg(
    locus_obs: HashMap<String, LocusObservation>,
    frag_mode: String,
    grid_rho: Vec<f64>,
    grid_d: Vec<f64>,
    grid_rin: Vec<f64>,
    grid_delta: Vec<f64>,
    kappa: f64,
    bp_table: Option<HashMap<String, HashMap<String, f64>>>,
) -> PyResult<HashMap<String, Vec<GridPosteriorRow>>> {
    if locus_obs.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "No locus observations provided",
        ));
    }
    if grid_rho.is_empty() || grid_d.is_empty() || grid_rin.is_empty() || grid_delta.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "All grid inputs must contain at least one value",
        ));
    }

    let mut out = HashMap::new();
    let mut errors = Vec::new();
    for (locus, (alleles, y, fvec, s)) in locus_obs {
        match grid_posterior_native(
            &alleles,
            &y,
            &fvec,
            &s,
            &locus,
            &frag_mode,
            bp_table.as_ref(),
            &grid_rho,
            &grid_d,
            &grid_rin,
            &grid_delta,
            kappa,
        ) {
            Ok(rows) => {
                out.insert(locus, rows);
            }
            Err(err) => {
                errors.push(format!("{locus}: {}", err));
            }
        }
    }

    if out.is_empty() && !errors.is_empty() {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "Grid PG failed for all loci: {}",
            errors.join("; ")
        )));
    }

    Ok(out)
}

#[pyfunction]
fn pg_locus_state(
    alleles: Vec<String>,
    fvec: Vec<f64>,
    stutter_matrix: Vec<Vec<f64>>,
    length_z: Vec<f64>,
    length_scale: Vec<f64>,
    weights: Vec<f64>,
    genotypes: Vec<Genotype>,
    scale: f64,
    base_dropout: f64,
    dropin_rate: f64,
    rho: f64,
    delta: f64,
    beta_cov: f64,
    beta_len: f64,
) -> PyResult<PgLocusState> {
    let n = alleles.len();
    if fvec.len() != n || length_z.len() != n || length_scale.len() != n {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "Allele-level vectors must all have the same length",
        ));
    }
    if stutter_matrix.len() != n || stutter_matrix.iter().any(|row| row.len() != n) {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "stutter_matrix must be square with one row per allele",
        ));
    }
    if weights.len() != genotypes.len() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "weights and genotypes must have the same length",
        ));
    }

    let k = weights.len();
    let mut genotype_component = vec![0.0; n];
    let mut raw_signal = vec![vec![0.0; n]; k];
    let mut dropout_probs = vec![vec![0.0; n]; k];
    let mut contributor_copy = vec![vec![0.0; n]; k];
    let mut contributor_genotype_scaled = vec![vec![0.0; n]; k];
    let degradation: Vec<f64> = length_scale.iter().map(|value| (-delta * value).exp()).collect();

    let base_dropout_clamped = clamp_probability(base_dropout, 1e-12);
    let base_logit = (base_dropout_clamped / (1.0 - base_dropout_clamped)).ln();

    for k_idx in 0..k {
        let copy_vec = genotype_copy_number_native(&alleles, &genotypes[k_idx]);
        let copy_total: f64 = copy_vec.iter().sum();
        if copy_total <= 0.0 {
            continue;
        }

        let weight = weights[k_idx].max(1e-9);
        for idx in 0..n {
            let frac = copy_vec[idx] / copy_total;
            let signal_proxy = scale * weight * frac * degradation[idx];
            let logit_dropout = base_logit + beta_len * length_z[idx] - beta_cov * (1.0 + signal_proxy).ln();
            let p_dropout = if copy_vec[idx] > 0.0 { expit(logit_dropout) } else { 0.0 };
            let retained_frac = (1.0 - p_dropout) * frac;

            raw_signal[k_idx][idx] = signal_proxy;
            dropout_probs[k_idx][idx] = p_dropout;
            contributor_copy[k_idx][idx] = copy_vec[idx];
            contributor_genotype_scaled[k_idx][idx] = scale * weight * retained_frac * degradation[idx];
            genotype_component[idx] += weights[k_idx] * retained_frac;
        }
    }

    let has_stutter = stutter_matrix.iter().flatten().any(|value| *value != 0.0) && rho > 0.0;
    let stutter_component = if has_stutter {
        mat_vec_mul(&stutter_matrix, &genotype_component)
            .into_iter()
            .map(|value| rho * value)
            .collect::<Vec<f64>>()
    } else {
        vec![0.0; n]
    };
    let dropin_component: Vec<f64> = fvec.iter().map(|value| dropin_rate * value).collect();

    let mut genotype_scaled = vec![0.0; n];
    for row in &contributor_genotype_scaled {
        for (idx, value) in row.iter().enumerate() {
            genotype_scaled[idx] += value;
        }
    }

    let stutter_scaled: Vec<f64> = stutter_component
        .iter()
        .zip(degradation.iter())
        .map(|(value, degr)| scale * *value * *degr)
        .collect();
    let dropin_scaled: Vec<f64> = dropin_component
        .iter()
        .zip(degradation.iter())
        .map(|(value, degr)| scale * *value * *degr)
        .collect();
    let mu: Vec<f64> = genotype_scaled
        .iter()
        .zip(stutter_scaled.iter())
        .zip(dropin_scaled.iter())
        .map(|((geno, stutter), dropin)| (geno + stutter + dropin).max(1e-9))
        .collect();

    let mut weighted_dropout = vec![0.0; n];
    for idx in 0..n {
        let mut copy_mass = 0.0;
        let mut dropout_mass = 0.0;
        for k_idx in 0..k {
            copy_mass += contributor_copy[k_idx][idx];
            dropout_mass += dropout_probs[k_idx][idx] * contributor_copy[k_idx][idx];
        }
        weighted_dropout[idx] = if copy_mass > 0.0 {
            dropout_mass / copy_mass
        } else {
            0.0
        };
    }

    Ok((
        mu,
        dropout_probs,
        weighted_dropout,
        raw_signal,
        contributor_copy,
        contributor_genotype_scaled,
        genotype_scaled,
        stutter_scaled,
        dropin_scaled,
    ))
}

#[pymodule]
fn dnamixture_rust(_py: Python<'_>, module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add("__version__", env!("CARGO_PKG_VERSION"))?;
    module.add_function(wrap_pyfunction!(compute_bp_length, module)?)?;
    module.add_function(wrap_pyfunction!(gamma_loglik, module)?)?;
    module.add_function(wrap_pyfunction!(genotype_indicator, module)?)?;
    module.add_function(wrap_pyfunction!(genotype_copy_number, module)?)?;
    module.add_function(wrap_pyfunction!(stutter_matrix, module)?)?;
    module.add_function(wrap_pyfunction!(prepare_pg_observations, module)?)?;
    module.add_function(wrap_pyfunction!(random_match_probability, module)?)?;
    module.add_function(wrap_pyfunction!(run_grid_pg, module)?)?;
    module.add_function(wrap_pyfunction!(prior_any_contributor_match, module)?)?;
    module.add_function(wrap_pyfunction!(pg_locus_state, module)?)?;
    module.add_function(wrap_pyfunction!(pg_full::run_pg_fit_json, module)?)?;
    Ok(())
}
