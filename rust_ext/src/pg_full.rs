//! Full Rust implementation of the enhanced probabilistic genotyping engine.
//!
//! Author: Moses Kalule
//!
//! This module performs Bayesian mixture fitting, posterior summarization, and
//! reference-aware PG likelihood-ratio support for InferMix.

use pyo3::prelude::*;
use rand::prelude::*;
use rand::rngs::StdRng;
use rand_distr::{Beta as BetaDist, Distribution, Gamma as GammaDist, Normal as NormalDist};
use serde::{Deserialize, Serialize};
use serde_json::{json, Map, Value};
use statrs::function::gamma::ln_gamma;
use std::cmp::Ordering;
use std::collections::HashMap;

type AlleleFreqs = HashMap<String, HashMap<String, f64>>;
type Genotype = (String, String);

#[derive(Clone, Serialize, Deserialize)]
pub struct LocusObservationInput {
    pub alleles: Vec<String>,
    pub y: Vec<f64>,
    pub fvec: Vec<f64>,
    pub s: Vec<Vec<f64>>,
}

#[derive(Clone, Serialize, Deserialize)]
pub struct PgRequest {
    pub locus_obs: HashMap<String, LocusObservationInput>,
    pub allele_freqs: AlleleFreqs,
    pub cfg: PgConfigPayload,
    pub suspect_long: Option<HashMap<String, Genotype>>,
}

#[derive(Clone, Serialize, Deserialize)]
pub struct PgConfigPayload {
    #[serde(rename = "K")]
    pub k: usize,
    pub iters: usize,
    pub burn: usize,
    pub thin: usize,
    pub theta: f64,
    pub seed: u64,
    pub alpha_w: f64,
    pub a_drop: f64,
    pub b_drop: f64,
    pub a_beta_cov: f64,
    pub b_beta_cov: f64,
    pub a_beta_len: f64,
    pub b_beta_len: f64,
    pub a_dropin: f64,
    pub b_dropin: f64,
    pub a_rho: f64,
    pub b_rho: f64,
    pub a_delta: f64,
    pub b_delta: f64,
    pub frag_mode: String,
    pub bp_table: Option<HashMap<String, HashMap<String, f64>>>,
    pub a_kappa: f64,
    pub b_kappa: f64,
}

#[derive(Clone)]
struct LocusData {
    name: String,
    alleles: Vec<String>,
    y: Vec<f64>,
    fvec: Vec<f64>,
    s_matrix: Vec<Vec<f64>>,
    lengths: Vec<f64>,
    length_z: Vec<f64>,
    length_scale: Vec<f64>,
    scale_prior_center: f64,
}

#[derive(Clone)]
struct LocusStateData {
    mu: Vec<f64>,
    weighted_dropout: Vec<f64>,
    contributor_genotype_scaled: Vec<Vec<f64>>,
    genotype_scaled: Vec<f64>,
    stutter_scaled: Vec<f64>,
}

#[derive(Clone)]
struct AlleleSupportRow {
    allele: String,
    expected_copy_number: f64,
    marginal_support: f64,
    expected_coverage: f64,
}

fn normalize(v: &[f64]) -> Vec<f64> {
    let sum: f64 = v.iter().sum();
    if sum > 0.0 {
        v.iter().map(|value| value / sum).collect()
    } else if v.is_empty() {
        Vec::new()
    } else {
        vec![1.0 / (v.len() as f64); v.len()]
    }
}

fn clamp_probability(value: f64, eps: f64) -> f64 {
    value.max(eps).min(1.0 - eps)
}

fn expit(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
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

fn prior_any_contributor_match(
    allele_freqs: &AlleleFreqs,
    locus: &str,
    genotype: &Genotype,
    theta: f64,
    k: usize,
) -> (f64, f64) {
    let freqs = allele_freqs.get(locus).cloned().unwrap_or_default();
    let prior_single = clamp_probability(hw_prior_native(&genotype.0, &genotype.1, &freqs, theta), 1e-12);
    let prior_any = 1.0 - (1.0 - prior_single).powi(k.max(1) as i32);
    (prior_single, clamp_probability(prior_any, 1e-12))
}

fn gamma_loglik(y: &[f64], mu: &[f64], kappa: f64) -> f64 {
    y.iter()
        .zip(mu.iter())
        .map(|(yy, mm)| {
            let mu_clamped = mm.max(1e-9);
            kappa * kappa.ln()
                - kappa * mu_clamped.ln()
                + (kappa - 1.0) * (yy + 1e-12).ln()
                - (kappa * yy / mu_clamped)
                - ln_gamma(kappa)
        })
        .sum()
}

fn scale_log_prior(x: f64, center: f64, sigma: f64) -> f64 {
    let x_clamped = x.max(1e-9);
    let center_clamped = center.max(1e-9);
    let z = (x_clamped.ln() - center_clamped.ln()) / sigma.max(1e-9);
    -x_clamped.ln() - 0.5 * z * z
}

fn gamma_log_prior(x: f64, a: f64, b: f64) -> f64 {
    (a - 1.0) * (x + 1e-12).ln() - (x / (b + 1e-12))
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

fn genotype_copy_number(alleles: &[String], genotype: &Genotype) -> Vec<f64> {
    let mut out = vec![0.0; alleles.len()];
    if let Some(index) = alleles.iter().position(|allele| allele == &genotype.0) {
        out[index] += 1.0;
    }
    if let Some(index) = alleles.iter().position(|allele| allele == &genotype.1) {
        out[index] += 1.0;
    }
    out
}

fn mat_vec_mul(matrix: &[Vec<f64>], vector: &[f64]) -> Vec<f64> {
    matrix
        .iter()
        .map(|row| row.iter().zip(vector.iter()).map(|(a, b)| *a * *b).sum())
        .collect()
}

fn sample_gamma(shape: f64, scale: f64, rng: &mut StdRng) -> PyResult<f64> {
    let dist = GammaDist::new(shape.max(1e-6), scale.max(1e-6))
        .map_err(|err| pyo3::exceptions::PyValueError::new_err(err.to_string()))?;
    Ok(dist.sample(rng))
}

fn sample_beta(a: f64, b: f64, rng: &mut StdRng) -> PyResult<f64> {
    let dist = BetaDist::new(a.max(1e-6), b.max(1e-6))
        .map_err(|err| pyo3::exceptions::PyValueError::new_err(err.to_string()))?;
    Ok(dist.sample(rng))
}

fn sample_normal(std_dev: f64, rng: &mut StdRng) -> PyResult<f64> {
    let dist = NormalDist::new(0.0, std_dev.max(1e-9))
        .map_err(|err| pyo3::exceptions::PyValueError::new_err(err.to_string()))?;
    Ok(dist.sample(rng))
}

fn sample_dirichlet(alpha: &[f64], rng: &mut StdRng) -> PyResult<Vec<f64>> {
    let mut draws = Vec::with_capacity(alpha.len());
    for value in alpha {
        draws.push(sample_gamma((*value).max(1e-6), 1.0, rng)?);
    }
    Ok(normalize(&draws))
}

fn sample_categorical(weights: &[f64], rng: &mut StdRng) -> usize {
    let normalized = normalize(weights);
    let target = rng.gen::<f64>();
    let mut cumulative = 0.0;
    for (index, weight) in normalized.iter().enumerate() {
        cumulative += *weight;
        if target <= cumulative {
            return index;
        }
    }
    normalized.len().saturating_sub(1)
}

fn sample_uniform_allele(alleles: &[String], rng: &mut StdRng) -> String {
    if alleles.is_empty() {
        return String::new();
    }
    let idx = rng.gen_range(0..alleles.len());
    alleles[idx].clone()
}

fn sort_genotype(a1: String, a2: String) -> Genotype {
    if a1 <= a2 {
        (a1, a2)
    } else {
        (a2, a1)
    }
}

fn random_genotype(locus: &LocusData, rng: &mut StdRng) -> Genotype {
    let idx1 = sample_categorical(&locus.fvec, rng);
    let idx2 = sample_categorical(&locus.fvec, rng);
    sort_genotype(locus.alleles[idx1].clone(), locus.alleles[idx2].clone())
}

fn genotype_key(genotype: &Genotype) -> String {
    format!("{}\t{}", genotype.0, genotype.1)
}

fn decode_genotype_key(key: &str) -> Genotype {
    let mut parts = key.splitn(2, '\t');
    let a1 = parts.next().unwrap_or("?").to_string();
    let a2 = parts.next().unwrap_or("?").to_string();
    (a1, a2)
}

fn mean(values: &[f64]) -> Option<f64> {
    if values.is_empty() {
        None
    } else {
        Some(values.iter().sum::<f64>() / (values.len() as f64))
    }
}

fn quantile(values: &[f64], q: f64) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(|left, right| left.partial_cmp(right).unwrap_or(Ordering::Equal));
    let position = q.clamp(0.0, 1.0) * ((sorted.len() - 1) as f64);
    let lower = position.floor() as usize;
    let upper = position.ceil() as usize;
    if lower == upper {
        return sorted.get(lower).copied();
    }
    let weight = position - (lower as f64);
    Some(sorted[lower] * (1.0 - weight) + sorted[upper] * weight)
}

fn ci_value(values: &[f64]) -> Value {
    json!({
        "q05": quantile(values, 0.05),
        "q50": quantile(values, 0.50),
        "q95": quantile(values, 0.95),
    })
}

fn vector_mean(vectors: &[Vec<f64>], index: usize) -> f64 {
    if vectors.is_empty() {
        0.0
    } else {
        vectors.iter().map(|row| row[index]).sum::<f64>() / (vectors.len() as f64)
    }
}

fn std_dev(values: &[f64]) -> f64 {
    if values.len() <= 1 {
        return 0.0;
    }
    let m = mean(values).unwrap_or(0.0);
    let variance = values
        .iter()
        .map(|value| {
            let delta = value - m;
            delta * delta
        })
        .sum::<f64>()
        / (values.len() as f64);
    variance.sqrt()
}

fn correlation(x: &[f64], y: &[f64]) -> Option<f64> {
    if x.len() != y.len() || x.len() <= 1 {
        return None;
    }
    let mx = mean(x)?;
    let my = mean(y)?;
    let sx = std_dev(x);
    let sy = std_dev(y);
    if sx <= 0.0 || sy <= 0.0 {
        return None;
    }
    let cov = x
        .iter()
        .zip(y.iter())
        .map(|(xx, yy)| (xx - mx) * (yy - my))
        .sum::<f64>()
        / (x.len() as f64);
    Some(cov / (sx * sy))
}

fn validate_config(cfg: &PgConfigPayload) -> PyResult<()> {
    if cfg.k < 1 {
        return Err(pyo3::exceptions::PyValueError::new_err("K must be >= 1"));
    }
    if cfg.iters < 1 {
        return Err(pyo3::exceptions::PyValueError::new_err("iters must be >= 1"));
    }
    if cfg.thin < 1 {
        return Err(pyo3::exceptions::PyValueError::new_err("thin must be >= 1"));
    }
    Ok(())
}

fn locus_state(
    locus: &LocusData,
    k: usize,
    weights: &[f64],
    genotypes: &[Genotype],
    scale: f64,
    baseline_dropout: f64,
    dropin_rate: f64,
    rho: f64,
    delta: f64,
    beta_cov: f64,
    beta_len: f64,
) -> LocusStateData {
    let n = locus.alleles.len();
    let mut genotype_component = vec![0.0; n];
    let mut dropout_probs = vec![vec![0.0; n]; k];
    let mut contributor_copy = vec![vec![0.0; n]; k];
    let mut contributor_genotype_scaled = vec![vec![0.0; n]; k];
    let degradation: Vec<f64> = locus
        .length_scale
        .iter()
        .map(|value| (-delta * value).exp())
        .collect();

    let base_dropout = clamp_probability(baseline_dropout, 1e-12);
    let base_logit = (base_dropout / (1.0 - base_dropout)).ln();

    for contributor_index in 0..k {
        let copy_vec = genotype_copy_number(&locus.alleles, &genotypes[contributor_index]);
        let copy_total: f64 = copy_vec.iter().sum();
        if copy_total <= 0.0 {
            continue;
        }

        let weight = weights[contributor_index].max(1e-9);
        for allele_index in 0..n {
            let frac = copy_vec[allele_index] / copy_total;
            let signal_proxy = scale * weight * frac * degradation[allele_index];
            let logit_dropout = base_logit
                + beta_len * locus.length_z[allele_index]
                - beta_cov * (1.0 + signal_proxy).ln();
            let p_dropout = if copy_vec[allele_index] > 0.0 {
                expit(logit_dropout)
            } else {
                0.0
            };
            let retained_frac = (1.0 - p_dropout) * frac;

            dropout_probs[contributor_index][allele_index] = p_dropout;
            contributor_copy[contributor_index][allele_index] = copy_vec[allele_index];
            contributor_genotype_scaled[contributor_index][allele_index] =
                scale * weight * retained_frac * degradation[allele_index];
            genotype_component[allele_index] += weights[contributor_index] * retained_frac;
        }
    }

    let has_stutter = locus.s_matrix.iter().flatten().any(|value| *value != 0.0) && rho > 0.0;
    let stutter_component = if has_stutter {
        mat_vec_mul(&locus.s_matrix, &genotype_component)
            .into_iter()
            .map(|value| rho * value)
            .collect::<Vec<f64>>()
    } else {
        vec![0.0; n]
    };
    let dropin_component: Vec<f64> = locus.fvec.iter().map(|value| dropin_rate * value).collect();

    let mut genotype_scaled = vec![0.0; n];
    for row in &contributor_genotype_scaled {
        for (allele_index, value) in row.iter().enumerate() {
            genotype_scaled[allele_index] += *value;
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
    for allele_index in 0..n {
        let mut copy_mass = 0.0;
        let mut dropout_mass = 0.0;
        for contributor_index in 0..k {
            copy_mass += contributor_copy[contributor_index][allele_index];
            dropout_mass +=
                dropout_probs[contributor_index][allele_index] * contributor_copy[contributor_index][allele_index];
        }
        weighted_dropout[allele_index] = if copy_mass > 0.0 {
            dropout_mass / copy_mass
        } else {
            0.0
        };
    }

    LocusStateData {
        mu,
        weighted_dropout,
        contributor_genotype_scaled,
        genotype_scaled,
        stutter_scaled,
    }
}

fn joint_loglik(
    loci: &[LocusData],
    k: usize,
    weights: &[f64],
    genotypes: &[Vec<Genotype>],
    scales: &[f64],
    dropout: &[f64],
    dropin: &[f64],
    rho: &[f64],
    delta: &[f64],
    beta_cov: f64,
    beta_len: f64,
    kappa: f64,
) -> f64 {
    loci.iter()
        .enumerate()
        .map(|(locus_index, locus)| {
            let state = locus_state(
                locus,
                k,
                weights,
                &genotypes[locus_index],
                scales[locus_index],
                dropout[locus_index],
                dropin[locus_index],
                rho[locus_index],
                delta[locus_index],
                beta_cov,
                beta_len,
            );
            gamma_loglik(&locus.y, &state.mu, kappa)
        })
        .sum()
}

fn json_object(map: Map<String, Value>) -> Value {
    Value::Object(map)
}

#[pyfunction]
pub fn run_pg_fit_json(payload_json: String) -> PyResult<String> {
    let request: PgRequest = serde_json::from_str(&payload_json)
        .map_err(|err| pyo3::exceptions::PyValueError::new_err(err.to_string()))?;
    validate_config(&request.cfg)?;

    let cfg = request.cfg.clone();
    let suspect_long = request.suspect_long.clone().unwrap_or_default();

    let mut locus_names: Vec<String> = request.locus_obs.keys().cloned().collect();
    locus_names.sort();

    let mut loci = Vec::with_capacity(locus_names.len());
    for locus_name in &locus_names {
        let obs = request
            .locus_obs
            .get(locus_name)
            .ok_or_else(|| pyo3::exceptions::PyValueError::new_err("Missing locus observation"))?;
        if obs.alleles.is_empty() {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "Locus {locus_name} has no alleles"
            )));
        }
        if obs.y.len() != obs.alleles.len()
            || obs.fvec.len() != obs.alleles.len()
            || obs.s.len() != obs.alleles.len()
            || obs.s.iter().any(|row| row.len() != obs.alleles.len())
        {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "Locus {locus_name} has inconsistent observation shapes"
            )));
        }

        let lengths: Vec<f64> = obs
            .alleles
            .iter()
            .map(|allele| compute_bp_length_native(allele, locus_name, &cfg.frag_mode, cfg.bp_table.as_ref()))
            .collect();
        let mean_length = mean(&lengths).unwrap_or(0.0);
        let std_length = std_dev(&lengths);
        let length_z = if lengths.len() > 1 && std_length > 0.0 {
            lengths
                .iter()
                .map(|value| (value - mean_length) / std_length)
                .collect()
        } else {
            vec![0.0; lengths.len()]
        };
        let length_scale = lengths
            .iter()
            .map(|value| (value / 100.0).max(0.25))
            .collect::<Vec<f64>>();
        let y_sum: f64 = obs.y.iter().sum();
        let y_max: f64 = obs.y.iter().copied().fold(0.0, f64::max);
        let scale_prior_center = y_sum.max(y_max).max(1.0);

        loci.push(LocusData {
            name: locus_name.clone(),
            alleles: obs.alleles.clone(),
            y: obs.y.clone(),
            fvec: normalize(&obs.fvec),
            s_matrix: obs.s.clone(),
            lengths,
            length_z,
            length_scale,
            scale_prior_center,
        });
    }

    let mut rng = StdRng::seed_from_u64(cfg.seed);
    let k = cfg.k;
    let n_loci = loci.len();

    let mut weights = sample_dirichlet(&vec![cfg.alpha_w; k], &mut rng)?;
    let mut genotypes: Vec<Vec<Genotype>> = loci
        .iter()
        .map(|locus| (0..k).map(|_| random_genotype(locus, &mut rng)).collect())
        .collect();
    let mut scales: Vec<f64> = loci
        .iter()
        .map(|locus| {
            let noise = sample_normal(0.35, &mut rng).unwrap_or(0.0);
            (locus.scale_prior_center * noise.exp()).max(1e-3)
        })
        .collect();
    let mut dropout: Vec<f64> = (0..n_loci)
        .map(|_| clamp_probability(sample_beta(cfg.a_drop, cfg.b_drop, &mut rng).unwrap_or(0.01), 1e-6).min(0.95))
        .collect();
    let mut dropin: Vec<f64> = (0..n_loci)
        .map(|_| clamp_probability(sample_beta(cfg.a_dropin, cfg.b_dropin, &mut rng).unwrap_or(0.01), 1e-6).min(0.5))
        .collect();
    let mut rho: Vec<f64> = (0..n_loci)
        .map(|_| sample_beta(cfg.a_rho, cfg.b_rho, &mut rng).unwrap_or(0.05).clamp(0.0, 0.9))
        .collect();
    let mut delta: Vec<f64> = (0..n_loci)
        .map(|_| clamp_probability(sample_beta(cfg.a_delta, cfg.b_delta, &mut rng).unwrap_or(0.01), 1e-6).min(0.2))
        .collect();
    let mut beta_cov = sample_gamma(cfg.a_beta_cov, cfg.b_beta_cov, &mut rng)?.max(1e-3);
    let mut beta_len = sample_gamma(cfg.a_beta_len, cfg.b_beta_len, &mut rng)?.max(1e-3);
    let mut kappa = sample_gamma(cfg.a_kappa, cfg.b_kappa, &mut rng)?.max(1e-3);

    let mut samples_w: Vec<Vec<f64>> = Vec::new();
    let mut samples_s = Vec::new();
    let mut samples_d = Vec::new();
    let mut samples_r_in = Vec::new();
    let mut samples_rho = Vec::new();
    let mut samples_delta = Vec::new();
    let mut samples_kappa = Vec::new();
    let mut samples_beta_cov = Vec::new();
    let mut samples_beta_len = Vec::new();
    let mut samples_loglik = Vec::new();

    let mut post_counts: Vec<HashMap<String, usize>> = vec![HashMap::new(); n_loci];
    let mut post_counts_by_contributor: Vec<Vec<HashMap<String, usize>>> =
        vec![vec![HashMap::new(); k]; n_loci];
    let mut allele_dose_sums: Vec<Vec<HashMap<String, f64>>> = loci
        .iter()
        .map(|locus| {
            (0..k)
                .map(|_| {
                    locus
                        .alleles
                        .iter()
                        .map(|allele| (allele.clone(), 0.0))
                        .collect::<HashMap<String, f64>>()
                })
                .collect()
        })
        .collect();
    let mut contributor_coverage_sums = allele_dose_sums.clone();

    let mut post_inclusion_any_counts = vec![0.0; n_loci];
    let mut post_inclusion_by_contributor_counts = vec![vec![0.0; k]; n_loci];
    let mut mu_sum_by_locus: Vec<Vec<f64>> = loci.iter().map(|locus| vec![0.0; locus.alleles.len()]).collect();
    let mut dropout_sum_by_locus = mu_sum_by_locus.clone();
    let mut stutter_sum_by_locus = mu_sum_by_locus.clone();
    let mut genotype_sum_by_locus = mu_sum_by_locus.clone();
    let mut retained_draws = 0_usize;

    for iteration in 0..cfg.iters {
        for locus_index in 0..n_loci {
            let locus = &loci[locus_index];
            let mut base_lp = gamma_loglik(
                &locus.y,
                &locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                )
                .mu,
                kappa,
            );

            for contributor_index in 0..k {
                let current = genotypes[locus_index][contributor_index].clone();
                let proposal = if rng.gen::<f64>() < 0.6 {
                    let pick = if rng.gen::<f64>() < 0.5 { 0 } else { 1 };
                    let replacement = sample_uniform_allele(&locus.alleles, &mut rng);
                    if pick == 0 {
                        sort_genotype(replacement, current.1.clone())
                    } else {
                        sort_genotype(current.0.clone(), replacement)
                    }
                } else {
                    random_genotype(locus, &mut rng)
                };

                genotypes[locus_index][contributor_index] = proposal.clone();
                let proposal_lp = gamma_loglik(
                    &locus.y,
                    &locus_state(
                        locus,
                        k,
                        &weights,
                        &genotypes[locus_index],
                        scales[locus_index],
                        dropout[locus_index],
                        dropin[locus_index],
                        rho[locus_index],
                        delta[locus_index],
                        beta_cov,
                        beta_len,
                    )
                    .mu,
                    kappa,
                );

                let locus_freqs = request
                    .allele_freqs
                    .get(&locus.name)
                    .cloned()
                    .unwrap_or_default();
                let lp_current = hw_prior_native(&current.0, &current.1, &locus_freqs, cfg.theta).ln();
                let lp_proposal = hw_prior_native(&proposal.0, &proposal.1, &locus_freqs, cfg.theta).ln();
                let acceptance = (proposal_lp + lp_proposal) - (base_lp + lp_current);

                if rng.gen::<f64>().ln() < acceptance {
                    base_lp = proposal_lp;
                } else {
                    genotypes[locus_index][contributor_index] = current;
                }
            }
        }

        let mut alpha = vec![cfg.alpha_w; k];
        for contributor_index in 0..k {
            let mut sh = 0.0;
            for locus_index in 0..n_loci {
                let locus = &loci[locus_index];
                let copy_vec = genotype_copy_number(&locus.alleles, &genotypes[locus_index][contributor_index])
                    .iter()
                    .map(|value| value / 2.0)
                    .collect::<Vec<f64>>();
                let contrib_sum: f64 = copy_vec
                    .iter()
                    .map(|value| (1.0 - dropout[locus_index]) * value)
                    .sum();
                sh += contrib_sum * (1.0_f64.max(locus.y.iter().sum::<f64>() / (locus.alleles.len() as f64).max(1.0)));
            }
            alpha[contributor_index] += (sh * 0.01).max(1e-3);
        }
        weights = sample_dirichlet(&alpha, &mut rng)?;

        for locus_index in 0..n_loci {
            let locus = &loci[locus_index];

            let current_mu = locus_state(
                locus,
                k,
                &weights,
                &genotypes[locus_index],
                scales[locus_index],
                dropout[locus_index],
                dropin[locus_index],
                rho[locus_index],
                delta[locus_index],
                beta_cov,
                beta_len,
            )
            .mu;
            let current_ll = gamma_loglik(&locus.y, &current_mu, kappa);

            let scale_old = scales[locus_index];
            let scale_prop = (scale_old * sample_normal(0.1, &mut rng)?.exp()).abs();
            scales[locus_index] = scale_prop;
            let scale_mu = locus_state(
                locus,
                k,
                &weights,
                &genotypes[locus_index],
                scales[locus_index],
                dropout[locus_index],
                dropin[locus_index],
                rho[locus_index],
                delta[locus_index],
                beta_cov,
                beta_len,
            )
            .mu;
            let ll_prop = gamma_loglik(&locus.y, &scale_mu, kappa);
            let lp_prop = scale_log_prior(scale_prop, locus.scale_prior_center, 1.0);
            let lp_curr = scale_log_prior(scale_old, locus.scale_prior_center, 1.0);
            if rng.gen::<f64>().ln() >= (ll_prop + lp_prop) - (current_ll + lp_curr) {
                scales[locus_index] = scale_old;
            }

            let d_old = dropout[locus_index];
            let d_logit = (d_old / (1.0 - d_old)).ln();
            let d_prop = expit(d_logit + sample_normal(0.35, &mut rng)?).clamp(1e-6, 0.95);
            dropout[locus_index] = d_prop;
            let ll_prop = gamma_loglik(
                &locus.y,
                &locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                )
                .mu,
                kappa,
            );
            dropout[locus_index] = d_old;
            let ll_curr = gamma_loglik(
                &locus.y,
                &locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                )
                .mu,
                kappa,
            );
            let lp_prop = ((cfg.a_drop - 1.0) * d_prop.max(1e-9).ln())
                + ((cfg.b_drop - 1.0) * (1.0 - d_prop).max(1e-9).ln());
            let lp_curr = ((cfg.a_drop - 1.0) * d_old.max(1e-9).ln())
                + ((cfg.b_drop - 1.0) * (1.0 - d_old).max(1e-9).ln());
            if rng.gen::<f64>().ln() < (ll_prop + lp_prop) - (ll_curr + lp_curr) {
                dropout[locus_index] = d_prop;
            }

            let rin_old = dropin[locus_index];
            let rin_logit = (rin_old / (1.0 - rin_old)).ln();
            let rin_prop = expit(rin_logit + sample_normal(0.35, &mut rng)?).clamp(1e-6, 0.5);
            dropin[locus_index] = rin_prop;
            let ll_prop = gamma_loglik(
                &locus.y,
                &locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                )
                .mu,
                kappa,
            );
            dropin[locus_index] = rin_old;
            let ll_curr = gamma_loglik(
                &locus.y,
                &locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                )
                .mu,
                kappa,
            );
            let lp_prop = ((cfg.a_dropin - 1.0) * rin_prop.max(1e-9).ln())
                + ((cfg.b_dropin - 1.0) * (1.0 - rin_prop).max(1e-9).ln());
            let lp_curr = ((cfg.a_dropin - 1.0) * rin_old.max(1e-9).ln())
                + ((cfg.b_dropin - 1.0) * (1.0 - rin_old).max(1e-9).ln());
            if rng.gen::<f64>().ln() < (ll_prop + lp_prop) - (ll_curr + lp_curr) {
                dropin[locus_index] = rin_prop;
            }

            let rho_old = rho[locus_index];
            let rho_logit = (rho_old.clamp(1e-9, 1.0 - 1e-9) / (1.0 - rho_old.clamp(1e-9, 1.0 - 1e-9))).ln();
            let rho_prop = expit(rho_logit + sample_normal(0.35, &mut rng)?).clamp(0.0, 0.9);
            rho[locus_index] = rho_prop;
            let ll_prop = gamma_loglik(
                &locus.y,
                &locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                )
                .mu,
                kappa,
            );
            rho[locus_index] = rho_old;
            let ll_curr = gamma_loglik(
                &locus.y,
                &locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                )
                .mu,
                kappa,
            );
            let lp_prop = ((cfg.a_rho - 1.0) * rho_prop.max(1e-9).ln())
                + ((cfg.b_rho - 1.0) * (1.0 - rho_prop).max(1e-9).ln());
            let lp_curr = ((cfg.a_rho - 1.0) * rho_old.max(1e-9).ln())
                + ((cfg.b_rho - 1.0) * (1.0 - rho_old).max(1e-9).ln());
            if rng.gen::<f64>().ln() < (ll_prop + lp_prop) - (ll_curr + lp_curr) {
                rho[locus_index] = rho_prop;
            }

            let delta_old = delta[locus_index];
            let delta_logit = (delta_old / (1.0 - delta_old)).ln();
            let delta_prop = expit(delta_logit + sample_normal(0.25, &mut rng)?).clamp(1e-6, 0.8);
            delta[locus_index] = delta_prop;
            let ll_prop = gamma_loglik(
                &locus.y,
                &locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                )
                .mu,
                kappa,
            );
            delta[locus_index] = delta_old;
            let ll_curr = gamma_loglik(
                &locus.y,
                &locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                )
                .mu,
                kappa,
            );
            let lp_prop = ((cfg.a_delta - 1.0) * delta_prop.max(1e-9).ln())
                + ((cfg.b_delta - 1.0) * (1.0 - delta_prop).max(1e-9).ln());
            let lp_curr = ((cfg.a_delta - 1.0) * delta_old.max(1e-9).ln())
                + ((cfg.b_delta - 1.0) * (1.0 - delta_old).max(1e-9).ln());
            if rng.gen::<f64>().ln() < (ll_prop + lp_prop) - (ll_curr + lp_curr) {
                delta[locus_index] = delta_prop;
            }
        }

        let mut current_joint_ll = joint_loglik(
            &loci,
            k,
            &weights,
            &genotypes,
            &scales,
            &dropout,
            &dropin,
            &rho,
            &delta,
            beta_cov,
            beta_len,
            kappa,
        );

        let beta_cov_old = beta_cov;
        let beta_cov_prop = (beta_cov_old * sample_normal(0.08, &mut rng)?.exp()).max(1e-6);
        beta_cov = beta_cov_prop;
        let ll_prop = joint_loglik(
            &loci,
            k,
            &weights,
            &genotypes,
            &scales,
            &dropout,
            &dropin,
            &rho,
            &delta,
            beta_cov,
            beta_len,
            kappa,
        );
        let lp_prop = gamma_log_prior(beta_cov_prop, cfg.a_beta_cov, cfg.b_beta_cov);
        let lp_curr = gamma_log_prior(beta_cov_old, cfg.a_beta_cov, cfg.b_beta_cov);
        if rng.gen::<f64>().ln() < (ll_prop + lp_prop) - (current_joint_ll + lp_curr) {
            current_joint_ll = ll_prop;
        } else {
            beta_cov = beta_cov_old;
        }

        let beta_len_old = beta_len;
        let beta_len_prop = (beta_len_old * sample_normal(0.08, &mut rng)?.exp()).max(1e-6);
        beta_len = beta_len_prop;
        let ll_prop = joint_loglik(
            &loci,
            k,
            &weights,
            &genotypes,
            &scales,
            &dropout,
            &dropin,
            &rho,
            &delta,
            beta_cov,
            beta_len,
            kappa,
        );
        let lp_prop = gamma_log_prior(beta_len_prop, cfg.a_beta_len, cfg.b_beta_len);
        let lp_curr = gamma_log_prior(beta_len_old, cfg.a_beta_len, cfg.b_beta_len);
        if rng.gen::<f64>().ln() < (ll_prop + lp_prop) - (current_joint_ll + lp_curr) {
            current_joint_ll = ll_prop;
        } else {
            beta_len = beta_len_old;
        }

        let kappa_old = kappa;
        let kappa_prop = (kappa_old * sample_normal(0.06, &mut rng)?.exp()).max(1e-6);
        kappa = kappa_prop;
        let ll_prop = joint_loglik(
            &loci,
            k,
            &weights,
            &genotypes,
            &scales,
            &dropout,
            &dropin,
            &rho,
            &delta,
            beta_cov,
            beta_len,
            kappa,
        );
        let lp_prop = gamma_log_prior(kappa_prop, cfg.a_kappa, cfg.b_kappa);
        let lp_curr = gamma_log_prior(kappa_old, cfg.a_kappa, cfg.b_kappa);
        if rng.gen::<f64>().ln() < (ll_prop + lp_prop) - (current_joint_ll + lp_curr) {
            current_joint_ll = ll_prop;
        } else {
            kappa = kappa_old;
        }

        if iteration >= cfg.burn && ((iteration - cfg.burn) % cfg.thin == 0) {
            retained_draws += 1;

            let mut sample_order: Vec<usize> = (0..k).collect();
            sample_order.sort_by(|left, right| {
                weights[*right]
                    .partial_cmp(&weights[*left])
                    .unwrap_or(Ordering::Equal)
            });
            let ordered_weights = sample_order.iter().map(|index| weights[*index]).collect::<Vec<f64>>();
            samples_w.push(ordered_weights);
            samples_s.push(mean(&scales).unwrap_or(0.0));
            samples_d.push(mean(&dropout).unwrap_or(0.0));
            samples_r_in.push(mean(&dropin).unwrap_or(0.0));
            samples_rho.push(mean(&rho).unwrap_or(0.0));
            samples_delta.push(mean(&delta).unwrap_or(0.0));
            samples_kappa.push(kappa);
            samples_beta_cov.push(beta_cov);
            samples_beta_len.push(beta_len);
            samples_loglik.push(current_joint_ll);

            for locus_index in 0..n_loci {
                let locus = &loci[locus_index];
                let state = locus_state(
                    locus,
                    k,
                    &weights,
                    &genotypes[locus_index],
                    scales[locus_index],
                    dropout[locus_index],
                    dropin[locus_index],
                    rho[locus_index],
                    delta[locus_index],
                    beta_cov,
                    beta_len,
                );
                for allele_index in 0..locus.alleles.len() {
                    mu_sum_by_locus[locus_index][allele_index] += state.mu[allele_index];
                    dropout_sum_by_locus[locus_index][allele_index] += state.weighted_dropout[allele_index];
                    stutter_sum_by_locus[locus_index][allele_index] += state.stutter_scaled[allele_index];
                    genotype_sum_by_locus[locus_index][allele_index] += state.genotype_scaled[allele_index];
                }

                for genotype in &genotypes[locus_index] {
                    let key = genotype_key(genotype);
                    *post_counts[locus_index].entry(key).or_insert(0) += 1;
                }

                for (out_index, source_index) in sample_order.iter().enumerate() {
                    let key = genotype_key(&genotypes[locus_index][*source_index]);
                    *post_counts_by_contributor[locus_index][out_index]
                        .entry(key.clone())
                        .or_insert(0) += 1;
                    let copy_vec = genotype_copy_number(&locus.alleles, &decode_genotype_key(&key));
                    for (allele_index, allele) in locus.alleles.iter().enumerate() {
                        *allele_dose_sums[locus_index][out_index]
                            .entry(allele.clone())
                            .or_insert(0.0) += copy_vec[allele_index];
                        *contributor_coverage_sums[locus_index][out_index]
                            .entry(allele.clone())
                            .or_insert(0.0) += state.contributor_genotype_scaled[*source_index][allele_index];
                    }
                }

                if let Some(suspect_genotype) = suspect_long.get(&locus.name) {
                    let ordered_genotypes = sample_order
                        .iter()
                        .map(|source_index| genotypes[locus_index][*source_index].clone())
                        .collect::<Vec<Genotype>>();
                    let matches = ordered_genotypes
                        .iter()
                        .map(|genotype| genotype == suspect_genotype)
                        .collect::<Vec<bool>>();
                    if matches.iter().any(|matched| *matched) {
                        post_inclusion_any_counts[locus_index] += 1.0;
                    }
                    for (contributor_index, matched) in matches.iter().enumerate() {
                        if *matched {
                            post_inclusion_by_contributor_counts[locus_index][contributor_index] += 1.0;
                        }
                    }
                }
            }
        }
    }

    let w_matrix = if samples_w.is_empty() {
        vec![weights.clone()]
    } else {
        samples_w.clone()
    };
    let weights_mean = (0..k).map(|index| vector_mean(&w_matrix, index)).collect::<Vec<f64>>();
    let weights_ci = (0..k)
        .map(|index| {
            let column = w_matrix.iter().map(|row| row[index]).collect::<Vec<f64>>();
            json!({
                "mean": mean(&column),
                "q05": quantile(&column, 0.05),
                "q50": quantile(&column, 0.50),
                "q95": quantile(&column, 0.95),
            })
        })
        .collect::<Vec<Value>>();

    let mut posterior_genotypes = Map::new();
    let mut contributor_genotypes = Map::new();
    let mut posterior_inclusion = Map::new();
    let mut posterior_inclusion_by_contributor = Map::new();
    let mut pg_lr_loci = Map::new();
    let mut coverage_fit = Vec::new();
    let mut locus_fit_summary = Vec::new();
    let mut total_log_lr = 0.0;
    let mut pg_lr_loci_used = 0_usize;
    let mean_kappa = mean(&samples_kappa).unwrap_or(kappa);

    for locus_index in 0..n_loci {
        let locus = &loci[locus_index];
        let best_post_genotype = post_counts[locus_index]
            .iter()
            .max_by(|left, right| left.1.cmp(right.1).then_with(|| left.0.cmp(right.0)))
            .map(|(key, _)| decode_genotype_key(key))
            .unwrap_or_else(|| ("?".to_string(), "?".to_string()));
        posterior_genotypes.insert(
            locus.name.clone(),
            json!([best_post_genotype.0, best_post_genotype.1]),
        );

        let mut contributor_rows = Vec::new();
        for out_index in 0..k {
            let counts = &post_counts_by_contributor[locus_index][out_index];
            let total = counts.values().sum::<usize>().max(1);
            let mut allele_stats = locus
                .alleles
                .iter()
                .map(|allele| {
                    let dose = allele_dose_sums[locus_index][out_index].get(allele).copied().unwrap_or(0.0);
                    let expected_copy_number = if retained_draws > 0 {
                        dose / (retained_draws as f64)
                    } else {
                        0.0
                    };
                    AlleleSupportRow {
                        allele: allele.clone(),
                        expected_copy_number,
                        marginal_support: expected_copy_number / 2.0,
                        expected_coverage: if retained_draws > 0 {
                            contributor_coverage_sums[locus_index][out_index]
                                .get(allele)
                                .copied()
                                .unwrap_or(0.0)
                                / (retained_draws as f64)
                        } else {
                            0.0
                        },
                    }
                })
                .collect::<Vec<AlleleSupportRow>>();
            allele_stats.sort_by(|left, right| {
                right
                    .expected_coverage
                    .partial_cmp(&left.expected_coverage)
                    .unwrap_or(Ordering::Equal)
                    .then_with(|| {
                        right
                            .expected_copy_number
                            .partial_cmp(&left.expected_copy_number)
                            .unwrap_or(Ordering::Equal)
                    })
                    .then_with(|| left.allele.cmp(&right.allele))
            });

            if counts.is_empty() {
                contributor_rows.push(json!({
                    "contributor": format!("C{}", out_index + 1),
                    "source_index": out_index + 1,
                    "allele1": "?",
                    "allele2": "?",
                    "posterior_prob": 0.0,
                    "max_state_posterior": 0.0,
                    "consensus_method": "marginal_expected_dosage",
                    "allele1_support": Value::Null,
                    "allele2_support": Value::Null,
                    "allele1_expected_coverage": Value::Null,
                    "allele2_expected_coverage": Value::Null,
                    "allele_support": allele_stats.iter().take(4).map(|row| json!({
                        "allele": row.allele.clone(),
                        "expected_copy_number": row.expected_copy_number,
                        "marginal_support": row.marginal_support,
                        "expected_coverage": row.expected_coverage,
                    })).collect::<Vec<Value>>(),
                    "top_genotypes": Vec::<Value>::new(),
                }));
                continue;
            }

            let mut ranked_counts = counts.iter().collect::<Vec<_>>();
            ranked_counts.sort_by(|left, right| right.1.cmp(left.1).then_with(|| left.0.cmp(right.0)));
            let (best_key, best_count) = ranked_counts[0];
            let best_genotype = decode_genotype_key(best_key);
            let top_genotypes = ranked_counts.iter().take(3).map(|(key, count)| {
                let genotype = decode_genotype_key(key);
                json!({
                    "allele1": genotype.0,
                    "allele2": genotype.1,
                    "posterior_prob": (**count as f64) / (total as f64),
                })
            }).collect::<Vec<Value>>();

            let (consensus_genotype, consensus_prob) = if allele_stats.is_empty() {
                (best_genotype.clone(), (*best_count as f64) / (total as f64))
            } else {
                let top_alleles = allele_stats.iter().take(2).collect::<Vec<_>>();
                let genotype = if top_alleles.len() == 1 {
                    sort_genotype(top_alleles[0].allele.clone(), top_alleles[0].allele.clone())
                } else if top_alleles[0].expected_copy_number >= 1.45 && top_alleles[1].expected_copy_number < 0.55 {
                    sort_genotype(top_alleles[0].allele.clone(), top_alleles[0].allele.clone())
                } else {
                    sort_genotype(top_alleles[0].allele.clone(), top_alleles[1].allele.clone())
                };
                let probability = counts.get(&genotype_key(&genotype)).copied().unwrap_or(0) as f64 / (total as f64);
                (genotype, probability)
            };

            let allele1_support = allele_stats
                .iter()
                .find(|row| row.allele == consensus_genotype.0.as_str())
                .map(|row| row.marginal_support);
            let allele2_support = allele_stats
                .iter()
                .find(|row| row.allele == consensus_genotype.1.as_str())
                .map(|row| row.marginal_support);
            let allele1_expected_coverage = allele_stats
                .iter()
                .find(|row| row.allele == consensus_genotype.0.as_str())
                .map(|row| row.expected_coverage);
            let allele2_expected_coverage = allele_stats
                .iter()
                .find(|row| row.allele == consensus_genotype.1.as_str())
                .map(|row| row.expected_coverage);

            contributor_rows.push(json!({
                "contributor": format!("C{}", out_index + 1),
                "source_index": out_index + 1,
                "allele1": consensus_genotype.0,
                "allele2": consensus_genotype.1,
                "posterior_prob": consensus_prob,
                "max_state_posterior": (*best_count as f64) / (total as f64),
                "consensus_method": "marginal_expected_dosage",
                "allele1_support": allele1_support,
                "allele2_support": allele2_support,
                "allele1_expected_coverage": allele1_expected_coverage,
                "allele2_expected_coverage": allele2_expected_coverage,
                "allele_support": allele_stats.iter().take(4).map(|row| json!({
                    "allele": row.allele.clone(),
                    "expected_copy_number": row.expected_copy_number,
                    "marginal_support": row.marginal_support,
                    "expected_coverage": row.expected_coverage,
                })).collect::<Vec<Value>>(),
                "top_genotypes": top_genotypes,
            }));
        }
        contributor_genotypes.insert(locus.name.clone(), Value::Array(contributor_rows));

        if retained_draws > 0 {
            if suspect_long.contains_key(&locus.name) {
                posterior_inclusion.insert(
                    locus.name.clone(),
                    Value::from(post_inclusion_any_counts[locus_index] / (retained_draws as f64)),
                );
                posterior_inclusion_by_contributor.insert(
                    locus.name.clone(),
                    Value::Array(
                        (0..k)
                            .map(|contributor_index| {
                                json!({
                                    "contributor": format!("C{}", contributor_index + 1),
                                    "posterior_prob": post_inclusion_by_contributor_counts[locus_index][contributor_index] / (retained_draws as f64),
                                })
                            })
                            .collect(),
                    ),
                );
            }
        }

        if retained_draws > 0 {
            if let Some(suspect_genotype) = suspect_long.get(&locus.name) {
                let (prior_single, prior_any) = prior_any_contributor_match(
                    &request.allele_freqs,
                    &locus.name,
                    suspect_genotype,
                    cfg.theta,
                    k,
                );
                let posterior_any = post_inclusion_any_counts[locus_index] / (retained_draws as f64);
                let posterior_any_smoothed = (post_inclusion_any_counts[locus_index] + 0.5) / ((retained_draws as f64) + 1.0);
                let locus_lr = posterior_any_smoothed / prior_any;
                let locus_log_lr = locus_lr.ln();
                total_log_lr += locus_log_lr;
                pg_lr_loci_used += 1;
                pg_lr_loci.insert(
                    locus.name.clone(),
                    json!({
                        "suspect_genotype": [suspect_genotype.0.clone(), suspect_genotype.1.clone()],
                        "posterior_any_contributor": posterior_any,
                        "posterior_any_contributor_smoothed": posterior_any_smoothed,
                        "prior_single_contributor": prior_single,
                        "prior_any_contributor": prior_any,
                        "lr": locus_lr,
                        "log_lr": locus_log_lr,
                        "log10_lr": locus_log_lr / 10.0_f64.ln(),
                        "matched_contributor_posteriors": posterior_inclusion_by_contributor.get(&locus.name).cloned().unwrap_or(Value::Array(vec![])),
                    }),
                );
            }
        }

        let mu_mean = mu_sum_by_locus[locus_index]
            .iter()
            .map(|value| value / (retained_draws.max(1) as f64))
            .collect::<Vec<f64>>();
        let dropout_mean = dropout_sum_by_locus[locus_index]
            .iter()
            .map(|value| value / (retained_draws.max(1) as f64))
            .collect::<Vec<f64>>();
        let stutter_mean = stutter_sum_by_locus[locus_index]
            .iter()
            .map(|value| value / (retained_draws.max(1) as f64))
            .collect::<Vec<f64>>();
        let genotype_mean = genotype_sum_by_locus[locus_index]
            .iter()
            .map(|value| value / (retained_draws.max(1) as f64))
            .collect::<Vec<f64>>();
        let mut locus_residuals = Vec::new();

        for allele_index in 0..locus.alleles.len() {
            let observed_cov = locus.y[allele_index];
            let expected_cov = mu_mean[allele_index];
            let residual = observed_cov - expected_cov;
            let pearson_residual = residual
                / (expected_cov + (expected_cov * expected_cov) / mean_kappa.max(1e-6)).max(1e-6).sqrt();
            locus_residuals.push(residual);
            coverage_fit.push(json!({
                "Locus": locus.name.clone(),
                "Allele": locus.alleles[allele_index].clone(),
                "ObservedCoverage": observed_cov,
                "ExpectedCoverage": expected_cov,
                "Residual": residual,
                "PearsonResidual": pearson_residual,
                "DropoutProb": dropout_mean[allele_index],
                "StutterCoverage": stutter_mean[allele_index],
                "GenotypeCoverage": genotype_mean[allele_index],
                "FragmentLength": locus.lengths[allele_index],
            }));
        }

        locus_fit_summary.push(json!({
            "Locus": locus.name.clone(),
            "ObservedTotal": locus.y.iter().sum::<f64>(),
            "ExpectedTotal": mu_mean.iter().sum::<f64>(),
            "RMSE": if locus_residuals.is_empty() { None } else { Some((locus_residuals.iter().map(|value| value * value).sum::<f64>() / (locus_residuals.len() as f64)).sqrt()) },
            "MeanDropoutProb": mean(&dropout_mean),
            "MeanStutterFraction": stutter_mean.iter().sum::<f64>() / mu_mean.iter().sum::<f64>().max(1e-9),
        }));
    }

    let pg_lr = if pg_lr_loci_used > 0 {
        Some((total_log_lr.min(700.0)).exp())
    } else {
        None
    };
    let pg_log10_lr = if pg_lr_loci_used > 0 {
        Some(total_log_lr / 10.0_f64.ln())
    } else {
        None
    };

    let observed_cov_all = coverage_fit
        .iter()
        .filter_map(|row| row.get("ObservedCoverage").and_then(|value| value.as_f64()))
        .collect::<Vec<f64>>();
    let expected_cov_all = coverage_fit
        .iter()
        .filter_map(|row| row.get("ExpectedCoverage").and_then(|value| value.as_f64()))
        .collect::<Vec<f64>>();
    let residual_all = observed_cov_all
        .iter()
        .zip(expected_cov_all.iter())
        .map(|(observed, expected)| observed - expected)
        .collect::<Vec<f64>>();
    let dropout_all = coverage_fit
        .iter()
        .filter_map(|row| row.get("DropoutProb").and_then(|value| value.as_f64()))
        .collect::<Vec<f64>>();
    let coverage_corr = correlation(&observed_cov_all, &expected_cov_all);

    let mut pg_lr_locus_rows = Vec::new();
    let mut sorted_pg_loci = pg_lr_loci.keys().cloned().collect::<Vec<String>>();
    sorted_pg_loci.sort();
    for locus_name in sorted_pg_loci {
        if let Some(Value::Object(row)) = pg_lr_loci.get(&locus_name) {
            let mut merged = row.clone();
            merged.insert("Locus".to_string(), Value::String(locus_name));
            pg_lr_locus_rows.push(Value::Object(merged));
        }
    }

    let suspect_prior_values = pg_lr_loci
        .values()
        .filter_map(|row| row.get("prior_any_contributor").and_then(|value| value.as_f64()))
        .collect::<Vec<f64>>();

    let mut output = Map::new();
    output.insert("K".to_string(), Value::from(k as u64));
    output.insert("weights_mean".to_string(), json!(weights_mean));
    output.insert("weights_ci".to_string(), Value::Array(weights_ci));
    output.insert(
        "major_contributor_index".to_string(),
        if weights_mean.is_empty() { Value::Null } else { Value::from(0) },
    );
    output.insert("posterior_genotypes".to_string(), json_object(posterior_genotypes));
    output.insert("contributor_genotypes".to_string(), json_object(contributor_genotypes));
    output.insert("posterior_inclusion".to_string(), json_object(posterior_inclusion));
    output.insert(
        "posterior_inclusion_by_contributor".to_string(),
        json_object(posterior_inclusion_by_contributor),
    );
    output.insert("pg_lr".to_string(), json!(pg_lr));
    output.insert("pg_log10_lr".to_string(), json!(pg_log10_lr));
    output.insert("pg_lr_loci".to_string(), json_object(pg_lr_loci));
    output.insert(
        "pg_lr_method".to_string(),
        if pg_lr_loci_used > 0 {
            Value::String("posterior_prior_any_contributor_inclusion_ratio".to_string())
        } else {
            Value::Null
        },
    );
    output.insert("pg_lr_loci_used".to_string(), Value::from(pg_lr_loci_used as u64));
    output.insert("pg_lr_locus_rows".to_string(), Value::Array(pg_lr_locus_rows));
    output.insert("coverage_fit".to_string(), Value::Array(coverage_fit));
    output.insert("locus_fit_summary".to_string(), Value::Array(locus_fit_summary));
    output.insert(
        "bayesian_model_stats".to_string(),
        json!({
            "framework": "Bayesian NGS coverage probabilistic genotyping",
            "likelihood_model": "Gamma coverage model",
            "dropout_model": "Allele-level logistic dropout model",
            "population_model": "Balding-Nichols genotype prior",
            "scale_prior_model": "Coverage-calibrated log-normal scale prior",
            "retained_draws": retained_draws,
            "max_retained_loglik": samples_loglik.iter().copied().reduce(f64::max),
            "posterior_loglik_ci": ci_value(&samples_loglik),
            "posterior_mean_loglik": mean(&samples_loglik),
            "coverage_rmse": if residual_all.is_empty() { None } else { Some((residual_all.iter().map(|value| value * value).sum::<f64>() / (residual_all.len() as f64)).sqrt()) },
            "coverage_mae": if residual_all.is_empty() { None } else { Some(residual_all.iter().map(|value| value.abs()).sum::<f64>() / (residual_all.len() as f64)) },
            "coverage_correlation": coverage_corr,
        }),
    );
    output.insert(
        "gamma_model_stats".to_string(),
        json!({
            "model": "Gamma coverage",
            "kappa_ci": ci_value(&samples_kappa),
            "kappa_mean": mean(&samples_kappa),
            "overdispersion_mean": mean(&samples_kappa).map(|value| 1.0 / value.max(1e-9)),
        }),
    );
    output.insert(
        "dropout_model_stats".to_string(),
        json!({
            "model": "Logistic dropout on expected coverage and fragment length",
            "formula": "logit(p_drop)=logit(d_locus)+beta_len*z(length)-beta_cov*log1p(expected_signal)",
            "beta_cov_ci": ci_value(&samples_beta_cov),
            "beta_len_ci": ci_value(&samples_beta_len),
            "baseline_dropout_ci": ci_value(&samples_d),
            "mean_allele_dropout_prob": mean(&dropout_all),
        }),
    );
    output.insert(
        "population_model_stats".to_string(),
        json!({
            "model": "Balding-Nichols",
            "theta": cfg.theta,
            "suspect_prior_match_mean": mean(&suspect_prior_values),
        }),
    );
    output.insert(
        "posterior_samples".to_string(),
        json!({
            "s": &samples_s,
            "d": &samples_d,
            "r_in": &samples_r_in,
            "rho": &samples_rho,
            "delta": &samples_delta,
            "kappa": &samples_kappa,
            "beta_cov": &samples_beta_cov,
            "beta_len": &samples_beta_len,
        }),
    );
    output.insert(
        "trace".to_string(),
        json!({
            "s_mean": &samples_s,
            "d_mean": &samples_d,
            "r_in_mean": &samples_r_in,
            "rho_mean": &samples_rho,
            "delta_mean": &samples_delta,
            "kappa_mean": &samples_kappa,
            "beta_cov_mean": &samples_beta_cov,
            "beta_len_mean": &samples_beta_len,
            "loglik_mean": &samples_loglik,
            "s_ci": ci_value(&samples_s),
            "d_ci": ci_value(&samples_d),
            "r_in_ci": ci_value(&samples_r_in),
            "rho_ci": ci_value(&samples_rho),
            "delta_ci": ci_value(&samples_delta),
            "kappa_ci": ci_value(&samples_kappa),
            "beta_cov_ci": ci_value(&samples_beta_cov),
            "beta_len_ci": ci_value(&samples_beta_len),
            "loglik_ci": ci_value(&samples_loglik),
        }),
    );

    serde_json::to_string(&Value::Object(output))
        .map_err(|err| pyo3::exceptions::PyValueError::new_err(err.to_string()))
}
