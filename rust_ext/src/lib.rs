//! InferMix compiled analytical backend.
//!
//! Author: Moses Kalule
//!
//! This crate exposes the numerical routines used by the Python web application,
//! including deterministic population statistics, locus-observation preparation,
//! grid-based posterior evaluation, and helper functions shared with the full PG engine.

mod pg_full;

use pyo3::prelude::*;
use std::collections::HashMap;



mod native;
use native::*;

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
    gamma_loglik_native(&y, &mu, kappa).map_err(pyo3::exceptions::PyValueError::new_err)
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
    prior_any_contributor_match_native(allele_freqs, locus, genotype, theta, k)
}

#[pyfunction]
fn prepare_pg_observations(
    records: Vec<(String, String, f64)>,
    allele_freqs: AlleleFreqs,
) -> HashMap<String, LocusObservation> {
    prepare_pg_observations_native(records, allele_freqs)
}

#[pyfunction]
fn random_match_probability(
    records: Vec<(String, String, f64)>,
    allele_freqs: AlleleFreqs,
    theta: f64,
) -> (f64, f64, f64) {
    random_match_probability_native(records, allele_freqs, theta)
}

/// pyo3 binding for the MCMC entry point. The implementation lives in
/// pg_full.rs as `run_pg_fit_core`, which carries no binding dependency so the
/// identical file also backs the extendr build.
#[pyfunction]
fn run_pg_fit_json(payload_json: String) -> PyResult<String> {
    pg_full::run_pg_fit_core(&payload_json)
        .map_err(pyo3::exceptions::PyValueError::new_err)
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
    run_grid_pg_native(
        locus_obs, frag_mode, grid_rho, grid_d, grid_rin, grid_delta, kappa, bp_table,
    )
    .map_err(pyo3::exceptions::PyValueError::new_err)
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
    pg_locus_state_native(
        alleles, fvec, stutter_matrix, length_z, length_scale, weights, genotypes,
        scale, base_dropout, dropin_rate, rho, delta, beta_cov, beta_len,
    )
    .map_err(pyo3::exceptions::PyValueError::new_err)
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
    module.add_function(wrap_pyfunction!(run_pg_fit_json, module)?)?;
    Ok(())
}
