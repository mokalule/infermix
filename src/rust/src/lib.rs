//! extendr bindings for the InferMix analytical backend.
//!
//! Author: Moses Kalule
//!
//! Every numeric routine lives in `native.rs` / `pg_full.rs`, which carry no
//! binding dependency and are compiled unchanged into the Python extension too.
//! This file is only marshalling, so the R and Python paths cannot drift apart.
//!
//! The R boundary is JSON in, JSON out. That avoids hand-written conversions for
//! the nested maps and matrices these routines exchange, and `run_pg_fit_core`
//! already spoke JSON. `jsonlite` handles the R side (see `R/boundary.R`).

use extendr_api::prelude::*;
use serde::Deserialize;
use serde_json::{json, Map, Value};
use std::collections::HashMap;

mod native;
mod pg_full;

use native::*;

// ---------------------------------------------------------------------------
// Boundary encoding
// ---------------------------------------------------------------------------

/// Encode an f64 for the JSON boundary, tagging non-finite values.
///
/// serde_json cannot represent Inf or NaN and silently emits `null`. That is not
/// hypothetical here: `random_match_probability` returns `f64::INFINITY` when the
/// random-match probability underflows to zero, which happens on realistic
/// panels (measured: 20 loci gives 1e-240, 30 loci gives exactly 0 -> Inf).
/// Emitting `null` would drop a live value and flip the reported conclusion, so
/// non-finite values cross as tagged strings and `from_rust_json()` decodes them.
fn f64_json(value: f64) -> Value {
    if value.is_finite() {
        json!(value)
    } else if value.is_nan() {
        json!("__NaN__")
    } else if value > 0.0 {
        json!("__Inf__")
    } else {
        json!("__-Inf__")
    }
}

fn vec_json(values: &[f64]) -> Value {
    Value::Array(values.iter().copied().map(f64_json).collect())
}

fn mat_json(rows: &[Vec<f64>]) -> Value {
    Value::Array(rows.iter().map(|row| vec_json(row)).collect())
}

/// Render a failure as data. `infermix_rust_call()` raises it as an R condition.
fn fail(message: impl Into<String>) -> String {
    Value::Object(
        [("__error__".to_string(), Value::String(message.into()))]
            .into_iter()
            .collect::<Map<String, Value>>(),
    )
    .to_string()
}

fn parse<'a, T: Deserialize<'a>>(payload: &'a str) -> std::result::Result<T, String> {
    serde_json::from_str(payload).map_err(|err| format!("invalid request JSON: {err}"))
}

fn emit(value: Value) -> String {
    match serde_json::to_string(&value) {
        Ok(text) => text,
        Err(err) => fail(err.to_string()),
    }
}

/// Unwrap a parsed request or return the tagged error string from the caller.
macro_rules! req {
    ($payload:expr, $ty:ty) => {
        match parse::<$ty>($payload) {
            Ok(value) => value,
            Err(message) => return fail(message),
        }
    };
}

// ---------------------------------------------------------------------------
// Request shapes
// ---------------------------------------------------------------------------

type AlleleFreqsIn = HashMap<String, HashMap<String, f64>>;
type BpTableIn = HashMap<String, HashMap<String, f64>>;

#[derive(Deserialize)]
struct BpLengthReq {
    allele: String,
    locus: String,
    frag_mode: String,
    #[serde(default)]
    bp_table: Option<BpTableIn>,
}

#[derive(Deserialize)]
struct GammaLoglikReq {
    y: Vec<f64>,
    mu: Vec<f64>,
    kappa: f64,
}

#[derive(Deserialize)]
struct GenotypeReq {
    alleles: Vec<String>,
    genotype: (String, String),
}

#[derive(Deserialize)]
struct AllelesReq {
    alleles: Vec<String>,
}

#[derive(Deserialize)]
struct PriorMatchReq {
    allele_freqs: AlleleFreqsIn,
    locus: String,
    genotype: (String, String),
    theta: f64,
    k: usize,
}

#[derive(Deserialize)]
struct RecordsReq {
    records: Vec<(String, String, f64)>,
    allele_freqs: AlleleFreqsIn,
    #[serde(default)]
    theta: f64,
}

/// A locus observation as named fields. The Rust side carries this as a bare
/// 4-tuple; naming the fields keeps the R payload readable and self-checking.
#[derive(Deserialize)]
struct LocusObsIn {
    alleles: Vec<String>,
    y: Vec<f64>,
    fvec: Vec<f64>,
    s: Vec<Vec<f64>>,
}

#[derive(Deserialize)]
struct GridReq {
    locus_obs: HashMap<String, LocusObsIn>,
    frag_mode: String,
    grid_rho: Vec<f64>,
    grid_d: Vec<f64>,
    grid_rin: Vec<f64>,
    grid_delta: Vec<f64>,
    #[serde(default = "default_kappa")]
    kappa: f64,
    #[serde(default)]
    bp_table: Option<BpTableIn>,
}

fn default_kappa() -> f64 {
    15.0
}

#[derive(Deserialize)]
#[allow(clippy::struct_field_names)]
struct LocusStateReq {
    alleles: Vec<String>,
    fvec: Vec<f64>,
    stutter_matrix: Vec<Vec<f64>>,
    length_z: Vec<f64>,
    length_scale: Vec<f64>,
    weights: Vec<f64>,
    genotypes: Vec<(String, String)>,
    scale: f64,
    base_dropout: f64,
    dropin_rate: f64,
    rho: f64,
    delta: f64,
    beta_cov: f64,
    beta_len: f64,
}

// ---------------------------------------------------------------------------
// Exported functions
// ---------------------------------------------------------------------------

/// Fragment length in base pairs for an allele under the given fragment model.
/// @export
#[extendr]
fn infermix_compute_bp_length(payload: &str) -> String {
    let req = req!(payload, BpLengthReq);
    let out = compute_bp_length_native(&req.allele, &req.locus, &req.frag_mode, req.bp_table.as_ref());
    emit(f64_json(out))
}

/// Gamma log-likelihood of observed coverage against expected coverage.
/// @export
#[extendr]
fn infermix_gamma_loglik(payload: &str) -> String {
    let req = req!(payload, GammaLoglikReq);
    match gamma_loglik_native(&req.y, &req.mu, req.kappa) {
        Ok(value) => emit(f64_json(value)),
        Err(message) => fail(message),
    }
}

/// Indicator vector marking which alleles a genotype carries.
/// @export
#[extendr]
fn infermix_genotype_indicator(payload: &str) -> String {
    let req = req!(payload, GenotypeReq);
    emit(vec_json(&genotype_indicator_native(&req.alleles, &req.genotype)))
}

/// Copy-number vector (0, 1 or 2) for a genotype over the locus allele list.
/// @export
#[extendr]
fn infermix_genotype_copy_number(payload: &str) -> String {
    let req = req!(payload, GenotypeReq);
    emit(vec_json(&genotype_copy_number_native(&req.alleles, &req.genotype)))
}

/// Back-stutter transfer matrix for a locus allele list. Deliberately asymmetric.
/// @export
#[extendr]
fn infermix_stutter_matrix(payload: &str) -> String {
    let req = req!(payload, AllelesReq);
    emit(mat_json(&stutter_matrix_native(&req.alleles)))
}

/// Prior probability that a specific genotype, or any of K contributors, matches.
/// @export
#[extendr]
fn infermix_prior_any_contributor_match(payload: &str) -> String {
    let req = req!(payload, PriorMatchReq);
    let (single, any) =
        prior_any_contributor_match_native(req.allele_freqs, req.locus, req.genotype, req.theta, req.k);
    emit(json!({"prior_single": f64_json(single), "prior_any": f64_json(any)}))
}

/// Group raw (locus, allele, coverage) records into per-locus observations.
/// @export
#[extendr]
fn infermix_prepare_pg_observations(payload: &str) -> String {
    let req = req!(payload, RecordsReq);
    let prepared = prepare_pg_observations_native(req.records, req.allele_freqs);
    let mut out = Map::new();
    for (locus, (alleles, y, fvec, s)) in prepared {
        out.insert(
            locus,
            json!({
                "alleles": alleles,
                "y": vec_json(&y),
                "fvec": vec_json(&fvec),
                "s": mat_json(&s),
            }),
        );
    }
    emit(Value::Object(out))
}

/// Random match probability, combined probability of inclusion, and LR proxy.
/// @export
#[extendr]
fn infermix_random_match_probability(payload: &str) -> String {
    let req = req!(payload, RecordsReq);
    let (rmp, cpi, lr_proxy) = random_match_probability_native(req.records, req.allele_freqs, req.theta);
    emit(json!({
        "rmp": f64_json(rmp),
        "cpi": f64_json(cpi),
        "lr_proxy": f64_json(lr_proxy),
    }))
}

/// Grid-based per-locus posterior evaluation.
/// @export
#[extendr]
fn infermix_run_grid_pg(payload: &str) -> String {
    let req = req!(payload, GridReq);
    let locus_obs: HashMap<String, (Vec<String>, Vec<f64>, Vec<f64>, Vec<Vec<f64>>)> = req
        .locus_obs
        .into_iter()
        .map(|(locus, obs)| (locus, (obs.alleles, obs.y, obs.fvec, obs.s)))
        .collect();

    match run_grid_pg_native(
        locus_obs,
        req.frag_mode,
        req.grid_rho,
        req.grid_d,
        req.grid_rin,
        req.grid_delta,
        req.kappa,
        req.bp_table,
    ) {
        Ok(grid) => {
            let mut out = Map::new();
            for (locus, rows) in grid {
                let encoded: Vec<Value> = rows
                    .into_iter()
                    .map(|row| {
                        let mut cells = Map::new();
                        for (key, value) in row {
                            cells.insert(key, f64_json(value));
                        }
                        Value::Object(cells)
                    })
                    .collect();
                out.insert(locus, Value::Array(encoded));
            }
            emit(Value::Object(out))
        }
        Err(message) => fail(message),
    }
}

/// Per-locus expected coverage and dropout state for a candidate configuration.
/// @export
#[extendr]
fn infermix_pg_locus_state(payload: &str) -> String {
    let req = req!(payload, LocusStateReq);
    match pg_locus_state_native(
        req.alleles,
        req.fvec,
        req.stutter_matrix,
        req.length_z,
        req.length_scale,
        req.weights,
        req.genotypes,
        req.scale,
        req.base_dropout,
        req.dropin_rate,
        req.rho,
        req.delta,
        req.beta_cov,
        req.beta_len,
    ) {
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
        )) => emit(json!({
            "mu": vec_json(&mu),
            "dropout_probs": mat_json(&dropout_probs),
            "weighted_dropout": vec_json(&weighted_dropout),
            "raw_signal": mat_json(&raw_signal),
            "contributor_copy": mat_json(&contributor_copy),
            "contributor_genotype_scaled": mat_json(&contributor_genotype_scaled),
            "genotype_scaled": vec_json(&genotype_scaled),
            "stutter_scaled": vec_json(&stutter_scaled),
            "dropin_scaled": vec_json(&dropin_scaled),
        })),
        Err(message) => fail(message),
    }
}

/// Run the enhanced probabilistic-genotyping MCMC.
///
/// The payload and the response are passed through untouched: `run_pg_fit_core`
/// already serialises with serde_json, so this path is byte-for-byte what the
/// Python build produces, including how it renders any non-finite value.
/// @export
#[extendr]
fn infermix_run_pg_fit(payload: &str) -> String {
    match pg_full::run_pg_fit_core(payload) {
        Ok(json_out) => json_out,
        Err(message) => fail(message),
    }
}

/// Deserialise and re-serialise a payload without touching the numbers.
///
/// Used by the test suite to separate JSON round-trip precision loss from a real
/// numerical difference: without it, a one-bit boundary loss and a math bug are
/// indistinguishable.
/// @export
#[extendr]
fn infermix_echo_json(payload: &str) -> String {
    let value = req!(payload, Value);
    emit(value)
}

/// Backend version, for provenance in reports.
/// @export
#[extendr]
fn infermix_backend_version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

extendr_module! {
    mod infermix;
    fn infermix_compute_bp_length;
    fn infermix_gamma_loglik;
    fn infermix_genotype_indicator;
    fn infermix_genotype_copy_number;
    fn infermix_stutter_matrix;
    fn infermix_prior_any_contributor_match;
    fn infermix_prepare_pg_observations;
    fn infermix_random_match_probability;
    fn infermix_run_grid_pg;
    fn infermix_pg_locus_state;
    fn infermix_run_pg_fit;
    fn infermix_echo_json;
    fn infermix_backend_version;
}
