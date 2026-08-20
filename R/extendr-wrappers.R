# Wrappers for the compiled Rust backend.
#
# These mirror the `extendr_module!` block in src/rust/src/lib.rs one-for-one.
# Every backend function takes a single JSON string and returns a JSON string;
# see R/boundary.R for the encoding rules. Keep this file in step with that
# module block -- a missing entry surfaces only as a load-time symbol error.

#' @useDynLib infermix, .registration = TRUE
NULL

infermix_compute_bp_length <- function(payload) .Call(wrap__infermix_compute_bp_length, payload)

infermix_gamma_loglik <- function(payload) .Call(wrap__infermix_gamma_loglik, payload)

infermix_genotype_indicator <- function(payload) .Call(wrap__infermix_genotype_indicator, payload)

infermix_genotype_copy_number <- function(payload) .Call(wrap__infermix_genotype_copy_number, payload)

infermix_stutter_matrix <- function(payload) .Call(wrap__infermix_stutter_matrix, payload)

infermix_prior_any_contributor_match <- function(payload) {
  .Call(wrap__infermix_prior_any_contributor_match, payload)
}

infermix_prepare_pg_observations <- function(payload) {
  .Call(wrap__infermix_prepare_pg_observations, payload)
}

infermix_random_match_probability <- function(payload) {
  .Call(wrap__infermix_random_match_probability, payload)
}

infermix_run_grid_pg <- function(payload) .Call(wrap__infermix_run_grid_pg, payload)

infermix_pg_locus_state <- function(payload) .Call(wrap__infermix_pg_locus_state, payload)

infermix_run_pg_fit <- function(payload) .Call(wrap__infermix_run_pg_fit, payload)

infermix_echo_json <- function(payload) .Call(wrap__infermix_echo_json, payload)

infermix_backend_version <- function() .Call(wrap__infermix_backend_version)
