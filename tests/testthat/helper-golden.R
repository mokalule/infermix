# Shared fixtures for the golden comparisons.
#
# The goldens were captured from the Python/Rust implementation before the port
# (tools/capture_goldens.py) and are the only oracle for numerical fidelity: the
# original Python test suite contained no numeric assertions at all.

golden_dir <- function() {
  p <- system.file("extdata", "golden", package = "infermix")
  if (!nzchar(p)) skip("golden fixtures not installed")
  p
}

golden <- function(name, simplify = TRUE) {
  jsonlite::fromJSON(file.path(golden_dir(), paste0(name, ".json")),
                     simplifyVector = simplify)
}

golden_freqs <- function() {
  unbox_deep(jsonlite::fromJSON(file.path(golden_dir(), "fixtures", "freqs.json"),
                                simplifyVector = FALSE))
}

# The 3 loci the pg_fit_k2 golden was captured from.
pg_fit_rows <- list(
  c("D3S1358", "15", 1400), c("D3S1358", "16", 600),
  c("vWA", "17", 1360),     c("vWA", "18", 640),
  c("FGA", "22", 1420),     c("FGA", "24", 580)
)

as_records <- function(rows) {
  lapply(rows, function(r) list(scalar(r[1]), scalar(r[2]), scalar(as.numeric(r[3]))))
}

# Mirrors the defaults in dnamixture/pg_engine.py PGConfig.
pg_cfg <- function(K = 2L, iters = 2000L, burn = 500L, seed = 1337L) {
  list(
    K = scalar(K), iters = scalar(iters), burn = scalar(burn), thin = scalar(5L),
    theta = scalar(0.01), seed = scalar(seed), alpha_w = scalar(1.0),
    a_drop = scalar(2.0), b_drop = scalar(8.0),
    a_beta_cov = scalar(2.0), b_beta_cov = scalar(1.0),
    a_beta_len = scalar(2.0), b_beta_len = scalar(0.5),
    a_dropin = scalar(1.0), b_dropin = scalar(99.0),
    a_rho = scalar(1.5), b_rho = scalar(8.5),
    a_delta = scalar(2.0), b_delta = scalar(100.0),
    frag_mode = scalar("repeat10"), bp_table = NULL,
    a_kappa = scalar(2.0), b_kappa = scalar(7.5)
  )
}
