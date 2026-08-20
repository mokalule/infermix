# Grid-based probabilistic deconvolution.
#
# Enumerates a per-locus parameter grid rather than running an MCMC chain, so it
# is deterministic and needs no convergence assessment.

.GRID_DEFAULTS <- list(
  rho   = c(0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30),
  d     = c(0.0, 0.05, 0.10, 0.20, 0.30, 0.40),
  r_in  = c(0.00, 0.02, 0.04, 0.06, 0.08, 0.10),
  delta = c(0.000, 0.005, 0.010, 0.015, 0.020)
)

#' Run grid-based deconvolution
#'
#' @param mixture A mixture data frame.
#' @param freqs A frequency list.
#' @param kappa Gamma dispersion.
#' @param grid_rho,grid_d,grid_rin,grid_delta Parameter axes; defaults are used
#'   when `NULL`.
#' @param frag_mode Fragment-length model.
#' @param bp_table Optional fragment-size lookup.
#' @return A list with the per-locus grid and the best state per locus.
#' @export
infermix_grid <- function(mixture, freqs, kappa = 15,
                          grid_rho = NULL, grid_d = NULL, grid_rin = NULL,
                          grid_delta = NULL, frag_mode = "repeat10", bp_table = NULL) {
  coverage <- infermix_check_frequencies(mixture, freqs)
  supported <- mixture[mixture$Locus %in% coverage$supported_locus_names, , drop = FALSE]
  if (!nrow(supported)) {
    stop("no locus has complete allele frequency support; cannot run grid PG",
         call. = FALSE)
  }
  axes <- list(
    rho   = grid_rho   %||% .GRID_DEFAULTS$rho,
    d     = grid_d     %||% .GRID_DEFAULTS$d,
    r_in  = grid_rin   %||% .GRID_DEFAULTS$r_in,
    delta = grid_delta %||% .GRID_DEFAULTS$delta
  )
  grid <- infermix_rust_call("run_grid_pg", list(
    locus_obs  = .prepare_observations(supported, coverage$covered_freqs),
    frag_mode  = scalar(frag_mode),
    grid_rho   = axes$rho, grid_d = axes$d,
    grid_rin   = axes$r_in, grid_delta = axes$delta,
    kappa      = scalar(as.numeric(kappa)),
    bp_table   = if (is.null(bp_table)) NULL else unbox_deep(bp_table)))

  best <- lapply(grid, function(rows) {
    if (!length(rows$posterior)) return(NULL)
    # Ties break on the first row in the enumerated order, which is fixed by the
    # axis order, so the choice is reproducible rather than order-dependent.
    i <- which.max(rows$posterior)
    lapply(rows, function(col) col[i])
  })

  list(grid = grid, best = best, axes = axes, kappa = kappa,
       loci_used = coverage$supported_loci, warnings = coverage$warnings)
}
