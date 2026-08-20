# MCMC convergence diagnostics and multi-chain pooling.
#
# Ported from dnamixture/pg_diagnostics.py. Pooling the chains tightens the
# posterior summaries; split-R-hat and ESS say whether that pooling is
# legitimate, so a non-converged fit is flagged rather than reported as precise.

.PARAM_KEYS <- c("s", "d", "r_in", "rho", "delta", "kappa", "beta_cov", "beta_len", "loglik")

#' Stan-style split R-hat
#'
#' Each chain is split in half before comparing, so a chain that drifts within
#' its own run is caught rather than averaging out.
#'
#' @param chains A list of numeric draw vectors.
#' @return The R-hat statistic, or `NULL` when it cannot be computed.
#' @export
infermix_split_rhat <- function(chains) {
  arrays <- Filter(function(c) !is.null(c) && length(c) >= 4L, chains)
  if (!length(arrays)) return(NULL)
  split <- unlist(lapply(arrays, function(c) {
    h <- length(c) %/% 2L
    list(c[seq_len(h)], c[(h + 1L):(2L * h)])
  }), recursive = FALSE)
  split <- Filter(function(c) length(c) >= 2L, split)
  if (length(split) < 2L) return(NULL)
  n <- min(vapply(split, length, integer(1)))
  if (n < 2L) return(NULL)
  split <- lapply(split, function(c) c[seq_len(n)])

  means <- vapply(split, mean, numeric(1))
  W <- mean(vapply(split, stats::var, numeric(1)))
  if (W <= 0) return(NULL)
  B <- n * stats::var(means)
  sqrt(max(((n - 1) / n) * W + B / n, 0) / W)
}

#' Effective sample size
#'
#' Multi-chain ESS with Geyer's initial-positive-sequence truncation.
#'
#' @param chains A list of numeric draw vectors.
#' @return The effective sample size, or `NULL` when it cannot be computed.
#' @export
infermix_ess <- function(chains) {
  arrays <- Filter(function(c) !is.null(c) && length(c) >= 8L, chains)
  m <- length(arrays)
  if (!m) return(NULL)
  n <- min(vapply(arrays, length, integer(1)))
  if (n < 8L) return(NULL)
  arrays <- lapply(arrays, function(c) c[seq_len(n)])

  W <- mean(vapply(arrays, stats::var, numeric(1)))
  if (W <= 0) return(NULL)
  var_plus <- if (m > 1L) {
    ((n - 1) / n) * W + n * stats::var(vapply(arrays, mean, numeric(1))) / n
  } else W
  if (var_plus <= 0) return(NULL)

  acov <- function(x, lag) {
    xm <- mean(x)
    sum((x[seq_len(n - lag)] - xm) * (x[(lag + 1L):n] - xm)) / n
  }
  rho <- numeric(n)
  for (t in seq_len(n - 1L)) {
    rho[t + 1L] <- 1 - (W - mean(vapply(arrays, acov, numeric(1), lag = t))) / var_plus
  }

  tau <- 1; t <- 1L
  while (t + 1L < n) {
    pair <- rho[t + 1L] + rho[t + 2L]
    if (pair <= 0) break
    tau <- tau + 2 * pair
    t <- t + 2L
  }
  max(1, min(if (tau > 0) (m * n) / tau else m * n, m * n))
}

#' Pool independent chains and attach convergence diagnostics
#'
#' @param fits A list of single-chain fit results.
#' @param rhat_threshold Convergence threshold for split R-hat.
#' @param ess_threshold Convergence threshold for effective sample size.
#' @return The first fit, with pooled traces and a `convergence` block.
#' @export
infermix_combine_chains <- function(fits, rhat_threshold = 1.05, ess_threshold = 400) {
  fits <- Filter(is.list, fits)
  if (!length(fits)) stop("at least one chain result is required", call. = FALSE)
  out <- fits[[1]]
  n_chains <- length(fits)

  # Record the per-chain draw counts BEFORE pooling. The loop below replaces the
  # first fit's traces in place, so reading these afterwards would report the
  # pooled length as chain one's own count.
  draws_per_chain <- vapply(fits, function(f) {
    arr <- f$trace$loglik_mean %||% f$trace$s_mean
    if (is.null(arr)) 0L else length(arr)
  }, integer(1))

  diagnostics <- list(); rhats <- numeric(0); esss <- numeric(0)
  for (param in .PARAM_KEYS) {
    key <- paste0(param, "_mean")
    per_chain <- Filter(length, lapply(fits, function(f) as.numeric(f$trace[[key]])))
    if (!length(per_chain)) next

    rhat <- if (n_chains > 1L) infermix_split_rhat(per_chain) else NULL
    ess <- infermix_ess(per_chain)
    diagnostics[[param]] <- list(rhat = rhat, ess = ess,
                                 n_draws = sum(vapply(per_chain, length, integer(1))))
    if (!is.null(rhat) && is.finite(rhat)) rhats <- c(rhats, rhat)
    if (!is.null(ess) && is.finite(ess)) esss <- c(esss, ess)

    pooled <- unlist(per_chain, use.names = FALSE)
    out$trace[[key]] <- pooled
    if (param != "loglik") out$posterior_samples[[param]] <- pooled
  }

  max_rhat <- if (length(rhats)) max(rhats) else NULL
  min_ess <- if (length(esss)) min(esss) else NULL
  converged <- if (n_chains < 2L) NULL else {
    !is.null(max_rhat) && max_rhat <= rhat_threshold &&
      (is.null(min_ess) || min_ess >= ess_threshold)
  }

  out$convergence <- list(
    n_chains = n_chains, draws_per_chain = draws_per_chain,
    total_draws = sum(draws_per_chain), parameters = diagnostics,
    max_rhat = max_rhat, min_ess = min_ess,
    rhat_threshold = rhat_threshold, ess_threshold = ess_threshold,
    converged = converged,
    criterion = sprintf("split-R-hat <= %g and ESS >= %g across all chains",
                        rhat_threshold, ess_threshold))
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Warnings for a non-converged fit
#'
#' A likelihood ratio read off a non-converged chain is not a reportable figure,
#' so this travels with the result into the report rather than living only in a
#' diagnostics panel.
#'
#' @param convergence A convergence block from [infermix_combine_chains()].
#' @return A character vector of warnings, empty when the fit converged.
#' @export
infermix_convergence_warnings <- function(convergence) {
  if (!is.list(convergence) || !isFALSE(convergence$converged)) return(character(0))
  fmt <- function(v, digits) if (is.numeric(v)) formatC(v, format = "f", digits = digits) else "n/a"

  out <- paste0(
    "Enhanced PG MCMC did not meet the convergence criterion (max split-R-hat ",
    fmt(convergence$max_rhat, 3), " (threshold ", fmt(convergence$rhat_threshold, 2),
    "); min ESS ", fmt(convergence$min_ess, 0), " (threshold ",
    fmt(convergence$ess_threshold, 0), ")). Posterior summaries and any ",
    "PG-derived likelihood ratio are provisional and should not be reported ",
    "without rerunning with more iterations or chains.")

  params <- convergence$parameters
  if (length(params)) {
    ess <- vapply(params, function(p) if (is.numeric(p$ess)) p$ess else NA_real_, numeric(1))
    lagging <- names(sort(ess[!is.na(ess) & ess < convergence$ess_threshold], method = "radix"))
    lagging <- head(lagging[order(ess[lagging])], 4L)
    if (length(lagging)) {
      out <- c(out, paste0("Worst-mixing PG parameters: ", paste(vapply(lagging, function(p)
        sprintf("%s (ESS %s, R-hat %s)", p, fmt(params[[p]]$ess, 0), fmt(params[[p]]$rhat, 3)),
        character(1)), collapse = ", "), "."))
    }
  }
  out
}
