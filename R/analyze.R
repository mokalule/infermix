# The one-call entry point.
#
# The individual functions are the supported API; this wrapper just runs a chosen
# set of them in dependency order and collects the results, so that a routine
# analysis is a single call without hiding what actually ran.

.ALL_STEPS <- c("qc", "frequencies", "noc", "advanced", "statistics", "pg", "grid", "lr")

#' Run a forensic mixture analysis
#'
#' @param mixture A mixture data frame from [infermix_read_mixture()], or a path.
#' @param freqs A frequency list from [infermix_read_freqs()], or a path.
#' @param reference Optional reference profile, or a path.
#' @param run Which analyses to run. Any of `"qc"`, `"frequencies"`, `"noc"`,
#'   `"advanced"`, `"statistics"`, `"pg"`, `"grid"`, `"lr"`. Defaults to
#'   everything except `"grid"`, which is comparatively slow.
#' @param K Number of contributors for probabilistic genotyping.
#' @param theta Co-ancestry correction.
#' @param iters,burn,thin,chains,seed Sampler settings; see
#'   [infermix_pg_defaults()].
#' @param quiet Suppress progress messages.
#' @param ... Passed to [infermix_pg()].
#' @return A list holding one element per analysis that ran, plus `warnings`.
#'
#' @details `"lr"` requires both `"pg"` and a reference profile: the
#'   reference-specific likelihood ratio comes from the sampler. Without them you
#'   get descriptive statistics only, and the case conclusion says so.
#'
#' @examples
#' \dontrun{
#' mix  <- infermix_read_mixture("mixture.csv")
#' freq <- infermix_read_freqs("freqs.json")
#' ref  <- infermix_read_reference("reference.csv")
#'
#' res <- infermix_analyze(mix, freq, reference = ref, K = 2)
#' res$lr$lr
#' res$case_conclusion$overall
#' }
#' @export
infermix_analyze <- function(mixture, freqs, reference = NULL,
                             run = c("qc", "frequencies", "noc", "advanced",
                                     "statistics", "pg", "lr"),
                             K = 2L, theta = 0.01,
                             iters = NULL, burn = NULL, thin = NULL,
                             chains = NULL, seed = NULL, quiet = FALSE, ...) {
  if (is.character(mixture)) mixture <- infermix_read_mixture(mixture)
  if (is.character(freqs)) freqs <- infermix_read_freqs(freqs)
  if (is.character(reference)) reference <- infermix_read_reference(reference)

  unknown <- setdiff(run, .ALL_STEPS)
  if (length(unknown)) {
    stop("unknown analysis step(s): ", paste(unknown, collapse = ", "),
         ". Expected any of: ", paste(.ALL_STEPS, collapse = ", "), call. = FALSE)
  }
  say <- function(...) if (!quiet) message(...)

  out <- list(); warnings <- character(0)
  out$inputs <- list(loci = length(unique(as.character(mixture$Locus))),
                     rows = nrow(mixture),
                     has_reference = !is.null(reference) && nrow(reference) > 0)

  if ("qc" %in% run) {
    say("Quality control ...")
    out$qc <- infermix_qc(mixture)
  }
  # Probabilistic genotyping keeps stutter, which the model explains; summary
  # views drop it. Everything downstream of here uses the PG-filtered frame.
  analysis_mixture <- infermix_qc_pg(mixture)

  if ("frequencies" %in% run) {
    say("Validating frequency coverage ...")
    out$frequencies <- infermix_check_frequencies(analysis_mixture, freqs, reference)
    warnings <- c(warnings, out$frequencies$warnings)
  }
  if ("noc" %in% run) {
    say("Estimating number of contributors ...")
    out$noc <- infermix_noc(analysis_mixture)
  }
  if ("advanced" %in% run) {
    say("Deterministic interpretation ...")
    out$advanced <- infermix_advanced_interpretation(analysis_mixture, freqs)
  }
  if ("statistics" %in% run) {
    say("Population statistics ...")
    out$statistics <- infermix_rmp(analysis_mixture, freqs, theta = theta)
    warnings <- c(warnings, out$statistics$warnings)
  }
  if ("pg" %in% run) {
    say("Probabilistic genotyping (this is the slow step) ...")
    out$pg <- infermix_pg(analysis_mixture, freqs, reference = reference, K = K,
                          iters = iters, burn = burn, thin = thin,
                          chains = chains, seed = seed, theta = theta, ...)
    warnings <- c(warnings, out$pg$warnings)
  }
  if ("grid" %in% run) {
    say("Grid deconvolution ...")
    out$grid <- infermix_grid(analysis_mixture, freqs)
    warnings <- c(warnings, out$grid$warnings)
  }
  if ("lr" %in% run) {
    say("Likelihood ratio and conclusion ...")
    out$comparison <- infermix_reference_comparison(analysis_mixture, reference, out$pg)
    lr_value <- out$pg$pg_lr
    out$lr <- list(
      lr = lr_value,
      method = if (!is.null(lr_value)) "Enhanced PG suspect-inclusion LR" else NULL,
      reference_specific = !is.null(lr_value),
      proxy = out$statistics$lr_proxy,
      text = infermix_lr_text(lr_value),
      strength = infermix_lr_strength(lr_value))
    out$case_conclusion <- infermix_case_conclusion(
      out$comparison, lr = lr_value,
      lr_method = out$lr$method, lr_proxy = out$statistics$lr_proxy)
  }

  out$warnings <- unique(warnings)
  out$settings <- list(K = K, theta = theta, run = run,
                       backend = infermix_backend_info()$version)
  class(out) <- c("infermix_analysis", "list")
  out
}

#' @export
print.infermix_analysis <- function(x, ...) {
  cat("InferMix analysis\n")
  cat("  loci      :", x$inputs$loci, " rows:", x$inputs$rows,
      " reference:", if (isTRUE(x$inputs$has_reference)) "yes" else "no", "\n")
  if (!is.null(x$noc)) {
    cat("  contributors (MAC):", x$noc$estimated_min_contributors,
        paste0("(", x$noc$confidence, ")"), "\n")
  }
  if (!is.null(x$statistics)) {
    cat("  RMP       :", format(x$statistics$rmp, digits = 4, scientific = TRUE),
        "  CPI:", format(x$statistics$cpi, digits = 4), "\n")
  }
  if (!is.null(x$lr) && !is.null(x$lr$lr)) {
    cat("  LR        :", format(x$lr$lr, digits = 4, scientific = TRUE),
        paste0("(", x$lr$strength$strength, " support for ", x$lr$strength$direction, ")"), "\n")
  }
  if (!is.null(x$case_conclusion)) cat("  conclusion:", x$case_conclusion$direction, "\n")
  if (!is.null(x$pg$convergence)) {
    conv <- x$pg$convergence
    cat("  converged :", isTRUE(conv$converged),
        sprintf(" (max R-hat %.3f, min ESS %.0f)", conv$max_rhat, conv$min_ess), "\n")
  }
  if (length(x$warnings)) cat("  warnings  :", length(x$warnings), "\n")
  invisible(x)
}
