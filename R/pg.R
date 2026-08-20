# Probabilistic genotyping: the compiled MCMC engine and its diagnostics.

#' Default sampler settings
#'
#' Sized so a default run actually clears the split-R-hat convergence gate. At
#' the previous 3,000 iterations the sampler reported single-digit effective
#' sample size and every analysis came back flagged non-converged.
#'
#' @return A list of sampler defaults.
#' @export
infermix_pg_defaults <- function() {
  list(iters = 30000L, burn = 10000L, thin = 5L, chains = 4L, seed = 1337L,
       theta = 0.01, K = 2L, frag_mode = "repeat10")
}

.pg_cfg <- function(K, iters, burn, thin, seed, theta, frag_mode, bp_table) {
  list(
    K = scalar(as.integer(K)), iters = scalar(as.integer(iters)),
    burn = scalar(as.integer(burn)), thin = scalar(as.integer(thin)),
    theta = scalar(as.numeric(theta)), seed = scalar(as.integer(seed)),
    alpha_w = scalar(1.0),
    a_drop = scalar(2.0), b_drop = scalar(8.0),
    a_beta_cov = scalar(2.0), b_beta_cov = scalar(1.0),
    a_beta_len = scalar(2.0), b_beta_len = scalar(0.5),
    a_dropin = scalar(1.0), b_dropin = scalar(99.0),
    a_rho = scalar(1.5), b_rho = scalar(8.5),
    a_delta = scalar(2.0), b_delta = scalar(100.0),
    frag_mode = scalar(as.character(frag_mode)),
    bp_table = if (is.null(bp_table)) NULL else unbox_deep(bp_table),
    a_kappa = scalar(2.0), b_kappa = scalar(7.5)
  )
}

.prepare_observations <- function(mixture, freqs) {
  obs <- infermix_rust_call("prepare_pg_observations", list(
    records = .mixture_records(mixture),
    allele_freqs = .freqs_for_backend(freqs)))
  lapply(obs, function(o) list(alleles = as.character(o$alleles),
                               y = as.numeric(o$y),
                               fvec = as.numeric(o$fvec),
                               s = o$s))
}

.reference_long <- function(reference) {
  if (is.null(reference) || !nrow(reference)) return(NULL)
  loci <- sort(unique(as.character(reference$Locus)), method = "radix")
  out <- lapply(loci, function(locus) {
    alleles <- as.character(reference$Allele[reference$Locus == locus])
    # A single call at a locus means a homozygote; the engine wants both copies.
    if (length(alleles) == 1L) alleles <- c(alleles, alleles)
    list(scalar(alleles[1]), scalar(alleles[2]))
  })
  stats::setNames(out, loci)
}

# Add any reference allele the mixture does not show, at zero coverage.
#
# Without this, an allele the reference carries but the evidence never showed is
# simply absent from the locus allele list, so the model treats it as impossible
# rather than as a possible dropout. The likelihood ratio for a non-contributor
# then collapses by many orders of magnitude and overstates exclusion. Measured
# on the fixture set: 1.4e-21 without augmentation against 5.8e-04 with it.
.augment_with_reference_alleles <- function(mixture, suspect_long) {
  if (is.null(suspect_long) || !length(suspect_long) || !nrow(mixture)) return(mixture)
  additions <- list()
  for (locus in names(suspect_long)) {
    present <- as.character(mixture$Allele[mixture$Locus == locus])
    if (!length(present)) next  # locus absent from the evidence entirely
    genotype <- sort(unique(vapply(suspect_long[[locus]], as.character, character(1))),
                     method = "radix")
    for (allele in setdiff(genotype, present)) {
      row <- mixture[1, , drop = FALSE]
      row[] <- NA
      row$Locus <- locus
      row$Allele <- allele
      row$Coverage <- 0
      if ("Proportion" %in% names(row)) row$Proportion <- 0
      if ("QC Flag" %in% names(row)) row[["QC Flag"]] <- "Pass"
      if ("#Type" %in% names(row)) row[["#Type"]] <- "Mixture"
      additions[[length(additions) + 1L]] <- row
    }
  }
  if (!length(additions)) return(mixture)
  rbind(mixture, do.call(rbind, additions))
}

#' Run probabilistic genotyping
#'
#' Fits the Bayesian NGS coverage model by MCMC and, when a reference profile is
#' supplied, computes the reference-specific likelihood ratio.
#'
#' @param mixture A mixture data frame.
#' @param freqs A frequency list from [infermix_read_freqs()].
#' @param reference Optional reference profile.
#' @param K Number of contributors.
#' @param iters,burn,thin,chains,seed Sampler settings; see
#'   [infermix_pg_defaults()].
#' @param theta Co-ancestry correction.
#' @param frag_mode Fragment-length model.
#' @param bp_table Optional fragment-size lookup.
#' @return A list holding the fit, pooled across chains, with a `convergence`
#'   block and any warnings.
#' @export
infermix_pg <- function(mixture, freqs, reference = NULL,
                        K = 2L, iters = NULL, burn = NULL, thin = NULL,
                        chains = NULL, seed = NULL, theta = 0.01,
                        frag_mode = "repeat10", bp_table = NULL) {
  d <- infermix_pg_defaults()
  iters  <- if (is.null(iters))  d$iters  else as.integer(iters)
  burn   <- if (is.null(burn))   d$burn   else as.integer(burn)
  thin   <- if (is.null(thin))   d$thin   else as.integer(thin)
  chains <- if (is.null(chains)) d$chains else as.integer(chains)
  seed   <- if (is.null(seed))   d$seed   else as.integer(seed)
  if (burn >= iters) stop("burn must be smaller than iters", call. = FALSE)
  if (chains < 1L) stop("chains must be at least 1", call. = FALSE)

  coverage <- infermix_check_frequencies(mixture, freqs, reference)
  supported <- mixture[mixture$Locus %in% coverage$supported_locus_names, , drop = FALSE]
  if (!nrow(supported)) {
    stop("no locus has complete allele frequency support; cannot run ",
         "probabilistic genotyping", call. = FALSE)
  }
  ref <- if (!is.null(reference))
    reference[reference$Locus %in% coverage$supported_locus_names, , drop = FALSE] else NULL

  suspect <- .reference_long(ref)
  # Augment before preparing observations so the added alleles are part of the
  # locus allele list the engine sees.
  supported <- .augment_with_reference_alleles(supported, suspect)
  locus_obs <- .prepare_observations(supported, coverage$covered_freqs)
  backend_freqs <- .freqs_for_backend(coverage$covered_freqs)

  # Independent chains differ only by seed, so R-hat and ESS measure mixing
  # rather than a difference in the data or the model.
  fits <- lapply(seq_len(chains), function(i) {
    infermix_rust_call("run_pg_fit", list(
      locus_obs = locus_obs, allele_freqs = backend_freqs,
      cfg = .pg_cfg(K, iters, burn, thin, seed + i - 1L, theta, frag_mode, bp_table),
      suspect_long = suspect))
  })

  out <- infermix_combine_chains(fits)
  out$K <- fits[[1]]$K
  out$settings <- list(K = K, iters = iters, burn = burn, thin = thin,
                       chains = chains, seed = seed, theta = theta,
                       frag_mode = frag_mode)
  out$loci_used <- coverage$supported_loci
  out$warnings <- c(coverage$warnings, infermix_convergence_warnings(out$convergence))
  out
}
