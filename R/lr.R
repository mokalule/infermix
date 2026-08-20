# Likelihood-ratio interpretation and the case conclusion.
#
# The Python code carried two divergent implementations of the strength scale --
# app/server.py::_lr_strength_bucket and
# dnamixture/report_generator.py::_lr_strength_text -- which disagreed at two
# points. This is the single reconciled version; the choices are:
#
#   LR == 1  -> "neutral", not "limited". A ratio of one means the evidence is
#               uninformative, which is not the same as weak support, and the
#               server version conflated the two.
#   LR == 0  -> infinite support for the defence, not "unavailable". Zero is a
#               real result (the evidence is impossible under the prosecution
#               hypothesis) and is the mirror of the Inf the RMP path can return.
#   LR <  0  -> "unavailable". A negative likelihood ratio is not meaningful, so
#               it is refused rather than silently bucketed.

#' Classify the strength of a likelihood ratio
#'
#' @param lr A likelihood ratio.
#' @return A list with `strength`, `direction` and the `evidence_ratio` used.
#' @export
infermix_lr_strength <- function(lr) {
  unavailable <- list(strength = "unavailable", direction = "unavailable",
                      evidence_ratio = NULL)
  if (is.null(lr) || !length(lr) || !is.numeric(lr) || is.na(lr) || lr < 0) {
    return(unavailable)
  }
  if (lr == 1) {
    return(list(strength = "neutral", direction = "neutral", evidence_ratio = 1))
  }

  if (lr > 1) {
    ratio <- lr; direction <- "prosecution"
  } else {
    ratio <- if (lr > 0) 1 / lr else Inf
    direction <- "defense"
  }
  strength <- if (ratio >= 1e6) "very strong"
              else if (ratio >= 1e4) "strong"
              else if (ratio >= 1e2) "moderate"
              else if (ratio >= 10) "limited-to-moderate"
              else "limited"
  list(strength = strength, direction = direction, evidence_ratio = ratio)
}

#' Describe a likelihood ratio in words
#'
#' @param lr A likelihood ratio.
#' @return A single sentence suitable for a report.
#' @export
infermix_lr_text <- function(lr) {
  s <- infermix_lr_strength(lr)
  switch(s$strength,
    unavailable = "Likelihood ratio was not available for interpretation.",
    neutral = paste("Likelihood ratio was neutral, so the evidence is not",
                    "directionally informative under the current model."),
    sprintf(paste("Likelihood ratio = %s, which provides %s support for the %s",
                  "hypothesis relative to the alternative."),
            format(lr, digits = 6, scientific = TRUE), s$strength, s$direction))
}

#' Compare a reference profile against the mixture
#'
#' Reports allele overlap per locus. This is descriptive: overlap alone is not
#' evidence of inclusion, and the likelihood ratio remains the quantitative
#' statement.
#'
#' @param mixture A mixture data frame.
#' @param reference A reference profile.
#' @param pg Optional PG fit, used for posterior inclusion probabilities.
#' @return A list of per-locus rows and a summary.
#' @export
infermix_reference_comparison <- function(mixture, reference, pg = NULL) {
  if (is.null(reference) || !nrow(reference)) {
    return(list(available = FALSE,
                reason = "No reference profile supplied; direct comparison is unavailable."))
  }
  loci <- sort(unique(as.character(reference$Locus)), method = "radix")
  rows <- list(); ratios <- numeric(0)
  full <- 0L; partial <- 0L; absent <- 0L; seen <- 0L; total <- 0L

  for (locus in loci) {
    ref_alleles <- sort(unique(as.character(reference$Allele[reference$Locus == locus])),
                        method = "radix")
    mix_alleles <- sort(unique(as.character(mixture$Allele[mixture$Locus == locus])),
                        method = "radix")
    if (!length(mix_alleles)) next
    matched <- intersect(ref_alleles, mix_alleles)
    ratio <- if (length(ref_alleles)) length(matched) / length(ref_alleles) else NA_real_
    ratios <- c(ratios, ratio)
    total <- total + length(ref_alleles); seen <- seen + length(matched)
    if (ratio == 1) full <- full + 1L
    else if (ratio > 0) partial <- partial + 1L
    else absent <- absent + 1L

    rows[[length(rows) + 1L]] <- list(
      Locus = locus, reference_alleles = ref_alleles, mixture_alleles = mix_alleles,
      matched_alleles = matched, match_ratio = ratio,
      posterior_inclusion = if (!is.null(pg)) pg$posterior_inclusion[[locus]] else NULL)
  }

  inclusion <- if (!is.null(pg) && length(pg$posterior_inclusion)) {
    vals <- suppressWarnings(as.numeric(unlist(pg$posterior_inclusion)))
    if (length(vals)) mean(vals, na.rm = TRUE) else NULL
  } else NULL

  list(available = TRUE, rows = rows, summary = list(
    compared_loci = length(rows), reference_loci = length(loci),
    fully_represented_loci = full, partially_represented_loci = partial,
    not_represented_loci = absent,
    reference_alleles_total = total, reference_alleles_observed = seen,
    mean_match_ratio_compared = if (length(ratios)) mean(ratios, na.rm = TRUE) else NULL,
    posterior_inclusion_mean = inclusion))
}

#' Build the case conclusion
#'
#' @param comparison Output of [infermix_reference_comparison()].
#' @param lr The reference-specific likelihood ratio, if one was computed.
#' @param lr_method How that LR was derived.
#' @param lr_proxy The deterministic mixture-only proxy.
#' @return A list with a direction, an overall statement and supporting points.
#' @export
infermix_case_conclusion <- function(comparison, lr = NULL,
                                     lr_method = NULL, lr_proxy = NULL) {
  if (!isTRUE(comparison$available)) {
    return(list(title = "Case Conclusion", direction = "unavailable",
                overall = paste("No reference profile was supplied, so no",
                                "inclusion or exclusion statement can be made."),
                points = character(0)))
  }
  s <- comparison$summary
  points <- c(sprintf(paste("Uploaded reference profile overlapped the mixture at %d loci,",
                            "with %d full allele-overlap loci, %d partial-overlap loci, and",
                            "%d loci not represented in the observed mixture alleles."),
                      s$compared_loci, s$fully_represented_loci,
                      s$partially_represented_loci, s$not_represented_loci))
  if (!is.null(s$mean_match_ratio_compared)) {
    points <- c(points, sprintf("Mean allele-overlap ratio across the compared loci was %.1f%%.",
                                s$mean_match_ratio_compared * 100))
  }
  if (!is.null(s$posterior_inclusion_mean)) {
    points <- c(points, sprintf("Mean posterior inclusion probability across the compared loci was %.1f%%.",
                                s$posterior_inclusion_mean * 100))
  }

  strength <- infermix_lr_strength(lr)
  if (strength$strength %in% c("unavailable", "neutral")) {
    # Without a reference-specific LR the comparison stays descriptive. The
    # mixture-only proxy is reported for scale but is explicitly not support for
    # including or excluding this person.
    if (!is.null(lr_proxy) && is.numeric(lr_proxy) && is.finite(lr_proxy)) {
      points <- c(points, sprintf(paste("A deterministic mixture-only LR proxy of %s was calculated",
                                        "for evidence-scale context, but it was not used as support",
                                        "for including or excluding the uploaded reference."),
                                  format(lr_proxy, digits = 3, scientific = TRUE)))
    }
    return(list(title = "Case Conclusion", direction = "descriptive_only",
                overall = paste("The uploaded reference can be compared descriptively to the",
                                "mixture, but no quantitative reference-specific likelihood",
                                "ratio was available under the current model settings."),
                points = points))
  }

  direction <- if (strength$direction == "prosecution") "inclusion_supported" else "exclusion_supported"
  overall <- sprintf(
    "The uploaded reference is %s consistent with inclusion in the mixture than exclusion under the current model settings (%s; LR = %s%s).",
    if (direction == "inclusion_supported") "more" else "less",
    if (direction == "inclusion_supported") paste(strength$strength, "support")
      else paste(strength$strength, "support for exclusion"),
    format(lr, digits = 3, scientific = TRUE),
    if (!is.null(lr_method)) paste0("; method: ", lr_method) else "")
  list(title = "Case Conclusion", direction = direction, overall = overall, points = points)
}
