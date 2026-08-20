# Deterministic, model-light interpretation layers.
#
# Ported from dnamixture/advanced_interpretation.py. Everything here is plain R
# arithmetic and runs without the compiled backend; the outputs are descriptive
# proxies that support, but never replace, the probabilistic-genotyping LR.

# The minor:major estimator and the deterministic deconvolution are two-person
# models by construction: the former reads the minor component off four-allele
# loci, the latter compares each allele's coverage share against exactly four
# expected values. Neither generalises, so above this many contributors they
# decline rather than returning a confident-looking Major/Minor attribution.
MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL <- 2L

.two_person_unavailable <- function(estimated_contributors, what) {
  list(
    available = FALSE,
    reason = paste0(
      what, " uses a two-person model and is not reported for an estimated ",
      estimated_contributors, " contributors. Use the probabilistic-genotyping ",
      "contributor weights instead."),
    estimated_min_contributors = as.integer(estimated_contributors),
    model_limit = MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL
  )
}

.valid_mixture <- function(mixture) {
  is.data.frame(mixture) && nrow(mixture) > 0 &&
    all(c("Locus", "Allele", "Coverage") %in% names(mixture))
}

# split() follows locale collation, which reorders forensic locus names (vWA and
# Y-GATA-H4 move under en_US relative to byte order). Rust and Python both sort
# by bytes, so anything that accumulates per locus must use radix ordering.
.by_locus <- function(mixture) {
  loci <- sort(unique(as.character(mixture$Locus)), method = "radix")
  stats::setNames(lapply(loci, function(l) mixture[mixture$Locus == l, , drop = FALSE]), loci)
}

.coverage_by_allele <- function(group) {
  alleles <- as.character(group$Allele)
  cov <- pmax(0, suppressWarnings(as.numeric(group$Coverage)))
  cov[is.na(cov)] <- 0
  tapply(cov, factor(alleles, levels = sort(unique(alleles), method = "radix")), sum)
}

#' Estimate the minimum number of contributors
#'
#' Uses the Maximum Allele Count rule and reports how strongly the data support
#' it: a maximum seen at several loci is firmer evidence than one driven by a
#' single locus.
#'
#' @param mixture A mixture data frame.
#' @return A list describing the estimate and its support.
#' @export
infermix_noc <- function(mixture) {
  if (!.valid_mixture(mixture)) {
    return(list(method = "Maximum Allele Count (MAC)",
                estimated_min_contributors = 0L, max_alleles_at_a_locus = 0L,
                driving_loci = character(0), loci_evaluated = 0L,
                mean_alleles_per_locus = 0, total_allele_count = 0L,
                confidence = "no data"))
  }
  groups <- .by_locus(mixture)
  counts <- vapply(groups, function(g) length(unique(as.character(g$Allele))), integer(1))
  max_alleles <- if (length(counts)) max(counts) else 0L
  driving <- sort(names(counts)[counts == max_alleles & counts > 0], method = "radix")

  confidence <- if (max_alleles <= 2L) {
    if (max_alleles > 0L) "single-source consistent" else "no data"
  } else if (length(driving) >= 3L) "well supported"
  else if (length(driving) == 2L) "moderately supported"
  else "driven by a single locus (interpret with caution)"

  list(
    method = "Maximum Allele Count (MAC)",
    estimated_min_contributors = if (max_alleles > 0L) as.integer(ceiling(max_alleles / 2)) else 0L,
    max_alleles_at_a_locus = as.integer(max_alleles),
    driving_loci = driving,
    allele_count_distribution = as.list(table(counts)),
    total_allele_count = as.integer(sum(counts)),
    mean_alleles_per_locus = if (length(counts)) mean(counts) else 0,
    loci_evaluated = length(counts),
    confidence = confidence
  )
}

#' Estimate the minor:major mixture proportion from coverage
#'
#' Four-allele loci are the informative case for a two-person mixture: both
#' contributors heterozygous with no shared allele, so the two smallest peaks are
#' the minor contributor. Two-allele loci cannot separate a heterozygous major
#' and would bias the estimate toward 0.5, so they are not used.
#'
#' @param mixture A mixture data frame.
#' @param estimated_contributors Contributor estimate; above two this declines.
#' @return A list with the proportion and its per-locus support.
#' @export
infermix_mixture_proportions <- function(mixture, estimated_contributors = NULL) {
  if (!is.null(estimated_contributors) &&
      estimated_contributors > MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL) {
    return(.two_person_unavailable(estimated_contributors, "Mixture-proportion estimation"))
  }
  if (!.valid_mixture(mixture)) {
    return(list(available = TRUE, basis = "insufficient_resolution",
                informative_loci = 0L, minor_proportion = NULL,
                major_proportion = NULL, per_locus = list(), ratio_display = NULL))
  }

  per_locus <- list(); clean <- numeric(0); coarse <- numeric(0)
  for (locus in names(.by_locus(mixture))) {
    covs <- sort(.coverage_by_allele(mixture[mixture$Locus == locus, , drop = FALSE]),
                 decreasing = TRUE)
    covs <- covs[covs > 0]
    total <- sum(covs); n <- length(covs)
    if (total <= 0 || n < 2L) next

    if (n == 4L) {
      minor <- (covs[3] + covs[4]) / total; informative <- TRUE
      clean <- c(clean, minor)
    } else if (n == 3L) {
      # One shared allele: the smallest peak approximates the minor's unshared
      # allele at about m*T/2, so the minor fraction is about 2*c3/total.
      minor <- min(0.5, 2 * covs[3] / total); informative <- TRUE
      coarse <- c(coarse, minor)
    } else {
      minor <- covs[2] / total; informative <- FALSE
    }
    minor <- max(0, min(0.5, minor))
    per_locus[[length(per_locus) + 1L]] <- list(
      Locus = locus, alleles = n, total_coverage = unname(total),
      minor_fraction = unname(minor), informative = informative,
      ratio_major_minor = if (minor > 0) unname((1 - minor) / minor) else NULL)
  }

  used <- if (length(clean)) clean else coarse
  basis <- if (length(clean)) "four_allele_loci"
           else if (length(coarse)) "three_allele_loci_approx"
           else "insufficient_resolution"
  minor <- if (length(used)) stats::median(used) else NULL

  out <- list(
    available = TRUE,
    method = "Coverage-based minor:major split (4-allele loci preferred)",
    basis = basis, informative_loci = length(used),
    minor_proportion = minor,
    major_proportion = if (!is.null(minor)) 1 - minor else NULL,
    spread = if (length(used))
      list(q05 = unname(stats::quantile(used, 0.05, type = 7)),
           q50 = unname(stats::quantile(used, 0.50, type = 7)),
           q95 = unname(stats::quantile(used, 0.95, type = 7)),
           mean = mean(used), n = length(used))
      else list(q05 = NULL, q50 = NULL, q95 = NULL, mean = NULL, n = 0L),
    per_locus = per_locus
  )
  out$ratio_display <- if (!is.null(minor) && minor > 0)
    sprintf("%.2f:1", (1 - minor) / minor) else NULL
  out
}

#' Per-locus quality diagnostics
#'
#' Peak-height ratio, back-stutter ratio, allele load and coverage, with the
#' flags an analyst would review.
#'
#' @param mixture A mixture data frame.
#' @param low_coverage_threshold Total coverage below which a locus is flagged.
#' @param phr_warning_threshold Peak-height ratio below which a two-allele locus
#'   is flagged as imbalanced.
#' @param stutter_warning_ratio Back-stutter ratio above which a locus is flagged.
#' @return A list of per-locus rows and a summary.
#' @export
infermix_locus_diagnostics <- function(mixture,
                                       low_coverage_threshold = 50,
                                       phr_warning_threshold = 0.6,
                                       stutter_warning_ratio = 0.15) {
  if (!.valid_mixture(mixture)) {
    return(list(rows = list(), summary = list(loci = 0L), flag_count = 0L))
  }
  rows <- list(); flag_count <- 0L
  for (locus in names(.by_locus(mixture))) {
    cov_map <- .coverage_by_allele(mixture[mixture$Locus == locus, , drop = FALSE])
    if (!length(cov_map)) next
    covs <- sort(cov_map, decreasing = TRUE)
    total <- sum(covs); n <- length(cov_map)
    phr <- if (n >= 2L && covs[1] > 0) unname(covs[2] / covs[1]) else NULL

    # Back-stutter: a peak one repeat below a true allele, and smaller than it.
    # If the lower peak is the larger one it is a genuine allele, not stutter, so
    # real stutter ratios lie strictly in (0, 1).
    reps <- suppressWarnings(as.numeric(names(cov_map)))
    max_stutter <- NULL
    for (i in seq_along(cov_map)) {
      if (is.na(reps[i]) || cov_map[i] <= 0) next
      parent <- which(!is.na(reps) & abs(reps - (reps[i] + 1)) < 1e-6)
      for (j in parent) {
        if (cov_map[j] > 0 && cov_map[i] < cov_map[j]) {
          ratio <- unname(cov_map[i] / cov_map[j])
          if (is.null(max_stutter) || ratio > max_stutter) max_stutter <- ratio
        }
      }
    }

    flags <- character(0)
    if (total < low_coverage_threshold) flags <- c(flags, "low_coverage")
    if (!is.null(phr) && phr < phr_warning_threshold && n == 2L) flags <- c(flags, "imbalance")
    if (!is.null(max_stutter) && max_stutter > stutter_warning_ratio) flags <- c(flags, "elevated_stutter")
    if (n > 2L) flags <- c(flags, "multi_allelic")
    flag_count <- flag_count + length(flags)

    rows[[length(rows) + 1L]] <- list(
      Locus = locus, alleles = n, total_coverage = unname(total),
      max_coverage = unname(covs[1]), min_coverage = unname(covs[length(covs)]),
      peak_height_ratio = phr, max_back_stutter_ratio = max_stutter, flags = flags)
  }
  phrs <- unlist(lapply(rows, `[[`, "peak_height_ratio"))
  stut <- unlist(lapply(rows, `[[`, "max_back_stutter_ratio"))
  has <- function(f) sum(vapply(rows, function(r) f %in% r$flags, logical(1)))
  list(rows = rows, flag_count = flag_count, summary = list(
    loci = length(rows),
    mean_peak_height_ratio = if (length(phrs)) mean(phrs) else NULL,
    min_peak_height_ratio = if (length(phrs)) min(phrs) else NULL,
    mean_back_stutter_ratio = if (length(stut)) mean(stut) else NULL,
    max_back_stutter_ratio = if (length(stut)) max(stut) else NULL,
    low_coverage_loci = has("low_coverage"),
    imbalanced_loci = has("imbalance"),
    elevated_stutter_loci = has("elevated_stutter")))
}

#' Assess template degradation
#'
#' Regresses log(coverage) on fragment size. A pronounced negative slope means
#' larger fragments have lost signal.
#'
#' @param mixture A mixture data frame.
#' @param bp_per_repeat Base pairs per repeat unit when no table is supplied.
#' @param bp_table Optional locus/allele to fragment-size lookup.
#' @return A list describing the regression and a degradation level.
#' @export
infermix_degradation <- function(mixture, bp_per_repeat = 10, bp_table = NULL) {
  if (!.valid_mixture(mixture)) {
    return(list(available = FALSE, reason = "No mixture data available.", points = 0L))
  }
  sizes <- numeric(0); logcov <- numeric(0)
  for (i in seq_len(nrow(mixture))) {
    amount <- suppressWarnings(as.numeric(mixture$Coverage[i]))
    if (is.na(amount) || amount <= 0) next
    locus <- as.character(mixture$Locus[i]); allele <- as.character(mixture$Allele[i])
    size <- NULL
    if (!is.null(bp_table) && !is.null(bp_table[[locus]]))
      size <- suppressWarnings(as.numeric(bp_table[[locus]][[allele]]))
    if (is.null(size) || !length(size) || is.na(size)) {
      rep <- suppressWarnings(as.numeric(allele))
      size <- if (!is.na(rep)) rep * bp_per_repeat else NULL
    }
    if (is.null(size) || is.na(size) || size <= 0) next
    sizes <- c(sizes, size); logcov <- c(logcov, log(amount))
  }
  if (length(sizes) < 3L) {
    return(list(available = FALSE,
                reason = "Insufficient numeric allele/coverage pairs for regression.",
                points = length(sizes)))
  }
  fit <- stats::lm(logcov ~ sizes)
  slope <- unname(stats::coef(fit)[2]); intercept <- unname(stats::coef(fit)[1])
  correlation <- if (stats::sd(sizes) > 0 && stats::sd(logcov) > 0)
    stats::cor(sizes, logcov) else 0
  retention <- exp(slope * 100)
  level <- if (slope >= -1e-4) "none"
           else if (retention >= 0.7) "mild"
           else if (retention >= 0.4) "moderate" else "severe"
  list(available = TRUE, model = "log(coverage) ~ fragment_size (OLS)",
       slope = slope, intercept = intercept, correlation = correlation,
       retention_per_100bp = retention, degradation_level = level,
       points = length(sizes),
       size_basis = if (!is.null(bp_table)) "bp_table" else paste0("repeat*", bp_per_repeat, "bp"))
}

#' Summarise mixture complexity and informativeness
#'
#' @param mixture A mixture data frame.
#' @param freqs Optional frequency list; enables expected heterozygosity and the
#'   combined probability of exclusion.
#' @return A list of complexity measures.
#' @export
infermix_complexity <- function(mixture, freqs = NULL) {
  if (!.valid_mixture(mixture)) return(list(loci = 0L, complexity_index = 0))
  groups <- .by_locus(mixture)
  counts <- integer(0); het <- numeric(0)
  cpi_include <- 1; cpi_loci <- 0L
  for (locus in names(groups)) {
    observed <- sort(unique(as.character(groups[[locus]]$Allele)), method = "radix")
    if (!length(observed)) next
    counts <- c(counts, length(observed))
    if (!is.null(freqs) && !is.null(freqs[[locus]])) {
      row <- freqs[[locus]]
      het <- c(het, max(0, 1 - sum(as.numeric(row)^2)))
      seen <- min(1, max(0, sum(as.numeric(row[observed]), na.rm = TRUE)))
      cpi_include <- cpi_include * seen^2
      cpi_loci <- cpi_loci + 1L
    }
  }
  loci <- length(counts)
  multi <- sum(counts > 2L)
  mean_alleles <- if (loci) mean(counts) else 0
  load_component <- max(0, (mean_alleles - 2) / 4)
  index <- min(1, 0.5 * (if (loci) multi / loci else 0) + 0.5 * load_component)
  label <- if (index <= 0) "single-source / simple"
           else if (index < 0.25) "low complexity"
           else if (index < 0.5) "moderate complexity"
           else if (index < 0.75) "high complexity" else "very high complexity"
  out <- list(loci = loci, mean_alleles_per_locus = mean_alleles,
              max_alleles_per_locus = if (loci) max(counts) else 0L,
              multi_allelic_loci = multi,
              multi_allelic_fraction = if (loci) multi / loci else 0,
              complexity_index = index, complexity_label = label)
  if (length(het)) {
    out$mean_expected_heterozygosity <- mean(het)
    out$informative_loci <- length(het)
  }
  if (cpi_loci > 0L) {
    out$combined_probability_of_exclusion <- 1 - cpi_include
    out$combined_probability_of_inclusion <- cpi_include
    out$cpe_loci_used <- cpi_loci
    out$cpe_method <- "RMNE: CPE = 1 - prod((sum observed allele freqs)^2)"
  }
  out
}

#' Run the full deterministic interpretation suite
#'
#' @param mixture A mixture data frame.
#' @param freqs Optional frequency list.
#' @param bp_table Optional fragment-size lookup.
#' @param bp_per_repeat Base pairs per repeat unit.
#' @return A list holding every deterministic interpretation section.
#' @export
infermix_advanced_interpretation <- function(mixture, freqs = NULL,
                                             bp_table = NULL, bp_per_repeat = 10) {
  if (!.valid_mixture(mixture)) {
    return(list(available = FALSE, reason = "No mixture data available."))
  }
  noc <- infermix_noc(mixture)
  proportions <- infermix_mixture_proportions(
    mixture, estimated_contributors = noc$estimated_min_contributors)
  complexity <- infermix_complexity(mixture, freqs)
  degradation <- infermix_degradation(mixture, bp_per_repeat = bp_per_repeat, bp_table = bp_table)

  headline <- character(0)
  if (noc$estimated_min_contributors > 0)
    headline <- c(headline, sprintf(
      "Estimated minimum of %d contributor(s) by Maximum Allele Count (%s).",
      noc$estimated_min_contributors, noc$confidence))
  if (!is.null(proportions$ratio_display) && !is.null(proportions$minor_proportion)) {
    headline <- c(headline, sprintf(
      "Approximate mixture ratio %s (minor component ~%.1f%% of template).",
      proportions$ratio_display, proportions$minor_proportion * 100))
  } else if (isFALSE(proportions$available)) {
    # State the omission; a silent gap in a forensic report is worse than a note.
    headline <- c(headline, paste0(
      "Minor:major mixture proportion was not estimated: ", proportions$reason))
  }
  if (!is.null(complexity$complexity_label))
    headline <- c(headline, sprintf("Mixture complexity assessed as %s.", complexity$complexity_label))
  if (!is.null(complexity$combined_probability_of_exclusion))
    headline <- c(headline, sprintf("Combined probability of exclusion (RMNE) = %.6g.",
                                    complexity$combined_probability_of_exclusion))
  if (isTRUE(degradation$available)) {
    headline <- c(headline, if (degradation$degradation_level != "none")
      sprintf("Template degradation appears %s (signal retention ~%.0f%% per 100 bp).",
              degradation$degradation_level, degradation$retention_per_100bp * 100)
      else "No appreciable template degradation detected.")
  }

  list(available = TRUE, headline = headline, number_of_contributors = noc,
       mixture_proportions = proportions,
       locus_diagnostics = infermix_locus_diagnostics(mixture),
       degradation = degradation, complexity = complexity)
}
