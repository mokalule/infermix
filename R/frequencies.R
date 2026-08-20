# Allele-frequency validation.
#
# InferMix computes frequency-backed statistics only from uploaded population
# data and never substitutes synthesised frequencies: a fabricated frequency
# silently changes a likelihood ratio. Loci the frequency file does not fully
# cover are therefore excluded from those calculations and reported, rather than
# being filled in.

#' Assess how well a frequency table covers the observed data
#'
#' @param mixture A mixture data frame.
#' @param freqs A frequency list from [infermix_read_freqs()].
#' @param reference Optional reference profile, also checked for coverage.
#' @return A list describing supported and excluded loci, missing alleles, and
#'   the frequency table restricted to fully supported loci.
#' @export
infermix_check_frequencies <- function(mixture, freqs, reference = NULL) {
  loci <- sort(unique(as.character(mixture$Locus)), method = "radix")

  needed <- lapply(loci, function(locus) {
    alleles <- as.character(mixture$Allele[mixture$Locus == locus])
    if (!is.null(reference)) {
      alleles <- c(alleles, as.character(reference$Allele[reference$Locus == locus]))
    }
    sort(unique(alleles), method = "radix")
  })
  names(needed) <- loci

  missing_loci <- character(0)
  skipped_empty <- character(0)
  missing_alleles <- character(0)
  supported <- character(0)

  for (locus in loci) {
    row <- freqs[[locus]]
    if (is.null(row)) {
      missing_loci <- c(missing_loci, locus)
      next
    }
    if (!length(row)) {
      # An empty object for a locus is a data-entry slip, not a statement that
      # every allele has zero frequency; treat it as absent and say so.
      skipped_empty <- c(skipped_empty, locus)
      next
    }
    absent <- setdiff(needed[[locus]], names(row))
    if (length(absent)) {
      missing_alleles <- c(missing_alleles, paste0(locus, ":", absent))
      next
    }
    supported <- c(supported, locus)
  }

  excluded <- sort(setdiff(loci, supported), method = "radix")
  warnings <- character(0)
  if (length(excluded)) {
    warnings <- c(warnings, paste0(
      "Skipped loci without complete allele frequency support: ",
      paste(excluded, collapse = ", "),
      ". Frequency-backed statistics are computed from the remaining ",
      length(supported), " loci."))
  }
  if (length(skipped_empty)) {
    warnings <- c(warnings, paste0(
      "Ignored empty allele frequency entries for: ",
      paste(skipped_empty, collapse = ", "), "."))
  }

  list(
    input_loci = length(loci),
    supported_loci = length(supported),
    supported_locus_names = supported,
    excluded_loci = excluded,
    missing_loci = sort(missing_loci, method = "radix"),
    missing_alleles = sort(missing_alleles, method = "radix"),
    skipped_empty_frequency_loci = sort(skipped_empty, method = "radix"),
    covered_freqs = freqs[supported],
    warnings = warnings
  )
}

.freqs_for_backend <- function(freqs) {
  unbox_deep(lapply(freqs, as.list))
}

.mixture_records <- function(mixture) {
  lapply(seq_len(nrow(mixture)), function(i) {
    list(scalar(as.character(mixture$Locus[i])),
         scalar(as.character(mixture$Allele[i])),
         scalar(as.numeric(mixture$Coverage[i])))
  })
}
