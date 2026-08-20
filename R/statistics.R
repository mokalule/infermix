# Deterministic population statistics.
#
# These do not involve the sampler: random match probability, combined
# probability of inclusion, and the mixture-only likelihood-ratio proxy all come
# straight from the allele frequencies.

#' Uniform-allele-frequency adjustment
#'
#' Add-one (Laplace) smoothing of allele frequencies, applied before the
#' deterministic population statistics. It keeps a rare or unobserved allele from
#' driving the random match probability to an unstably small value.
#'
#' This is deliberately *not* applied before probabilistic genotyping, which
#' models allele frequencies directly and would be biased by the flattening.
#'
#' @param freqs A frequency list from [infermix_read_freqs()].
#' @param db_size Optional reference database size. When given, frequencies are
#'   smoothed toward the database rather than by plain add-one.
#' @return The adjusted frequency list.
#' @export
infermix_uaf_adjust <- function(freqs, db_size = NULL) {
  if (!length(freqs)) return(list())
  out <- lapply(freqs, function(row) {
    n <- length(row)
    if (!n) return(NULL)
    if (!is.null(db_size) && db_size > 0) {
      (row * db_size + 1) / (db_size + n)
    } else {
      (row + 1) / (sum(row) + n)
    }
  })
  Filter(Negate(is.null), out)
}

#' Random match probability, CPI, and the mixture-only LR proxy
#'
#' @param mixture A mixture data frame.
#' @param freqs A frequency list from [infermix_read_freqs()].
#' @param theta Co-ancestry (Balding-Nichols) correction. Default 0.01.
#' @param db_size Optional reference database size for the frequency adjustment.
#' @return A list with `rmp`, `cpi` and `lr_proxy`.
#'
#' @details `lr_proxy` is a deterministic mixture-only figure. It is *not* a
#'   reference-specific likelihood ratio and must not be reported as support for
#'   including or excluding a person; use [infermix_lr()] for that.
#' @export
infermix_rmp <- function(mixture, freqs, theta = 0.01, db_size = NULL) {
  stopifnot(is.numeric(theta), length(theta) == 1L, theta >= 0, theta <= 1)
  coverage <- infermix_check_frequencies(mixture, freqs)
  supported <- mixture[mixture$Locus %in% coverage$supported_locus_names, , drop = FALSE]
  if (!nrow(supported)) {
    stop("no locus has complete allele frequency support; cannot compute ",
         "population statistics", call. = FALSE)
  }
  # Smoothing is applied here and only here: the deterministic statistics use
  # adjusted frequencies, the sampler uses the raw ones.
  adjusted <- infermix_uaf_adjust(coverage$covered_freqs, db_size = db_size)
  out <- infermix_rust_call("random_match_probability", list(
    records = .mixture_records(supported),
    allele_freqs = .freqs_for_backend(adjusted),
    theta = scalar(theta)
  ))
  c(out, list(loci_used = coverage$supported_loci, warnings = coverage$warnings))
}
