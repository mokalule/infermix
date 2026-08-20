# Quality-control filtering.
#
# Ported from dnamixture/qc_policy.py. Two filters exist because the thresholds
# differ by purpose: summary views hide stutter, while probabilistic genotyping
# keeps it because the model explains stutter explicitly rather than discarding it.

.REVIEW_COLUMN_ALIASES <- c("qc_review", "qc_decision", "review_status", "qc_status",
                            "reviewed_qc", "analyst_review", "peak_review",
                            "artifact_review", "artifact_status")
.SUMMARY_VISIBLE_FLAGS <- c("", "pass", "imbalance", "ok")
.PG_VISIBLE_FLAGS <- c(.SUMMARY_VISIBLE_FLAGS, "stutter", "ngstutter")
.REVIEW_INCLUDE <- c("include", "keep", "retain", "use", "accept", "accepted",
                     "reviewedinclude")
.REVIEW_EXCLUDE <- c("exclude", "drop", "remove", "reject", "filtered",
                     "confirmedartifact", "confirmedstutter", "confirmedngstutter")

.norm_flag <- function(x) gsub("_", "", .stdkey(x))

.qc_review_column <- function(df) {
  hit <- vapply(names(df), function(n) .stdkey(n) %in% .REVIEW_COLUMN_ALIASES, logical(1))
  if (any(hit)) names(df)[which(hit)[1]] else NULL
}

.review_decision <- function(values) {
  token <- vapply(values, .norm_flag, character(1), USE.NAMES = FALSE)
  out <- rep(NA_character_, length(token))
  out[token %in% .REVIEW_INCLUDE] <- "include"
  out[token %in% .REVIEW_EXCLUDE] <- "exclude"
  out
}

.qc_mask <- function(df, visible_flags) {
  flags <- if ("QC Flag" %in% names(df)) df[["QC Flag"]] else rep("Pass", nrow(df))
  flags[is.na(flags)] <- "Pass"
  mask <- vapply(flags, function(f) .norm_flag(f) %in% visible_flags, logical(1),
                 USE.NAMES = FALSE)

  review_col <- .qc_review_column(df)
  if (!is.null(review_col)) {
    decision <- .review_decision(df[[review_col]])
    # An explicit analyst decision overrides the flag in both directions.
    mask <- (mask | (!is.na(decision) & decision == "include")) &
            !(!is.na(decision) & decision == "exclude")
  }
  mask
}

#' Apply the summary quality-control filter
#'
#' Keeps rows an analyst would see in a summary table: passing peaks and
#' heterozygote imbalance, but not stutter.
#'
#' @param mixture A mixture data frame from [infermix_read_mixture()].
#' @param include_artifacts Keep every row regardless of flag.
#' @return The filtered mixture.
#' @export
infermix_qc_summary <- function(mixture, include_artifacts = FALSE) {
  if (isTRUE(include_artifacts)) return(mixture)
  mixture[.qc_mask(mixture, .SUMMARY_VISIBLE_FLAGS), , drop = FALSE]
}

#' Apply the probabilistic-genotyping quality-control filter
#'
#' Keeps stutter as well, because the PG model explains stutter rather than
#' discarding it; removing those peaks would bias the fit.
#'
#' @param mixture A mixture data frame from [infermix_read_mixture()].
#' @return The filtered mixture.
#' @export
infermix_qc_pg <- function(mixture) {
  mixture[.qc_mask(mixture, .PG_VISIBLE_FLAGS), , drop = FALSE]
}

#' Summarise the quality-control policy and its effect
#'
#' @param mixture A mixture data frame from [infermix_read_mixture()].
#' @return A list describing the policy and the row counts it produces.
#' @export
infermix_qc <- function(mixture) {
  list(
    review_column = .qc_review_column(mixture),
    summary_visible_flags = sort(.SUMMARY_VISIBLE_FLAGS, method = "radix"),
    pg_visible_flags = sort(.PG_VISIBLE_FLAGS, method = "radix"),
    review_include_values = sort(.REVIEW_INCLUDE, method = "radix"),
    review_exclude_values = sort(.REVIEW_EXCLUDE, method = "radix"),
    raw_rows = nrow(mixture),
    summary_rows = nrow(infermix_qc_summary(mixture)),
    pg_rows = nrow(infermix_qc_pg(mixture))
  )
}
