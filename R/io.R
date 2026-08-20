# Reading and normalising the three input files.
#
# Column handling mirrors app/server.py so that a file accepted by the web app
# is accepted identically here: header aliases, percent-suffixed proportions and
# the wide/long reference layouts all behave the same way.

.MIX_REQUIRED <- c("#Type", "Locus", "Allele", "QC Flag", "Proportion", "Coverage")

.stdkey <- function(x) {
  text <- tolower(trimws(as.character(x)))
  text <- gsub("[-/ ]", "_", text)
  text <- gsub("_+", "_", text)
  gsub("^_|_$", "", text)
}

.normalize_allele_header <- function(key) {
  m <- regmatches(key, regexec("^allele(?:_?([0-9]+))?$", key))[[1]]
  if (length(m) == 0L) return(NULL)
  if (is.na(m[2]) || !nzchar(m[2])) "Allele" else paste0("Allele_", as.integer(m[2]))
}

.normalize_columns <- function(df) {
  for (i in seq_along(names(df))) {
    key <- .stdkey(names(df)[i])
    allele <- .normalize_allele_header(key)
    names(df)[i] <- if (key %in% c("type", "#type")) {
      "#Type"
    } else if (key == "locus") {
      "Locus"
    } else if (!is.null(allele)) {
      allele
    } else if (key %in% c("qc_flag", "qc", "flag")) {
      "QC Flag"
    } else if (startsWith(key, "proportion")) {
      "Proportion"
    } else if (key %in% c("coverage", "height", "readcount", "reads")) {
      "Coverage"
    } else {
      names(df)[i]
    }
  }
  df
}

.parse_percent <- function(x) {
  s <- trimws(as.character(x))
  s <- sub("%$", "", s)
  suppressWarnings(as.numeric(s))
}

.require_columns <- function(df, needed, label) {
  missing <- setdiff(needed, names(df))
  if (length(missing)) {
    stop(label, " missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

.read_table <- function(path) {
  if (!file.exists(path)) stop("file not found: ", path, call. = FALSE)
  df <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                        colClasses = "character")
  .normalize_columns(df)
}

#' Read a mixture (evidence) profile
#'
#' @param path Path to a CSV with columns `#Type`, `Locus`, `Allele`,
#'   `QC Flag`, `Proportion` and `Coverage`. Header aliases accepted by the web
#'   application (`QC_Flag`, `Height`, `Reads`, ...) are normalised.
#' @return A data frame of mixture rows.
#' @export
infermix_read_mixture <- function(path) {
  df <- .read_table(path)
  .require_columns(df, .MIX_REQUIRED, "Mixture")
  df$Allele <- as.character(df$Allele)
  df$Proportion <- .parse_percent(df$Proportion)
  df$Coverage <- suppressWarnings(as.numeric(df$Coverage))
  df$Coverage[is.na(df$Coverage)] <- 0
  df
}

#' Read a reference profile
#'
#' Accepts the wide layout (`Allele_1`, `Allele_2`, ...) or the long layout
#' (one `Allele` column per row) and always returns the long form.
#'
#' @param path Path to the reference CSV.
#' @return A data frame with `Locus` and `Allele` columns.
#' @export
infermix_read_reference <- function(path) {
  df <- .read_table(path)
  .require_columns(df, c("#Type", "Locus", "QC Flag"), "Reference")

  if ("Allele" %in% names(df)) {
    df$Allele <- as.character(df$Allele)
    return(df)
  }

  allele_cols <- grep("^Allele_[0-9]+$", names(df), value = TRUE)
  if (!length(allele_cols)) {
    stop("Reference missing allele columns: expected 'Allele' or numbered ",
         "columns such as 'Allele_1' and 'Allele_2'", call. = FALSE)
  }
  # Widen to long, dropping blanks so a homozygote written as a single allele
  # does not become a phantom empty call.
  long <- do.call(rbind, lapply(allele_cols, function(col) {
    keep <- !is.na(df[[col]]) & nzchar(trimws(df[[col]]))
    if (!any(keep)) return(NULL)
    data.frame(`#Type` = df[["#Type"]][keep], Locus = df$Locus[keep],
               Allele = as.character(df[[col]][keep]),
               `QC Flag` = df[["QC Flag"]][keep],
               check.names = FALSE, stringsAsFactors = FALSE)
  }))
  long[order(long$Locus, long$Allele, method = "radix"), , drop = FALSE]
}

#' Read an allele frequency table
#'
#' @param path Path to a JSON object mapping locus to allele to frequency.
#' @return A named list of named numeric vectors.
#' @export
infermix_read_freqs <- function(path) {
  if (!file.exists(path)) stop("file not found: ", path, call. = FALSE)
  freqs <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  if (!is.list(freqs) || !length(freqs)) {
    stop("frequency file must be a non-empty JSON object mapping loci to ",
         "allele frequencies: ", path, call. = FALSE)
  }
  lapply(freqs, function(locus) vapply(locus, as.numeric, numeric(1)))
}
