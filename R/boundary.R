# The R <-> Rust JSON boundary.
#
# Every call into the compiled backend goes through infermix_rust_call(). Routing
# it through one place is deliberate: the encoding has three sharp edges that are
# silent when you get them wrong, and all three were measured on this stack rather
# than assumed.
#
#   1. Precision. jsonlite's default `digits = 4` truncates, and `digits = NA`
#      emits only 15 significant digits -- neither round-trips a double. Measured:
#      identical() after a round trip is FALSE at 4, NA and 15, and TRUE from 16
#      up. We use 17, the documented round-trip width for IEEE754 doubles.
#      Note `digits` counts DECIMAL PLACES, not significant digits; `digits = NA`
#      is worse, not better, and additionally rounds .Machine$double.xmax up past
#      the representable range so the backend rejects it outright.
#      This only holds because the Rust side enables serde_json's
#      `float_roundtrip` feature. Its default parser is a fast path that lands one
#      ULP off for some faithful 17-digit decimals -- measured at ~16% of a
#      25,000-value sample before the feature was turned on.
#
#   2. Non-finite values. toJSON() renders Inf/NaN/NA as the JSON *strings*
#      "Inf"/"NaN"/"NA", which serde rejects outright when reading a float; and
#      serde_json cannot emit Inf at all, silently writing null instead. That is
#      not hypothetical: random_match_probability() returns Inf once the random
#      match probability underflows to zero, which happens on realistic panels
#      (20 loci -> 1e-240, 30 loci -> exactly 0 -> Inf). Losing it would flip the
#      reported conclusion, so the backend tags non-finite values and we decode
#      them here.
#
#   3. Scalar vs length-one vector. R has no scalar type, so `auto_unbox = TRUE`
#      cannot tell `3` from `c(3)` and would unbox a genuine one-element vector.
#      A locus with a single observed allele -- a homozygote, or dropout down to
#      one peak -- is routine forensic data and would then fail to deserialise as
#      Vec<String>. We therefore never auto-unbox: callers mark scalars with
#      scalar() and every vector field stays an array.

.RUST_SENTINELS <- c(`__Inf__` = Inf, `__-Inf__` = -Inf, `__NaN__` = NaN)

#' Mark a value as a JSON scalar rather than a length-one array
#'
#' Wrap configuration scalars (`K`, `iters`, `theta`, ...) with this. Vector
#' fields must be left alone so they always serialise as arrays.
#'
#' @param x A length-one value.
#' @return The value marked for scalar serialisation.
#' @export
scalar <- function(x) {
  if (length(x) != 1L) {
    stop("scalar() expects a length-one value, got length ", length(x), call. = FALSE)
  }
  jsonlite::unbox(x)
}

#' Recursively mark every length-one leaf as a JSON scalar
#'
#' For nested maps whose leaves are all scalars by definition -- allele
#' frequencies (`locus -> allele -> f64`) and base-pair tables -- where marking
#' each leaf by hand would be unreadable.
#'
#' Do not use this on a structure that can legitimately hold a length-one
#' *vector*: it cannot tell the two apart, which is the same ambiguity that makes
#' jsonlite's `auto_unbox = TRUE` unsafe here. For those fields leave the vector
#' alone so it serialises as an array.
#'
#' @param x A nested list of scalar leaves.
#' @return The structure with length-one atomic leaves marked as scalars.
#' @export
unbox_deep <- function(x) {
  if (is.list(x)) {
    return(lapply(x, unbox_deep))
  }
  if (is.atomic(x) && length(x) == 1L && is.null(dim(x))) {
    return(jsonlite::unbox(x))
  }
  x
}

.assert_finite <- function(x, path = "payload") {
  if (is.list(x)) {
    nms <- names(x)
    for (i in seq_along(x)) {
      label <- if (!is.null(nms) && nzchar(nms[i])) paste0(path, "$", nms[i]) else paste0(path, "[[", i, "]]")
      .assert_finite(x[[i]], label)
    }
  } else if (is.numeric(x) && length(x) && !all(is.finite(x))) {
    # Refuse rather than let jsonlite emit "Inf"/"NA" strings that serde would
    # reject with an opaque type error far from the actual cause.
    stop(
      "non-finite value in ", path,
      " (", paste(unique(x[!is.finite(x)]), collapse = ", "), ")",
      "; the backend accepts only finite numbers here",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Serialise an R payload for the Rust backend
#' @noRd
to_rust_json <- function(payload) {
  .assert_finite(payload)
  as.character(jsonlite::toJSON(
    payload,
    digits = 17,       # round-trip width for a double; NA and 15 both lose bits
    auto_unbox = FALSE, # see note 3 above
    null = "null",
    na = "null"
  ))
}

.decode_sentinels <- function(x) {
  if (is.list(x)) {
    out <- lapply(x, .decode_sentinels)
    # Restore class, names and row.names. jsonlite simplifies a JSON array of
    # objects into a data.frame, and a bare lapply() would silently demote it to
    # a plain list -- which is how every table-shaped response lost its shape.
    attributes(out) <- attributes(x)
    return(out)
  }
  if (is.character(x) && length(x)) {
    hit <- x %in% names(.RUST_SENTINELS)
    if (any(hit)) {
      # A numeric array containing a tagged value arrives as character, because
      # JSON arrays are homogeneous once one element is a string. Restore it.
      out <- suppressWarnings(as.numeric(x))
      out[hit] <- unname(.RUST_SENTINELS[x[hit]])
      if (!any(is.na(out) & !is.na(x) & !hit)) {
        return(out)
      }
    }
  }
  x
}

#' Parse a Rust response back into R
#' @noRd
from_rust_json <- function(txt) {
  .decode_sentinels(jsonlite::fromJSON(txt, simplifyVector = TRUE))
}

#' Call a function in the compiled Rust backend
#'
#' Encodes `payload`, dispatches to the named backend function, and decodes the
#' response. This is the only supported route into the compiled code.
#'
#' @param fn Name of the backend function, e.g. `"run_pg_fit"`.
#' @param payload A named list. Mark scalars with `scalar()`.
#' @param raw If `TRUE`, return the undecoded JSON string.
#' @return The decoded response, or the raw JSON when `raw = TRUE`.
#' @export
infermix_rust_call <- function(fn, payload = list(), raw = FALSE) {
  handlers <- list(
    compute_bp_length          = infermix_compute_bp_length,
    gamma_loglik               = infermix_gamma_loglik,
    genotype_indicator         = infermix_genotype_indicator,
    genotype_copy_number       = infermix_genotype_copy_number,
    stutter_matrix             = infermix_stutter_matrix,
    prior_any_contributor_match = infermix_prior_any_contributor_match,
    prepare_pg_observations    = infermix_prepare_pg_observations,
    random_match_probability   = infermix_random_match_probability,
    run_grid_pg                = infermix_run_grid_pg,
    pg_locus_state             = infermix_pg_locus_state,
    run_pg_fit                 = infermix_run_pg_fit,
    echo_json                  = infermix_echo_json
  )
  handler <- handlers[[fn]]
  if (is.null(handler)) {
    stop("unknown backend function '", fn, "'; expected one of: ",
         paste(names(handlers), collapse = ", "), call. = FALSE)
  }
  out <- handler(to_rust_json(payload))
  if (isTRUE(raw)) {
    return(out)
  }
  decoded <- from_rust_json(out)
  # The backend reports failures as data rather than by returning Err: extendr
  # 0.7 panics when converting an Err into an R object, which would abort the
  # session instead of raising a catchable condition.
  if (is.list(decoded) && !is.null(decoded[["__error__"]])) {
    stop("infermix backend (", fn, "): ", decoded[["__error__"]], call. = FALSE)
  }
  decoded
}

#' Report on the compiled backend
#'
#' @return A list with the backend version and the available functions.
#' @export
infermix_backend_info <- function() {
  list(
    version = infermix_backend_version(),
    functions = c(
      "compute_bp_length", "gamma_loglik", "genotype_indicator",
      "genotype_copy_number", "stutter_matrix", "prior_any_contributor_match",
      "prepare_pg_observations", "random_match_probability", "run_grid_pg",
      "pg_locus_state", "run_pg_fit", "echo_json"
    )
  )
}
