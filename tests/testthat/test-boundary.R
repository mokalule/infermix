test_that("doubles survive the JSON boundary bit-for-bit", {
  # serde_json's default float parser lands one ULP off for some faithful
  # 17-digit decimals; the Rust crate enables its float_roundtrip feature to
  # prevent that. Before the feature, ~16% of this sample was corrupted.
  set.seed(1)
  x <- c(pi, exp(1), 1 / 3,
         .Machine$double.xmax, .Machine$double.xmin, 2^-1074,
         0.1 + 0.2, -0.0, 1e-300, 1e300,
         runif(20000), rnorm(5000) * 1e12)

  round_tripped <- infermix_rust_call("echo_json", list(v = x))$v

  expect_identical(length(round_tripped), length(x))
  expect_identical(round_tripped, x)
})

test_that("non-finite values survive as tagged sentinels", {
  # random_match_probability returns Inf once the random match probability
  # underflows to zero, which happens on realistic panel sizes. serde_json emits
  # null for Inf, so it crosses as a tagged string instead.
  ids <- sprintf("L%02d", 0:29)
  records <- lapply(ids, function(id) list(scalar(id), scalar("1"), scalar(100)))
  freqs <- unbox_deep(stats::setNames(
    lapply(ids, function(id) list(`1` = 1e-40, `2` = 0.5)), ids))

  out <- infermix_rust_call("random_match_probability",
                            list(records = records, allele_freqs = freqs, theta = scalar(0)))

  expect_identical(out$rmp, 0)
  expect_true(is.infinite(out$lr_proxy))
  expect_gt(out$lr_proxy, 0)
})

test_that("non-finite input is refused rather than silently mangled", {
  # toJSON renders Inf as the string "Inf", which serde rejects with an opaque
  # type error far from the cause; fail loudly at the boundary instead.
  expect_error(
    infermix_rust_call("gamma_loglik", list(y = c(1, Inf), mu = c(1, 2), kappa = scalar(8))),
    "non-finite value"
  )
  expect_error(
    infermix_rust_call("gamma_loglik", list(y = c(1, NA_real_), mu = c(1, 2), kappa = scalar(8))),
    "non-finite value"
  )
})

test_that("a single-allele locus crosses the boundary intact", {
  # Homozygotes and dropout down to one peak are routine, and a length-one vector
  # is exactly what jsonlite's auto_unbox would silently turn into a scalar.
  out <- infermix_rust_call("prepare_pg_observations", list(
    records = list(list(scalar("D3S1358"), scalar("15"), scalar(1500))),
    allele_freqs = unbox_deep(list(D3S1358 = list(`15` = 0.25, `99` = 0.75)))
  ))

  expect_length(out$D3S1358$alleles, 1L)
  expect_identical(as.character(out$D3S1358$alleles), "15")
  expect_identical(as.numeric(out$D3S1358$y), 1500)
})

test_that("backend errors surface as catchable R conditions, not panics", {
  expect_error(
    infermix_rust_call("gamma_loglik", list(y = c(1, 2), mu = c(1, 2), kappa = scalar(-1))),
    "kappa must be > 0"
  )
  expect_error(
    infermix_rust_call("stutter_matrix", list(wrong_field = 1)),
    "invalid request JSON"
  )
  expect_error(infermix_rust_call("no_such_function"), "unknown backend function")
  # The session must still be usable afterwards.
  expect_type(infermix_backend_version(), "character")
})

test_that("scalar() rejects non-scalars", {
  expect_error(scalar(c(1, 2)), "length-one")
})
