# Numerical fidelity of the R backend against the frozen Python/Rust goldens.
#
# Both builds compile the identical native.rs / pg_full.rs, so a divergence here
# means the JSON boundary altered a value, not that the math differs.

test_that("the no-RNG unit probes reproduce the goldens exactly", {
  g <- golden("rust_units")
  alleles <- c("10", "11", "12", "13.3")

  for (mode in c("repeat", "repeat4", "repeat10", "unknown_mode")) {
    expect_identical(
      infermix_rust_call("compute_bp_length", list(
        allele = scalar("13.3"), locus = scalar("D3S1358"), frag_mode = scalar(mode))),
      g$compute_bp_length[[mode]],
      info = mode
    )
  }

  expect_identical(
    infermix_rust_call("compute_bp_length", list(
      allele = scalar("13.3"), locus = scalar("D3S1358"), frag_mode = scalar("repeat10"),
      bp_table = unbox_deep(list(D3S1358 = list(`13.3` = 213.5))))),
    g$compute_bp_length_bp_table
  )

  expect_identical(
    infermix_rust_call("gamma_loglik",
                       list(y = c(1400, 600, 12), mu = c(1350, 640, 20), kappa = scalar(8))),
    g$gamma_loglik
  )

  expect_identical(
    infermix_rust_call("genotype_indicator", list(alleles = alleles, genotype = c("11", "12"))),
    g$genotype_indicator
  )
  expect_identical(
    infermix_rust_call("genotype_indicator", list(alleles = alleles, genotype = c("11", "11"))),
    g$genotype_indicator_homozygote
  )
  expect_identical(
    infermix_rust_call("genotype_copy_number", list(alleles = alleles, genotype = c("11", "12"))),
    g$genotype_copy_number
  )
  expect_identical(
    infermix_rust_call("genotype_copy_number", list(alleles = alleles, genotype = c("11", "11"))),
    g$genotype_copy_number_homozygote
  )
})

test_that("the stutter matrix is asymmetric, so a transpose cannot pass unnoticed", {
  alleles <- c("10", "11", "12", "13.3")
  m <- infermix_rust_call("stutter_matrix", list(alleles = alleles))

  expect_identical(m, golden("rust_units")$stutter_matrix)
  expect_false(identical(m, t(m)))
})

test_that("prepare_pg_observations reproduces the golden for every locus", {
  g <- golden("rust_units")$prepare_pg_observations
  mix <- utils::read.csv(file.path(golden_dir(), "fixtures", "mixture.csv"),
                         check.names = FALSE)
  records <- lapply(seq_len(nrow(mix)), function(i)
    list(scalar(mix$Locus[i]), scalar(as.character(mix$Allele[i])), scalar(mix$Coverage[i])))

  out <- infermix_rust_call("prepare_pg_observations",
                            list(records = records, allele_freqs = golden_freqs()))

  # radix, never locale collation: en_US reorders forensic locus names such as
  # vWA and Y-GATA-H4 relative to byte order, which Rust and Python both use.
  loci <- sort(names(g), method = "radix")
  expect_identical(sort(names(out), method = "radix"), loci)
  for (locus in loci) {
    expect_identical(as.character(out[[locus]]$alleles), as.character(g[[locus]][[1]]), info = locus)
    expect_identical(as.numeric(out[[locus]]$y),         as.numeric(g[[locus]][[2]]), info = locus)
    expect_identical(as.numeric(out[[locus]]$fvec),      as.numeric(g[[locus]][[3]]), info = locus)
  }
})

test_that("random_match_probability reproduces the golden exactly", {
  g <- golden("rust_units")$random_match_probability
  mix <- utils::read.csv(file.path(golden_dir(), "fixtures", "mixture.csv"),
                         check.names = FALSE)
  records <- lapply(seq_len(nrow(mix)), function(i)
    list(scalar(mix$Locus[i]), scalar(as.character(mix$Allele[i])), scalar(mix$Coverage[i])))

  out <- infermix_rust_call("random_match_probability",
                            list(records = records, allele_freqs = golden_freqs(),
                                 theta = scalar(0.01)))

  expect_identical(out$rmp, g$rmp)
  expect_identical(out$cpi, g$cpi)
  expect_identical(out$lr_proxy, g$lr_proxy)
})

test_that("the MCMC reproduces the golden bit-for-bit at a fixed seed", {
  g <- golden("pg_fit_k2")
  freqs <- golden_freqs()
  obs <- infermix_rust_call("prepare_pg_observations",
                            list(records = as_records(pg_fit_rows), allele_freqs = freqs))
  locus_obs <- lapply(obs, function(o) list(
    alleles = as.character(o$alleles),
    y = as.numeric(o$y), fvec = as.numeric(o$fvec), s = o$s))

  out <- infermix_rust_call("run_pg_fit", list(
    locus_obs = locus_obs, allele_freqs = freqs, cfg = pg_cfg(), suspect_long = NULL))

  expect_identical(out$K, g$K)
  expect_identical(as.numeric(out$weights_mean), as.numeric(g$weights_mean))
  expect_identical(out$pg_lr, g$pg_lr)
  expect_identical(out$posterior_genotypes, g$posterior_genotypes)
  expect_identical(out$bayesian_model_stats$retained_draws, g$bayesian_model_stats$retained_draws)
  expect_identical(out$bayesian_model_stats$coverage_rmse, g$bayesian_model_stats$coverage_rmse)
  # Full traces, not just summaries: a sampler that diverges late would still
  # match on means while differing draw by draw.
  for (param in c("s", "d", "r_in", "rho", "delta", "kappa", "beta_cov", "beta_len", "loglik")) {
    key <- paste0(param, "_mean")
    expect_identical(as.numeric(out$trace[[key]]), as.numeric(g$trace[[key]]), info = key)
  }
})

test_that("the MCMC is reproducible across repeated calls at the same seed", {
  freqs <- golden_freqs()
  obs <- infermix_rust_call("prepare_pg_observations",
                            list(records = as_records(pg_fit_rows), allele_freqs = freqs))
  locus_obs <- lapply(obs, function(o) list(
    alleles = as.character(o$alleles),
    y = as.numeric(o$y), fvec = as.numeric(o$fvec), s = o$s))
  payload <- list(locus_obs = locus_obs, allele_freqs = freqs,
                  cfg = pg_cfg(iters = 400L, burn = 100L), suspect_long = NULL)

  first  <- infermix_rust_call("run_pg_fit", payload)
  second <- infermix_rust_call("run_pg_fit", payload)

  expect_identical(as.numeric(first$trace$loglik_mean), as.numeric(second$trace$loglik_mean))
  expect_identical(first$pg_lr, second$pg_lr)
})

test_that("the grid engine reproduces the golden for every locus", {
  g <- golden("grid_pg_raw", simplify = FALSE)
  freqs <- golden_freqs()
  obs <- infermix_rust_call("prepare_pg_observations",
                            list(records = as_records(pg_fit_rows), allele_freqs = freqs))
  locus_obs <- lapply(obs, function(o) list(
    alleles = as.character(o$alleles),
    y = as.numeric(o$y), fvec = as.numeric(o$fvec), s = o$s))

  out <- infermix_rust_call("run_grid_pg", list(
    locus_obs  = locus_obs,
    frag_mode  = scalar("repeat10"),
    grid_rho   = as.numeric(unlist(g$grid_rho)),
    grid_d     = as.numeric(unlist(g$grid_d)),
    grid_rin   = as.numeric(unlist(g$grid_rin)),
    grid_delta = as.numeric(unlist(g$grid_delta)),
    kappa      = scalar(as.numeric(g$kappa))
  ))

  loci <- sort(names(g$result), method = "radix")
  expect_identical(sort(names(out), method = "radix"), loci)

  for (locus in loci) {
    want <- g$result[[locus]]
    got  <- out[[locus]]
    expect_identical(nrow(got), length(want), info = locus)
    # Compare every cell of every grid row, not just the best state: a wrong
    # posterior that still happens to peak in the same place would pass otherwise.
    for (i in seq_along(want)) {
      for (key in names(want[[i]])) {
        expect_identical(got[[key]][i], as.numeric(want[[i]][[key]]),
                         info = paste(locus, i, key))
      }
    }
  }
})
