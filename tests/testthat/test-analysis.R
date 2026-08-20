# The R analysis layer against the frozen Python goldens.

fixture <- function(name) file.path(golden_dir(), "fixtures", name)

test_that("input files parse, including the wide reference layout", {
  mix <- infermix_read_mixture(fixture("mixture.csv"))
  expect_equal(nrow(mix), 16L)
  expect_true(all(c("Locus", "Allele", "Coverage", "Proportion") %in% names(mix)))
  expect_type(mix$Coverage, "double")

  # Allele_1/Allele_2 must come back as one row per allele.
  ref <- infermix_read_reference(fixture("reference.csv"))
  expect_true(all(c("Locus", "Allele") %in% names(ref)))
  expect_equal(length(unique(ref$Locus)), 8L)

  freq <- infermix_read_freqs(fixture("freqs.json"))
  expect_length(freq, 8L)
  expect_type(freq[[1]], "double")
})

test_that("percent-suffixed proportions and header aliases are accepted", {
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path))
  writeLines(c("#Type,Locus,Allele,QC_Flag,Proportion,Height",
               "Mixture,D3S1358,15,Pass,70%,1400"), path)
  mix <- infermix_read_mixture(path)
  expect_equal(mix$Proportion, 70)
  expect_equal(mix$Coverage, 1400)
  expect_true("QC Flag" %in% names(mix))
})

test_that("population statistics reproduce the golden exactly", {
  # These use add-one smoothed frequencies (infermix_uaf_adjust); the sampler
  # deliberately uses the raw ones.
  g <- golden("analyze_k2_enriched")
  out <- infermix_rmp(infermix_read_mixture(fixture("mixture.csv")),
                      infermix_read_freqs(fixture("freqs.json")), theta = 0.01)
  expect_identical(out$rmp, g$rmp)
  expect_identical(out$cpi, g$cpi)
})

test_that("the deterministic interpretation reproduces the golden", {
  g <- golden("advanced_interpretation_k2", simplify = FALSE)$advanced_interpretation
  out <- infermix_advanced_interpretation(infermix_read_mixture(fixture("mixture.csv")),
                                          infermix_read_freqs(fixture("freqs.json")))
  expect_equal(out$number_of_contributors$estimated_min_contributors,
               g$number_of_contributors$estimated_min_contributors)
  expect_equal(out$complexity$complexity_label, g$complexity$complexity_label)
  expect_equal(out$complexity$combined_probability_of_exclusion,
               g$complexity$combined_probability_of_exclusion, tolerance = 1e-12)
  expect_equal(out$complexity$mean_expected_heterozygosity,
               g$complexity$mean_expected_heterozygosity, tolerance = 1e-12)
  expect_equal(out$degradation$slope, g$degradation$slope, tolerance = 1e-12)
  expect_equal(out$degradation$correlation, g$degradation$correlation, tolerance = 1e-12)
})

test_that("the two-person model declines above two contributors", {
  g <- golden("advanced_interpretation_k3_guard", simplify = FALSE)
  out <- infermix_advanced_interpretation(infermix_read_mixture(fixture("three_person_mixture.csv")),
                                          infermix_read_freqs(fixture("freqs.json")))
  expect_equal(out$number_of_contributors$estimated_min_contributors, 3L)
  expect_false(out$mixture_proportions$available)
  expect_identical(out$mixture_proportions$reason,
                   g$advanced_interpretation$mixture_proportions$reason)
  # The omission must be stated, not silently dropped from the report.
  expect_true(any(grepl("not estimated", out$headline)))
})

test_that("the full analysis reproduces the golden likelihood ratios", {
  mix <- infermix_read_mixture(fixture("mixture.csv"))
  freq <- infermix_read_freqs(fixture("freqs.json"))

  true_ref <- infermix_analyze(mix, freq, reference = infermix_read_reference(fixture("reference.csv")),
                               K = 2, iters = 2000, burn = 500, chains = 2, quiet = TRUE)
  expect_equal(true_ref$lr$lr, golden("analyze_k2_enriched")$lr, tolerance = 1e-12)
  expect_equal(true_ref$case_conclusion$direction, "inclusion_supported")

  non_ref <- infermix_analyze(mix, freq, reference = infermix_read_reference(fixture("noncontributor.csv")),
                              K = 2, iters = 2000, burn = 500, chains = 2, quiet = TRUE)
  expect_equal(non_ref$lr$lr, golden("analyze_k2_noncontributor")$lr, tolerance = 1e-12)
  expect_equal(non_ref$case_conclusion$direction, "exclusion_supported")

  # The whole point of the method: a true contributor must be separated from a
  # non-contributor by many orders of magnitude.
  expect_gt(true_ref$lr$lr / non_ref$lr$lr, 1e9)
})

test_that("reference alleles absent from the evidence are added at zero coverage", {
  # Without this the model treats an unobserved reference allele as impossible
  # rather than as dropout, collapsing a non-contributor LR by ~17 orders.
  mix <- infermix_read_mixture(fixture("mixture.csv"))
  freq <- infermix_read_freqs(fixture("freqs.json"))
  suspect <- list(D3S1358 = list(scalar("99"), scalar("99")))
  augmented <- infermix:::.augment_with_reference_alleles(mix, suspect)

  expect_equal(nrow(augmented), nrow(mix) + 1L)
  added <- augmented[augmented$Locus == "D3S1358" & augmented$Allele == "99", ]
  expect_equal(nrow(added), 1L)
  expect_equal(added$Coverage, 0)
})

test_that("the analysis runs without a reference and says so", {
  out <- infermix_analyze(infermix_read_mixture(fixture("mixture.csv")),
                          infermix_read_freqs(fixture("freqs.json")),
                          run = c("qc", "noc", "statistics", "lr"), quiet = TRUE)
  expect_false(out$comparison$available)
  expect_equal(out$case_conclusion$direction, "unavailable")
  expect_null(out$pg)
})

test_that("the run selector controls which analyses execute", {
  mix <- infermix_read_mixture(fixture("mixture.csv"))
  freq <- infermix_read_freqs(fixture("freqs.json"))

  out <- infermix_analyze(mix, freq, run = c("qc", "noc"), quiet = TRUE)
  expect_named(out$qc, c("review_column", "summary_visible_flags", "pg_visible_flags",
                         "review_include_values", "review_exclude_values",
                         "raw_rows", "summary_rows", "pg_rows"))
  expect_null(out$pg)
  expect_null(out$statistics)
  expect_null(out$advanced)

  expect_error(infermix_analyze(mix, freq, run = "nonsense", quiet = TRUE),
               "unknown analysis step")
})

test_that("frequency coverage gaps are reported rather than filled in", {
  mix <- infermix_read_mixture(fixture("mixture.csv"))
  freq <- infermix_read_freqs(fixture("freqs.json"))
  freq[["vWA"]] <- NULL          # drop a locus entirely
  freq[["FGA"]] <- freq[["FGA"]][1]  # leave an allele uncovered

  cov <- infermix_check_frequencies(mix, freq)
  expect_true("vWA" %in% cov$missing_loci)
  expect_true("vWA" %in% cov$excluded_loci)
  expect_true("FGA" %in% cov$excluded_loci)
  expect_equal(cov$supported_loci, 6L)
  expect_true(any(grepl("Skipped loci", cov$warnings)))
})

test_that("locus ordering never depends on locale collation", {
  # en_US collation reorders vWA and Y-GATA-H4 relative to byte order, which is
  # what Rust and Python both use; a locale-sorted fold would drift.
  loci <- c("vWA", "D3S1358", "Penta E", "PentaD", "SE33", "Y-GATA-H4", "D10S1248")
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", old))
  Sys.setlocale("LC_COLLATE", "en_US.UTF-8")
  expect_identical(sort(loci, method = "radix"),
                   c("D10S1248", "D3S1358", "Penta E", "PentaD", "SE33", "Y-GATA-H4", "vWA"))
})
