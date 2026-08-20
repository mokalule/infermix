# The reconciled likelihood-ratio strength scale.
#
# app/server.py and dnamixture/report_generator.py carried two implementations
# that disagreed; these tests pin the resolution so it cannot drift back.

test_that("the strength scale follows the standard verbal bands", {
  expect_equal(infermix_lr_strength(1e7)$strength, "very strong")
  expect_equal(infermix_lr_strength(1e5)$strength, "strong")
  expect_equal(infermix_lr_strength(1e3)$strength, "moderate")
  expect_equal(infermix_lr_strength(50)$strength, "limited-to-moderate")
  expect_equal(infermix_lr_strength(5)$strength, "limited")
})

test_that("direction follows which hypothesis the ratio favours", {
  expect_equal(infermix_lr_strength(1e7)$direction, "prosecution")
  expect_equal(infermix_lr_strength(1e-7)$direction, "defense")
  # A ratio below one is read as its reciprocal in favour of the defence.
  expect_equal(infermix_lr_strength(1e-7)$strength, "very strong")
})

test_that("LR of exactly one is neutral, not weak support", {
  # server.py bucketed this as "limited", conflating no information with weak
  # information. report_generator.py called it neutral, which is correct.
  s <- infermix_lr_strength(1)
  expect_equal(s$strength, "neutral")
  expect_equal(s$direction, "neutral")
  expect_match(infermix_lr_text(1), "neutral")
})

test_that("LR of exactly zero is infinite support for the defence", {
  # server.py called this "unavailable". Zero is a real result -- the evidence is
  # impossible under the prosecution hypothesis -- and mirrors the Inf the RMP
  # path can return.
  s <- infermix_lr_strength(0)
  expect_equal(s$direction, "defense")
  expect_equal(s$strength, "very strong")
  expect_true(is.infinite(s$evidence_ratio))
})

test_that("meaningless inputs are refused rather than bucketed", {
  for (bad in list(NULL, NA_real_, -1, character(0))) {
    expect_equal(infermix_lr_strength(bad)$strength, "unavailable")
  }
  expect_match(infermix_lr_text(NULL), "not available")
})

test_that("an infinite LR is very strong support for the prosecution", {
  s <- infermix_lr_strength(Inf)
  expect_equal(s$strength, "very strong")
  expect_equal(s$direction, "prosecution")
})

test_that("the case conclusion is descriptive when no reference-specific LR exists", {
  comparison <- list(available = TRUE, summary = list(
    compared_loci = 8L, fully_represented_loci = 8L, partially_represented_loci = 0L,
    not_represented_loci = 0L, mean_match_ratio_compared = 1))
  out <- infermix_case_conclusion(comparison, lr = NULL, lr_proxy = 1.38e6)
  expect_equal(out$direction, "descriptive_only")
  # The proxy may be shown for scale but must not read as support for inclusion.
  expect_true(any(grepl("not used as support", out$points)))
})

test_that("no reference means no inclusion or exclusion statement", {
  out <- infermix_case_conclusion(list(available = FALSE))
  expect_equal(out$direction, "unavailable")
})
