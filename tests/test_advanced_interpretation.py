"""
Coverage for dnamixture/advanced_interpretation.py.

This module fed a public endpoint and the PDF report with no tests at all, which
is how the two-person-model-on-a-K>2-mixture behaviour went unnoticed: the
minor:major estimator and the deterministic deconvolution are two-person models
by construction, but ran on any mixture and returned a confident-looking
Major/Minor attribution regardless of contributor count.
"""
from __future__ import annotations

import unittest

import pandas as pd

from dnamixture.advanced_interpretation import (
    MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL,
    assess_degradation,
    compute_advanced_interpretation,
    deterministic_deconvolution,
    estimate_mixture_proportions,
    estimate_number_of_contributors,
    mixture_complexity,
    per_locus_diagnostics,
)


def _df(rows) -> pd.DataFrame:
    return pd.DataFrame(
        [{"Locus": l, "Allele": a, "Coverage": float(c)} for l, a, c in rows]
    )


# A clean two-person 70:30 mixture: two alleles per locus.
TWO_PERSON = [
    ("D3S1358", "15", 1400), ("D3S1358", "16", 600),
    ("vWA", "17", 1360), ("vWA", "18", 640),
    ("FGA", "22", 1420), ("FGA", "24", 580),
]

# Four alleles at every locus -> MAC gives 2 contributors, and these are the
# "gold standard" loci the proportion estimator prefers.
FOUR_ALLELE = [
    ("D3S1358", "15", 700), ("D3S1358", "16", 700), ("D3S1358", "17", 300), ("D3S1358", "18", 300),
    ("vWA", "17", 680), ("vWA", "18", 680), ("vWA", "19", 320), ("vWA", "20", 320),
]

# Six alleles at a locus -> MAC gives 3 contributors, above the two-person limit.
THREE_PERSON = [
    ("D3S1358", "14", 900), ("D3S1358", "15", 850), ("D3S1358", "16", 600),
    ("D3S1358", "17", 550), ("D3S1358", "18", 300), ("D3S1358", "19", 280),
    ("vWA", "16", 880), ("vWA", "17", 860), ("vWA", "18", 610),
    ("vWA", "19", 540), ("vWA", "20", 310), ("vWA", "21", 300),
]


class NumberOfContributorsTests(unittest.TestCase):
    def test_mac_rule_two_alleles_gives_one_contributor(self):
        out = estimate_number_of_contributors(_df(TWO_PERSON))
        self.assertEqual(out["max_alleles_at_a_locus"], 2)
        self.assertEqual(out["estimated_min_contributors"], 1)
        self.assertEqual(out["confidence"], "single-source consistent")

    def test_mac_rule_rounds_up_odd_allele_counts(self):
        # 5 alleles cannot come from 2 people, so MAC must give 3.
        rows = [("D3S1358", str(a), 500) for a in range(14, 19)]
        out = estimate_number_of_contributors(_df(rows))
        self.assertEqual(out["max_alleles_at_a_locus"], 5)
        self.assertEqual(out["estimated_min_contributors"], 3)

    def test_confidence_reflects_number_of_driving_loci(self):
        single = estimate_number_of_contributors(_df(THREE_PERSON[:6] + [("vWA", "17", 900)]))
        self.assertIn("single locus", single["confidence"])
        multi = estimate_number_of_contributors(_df(THREE_PERSON))
        self.assertEqual(multi["confidence"], "moderately supported")

    def test_empty_frame_reports_no_data(self):
        out = estimate_number_of_contributors(
            pd.DataFrame(columns=["Locus", "Allele", "Coverage"])
        )
        self.assertEqual(out["estimated_min_contributors"], 0)
        self.assertEqual(out["confidence"], "no data")


class MixtureProportionTests(unittest.TestCase):
    def test_four_allele_loci_are_the_preferred_basis(self):
        out = estimate_mixture_proportions(_df(FOUR_ALLELE))
        self.assertTrue(out["available"])
        self.assertEqual(out["basis"], "four_allele_loci")
        # D3S1358 minor = 600/2000 = 0.30; vWA minor = 640/2000 = 0.32.
        # Per-locus fractions are aggregated by median -> 0.31.
        self.assertAlmostEqual(out["minor_proportion"], 0.31, places=6)
        self.assertAlmostEqual(out["major_proportion"], 0.69, places=6)

    def test_two_allele_loci_are_not_treated_as_informative(self):
        out = estimate_mixture_proportions(_df(TWO_PERSON))
        self.assertEqual(out["basis"], "insufficient_resolution")
        self.assertTrue(all(not r["informative"] for r in out["per_locus"]))

    def test_declines_above_the_two_person_limit(self):
        out = estimate_mixture_proportions(_df(FOUR_ALLELE), estimated_contributors=3)
        self.assertFalse(out["available"])
        self.assertIn("two-person model", out["reason"])
        self.assertEqual(out["model_limit"], MAX_CONTRIBUTORS_FOR_TWO_PERSON_MODEL)
        self.assertNotIn("minor_proportion", out)

    def test_reports_at_or_below_the_limit(self):
        for k in (1, 2):
            out = estimate_mixture_proportions(_df(FOUR_ALLELE), estimated_contributors=k)
            self.assertTrue(out["available"], f"K={k} should still report")


class DeterministicDeconvolutionTests(unittest.TestCase):
    def test_attributes_alleles_to_major_and_minor(self):
        out = deterministic_deconvolution(_df(FOUR_ALLELE), minor_fraction=0.30)
        self.assertTrue(out["available"])
        self.assertEqual(out["assumed_minor_proportion"], 0.30)
        for locus in out["per_locus"]:
            self.assertTrue(locus["major_alleles"])
            self.assertTrue(locus["minor_alleles"])

    def test_declines_above_the_two_person_limit(self):
        out = deterministic_deconvolution(_df(THREE_PERSON), estimated_contributors=3)
        self.assertFalse(out["available"])
        self.assertIn("two-person model", out["reason"])
        self.assertNotIn("per_locus", out)

    def test_single_allele_locus_is_marked_shared(self):
        out = deterministic_deconvolution(_df([("D3S1358", "15", 1000)]), minor_fraction=0.3)
        self.assertTrue(out["available"])
        alleles = out["per_locus"][0]["alleles"]
        self.assertEqual(alleles[0]["assigned"], "Shared")

    def test_empty_frame_declines(self):
        self.assertFalse(deterministic_deconvolution(_df([]))["available"])


class DiagnosticsAndDegradationTests(unittest.TestCase):
    def test_peak_height_ratio_and_flags(self):
        out = per_locus_diagnostics(_df(TWO_PERSON))
        rows = {r["Locus"]: r for r in out["rows"]}
        self.assertAlmostEqual(rows["D3S1358"]["peak_height_ratio"], 600 / 1400, places=6)
        self.assertIn("imbalance", rows["D3S1358"]["flags"])
        self.assertEqual(out["summary"]["loci"], 3)

    def test_low_coverage_is_flagged(self):
        out = per_locus_diagnostics(_df([("D3S1358", "15", 10), ("D3S1358", "16", 8)]))
        self.assertIn("low_coverage", out["rows"][0]["flags"])

    def test_back_stutter_ratio_only_counts_smaller_than_parent(self):
        # allele 14 sits one repeat below 15 and is smaller -> genuine stutter
        out = per_locus_diagnostics(_df([("D3S1358", "15", 1000), ("D3S1358", "14", 80)]))
        self.assertAlmostEqual(out["rows"][0]["max_back_stutter_ratio"], 0.08, places=6)

    def test_degradation_needs_enough_points(self):
        self.assertFalse(assess_degradation(_df([("D3S1358", "15", 100)]))["available"])

    def test_degradation_detects_negative_slope(self):
        # coverage falls as repeat number (hence fragment size) rises
        rows = [("L1", "10", 2000), ("L1", "20", 1000), ("L1", "30", 500), ("L1", "40", 250)]
        out = assess_degradation(_df(rows))
        self.assertTrue(out["available"])
        self.assertLess(out["slope"], 0.0)
        self.assertLess(out["correlation"], 0.0)
        self.assertIn(out["degradation_level"], {"mild", "moderate", "severe"})


class ComplexityTests(unittest.TestCase):
    def test_two_allele_mixture_is_simple(self):
        out = mixture_complexity(_df(TWO_PERSON))
        self.assertEqual(out["complexity_index"], 0.0)
        self.assertEqual(out["complexity_label"], "single-source / simple")

    def test_multi_allelic_raises_complexity(self):
        out = mixture_complexity(_df(THREE_PERSON))
        self.assertGreater(out["complexity_index"], 0.0)
        self.assertEqual(out["multi_allelic_loci"], 2)

    def test_cpe_requires_frequencies(self):
        without = mixture_complexity(_df(TWO_PERSON))
        self.assertNotIn("combined_probability_of_exclusion", without)
        freqs = {"D3S1358": {"15": 0.25, "16": 0.20}, "vWA": {"17": 0.18, "18": 0.16},
                 "FGA": {"22": 0.15, "24": 0.20}}
        with_freqs = mixture_complexity(_df(TWO_PERSON), freqs)
        self.assertIn("combined_probability_of_exclusion", with_freqs)
        self.assertGreater(with_freqs["combined_probability_of_exclusion"], 0.0)
        self.assertEqual(with_freqs["cpe_loci_used"], 3)


class OrchestratorTests(unittest.TestCase):
    def test_full_suite_runs_on_a_two_person_mixture(self):
        out = compute_advanced_interpretation(_df(FOUR_ALLELE))
        self.assertTrue(out["available"])
        for key in ("headline", "number_of_contributors", "mixture_proportions",
                    "locus_diagnostics", "degradation", "complexity"):
            self.assertIn(key, out)
        self.assertTrue(out["mixture_proportions"]["available"])

    def test_k3_mixture_omits_the_two_person_sections(self):
        out = compute_advanced_interpretation(_df(THREE_PERSON))
        self.assertTrue(out["available"])
        self.assertEqual(out["number_of_contributors"]["estimated_min_contributors"], 3)
        self.assertFalse(out["mixture_proportions"]["available"])
        # The omission must be stated, not silently dropped from the report.
        self.assertTrue(
            any("not estimated" in point for point in out["headline"]),
            f"headline should disclose the omission: {out['headline']}",
        )

    def test_missing_columns_reported(self):
        out = compute_advanced_interpretation(pd.DataFrame([{"Locus": "D3S1358"}]))
        self.assertFalse(out["available"])
        self.assertIn("Missing required columns", out["reason"])

    def test_empty_frame_reported(self):
        self.assertFalse(compute_advanced_interpretation(pd.DataFrame())["available"])


class MalformedInputTests(unittest.TestCase):
    """
    Each estimator is part of the public composable API and is called directly,
    not only through compute_advanced_interpretation(), so none may raise on
    input that lacks the expected columns.
    """

    CASES = {
        "empty frame": pd.DataFrame(),
        "missing columns": pd.DataFrame([{"Locus": "D3S1358"}]),
        "not a dataframe": None,
    }

    def test_estimators_degrade_instead_of_raising(self):
        estimators = (
            estimate_number_of_contributors,
            estimate_mixture_proportions,
            per_locus_diagnostics,
            assess_degradation,
            mixture_complexity,
        )
        for label, frame in self.CASES.items():
            for fn in estimators:
                with self.subTest(case=label, fn=fn.__name__):
                    out = fn(frame)
                    self.assertIsInstance(out, dict)

    def test_no_contributors_inferred_from_unusable_input(self):
        for label, frame in self.CASES.items():
            with self.subTest(case=label):
                out = estimate_number_of_contributors(frame)
                self.assertEqual(out["estimated_min_contributors"], 0)
                self.assertEqual(out["loci_evaluated"], 0)


if __name__ == "__main__":
    unittest.main()
