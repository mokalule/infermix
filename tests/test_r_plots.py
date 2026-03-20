from __future__ import annotations

import shutil
import unittest

from app.server import app
from dnamixture.r_plot_renderer import render_plot_png
from dnamixture.report_generator import generate_report


@unittest.skipUnless(shutil.which("Rscript"), "Rscript is not installed")
class RPlotTests(unittest.TestCase):
    def setUp(self):
        app.config["TESTING"] = True
        self.client = app.test_client()

    def test_render_plot_png_returns_png_bytes(self):
        png_bytes = render_plot_png(
            "contributor_ratio",
            {
                "segments": [
                    {"label": "C1", "value": 0.62},
                    {"label": "C2", "value": 0.38},
                ],
                "ratio_label": "1.63:1",
            },
        )

        self.assertTrue(png_bytes.startswith(b"\x89PNG\r\n\x1a\n"))

    def test_api_plot_endpoint_returns_png(self):
        response = self.client.post(
            "/api/plot",
            json={
                "kind": "mixture_curve",
                "data": {
                    "series": [
                        {"Locus": "D3S1358", "MaxProp": 60.0},
                        {"Locus": "vWA", "MaxProp": 55.0},
                    ]
                },
            },
        )

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.mimetype, "image/png")
        self.assertTrue(response.data.startswith(b"\x89PNG\r\n\x1a\n"))
        response.close()

    def test_generate_report_returns_pdf_with_r_figures(self):
        results = {
            "contributors": 2,
            "ratio": 1.63,
            "contributor_proportions": {"C1": 0.62, "C2": 0.38},
            "num_loci": 2,
            "lr": 1234.5,
            "likelihood_ratio": 1234.5,
            "lr_method": "Enhanced PG",
            "lr_reference_specific": True,
            "rmp": 1.2e-6,
            "warnings": [],
            "analysis_parameters": {},
            "mixture": {
                "curve": [
                    {"Locus": "D3S1358", "MaxProp": 60.0},
                    {"Locus": "vWA", "MaxProp": 55.0},
                ],
                "table": [
                    {"Locus": "D3S1358", "Allele": "15", "Coverage": 120.0},
                    {"Locus": "D3S1358", "Allele": "16", "Coverage": 80.0},
                    {"Locus": "vWA", "Allele": "17", "Coverage": 90.0},
                    {"Locus": "vWA", "Allele": "18", "Coverage": 70.0},
                ],
            },
            "locus_summary": [
                {"locus": "D3S1358", "total_coverage": 200.0},
                {"locus": "vWA", "total_coverage": 160.0},
            ],
            "coverage_fit": [
                {
                    "Locus": "D3S1358",
                    "ObservedCoverage": 120.0,
                    "ExpectedCoverage": 115.0,
                    "DropoutProb": 0.05,
                    "FragmentLength": 101.0,
                },
                {
                    "Locus": "vWA",
                    "ObservedCoverage": 80.0,
                    "ExpectedCoverage": 84.0,
                    "DropoutProb": 0.11,
                    "FragmentLength": 115.0,
                },
            ],
            "locus_lr_contributions": [
                {"Locus": "D3S1358", "log10_lr": 1.2},
                {"Locus": "vWA", "log10_lr": 0.8},
            ],
            "case_conclusion": {
                "overall": "The uploaded reference is supported by the PG evidence.",
                "direction": "inclusion_supported",
                "points": ["This is a synthetic regression test payload."],
            },
            "pg_enhanced": {
                "K": 2,
                "weights_mean": [0.62, 0.38],
                "posterior_samples": {
                    "s": [0.91, 1.03, 0.98, 1.06],
                    "d": [0.10, 0.12, 0.15, 0.13],
                    "r_in": [0.01, 0.015, 0.012, 0.011],
                    "rho": [0.05, 0.06, 0.055, 0.058],
                },
                "trace": {},
                "posterior_genotypes": {"D3S1358": ["15/16"], "vWA": ["17/18"]},
            },
        }

        pdf_buffer = generate_report(results)
        pdf_buffer.seek(0)
        self.assertTrue(pdf_buffer.read(5).startswith(b"%PDF"))

    def test_generate_report_handles_wide_deconvolution_payload(self):
        results = {
            "contributors": 4,
            "ratio": 2.1,
            "contributor_proportions": {"C1": 0.42, "C2": 0.26, "C3": 0.19, "C4": 0.13},
            "num_loci": 2,
            "lr": 9876.5,
            "likelihood_ratio": 9876.5,
            "lr_method": "Enhanced PG",
            "lr_reference_specific": True,
            "rmp": 8.0e-7,
            "warnings": [],
            "analysis_parameters": {},
            "mixture": {
                "curve": [
                    {"Locus": "D3S1358", "MaxProp": 52.0},
                    {"Locus": "vWA", "MaxProp": 48.0},
                ],
                "table": [
                    {"Locus": "D3S1358", "Allele": "15", "Coverage": 120.0},
                    {"Locus": "D3S1358", "Allele": "16", "Coverage": 82.0},
                    {"Locus": "vWA", "Allele": "17", "Coverage": 97.0},
                    {"Locus": "vWA", "Allele": "18", "Coverage": 68.0},
                ],
            },
            "locus_summary": [
                {"locus": "D3S1358", "total_coverage": 202.0},
                {"locus": "vWA", "total_coverage": 165.0},
            ],
            "case_conclusion": {
                "overall": "This is a deconvolution layout regression test.",
                "direction": "inclusion_supported",
                "points": [],
            },
            "contributor_stats": [
                {"contributor": "C1", "mean_weight": 0.42, "mean_percent": 42.0, "q05": 0.38, "q50": 0.42, "q95": 0.47, "ratio_to_smallest": 3.23},
                {"contributor": "C2", "mean_weight": 0.26, "mean_percent": 26.0, "q05": 0.22, "q50": 0.26, "q95": 0.29, "ratio_to_smallest": 2.0},
                {"contributor": "C3", "mean_weight": 0.19, "mean_percent": 19.0, "q05": 0.16, "q50": 0.19, "q95": 0.22, "ratio_to_smallest": 1.46},
                {"contributor": "C4", "mean_weight": 0.13, "mean_percent": 13.0, "q05": 0.11, "q50": 0.13, "q95": 0.16, "ratio_to_smallest": 1.0},
            ],
            "pg_enhanced": {
                "K": 4,
                "weights_mean": [0.42, 0.26, 0.19, 0.13],
                "posterior_samples": {
                    "s": [0.91, 1.03, 0.98, 1.06],
                    "d": [0.10, 0.12, 0.15, 0.13],
                },
                "trace": {},
                "posterior_genotypes": {
                    "D3S1358": ["15/16"],
                    "vWA": ["17/18"],
                },
            },
            "deconvolution": {
                "contributor_table": [
                    {
                        "Locus": "D3S1358",
                        "contributors": [
                            {"contributor": "C1", "allele1": "15", "allele1_support": 0.91, "allele2": "16", "allele2_support": 0.87, "posterior_prob": 0.84},
                            {"contributor": "C2", "allele1": "15", "allele1_support": 0.72, "allele2": "16", "allele2_support": 0.68, "posterior_prob": 0.61},
                            {"contributor": "C3", "allele1": "14", "allele1_support": 0.55, "allele2": "15", "allele2_support": 0.58, "posterior_prob": 0.47},
                            {"contributor": "C4", "allele1": "16", "allele1_support": 0.44, "allele2": "17", "allele2_support": 0.39, "posterior_prob": 0.31},
                        ],
                        "observed_alleles": "15, 16",
                        "total_coverage": 202.0,
                        "expected_total_coverage": 198.4,
                        "fit_rmse": 4.2,
                        "mean_dropout_prob": 0.07,
                    },
                    {
                        "Locus": "vWA",
                        "contributors": [
                            {"contributor": "C1", "allele1": "17", "allele1_support": 0.89, "allele2": "18", "allele2_support": 0.85, "posterior_prob": 0.82},
                            {"contributor": "C2", "allele1": "17", "allele1_support": 0.70, "allele2": "18", "allele2_support": 0.66, "posterior_prob": 0.59},
                            {"contributor": "C3", "allele1": "16", "allele1_support": 0.53, "allele2": "17", "allele2_support": 0.57, "posterior_prob": 0.45},
                            {"contributor": "C4", "allele1": "18", "allele1_support": 0.41, "allele2": "19", "allele2_support": 0.36, "posterior_prob": 0.29},
                        ],
                        "observed_alleles": "17, 18",
                        "total_coverage": 165.0,
                        "expected_total_coverage": 162.7,
                        "fit_rmse": 3.6,
                        "mean_dropout_prob": 0.09,
                    },
                ],
                "allele_ranking": [
                    {"Locus": "D3S1358", "Rank": 1, "Allele": "15", "Coverage": 120.0, "Proportion": 0.59},
                    {"Locus": "D3S1358", "Rank": 2, "Allele": "16", "Coverage": 82.0, "Proportion": 0.41},
                    {"Locus": "vWA", "Rank": 1, "Allele": "17", "Coverage": 97.0, "Proportion": 0.59},
                    {"Locus": "vWA", "Rank": 2, "Allele": "18", "Coverage": 68.0, "Proportion": 0.41},
                ],
            },
        }

        pdf_buffer = generate_report(results)
        pdf_buffer.seek(0)
        self.assertTrue(pdf_buffer.read(5).startswith(b"%PDF"))


if __name__ == "__main__":
    unittest.main()
