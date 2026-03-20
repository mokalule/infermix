from __future__ import annotations

import os
import unittest

import pandas as pd

from dnamixture.pg_engine import PGConfig, ProbabilisticGenotyper
from dnamixture.pg_grid import run_grid_pg
from dnamixture.population_models import random_match_probability
from dnamixture.rust_backend import (
    RustBackendUnavailableError,
    reset_rust_backend_cache,
)


class RustBackendRequiredTests(unittest.TestCase):
    def setUp(self):
        self.previous_disable = os.environ.get("DNAMIXTURE_RUST_DISABLE")
        os.environ["DNAMIXTURE_RUST_DISABLE"] = "1"
        reset_rust_backend_cache()

        self.mixture_df = pd.DataFrame(
            [
                {"Locus": "D3S1358", "Allele": "15", "Coverage": 120.0, "Proportion_pct": 60.0, "QC Flag": "Pass"},
                {"Locus": "D3S1358", "Allele": "16", "Coverage": 80.0, "Proportion_pct": 40.0, "QC Flag": "Pass"},
                {"Locus": "vWA", "Allele": "17", "Coverage": 90.0, "Proportion_pct": 55.0, "QC Flag": "Pass"},
                {"Locus": "vWA", "Allele": "18", "Coverage": 70.0, "Proportion_pct": 45.0, "QC Flag": "Pass"},
            ]
        )
        self.allele_freqs = {
            "D3S1358": {"15": 0.25, "16": 0.20},
            "vWA": {"17": 0.18, "18": 0.16},
        }

    def tearDown(self):
        if self.previous_disable is None:
            os.environ.pop("DNAMIXTURE_RUST_DISABLE", None)
        else:
            os.environ["DNAMIXTURE_RUST_DISABLE"] = self.previous_disable
        reset_rust_backend_cache()

    def test_population_model_requires_backend(self):
        with self.assertRaises(RustBackendUnavailableError):
            random_match_probability(self.mixture_df, self.allele_freqs, theta=0.01)

    def test_grid_engine_requires_backend(self):
        with self.assertRaises(RustBackendUnavailableError):
            run_grid_pg(
                {
                    "D3S1358": (
                        ["15", "16"],
                        [120.0, 80.0],
                        [0.25, 0.20],
                        [[0.0, 0.0], [0.0, 0.0]],
                    )
                },
                "repeat10",
                None,
                [0.0, 0.1],
                [0.0, 0.1],
                [0.0, 0.05],
                [0.0, 0.01],
                10.0,
            )

    def test_pg_engine_requires_backend(self):
        with self.assertRaises(RustBackendUnavailableError):
            ProbabilisticGenotyper(
                self.mixture_df,
                self.allele_freqs,
                PGConfig(K=2, iters=12, burn=4, thin=2, seed=7),
            )


if __name__ == "__main__":
    unittest.main()
