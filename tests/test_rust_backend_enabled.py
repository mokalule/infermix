from __future__ import annotations

import io
import json
import unittest

import pandas as pd

from app.server import app
from dnamixture.mixture_analysis import DNAMixtureAnalyzer
from dnamixture.pg_engine import PGConfig, ProbabilisticGenotyper
from dnamixture.pg_grid import run_grid_pg
from dnamixture.population_models import random_match_probability
from dnamixture.rust_backend import rust_backend_info


@unittest.skipUnless(rust_backend_info().get("enabled"), "Compiled Rust backend is not installed")
class RustBackendEnabledTests(unittest.TestCase):
    def setUp(self):
        app.config["TESTING"] = True
        self.client = app.test_client()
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

    def test_population_model_uses_compiled_backend(self):
        info = rust_backend_info()
        self.assertTrue(info["features"]["random_match_probability"])
        rmp, cpi, lr_proxy = random_match_probability(self.mixture_df, self.allele_freqs, theta=0.01)
        self.assertGreater(rmp, 0.0)
        self.assertGreater(lr_proxy, 0.0)
        self.assertGreaterEqual(cpi, 0.0)

    def test_grid_engine_uses_compiled_backend(self):
        pg = ProbabilisticGenotyper(
            self.mixture_df,
            self.allele_freqs,
            PGConfig(K=2, iters=8, burn=2, thin=2, seed=11),
        )
        out = run_grid_pg(
            pg.obs,
            "repeat10",
            None,
            [0.0, 0.1],
            [0.0, 0.1],
            [0.0, 0.05],
            [0.0, 0.01],
            10.0,
        )
        self.assertEqual(sorted(out.keys()), ["D3S1358", "vWA"])

    def test_pg_engine_uses_compiled_backend(self):
        pg = ProbabilisticGenotyper(
            self.mixture_df,
            self.allele_freqs,
            PGConfig(K=2, iters=12, burn=4, thin=2, seed=7),
        )
        out = pg.fit()
        self.assertTrue(out["compute_backend"]["enabled"])
        self.assertTrue(out["compute_backend"]["features"]["run_pg_fit_json"])
        self.assertEqual(out["K"], 2)
        self.assertIn("trace", out)
        self.assertTrue(out["trace"]["loglik_mean"])

    def test_auto_k_uses_evidence_inferred_candidate_range(self):
        mixture_df = pd.DataFrame(
            [
                {"Locus": "D3S1358", "Allele": "10", "Coverage": 70.0, "Proportion_pct": 18.0, "QC Flag": "Pass"},
                {"Locus": "D3S1358", "Allele": "11", "Coverage": 68.0, "Proportion_pct": 17.0, "QC Flag": "Pass"},
                {"Locus": "D3S1358", "Allele": "12", "Coverage": 62.0, "Proportion_pct": 16.0, "QC Flag": "Pass"},
                {"Locus": "D3S1358", "Allele": "13", "Coverage": 57.0, "Proportion_pct": 15.0, "QC Flag": "Pass"},
                {"Locus": "D3S1358", "Allele": "14", "Coverage": 51.0, "Proportion_pct": 13.0, "QC Flag": "Pass"},
                {"Locus": "D3S1358", "Allele": "15", "Coverage": 44.0, "Proportion_pct": 11.0, "QC Flag": "Pass"},
                {"Locus": "vWA", "Allele": "16", "Coverage": 66.0, "Proportion_pct": 31.0, "QC Flag": "Pass"},
                {"Locus": "vWA", "Allele": "17", "Coverage": 58.0, "Proportion_pct": 27.0, "QC Flag": "Pass"},
                {"Locus": "vWA", "Allele": "18", "Coverage": 49.0, "Proportion_pct": 23.0, "QC Flag": "Pass"},
                {"Locus": "vWA", "Allele": "19", "Coverage": 41.0, "Proportion_pct": 19.0, "QC Flag": "Pass"},
            ]
        )
        allele_freqs = {
            "D3S1358": {
                "10": 0.10,
                "11": 0.11,
                "12": 0.12,
                "13": 0.13,
                "14": 0.14,
                "15": 0.15,
            },
            "vWA": {
                "16": 0.16,
                "17": 0.17,
                "18": 0.18,
                "19": 0.19,
            },
        }

        analyzer = DNAMixtureAnalyzer(mixture_df)
        analyzer.detect_mixture()
        analyzer.estimate_contributor_ratio()
        out = analyzer.run_pg_enhanced(
            allele_freqs=allele_freqs,
            K="auto",
            iters=24,
            burn=6,
            thin=3,
            seed=19,
        )

        self.assertEqual(out["selection_mode"], "auto")
        self.assertEqual(out["K_requested"], "auto")
        self.assertEqual(out["model_selection"]["candidate_source"], "evidence_inferred")
        self.assertEqual(out["model_selection"]["candidate_Ks"], [2, 3, 4])
        self.assertIn(out["model_selection"]["selected_K"], [2, 3, 4])
        self.assertTrue(any(candidate.get("status") == "ok" for candidate in out["model_selection"]["candidates"]))

    def test_api_auto_k_uses_inferred_candidates(self):
        mixture_csv = """#Type,Locus,Allele,QC Flag,Proportion,Coverage
Mixture,D3S1358,10,Pass,18,70
Mixture,D3S1358,11,Pass,17,68
Mixture,D3S1358,12,Pass,16,62
Mixture,D3S1358,13,Pass,15,57
Mixture,D3S1358,14,Pass,13,51
Mixture,D3S1358,15,Pass,11,44
Mixture,vWA,16,Pass,31,66
Mixture,vWA,17,Pass,27,58
Mixture,vWA,18,Pass,23,49
Mixture,vWA,19,Pass,19,41
"""
        freqs = {
            "D3S1358": {"10": 0.10, "11": 0.11, "12": 0.12, "13": 0.13, "14": 0.14, "15": 0.15},
            "vWA": {"16": 0.16, "17": 0.17, "18": 0.18, "19": 0.19},
        }

        response = self.client.post(
            "/api/analyze",
            data={
                "mixture": (io.BytesIO(mixture_csv.encode("utf-8")), "mixture.csv"),
                "freqs": (io.BytesIO(json.dumps(freqs).encode("utf-8")), "freqs.json"),
                "run_pg_enhanced": "true",
                "pg_enh_K": "auto",
                "pg_enh_iters": "24",
                "pg_enh_burn": "6",
                "pg_enh_thin": "3",
                "pg_enh_seed": "19",
            },
            content_type="multipart/form-data",
        )

        self.assertEqual(response.status_code, 200)
        payload = response.get_json()
        model_selection = (payload.get("pg_enhanced") or {}).get("model_selection") or {}
        self.assertEqual(model_selection.get("candidate_source"), "evidence_inferred")
        self.assertEqual(model_selection.get("candidate_Ks"), [2, 3, 4])
        self.assertIn(model_selection.get("selected_K"), [2, 3, 4])


if __name__ == "__main__":
    unittest.main()
