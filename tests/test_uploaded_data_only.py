from __future__ import annotations

import io
import json
import unittest

import pandas as pd

from app.server import app
from dnamixture.mixture_analysis import DNAMixtureAnalyzer
from dnamixture.rust_backend import rust_backend_info


MIXTURE_CSV = """#Type,Locus,Allele,QC Flag,Proportion,Coverage
Mixture,D3S1358,15,Pass,60,120
Mixture,D3S1358,16,Pass,40,80
Mixture,vWA,17,Pass,55,90
Mixture,vWA,18,Pass,45,70
"""

FREQS_JSON = {
    "D3S1358": {"15": 0.25, "16": 0.20},
    "vWA": {"17": 0.18, "18": 0.16},
}


class UploadedDataOnlyTests(unittest.TestCase):
    def setUp(self):
        app.config["TESTING"] = True
        self.client = app.test_client()
        self.mixture_df = pd.DataFrame(
            [
                {"#Type": "Mixture", "Locus": "D3S1358", "Allele": "15", "QC Flag": "Pass", "Proportion": 60.0, "Coverage": 120.0},
                {"#Type": "Mixture", "Locus": "D3S1358", "Allele": "16", "QC Flag": "Pass", "Proportion": 40.0, "Coverage": 80.0},
                {"#Type": "Mixture", "Locus": "vWA", "Allele": "17", "QC Flag": "Pass", "Proportion": 55.0, "Coverage": 90.0},
                {"#Type": "Mixture", "Locus": "vWA", "Allele": "18", "QC Flag": "Pass", "Proportion": 45.0, "Coverage": 70.0},
            ]
        )

    def _multipart(self, *, include_freqs: bool = True, freq_payload=None):
        data = {
            "mixture": (io.BytesIO(MIXTURE_CSV.encode("utf-8")), "mixture.csv"),
        }
        if include_freqs:
            payload = FREQS_JSON if freq_payload is None else freq_payload
            data["freqs"] = (
                io.BytesIO(json.dumps(payload).encode("utf-8")),
                "freqs.json",
            )
        return data

    def test_analyzer_requires_uploaded_frequency_data(self):
        analyzer = DNAMixtureAnalyzer(self.mixture_df)
        with self.assertRaisesRegex(ValueError, "Allele frequency data is required"):
            analyzer.compute_probabilities(allele_freqs=None)

    def test_api_rejects_analysis_without_frequency_upload(self):
        response = self.client.post(
            "/api/analyze",
            data=self._multipart(include_freqs=False),
            content_type="multipart/form-data",
        )

        self.assertEqual(response.status_code, 400)
        payload = response.get_json()
        self.assertIn("frequency file", payload["error"].lower())

    def test_api_skips_loci_without_frequency_coverage(self):
        response = self.client.post(
            "/api/analyze",
            data=self._multipart(freq_payload={"D3S1358": {"15": 0.25, "16": 0.20}}),
            content_type="multipart/form-data",
        )

        self.assertEqual(response.status_code, 200)
        payload = response.get_json()
        self.assertEqual(payload["num_loci"], 1)
        self.assertEqual(payload["frequency_coverage"]["supported_loci"], 1)
        self.assertIn("vWA", payload["frequency_coverage"]["excluded_loci"])
        self.assertTrue(
            any("skipped loci" in warning.lower() for warning in payload["warnings"])
        )

    def test_api_skips_empty_frequency_locus_entries(self):
        response = self.client.post(
            "/api/analyze",
            data=self._multipart(
                freq_payload={
                    "D3S1358": {"15": 0.25, "16": 0.20},
                    "vWA": {},
                }
            ),
            content_type="multipart/form-data",
        )

        self.assertEqual(response.status_code, 200)
        payload = response.get_json()
        self.assertEqual(payload["num_loci"], 1)
        self.assertIn("vWA", payload["frequency_coverage"]["excluded_loci"])
        self.assertIn("vWA", payload["frequency_coverage"]["skipped_empty_frequency_loci"])
        self.assertTrue(
            any("ignored empty allele frequency entries" in warning.lower() for warning in payload["warnings"])
        )

    def test_template_endpoints_return_schema_files(self):
        checks = {
            "/api/template/mixture": "#Type,Locus,Allele,QC Flag,Proportion,Coverage",
            "/api/template/reference": "#Type,Locus,Allele_1,Allele_2,QC Flag",
            "/api/template/frequency": "{}",
        }

        for path, expected in checks.items():
            response = self.client.get(path)
            self.assertEqual(response.status_code, 200, path)
            self.assertIn(expected, response.get_data(as_text=True))
            response.close()

    def test_unknown_template_returns_404(self):
        response = self.client.get("/api/template/not-a-template")
        self.assertEqual(response.status_code, 404)

    @unittest.skipUnless(rust_backend_info().get("enabled"), "Compiled Rust backend is not installed")
    def test_api_does_not_derive_reference_when_none_uploaded(self):
        response = self.client.post(
            "/api/analyze",
            data=self._multipart(),
            content_type="multipart/form-data",
        )

        self.assertEqual(response.status_code, 200)
        payload = response.get_json()
        self.assertIsNone(payload["analysis_parameters"]["files"]["reference_source"])
        self.assertFalse(payload["reference_comparison"]["available"])
        self.assertEqual(payload["case_conclusion"]["direction"], "unavailable")


if __name__ == "__main__":
    unittest.main()
