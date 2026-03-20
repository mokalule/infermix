from __future__ import annotations

import io
import json
import os
import tempfile
import unittest

from app import server
from app.server import app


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


class ServerSecurityTests(unittest.TestCase):
    def setUp(self):
        app.config["TESTING"] = True
        self.client = app.test_client()
        self._session_state_path = server.SESSION_STATE_PATH
        self._temp_dir = tempfile.TemporaryDirectory()
        server.SESSION_STATE_PATH = os.path.join(self._temp_dir.name, "session_state.json")

    def tearDown(self):
        server.SESSION_STATE_PATH = self._session_state_path
        self._temp_dir.cleanup()

    def _analysis_data(self, *, mixture_name: str = "mixture.csv", extra_fields=None):
        data = {
            "mixture": (io.BytesIO(MIXTURE_CSV.encode("utf-8")), mixture_name),
            "freqs": (io.BytesIO(json.dumps(FREQS_JSON).encode("utf-8")), "freqs.json"),
        }
        if extra_fields:
            data.update(extra_fields)
        return data

    def test_plot_endpoint_requires_json_content_type(self):
        response = self.client.post("/api/plot", data="{}", content_type="text/plain")
        self.assertEqual(response.status_code, 415)
        self.assertIn("application/json", response.get_json()["error"])

    def test_cross_origin_post_is_rejected(self):
        response = self.client.post(
            "/api/save_session",
            json={},
            headers={"Origin": "https://evil.example"},
        )
        self.assertEqual(response.status_code, 403)
        self.assertIn("Cross-origin", response.get_json()["error"])

    def test_analyze_rejects_unsupported_mixture_extension(self):
        response = self.client.post(
            "/api/analyze",
            data=self._analysis_data(mixture_name="mixture.txt"),
            content_type="multipart/form-data",
        )
        self.assertEqual(response.status_code, 400)
        self.assertIn("Allowed extensions", response.get_json()["error"])

    def test_analyze_rejects_custom_fragment_mode_without_bp_table(self):
        response = self.client.post(
            "/api/analyze",
            data=self._analysis_data(extra_fields={"frag_mode": "custom"}),
            content_type="multipart/form-data",
        )
        self.assertEqual(response.status_code, 400)
        self.assertIn("Custom fragment mode requires", response.get_json()["error"])

    def test_save_session_requires_json_object(self):
        response = self.client.post("/api/save_session", json=["not", "an", "object"])
        self.assertEqual(response.status_code, 400)
        self.assertIn("JSON body must be an object", response.get_json()["error"])

    def test_export_xlsx_neutralizes_formula_like_cells(self):
        response = self.client.post(
            "/api/export-xlsx",
            json={"table": [{"Locus": "=2+2", "Allele": "@danger", "Coverage": 10}]},
        )
        self.assertEqual(response.status_code, 200)

        from openpyxl import load_workbook

        workbook = load_workbook(io.BytesIO(response.data))
        worksheet = workbook["Mixture_Data"]
        self.assertNotEqual(worksheet["A2"].data_type, "f")
        self.assertNotEqual(worksheet["B2"].data_type, "f")

    def test_api_responses_include_security_headers(self):
        response = self.client.get("/api/health")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.headers.get("X-Content-Type-Options"), "nosniff")
        self.assertEqual(response.headers.get("Cache-Control"), "no-store")
        self.assertIn("default-src", response.headers.get("Content-Security-Policy", ""))


if __name__ == "__main__":
    unittest.main()
