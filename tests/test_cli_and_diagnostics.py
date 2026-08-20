"""
Regression coverage for the CLI entry point and the MCMC pooling diagnostics.

The CLI previously drifted out of sync with DNAMixtureAnalyzer (it called three
methods that no longer existed) because nothing exercised it. These tests keep the
CLI wired to the real analyzer API and pin the per-chain draw accounting.
"""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from dnamixture.mixture_analysis import DNAMixtureAnalyzer
from dnamixture.pg_diagnostics import combine_mcmc_chains
from dnamixture.rust_backend import rust_backend_info

REPO_ROOT = Path(__file__).resolve().parents[1]

MIX_ROWS = [
    ("D3S1358", "15", 70, 1400), ("D3S1358", "16", 30, 600),
    ("vWA", "17", 68, 1360), ("vWA", "18", 32, 640),
    ("FGA", "22", 71, 1420), ("FGA", "24", 29, 580),
    ("D8S1179", "13", 66, 1320), ("D8S1179", "14", 34, 680),
]


def _write_fixtures(directory: Path) -> tuple[Path, Path, Path]:
    mixture = directory / "mixture.csv"
    mixture.write_text(
        "#Type,Locus,Allele,QC Flag,Proportion,Coverage\n"
        + "".join(f"Mixture,{l},{a},Pass,{p},{c}\n" for l, a, p, c in MIX_ROWS),
        encoding="utf-8",
    )

    reference = directory / "reference.csv"
    reference.write_text(
        "#Type,Locus,Allele_1,Allele_2,QC Flag\n"
        + "".join(f"Reference,{l},{a},{a},Pass\n" for l, a, p, _ in MIX_ROWS if p > 50),
        encoding="utf-8",
    )

    freqs: dict[str, dict[str, float]] = {}
    for locus, allele, proportion, _ in MIX_ROWS:
        freqs.setdefault(locus, {})[allele] = 0.15 if proportion > 50 else 0.20
    for locus in freqs:
        freqs[locus]["99"] = 0.65
    frequencies = directory / "freqs.json"
    frequencies.write_text(json.dumps(freqs), encoding="utf-8")

    return mixture, reference, frequencies


def _run_cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "dnamixture.cli", *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        timeout=900,
    )


class CliContractTests(unittest.TestCase):
    """The CLI must only call methods that DNAMixtureAnalyzer actually exposes."""

    def test_cli_only_references_existing_analyzer_methods(self):
        for name in ("run_pg_enhanced", "run_grid_pg", "compute_probabilities",
                     "compute_advanced_interpretation", "export_results",
                     "detect_mixture", "estimate_contributor_ratio", "compare_to_suspect"):
            self.assertTrue(
                hasattr(DNAMixtureAnalyzer, name),
                f"DNAMixtureAnalyzer is missing {name}, which dnamixture/cli.py calls",
            )

    def test_removed_legacy_methods_are_not_referenced(self):
        source = (REPO_ROOT / "dnamixture" / "cli.py").read_text(encoding="utf-8")
        for stale in ("run_probabilistic_genotyping", "run_deconvolution", "generate_full_report"):
            self.assertNotIn(stale, source, f"cli.py still calls removed method {stale}")

    def test_frequency_file_is_required(self):
        with tempfile.TemporaryDirectory() as tmp:
            mixture, _, _ = _write_fixtures(Path(tmp))
            result = _run_cli("--mixture", str(mixture), "--report", str(Path(tmp) / "r.pdf"))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("--freqs", result.stderr)

    def test_missing_frequency_file_reports_cleanly(self):
        with tempfile.TemporaryDirectory() as tmp:
            mixture, _, _ = _write_fixtures(Path(tmp))
            result = _run_cli(
                "--mixture", str(mixture),
                "--freqs", str(Path(tmp) / "absent.json"),
                "--report", str(Path(tmp) / "r.pdf"),
            )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("not found", result.stderr)

    @unittest.skipUnless(rust_backend_info().get("enabled"), "Compiled Rust backend is not installed")
    def test_cli_writes_report_with_case_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            mixture, reference, frequencies = _write_fixtures(Path(tmp))
            report = Path(tmp) / "report.pdf"
            result = _run_cli(
                "--mixture", str(mixture),
                "--suspect", str(reference),
                "--freqs", str(frequencies),
                "--report", str(report),
                "--case-number", "CASE-123",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(report.exists(), "CLI did not write the report file")
            self.assertEqual(report.read_bytes()[:4], b"%PDF")

    @unittest.skipUnless(rust_backend_info().get("enabled"), "Compiled Rust backend is not installed")
    def test_cli_pg_and_deconv_paths_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            mixture, reference, frequencies = _write_fixtures(Path(tmp))
            report = Path(tmp) / "pg.pdf"
            result = _run_cli(
                "--mixture", str(mixture),
                "--suspect", str(reference),
                "--freqs", str(frequencies),
                "--report", str(report),
                "--pg", "--pg-iters", "400", "--pg-burn", "150", "--pg-chains", "2",
                "--deconv",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(report.read_bytes()[:4], b"%PDF")

    @unittest.skipUnless(rust_backend_info().get("enabled"), "Compiled Rust backend is not installed")
    def test_retired_deconv_flags_warn_instead_of_silently_applying(self):
        with tempfile.TemporaryDirectory() as tmp:
            mixture, _, frequencies = _write_fixtures(Path(tmp))
            result = _run_cli(
                "--mixture", str(mixture),
                "--freqs", str(frequencies),
                "--report", str(Path(tmp) / "d.pdf"),
                "--deconv", "--deconv-K", "3",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("--deconv-K", result.stderr)
            self.assertIn("no longer apply", result.stderr)


class ChainPoolingTests(unittest.TestCase):
    """Per-chain draw counts must be recorded before chain 0 is overwritten by pooling."""

    @staticmethod
    def _chain(value: float, draws: int) -> dict:
        trace = {
            f"{key}_mean": [value] * draws
            for key in ("loglik", "s", "d", "r_in", "rho", "delta", "kappa", "beta_cov", "beta_len")
        }
        return {"trace": trace, "posterior_samples": {}}

    def test_draws_per_chain_is_not_inflated_by_pooling(self):
        out = combine_mcmc_chains([self._chain(1.0, 200), self._chain(1.1, 200)])
        convergence = out["convergence"]
        self.assertEqual(convergence["draws_per_chain"], [200, 200])
        self.assertEqual(convergence["total_draws"], 400)

    def test_draws_per_chain_across_four_chains(self):
        chains = [self._chain(1.0 + 0.01 * i, 800) for i in range(4)]
        convergence = combine_mcmc_chains(chains)["convergence"]
        self.assertEqual(convergence["draws_per_chain"], [800, 800, 800, 800])
        self.assertEqual(convergence["total_draws"], 3200)

    def test_pooled_trace_still_contains_every_draw(self):
        out = combine_mcmc_chains([self._chain(1.0, 200), self._chain(1.1, 200)])
        self.assertEqual(len(out["trace"]["s_mean"]), 400)

    def test_single_chain_reports_no_verdict(self):
        convergence = combine_mcmc_chains([self._chain(1.0, 200)])["convergence"]
        self.assertIsNone(convergence["converged"])
        self.assertEqual(convergence["draws_per_chain"], [200])


class ConvergenceWarningTests(unittest.TestCase):
    """A non-converged fit must be flagged in the top-level warnings, not just the UI panel."""

    def setUp(self):
        from app.server import _pg_convergence_warnings
        self._warn = _pg_convergence_warnings

    def test_no_warning_when_absent_or_converged(self):
        self.assertEqual(self._warn(None), [])
        self.assertEqual(self._warn({"converged": None}), [])
        self.assertEqual(self._warn({"converged": True, "max_rhat": 1.01, "min_ess": 900.0}), [])

    def test_warns_when_not_converged(self):
        warnings = self._warn(
            {
                "converged": False,
                "max_rhat": 1.32,
                "min_ess": 45.0,
                "rhat_threshold": 1.05,
                "ess_threshold": 400.0,
                "parameters": {"beta_cov": {"ess": 45.0, "rhat": 1.32}},
            }
        )
        self.assertTrue(warnings)
        self.assertIn("did not meet the convergence criterion", warnings[0])
        self.assertIn("provisional", warnings[0])
        self.assertTrue(any("beta_cov" in w for w in warnings))


if __name__ == "__main__":
    unittest.main()
