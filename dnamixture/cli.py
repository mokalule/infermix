# dnamixture/dnamixture/cli.py
import argparse
import json
import os
import sys
import pandas as pd
from dnamixture.mixture_analysis import DNAMixtureAnalyzer
from dnamixture.report_generator import generate_report


# ---------- helpers ----------
def _load_csv(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    # accept either QC Flag or QC_Flag
    if "QC_Flag" in df.columns and "QC Flag" not in df.columns:
        df = df.rename(columns={"QC_Flag": "QC Flag"})
    return df


# ---------- CLI ----------
def main():
    p = argparse.ArgumentParser(prog="dnamixture", description="DNA mixture analysis")
    p.add_argument("--mixture", required=True,
                   help="Mixture CSV (long form: Locus,Allele,Coverage,Proportion_pct,QC_Flag)")
    p.add_argument("--suspect", required=False,
                   help="Suspect genotype CSV (wide Allele_1/2 or long Locus/Allele)")
    p.add_argument("--suspect-info", required=False, default="",
                   help="Suspect details CSV to embed in the report (optional)")
    p.add_argument("--freqs", required=True,
                   help="Allele frequency JSON (required). InferMix computes frequency-backed "
                        "statistics only from uploaded population data; it never substitutes "
                        "synthesised frequencies.")
    p.add_argument("--report", required=False, default="mixture_report.pdf",
                   help="Output PDF report filename")
    p.add_argument("--theta", type=float, default=0.01,
                   help="Coancestry correction (Balding–Nichols). Default 0.01")

    # ---- Probabilistic genotyping (PG) flags ----
    p.add_argument("--pg", action="store_true",
                   help="Run fully probabilistic genotyping engine")
    p.add_argument("--pg-K", type=int, default=2,
                   help="Number of contributors for PG (default 2)")
    p.add_argument("--pg-iters", type=int, default=30000,
                   help="Total MCMC iterations (default 30000; shorter runs are "
                        "reported as non-converged)")
    p.add_argument("--pg-burn", type=int, default=10000,
                   help="Burn-in iterations (default 10000)")
    p.add_argument("--pg-thin", type=int, default=5,
                   help="Thinning interval")
    p.add_argument("--pg-seed", type=int, default=1337,
                   help="PRNG seed for the PG sampler (default 1337)")
    p.add_argument("--pg-chains", type=int, default=4,
                   help="Independent MCMC chains for R-hat / ESS diagnostics (default 4)")
    p.add_argument("--pg-theta", type=float, default=None,
                   help="θ for PG (default: use --theta)")

    # ---- Grid PG deconvolution flags ----
    p.add_argument("--deconv", action="store_true",
                   help="Run grid-based probabilistic deconvolution (Grid PG engine)")
    p.add_argument("--deconv-kappa", type=float, default=15.0,
                   help="Gamma dispersion (kappa) for the Grid PG engine (default 15.0)")
    p.add_argument("--deconv-no-refine", action="store_true",
                   help="Disable adaptive grid refinement in the Grid PG engine")
    # Retained for backward compatibility with the removed multinomial sampler.
    # The Grid PG engine enumerates a parameter grid per locus instead of running an
    # MCMC chain, so these have no effect; warn rather than silently ignore them.
    p.add_argument("--deconv-K", type=int, default=None, help=argparse.SUPPRESS)
    p.add_argument("--deconv-iters", type=int, default=None, help=argparse.SUPPRESS)
    p.add_argument("--deconv-burn", type=int, default=None, help=argparse.SUPPRESS)
    p.add_argument("--deconv-theta", type=float, default=None, help=argparse.SUPPRESS)

    # ---- Optional metadata for the report header ----
    p.add_argument("--lab-name", default="", help="Testing laboratory name")
    p.add_argument("--lab-address", default="", help="Testing laboratory address")
    p.add_argument("--case-number", default="", help="Laboratory case number")
    p.add_argument("--submitting-agency", default="", help="Submitting agency")
    p.add_argument("--submitting-officer", default="", help="Submitting officer")
    p.add_argument("--agency-case-number", default="", help="Agency case number")
    p.add_argument("--offense", default="", help="Offense/Incident")
    p.add_argument("--incident-date", default="", help="Incident date (YYYY-MM-DD)")
    p.add_argument("--victims", default="", help="Victim(s)")
    p.add_argument("--suspects", default="", help="Suspect(s)")
    p.add_argument("--submission-date", default="", help="Submission date(s)")
    p.add_argument("--disposition", default="", help="Disposition of items")

    args = p.parse_args()

    # ---------- load mixture ----------
    mix = _load_csv(args.mixture)
    analyzer = DNAMixtureAnalyzer(mix)

    # ---------- basic analysis ----------
    analyzer.detect_mixture()
    analyzer.estimate_contributor_ratio()

    # ---------- suspect comparison ----------
    suspect_df = None
    if args.suspect and os.path.exists(args.suspect):
        suspect_df = pd.read_csv(args.suspect)
        analyzer.compare_to_suspect(suspect_df)

    # ---------- allele frequencies (required) ----------
    if not os.path.exists(args.freqs):
        p.error(f"--freqs file not found: {args.freqs}")
    with open(args.freqs, "r", encoding="utf-8") as fh:
        allele_freqs = json.load(fh)
    if not isinstance(allele_freqs, dict) or not allele_freqs:
        p.error(f"--freqs must contain a non-empty JSON object mapping loci to allele frequencies: {args.freqs}")
    analyzer.results["freq_source"] = os.path.basename(args.freqs)

    analyzer.compute_probabilities(allele_freqs=allele_freqs, theta=args.theta)
    analyzer.compute_advanced_interpretation(allele_freqs=allele_freqs)

    # ---------- probabilistic genotyping (optional) ----------
    if args.pg:
        pg_theta = args.pg_theta if args.pg_theta is not None else args.theta
        analyzer.run_pg_enhanced(
            allele_freqs=allele_freqs,
            theta=pg_theta,
            K=args.pg_K,
            iters=args.pg_iters,
            burn=args.pg_burn,
            thin=args.pg_thin,
            seed=args.pg_seed,
            suspect_profile=suspect_df,
            chains=args.pg_chains,
        )

    # ---------- grid PG deconvolution (optional) ----------
    if args.deconv:
        stale = [
            name
            for name, value in (
                ("--deconv-K", args.deconv_K),
                ("--deconv-iters", args.deconv_iters),
                ("--deconv-burn", args.deconv_burn),
                ("--deconv-theta", args.deconv_theta),
            )
            if value is not None
        ]
        if stale:
            print(
                "warning: "
                + ", ".join(stale)
                + " no longer apply. Deconvolution now uses the Grid PG engine, which "
                  "enumerates a per-locus parameter grid rather than running an MCMC "
                  "chain. Use --deconv-kappa / --deconv-no-refine instead.",
                file=sys.stderr,
            )
        analyzer.run_grid_pg(
            allele_freqs=allele_freqs,
            kappa=args.deconv_kappa,
            refine=not args.deconv_no_refine,
        )

    # ---------- report metadata ----------
    # If a separate suspect-info CSV is supplied, embed that as "Suspect file" for the report;
    # otherwise, fall back to the suspect genotype CSV path (if any).
    suspect_file_for_report = args.suspect_info if args.suspect_info else (args.suspect or "")

    meta = {
        # Files
        "Mixture file": args.mixture,
        "Suspect file": suspect_file_for_report,
        "Frequencies file": args.freqs or analyzer.results.get("freq_source", ""),
        # Lab header
        "Lab Name": args.lab_name,
        "Lab Address": args.lab_address,
        "Case Number": args.case_number,
        "Submitting Agency": args.submitting_agency,
        "Submitting Officer": args.submitting_officer,
        "Agency Case Number": args.agency_case_number,
        "Offense": args.offense,
        "Incident Date": args.incident_date,
        "Victims": args.victims,
        "Suspects": args.suspects,
        "Submission Date": args.submission_date,
        "Disposition": args.disposition,
    }

    # ---------- report ----------
    results = analyzer.export_results()
    results["case_metadata"] = {k: v for k, v in meta.items() if str(v).strip()}
    results.setdefault("analysis_parameters", {})["files"] = {
        "mixture_file": os.path.basename(args.mixture),
        "reference_file": os.path.basename(args.suspect) if args.suspect else None,
        "reference_source": "uploaded_csv" if suspect_df is not None else None,
        "frequency_file": os.path.basename(args.freqs),
        "frequency_source": "uploaded_json",
    }

    buf = generate_report(results)
    buf.seek(0)
    with open(args.report, "wb") as fh:
        fh.write(buf.read())
    print(f"Wrote report: {args.report}")


if __name__ == "__main__":
    main()
