# dnamixture/dnamixture/cli.py
import argparse
import json
import os
import pandas as pd
from dnamixture.mixture_analysis import DNAMixtureAnalyzer


# ---------- helpers ----------
def _load_csv(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    # accept either QC Flag or QC_Flag
    if "QC_Flag" in df.columns and "QC Flag" not in df.columns:
        df = df.rename(columns={"QC_Flag": "QC Flag"})
    return df


def _build_fallback_freqs(mix_df: pd.DataFrame, maf: float = 0.01) -> dict:
    """
    Create a conservative allele-frequency dict per locus from the mixture alleles only.
    - Equal-within-locus baseline
    - Apply a minimum allele frequency (maf) per allele
    - Renormalize to sum to 1 within locus
    """
    freqs = {}
    for locus, g in mix_df.groupby("Locus"):
        alleles = sorted(map(str, g["Allele"].unique()))
        if not alleles:
            continue
        k = max(1, len(alleles))
        base = 1.0 / k
        vals = {a: max(base, maf) for a in alleles}
        s = sum(vals.values())
        freqs[locus] = {a: v / s for a, v in vals.items()}
    return freqs


# ---------- CLI ----------
def main():
    p = argparse.ArgumentParser(prog="dnamixture", description="DNA mixture analysis")
    p.add_argument("--mixture", required=True,
                   help="Mixture CSV (long form: Locus,Allele,Coverage,Proportion_pct,QC_Flag)")
    p.add_argument("--suspect", required=False,
                   help="Suspect genotype CSV (wide Allele_1/2 or long Locus/Allele)")
    p.add_argument("--suspect-info", required=False, default="",
                   help="Suspect details CSV to embed in the report (optional)")
    p.add_argument("--freqs", required=False, default=None,
                   help="Allele frequency JSON (optional). If omitted, a fallback is used.")
    p.add_argument("--report", required=False, default="mixture_report.pdf",
                   help="Output PDF report filename")
    p.add_argument("--theta", type=float, default=0.01,
                   help="Coancestry correction (Balding–Nichols). Default 0.01")

    # ---- Probabilistic genotyping (PG) flags ----
    p.add_argument("--pg", action="store_true",
                   help="Run fully probabilistic genotyping engine")
    p.add_argument("--pg-K", type=int, default=2,
                   help="Number of contributors for PG (default 2)")
    p.add_argument("--pg-iters", type=int, default=3500,
                   help="Total MCMC iterations")
    p.add_argument("--pg-burn", type=int, default=1200,
                   help="Burn-in iterations")
    p.add_argument("--pg-thin", type=int, default=5,
                   help="Thinning interval")
    p.add_argument("--pg-theta", type=float, default=None,
                   help="θ for PG (default: use --theta)")

    # ---- Deconvolution flags (multinomial) ----
    p.add_argument("--deconv", action="store_true",
                   help="Run Bayesian deconvolution (multinomial peak counts)")
    p.add_argument("--deconv-K", type=int, default=2,
                   help="Number of contributors for deconvolution (default 2)")
    p.add_argument("--deconv-iters", type=int, default=2500,
                   help="Total iterations for deconvolution sampler")
    p.add_argument("--deconv-burn", type=int, default=800,
                   help="Burn-in iterations for deconvolution sampler")
    p.add_argument("--deconv-theta", type=float, default=None,
                   help="θ for deconvolution (default: use --theta)")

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

    # ---------- allele frequencies ----------
    if args.freqs and os.path.exists(args.freqs):
        with open(args.freqs, "r", encoding="utf-8") as fh:
            allele_freqs = json.load(fh)
        analyzer.results["freq_source"] = os.path.basename(args.freqs)
    else:
        allele_freqs = _build_fallback_freqs(mix, maf=0.01)
        analyzer.results["freq_source"] = "Fallback (equal within-locus; maf=0.01)"

    analyzer.compute_probabilities(allele_freqs=allele_freqs, theta=args.theta)

    # ---------- probabilistic genotyping (optional) ----------
    if args.pg:
        pg_theta = args.pg_theta if args.pg_theta is not None else args.theta
        # This method should exist on your analyzer (stub if needed)
        analyzer.run_probabilistic_genotyping(
            K=args.pg_K,
            iters=args.pg_iters,
            burn=args.pg_burn,
            thin=args.pg_thin,
            theta=pg_theta,
        )


    # ---------- deconvolution (optional) ----------
    if args.deconv:
        d_theta = args.deconv_theta if args.deconv_theta is not None else args.theta
        analyzer.run_deconvolution(
            allele_freqs=allele_freqs,
            K=args.deconv_K,
            iters=args.deconv_iters,
            burn_in=args.deconv_burn,
            theta=d_theta,
            suspect_profile=suspect_df,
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

    analyzer.generate_full_report(args.report, case_meta=meta)


if __name__ == "__main__":
    main()
