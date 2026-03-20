"""
Allele-frequency normalization and coverage-validation utilities for InferMix.

Author: Moses Kalule

This module validates uploaded frequency JSON data, identifies supported loci, and
reports partial-coverage conditions so analysis can proceed transparently when possible.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, Iterable, Mapping, Optional, Tuple

import pandas as pd

__author__ = "Moses Kalule"


AlleleFreqs = Dict[str, Dict[str, float]]
RequiredSource = Tuple[str, object]


@dataclass(frozen=True)
class FrequencyCoverageResult:
    normalized_freqs: AlleleFreqs
    covered_freqs: AlleleFreqs
    supported_loci: Tuple[str, ...]
    required_loci: Tuple[str, ...]
    missing_loci: Tuple[str, ...]
    missing_alleles: Tuple[str, ...]
    skipped_empty_loci: Tuple[str, ...]
    context: str = "analysis"

    @property
    def excluded_loci(self) -> Tuple[str, ...]:
        return tuple(
            sorted(set(self.required_loci).difference(self.supported_loci))
        )


def _normalize_allele_freqs_with_meta(
    allele_freqs: Optional[Mapping],
    *,
    skip_empty_loci: bool = False,
) -> tuple[AlleleFreqs, tuple[str, ...]]:
    if not allele_freqs:
        return {}, ()
    if not isinstance(allele_freqs, Mapping):
        raise ValueError(
            "Allele frequency JSON must be an object mapping loci to allele-frequency objects."
        )

    normalized: AlleleFreqs = {}
    skipped_empty_loci = []
    for locus, raw_freqs in allele_freqs.items():
        locus_key = str(locus)

        if raw_freqs is None and skip_empty_loci:
            skipped_empty_loci.append(locus_key)
            continue
        if not isinstance(raw_freqs, Mapping):
            raise ValueError(
                f"Allele frequency entry for locus '{locus}' must be an object of allele values."
            )

        locus_freqs: Dict[str, float] = {}
        for allele, value in raw_freqs.items():
            try:
                freq = float(value)
            except Exception as exc:
                raise ValueError(
                    f"Allele frequency value for {locus_key}:{allele} must be numeric."
                ) from exc
            if not math.isfinite(freq) or freq < 0.0:
                raise ValueError(
                    f"Allele frequency value for {locus_key}:{allele} must be finite and non-negative."
                )
            locus_freqs[str(allele)] = freq

        if not locus_freqs:
            if skip_empty_loci:
                skipped_empty_loci.append(locus_key)
                continue
            raise ValueError(f"Allele frequency entry for locus '{locus_key}' is empty.")

        total = float(sum(locus_freqs.values()))
        if total <= 0.0:
            if skip_empty_loci:
                skipped_empty_loci.append(locus_key)
                continue
            raise ValueError(
                f"Allele frequency values for locus '{locus_key}' must sum to a positive number."
            )

        normalized[locus_key] = {
            allele: value / total for allele, value in locus_freqs.items()
        }

    return normalized, tuple(sorted(set(skipped_empty_loci)))


def normalize_allele_freqs(allele_freqs: Optional[Mapping]) -> AlleleFreqs:
    normalized, _ = _normalize_allele_freqs_with_meta(allele_freqs, skip_empty_loci=False)
    return normalized


def _iter_profile_alleles(profile: object):
    if profile is None:
        return

    if isinstance(profile, pd.DataFrame):
        if profile.empty:
            return
        required = {"Locus", "Allele"}
        if not required.issubset(profile.columns):
            raise ValueError("Profile data must include 'Locus' and 'Allele' columns.")
        for locus, group in profile.groupby("Locus"):
            alleles = sorted({str(allele) for allele in group["Allele"].dropna().astype(str)})
            if alleles:
                yield str(locus), alleles
        return

    if isinstance(profile, Mapping):
        for locus, alleles in profile.items():
            if isinstance(alleles, (list, tuple, set)):
                values = [str(allele) for allele in alleles if allele is not None]
            else:
                values = [str(alleles)] if alleles is not None else []
            deduped = sorted(set(values))
            if deduped:
                yield str(locus), deduped
        return

    raise ValueError("Profile data must be a pandas DataFrame or a locus-to-alleles mapping.")


def validate_frequency_coverage(
    allele_freqs: Optional[Mapping],
    required_sources: Iterable[RequiredSource],
    *,
    context: str = "analysis",
    max_examples: int = 8,
) -> AlleleFreqs:
    return assess_frequency_coverage(
        allele_freqs,
        required_sources,
        context=context,
        max_examples=max_examples,
        allow_partial=False,
    ).normalized_freqs


def assess_frequency_coverage(
    allele_freqs: Optional[Mapping],
    required_sources: Iterable[RequiredSource],
    *,
    context: str = "analysis",
    max_examples: int = 8,
    allow_partial: bool = False,
) -> FrequencyCoverageResult:
    normalized, skipped_empty_loci = _normalize_allele_freqs_with_meta(
        allele_freqs,
        skip_empty_loci=allow_partial,
    )
    if not normalized:
        raise ValueError(
            f"Allele frequency data is required for {context}; upload a frequency JSON file."
        )

    missing_loci = set()
    missing_alleles = []
    required_loci = set()
    required_alleles_by_locus: dict[str, set[str]] = {}

    for label, profile in required_sources:
        for locus, alleles in _iter_profile_alleles(profile):
            locus_key = str(locus)
            required_loci.add(locus_key)
            required_alleles_by_locus.setdefault(locus_key, set()).update(
                str(allele) for allele in alleles
            )

            locus_freqs = normalized.get(locus_key)
            if locus_freqs is None:
                missing_loci.add(f"{label}:{locus_key}")
                continue
            for allele in alleles:
                allele_key = str(allele)
                if allele_key not in locus_freqs:
                    missing_alleles.append(f"{label}:{locus_key}:{allele_key}")

    if not required_loci:
        supported_loci = tuple(sorted(normalized.keys()))
    else:
        supported_loci = tuple(
            sorted(
                locus
                for locus, alleles in required_alleles_by_locus.items()
                if locus in normalized and all(allele in normalized[locus] for allele in alleles)
            )
        )

    if missing_loci or missing_alleles:
        parts = []
        if missing_loci:
            preview = ", ".join(sorted(missing_loci)[:max_examples])
            suffix = " ..." if len(missing_loci) > max_examples else ""
            parts.append(f"missing loci [{preview}{suffix}]")
        if missing_alleles:
            preview = ", ".join(sorted(missing_alleles)[:max_examples])
            suffix = " ..." if len(missing_alleles) > max_examples else ""
            parts.append(f"missing alleles [{preview}{suffix}]")
        if not allow_partial:
            raise ValueError(
                f"Uploaded allele frequency data does not cover the {context}: " + "; ".join(parts) + "."
            )
        if required_loci and not supported_loci:
            raise ValueError(
                f"Uploaded allele frequency data does not cover any loci required for the {context}: "
                + "; ".join(parts)
                + "."
            )

    covered_freqs = {
        locus: normalized[locus]
        for locus in supported_loci
        if locus in normalized
    }

    return FrequencyCoverageResult(
        normalized_freqs=normalized,
        covered_freqs=covered_freqs,
        supported_loci=supported_loci,
        required_loci=tuple(sorted(required_loci)),
        missing_loci=tuple(sorted(missing_loci)),
        missing_alleles=tuple(sorted(missing_alleles)),
        skipped_empty_loci=tuple(skipped_empty_loci),
        context=context,
    )


def filter_profile_to_supported_loci(profile: object, supported_loci: Iterable[str]):
    allowed = {str(locus) for locus in supported_loci}
    if profile is None:
        return None
    if isinstance(profile, pd.DataFrame):
        if profile.empty or "Locus" not in profile.columns:
            return profile.copy()
        mask = profile["Locus"].astype(str).isin(allowed)
        return profile.loc[mask].copy()
    if isinstance(profile, Mapping):
        return {
            str(locus): value
            for locus, value in profile.items()
            if str(locus) in allowed
        }
    raise ValueError("Profile data must be a pandas DataFrame or a locus-to-alleles mapping.")


def build_frequency_coverage_warnings(
    coverage: FrequencyCoverageResult,
    *,
    max_examples: int = 8,
) -> list[str]:
    warnings = []

    if coverage.skipped_empty_loci:
        preview = ", ".join(list(coverage.skipped_empty_loci)[:max_examples])
        suffix = " ..." if len(coverage.skipped_empty_loci) > max_examples else ""
        warnings.append(
            f"Ignored empty allele frequency entries for loci [{preview}{suffix}]."
        )

    excluded_loci = coverage.excluded_loci
    if excluded_loci:
        preview = ", ".join(list(excluded_loci)[:max_examples])
        suffix = " ..." if len(excluded_loci) > max_examples else ""
        detail_parts = []
        if coverage.missing_loci:
            locus_preview = ", ".join(list(coverage.missing_loci)[:max_examples])
            locus_suffix = " ..." if len(coverage.missing_loci) > max_examples else ""
            detail_parts.append(f"missing loci [{locus_preview}{locus_suffix}]")
        if coverage.missing_alleles:
            allele_preview = ", ".join(list(coverage.missing_alleles)[:max_examples])
            allele_suffix = " ..." if len(coverage.missing_alleles) > max_examples else ""
            detail_parts.append(f"missing alleles [{allele_preview}{allele_suffix}]")
        detail_text = f" Details: {'; '.join(detail_parts)}." if detail_parts else "."
        warnings.append(
            f"Frequency-backed calculations used {len(coverage.supported_loci)} of "
            f"{len(coverage.required_loci)} required loci for {coverage.context}; "
            f"skipped loci [{preview}{suffix}].{detail_text}"
        )

    return warnings
