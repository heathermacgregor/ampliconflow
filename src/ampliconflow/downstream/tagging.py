"""Quality tags: what a release can say about itself, with the rule behind each verdict.

A verdict without its rule is an opinion. Every tag here carries the value, the anchor it was
measured against, the stratum that anchor belongs to, and the rule that makes the number mean
something. The anchors are stratified because the same depth is generous for a skin swab and
thin for soil, and because richness is never comparable across regions.
"""

from __future__ import annotations

from typing import Any

import numpy as np

# Post-QC depth floors, by region class and biomass. A floor is a minimum for the estimates to
# mean something, not a target: soil and stool want far more.
DEPTH_FLOORS = {
    ("v4", "high"): 10_000,
    ("v4v5", "high"): 15_000,
    ("v3v4", "high"): 15_000,
    ("any", "low"): 5_000,
    ("full_length", "any"): 5_000,
}
GOODS_WARN = 0.90
GOODS_CONFIDENT = 0.95
OFF_TARGET_WARN = 0.01
GENUS_PASS = 0.70
GENUS_WARN = 0.60

HIGH_BIOMASS = ("stool", "faeces", "feces", "soil", "sediment", "sludge", "manure", "compost")
LOW_BIOMASS = ("skin", "lung", "air", "surface", "swab", "concrete", "rock", "stone")


def region_class(region: str | None) -> str:
    text = (region or "").lower().replace(" ", "")
    if "v3-v4" in text or "v3v4" in text:
        return "v3v4"
    if "v4-v5" in text or "v4v5" in text:
        return "v4v5"
    if text in ("v4", "v3", "v5", "v1-v2", "v1-v3"):
        return "v4" if text == "v4" else "v3v4"
    if "full" in text or "ccs" in text:
        return "full_length"
    return "any"


def biomass_class(text: str | None) -> str:
    lowered = (text or "").lower()
    if any(word in lowered for word in HIGH_BIOMASS):
        return "high"
    if any(word in lowered for word in LOW_BIOMASS):
        return "low"
    return "any"


def _tag(metric: str, value: Any, anchor: str, verdict: str, rule: str, stratum: str,
         reason: str) -> dict[str, Any]:
    return {"metric": metric, "value": value, "anchor": anchor, "verdict": verdict,
            "rule": rule, "stratum": stratum, "reason": reason}


def _poly_g_tag(samples, stratum: str) -> dict[str, Any]:
    """Poly-G is a two-colour artefact: expected there, suspicious elsewhere.

    A cycle with no signal is called G on NextSeq, NovaSeq and MiniSeq, so a library that ends
    in long G runs is normal for that chemistry. On four-colour instruments the same pattern is
    not an artefact and must not be trimmed away.
    """
    rate = None
    for column in ("qc_poly_g_rate", "poly_g_rate"):
        if column in samples.columns:
            values = _numbers(samples[column].tolist())
            if values:
                rate = float(np.median(values))
                break
    if rate is None:
        return _tag("poly_g_signature", None, "expected on two-channel chemistry; warn above 10%",
                    "not_recorded", "chemistry-bound: never a failure",
                    stratum, "the release carries no per-sample poly-G rate")
    high = rate > 0.10
    return _tag("poly_g_signature", round(rate, 4),
                "expected on two-channel chemistry; warn above 10%",
                "warn" if high else "pass",
                "chemistry-bound: never a failure, and never trimmed on four-colour data",
                stratum,
                "share of reads ending in a G-run; trim only when the chemistry is two-channel")


def _numbers(values) -> list[float]:
    out: list[float] = []
    for value in values:
        if value is None:
            continue
        try:
            number = float(value)
        except (TypeError, ValueError):
            continue
        if number == number:
            out.append(number)
    return out


def quality_tags(context) -> dict[str, Any]:
    """Tags for one release, computed from its own table and metadata."""
    counts = np.asarray(context.counts, dtype=float)
    n_samples, n_features = counts.shape
    if not n_samples or not n_features:
        return {"available": False, "reason": "no matrix to tag"}
    samples = context.samples
    region = ""
    for column in ("qc_region", "region"):
        if column in samples.columns:
            values = [str(v) for v in samples[column].tolist() if str(v) not in ("", "None", "nan")]
            if values:
                region = max(set(values), key=values.count)
                break
    medium = ""
    for column in ("env_medium", "environment_term", "isolation_source", "env_local_scale"):
        if column in samples.columns:
            values = [str(v) for v in samples[column].tolist() if str(v) not in ("", "None", "nan")]
            if values:
                medium = max(set(values), key=values.count)
                break
    biomass = biomass_class(medium)
    region_name = region_class(region)
    stratum = f"{region or 'region unknown'} | {medium or 'medium unknown'}"

    depth = counts.sum(axis=1)
    totals = float(depth.sum())
    singletons = int((counts == 1).sum())
    goods = 1.0 - (singletons / totals if totals else 0.0)
    observed = (counts > 0).sum(axis=1)
    proportions = counts / np.where(depth[:, None] > 0, depth[:, None], 1)
    shannon = -(proportions * np.log(np.where(proportions > 0, proportions, 1))).sum(axis=1)
    sparsity = float((counts == 0).mean())

    taxonomy = getattr(context, "taxonomy", {}) or {}
    genus = 0
    phylum = 0
    off_target = 0
    for name in getattr(context, "features", []):
        ranks = taxonomy.get(name) or {}
        phylum_name = str(ranks.get("phylum") or "")
        genus_name = str(ranks.get("genus") or "")
        if phylum_name and phylum_name.lower() not in ("unassigned", "unclassified", "none"):
            phylum += 1
        if genus_name and genus_name.lower() not in ("unassigned", "unclassified", "none",
                                                     "incertae sedis"):
            genus += 1
        lowered = f"{phylum_name} {genus_name}".lower()
        if "mitochond" in lowered or "chloroplast" in lowered:
            off_target += 1
    genus_share = genus / len(getattr(context, "features", [])) if getattr(context, "features", []) else 0.0
    off_share = off_target / n_features

    floor = DEPTH_FLOORS.get((region_name, biomass))
    if floor is None:
        floor = DEPTH_FLOORS.get(("any", biomass), 5_000)
    median_depth = float(np.median(depth))
    tags = [
        _tag("post_qc_depth", int(median_depth), f">= {floor:,} reads",
             "pass" if median_depth >= floor else "fail",
             "per-stratum floor, not corpus-wide",
             stratum,
             f"median depth {median_depth:,.0f} against a {floor:,} floor for this amplicon and biomass class"),
        _tag("goods_coverage", round(float(goods), 4), f"warn below {GOODS_WARN}, confident at {GOODS_CONFIDENT}",
             "pass" if goods >= GOODS_CONFIDENT else ("warn" if goods >= GOODS_WARN else "fail"),
             "within stratum; DADA2 removes singletons so this is an upper bound",
             stratum,
             "computed as 1 - singletons/total, so it cannot fall below what the denoiser already removed"),
        _tag("off_target_fraction", round(float(off_share), 5), f"< {OFF_TARGET_WARN:.0%} after filtering",
             "pass" if off_share < OFF_TARGET_WARN else "warn",
             "within biomass/host class",
             stratum,
             "share of features assigned to mitochondria or chloroplast"),
        _tag("genus_assignment", round(float(genus_share), 4), f">= {GENUS_PASS:.0%} pass, {GENUS_WARN:.0%} warn",
             "pass" if genus_share >= GENUS_PASS else ("warn" if genus_share >= GENUS_WARN else "fail"),
             "within region stratum: V4 resolves less than full-length",
             region or "region unknown",
             f"share of features assigned at least to genus; phylum coverage {phylum / n_features:.1%}"),
        _poly_g_tag(samples, stratum),
        _tag("sparsity", round(float(sparsity), 4), "within environment and depth stratum",
             "not_compared", "corpus-relative; no baseline loaded",
             stratum,
             "share of zero cells in the matrix; only meaningful against similar depth and medium"),
        _tag("observed_richness", int(np.median(observed)), "within region and environment stratum",
             "not_compared", "never corpus-wide: region and environment dominate",
             stratum,
             f"median {np.median(observed):.0f} features per sample"),
        _tag("shannon", round(float(np.median(shannon)), 3), "within region and environment stratum",
             "not_compared", "never corpus-wide: region and environment dominate",
             stratum,
             "median Shannon index across samples"),
    ]
    return {"available": True, "stratum": stratum, "tags": tags}
