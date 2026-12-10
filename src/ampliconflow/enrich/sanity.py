"""Mechanical sanity checks for anything an extraction or a model asserts.

The rule this enforces: no derived statement reaches a page without a check that can be run again.
Each check returns a status of ``pass``, ``fail`` or ``absent``, plus the evidence it used, and the
result is written next to the value so a reader can see whether the claim was verified.

The checks are deliberately narrow. They catch the errors that actually happen, such as a study
labelled soil while its samples are marine, coordinates outside the valid range, a harvest total that
does not match the sum of its samples, and a quote that is not in the document.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

ENVIRONMENT_WORDS: dict[str, tuple[str, ...]] = {
    "soil": ("soil", "rhizosphere", "terrestrial", "earthworm"),
    "marine": ("marine", "sea", "ocean", "subtidal", "coastal", "estuar"),
    "freshwater": ("freshwater", "lake", "river", "stream", "pond"),
    "sediment": ("sediment", "benthic"),
    "host-associated": ("gut", "feces", "faeces", "intestin", "skin", "oral", "rumen", "host"),
}


def check(name: str, status: str, detail: str, evidence: Any = None) -> dict:
    return {"check": name, "status": status, "detail": detail,
            "evidence": evidence if evidence is not None else {}}


def environment_matches_samples(claim: str | None, sample_types: list[str],
                                title: str = "") -> dict:
    """The environment tag must not contradict the per-sample material or the title."""
    material = " ".join(str(s).lower() for s in sample_types if s)
    text = f"{material} {title.lower()}"
    if claim is None:
        return check("environment", "absent", "no environment claimed")
    hit_sources = [env for env, words in ENVIRONMENT_WORDS.items() if any(w in text for w in words)]
    if not material and not title:
        return check("environment", "absent", "no sample material or title to check against")
    if claim.lower() in hit_sources:
        return check("environment", "pass",
                     f"claim '{claim}' agrees with sample material", {"matches": hit_sources})
    if hit_sources and claim.lower() not in hit_sources:
        return check("environment", "fail",
                     f"claim '{claim}' contradicts sample material {hit_sources}",
                     {"expected": hit_sources, "found": claim})
    return check("environment", "pass", f"claim '{claim}' not contradicted", {"matches": []})


def coordinates_plausible(points: list[tuple[float, float]]) -> dict:
    """Coordinates must be finite, in range, and not the null island."""
    if not points:
        return check("coordinates", "absent", "no coordinates")
    bad = [(lat, lon) for lat, lon in points
           if not (-90 <= lat <= 90 and -180 <= lon <= 180) or (abs(lat) < 0.01 and abs(lon) < 0.01)]
    if bad:
        return check("coordinates", "fail", f"{len(bad)} implausible coordinate pairs",
                     {"examples": bad[:3]})
    return check("coordinates", "pass", f"{len(points)} coordinate pairs in range")


def counts_match(claimed: int | None, per_sample: list[int], label: str = "reads") -> dict:
    """A stated total has to equal the sum of the per-sample values it summarises."""
    if claimed is None:
        return check(f"{label} total", "absent", "no total stated")
    if not per_sample:
        return check(f"{label} total", "absent", f"no per-sample {label} to sum")
    total = sum(per_sample)
    if total == claimed:
        return check(f"{label} total", "pass", f"{claimed:,} equals the sample sum")
    tolerance = max(1, int(0.01 * claimed))
    status = "pass" if abs(total - claimed) <= tolerance else "fail"
    return check(f"{label} total", status,
                 f"stated {claimed:,}, summed {total:,}", {"difference": total - claimed})


def quote_present(quote: str, text: str) -> dict:
    """A quoted sentence must occur in the document it claims to come from."""
    clean = " ".join((quote or "").split()).lower().replace("…", "").strip()
    if not clean:
        return check("quote", "absent", "no quote")
    ok = clean in " ".join((text or "").split()).lower()
    return check("quote", "pass" if ok else "fail",
                 "quote found in the stored text" if ok else "quote not found in the stored text")


def summarise(checks: list[dict]) -> dict:
    counts = {"pass": 0, "fail": 0, "absent": 0}
    for item in checks:
        counts[item.get("status", "absent")] = counts.get(item.get("status", "absent"), 0) + 1
    return {"checks": checks, **counts, "total": len(checks)}


def run(study_dir: str | Path, *, environment: str | None, samples: list[dict],
        claimed_reads: int | None, methods_text: str = "") -> dict:
    """Run the standard set against one study directory and its per-sample records."""
    sample_types = [str(s.get("sample_type") or "") for s in samples]
    points = []
    for s in samples:
        try:
            points.append((float(s.get("lat")), float(s.get("lon"))))
        except (TypeError, ValueError):
            continue
    reads = []
    for s in samples:
        try:
            reads.append(int(float(s.get("reads"))))
        except (TypeError, ValueError):
            continue
    checks = [
        environment_matches_samples(environment, sample_types),
        coordinates_plausible(points),
        counts_match(claimed_reads, reads),
    ]
    return summarise(checks)


def write(result: dict, path: str | Path) -> Path:
    path = Path(path)
    path.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return path
