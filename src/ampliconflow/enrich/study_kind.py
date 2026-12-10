"""What kind of study this is, and which design fields that kind requires.

A release without its design is a table of sequences. Whether a soil was sampled once across a
gradient or incubated for six months in mesocosms decides what any association in it can mean, so the
kind is inferred from evidence and the fields the kind requires are listed, present or missing.

Kinds are deliberately coarse: the point is to compare studies with each other, not to name every
design in ecology.
"""

from __future__ import annotations

from dataclasses import dataclass, field

# Fields each kind needs before its design can be read. Missing ones are reported, not hidden.
REQUIRED: dict[str, tuple[str, ...]] = {
    "experimental-mesocosm": ("treatments", "replicates", "incubation_duration",
                              "incubation_temperature", "sampling_timepoints"),
    "experimental-amendment": ("treatments", "replicates", "incubation_duration", "sampling_timepoints"),
    "observational-field": ("sampling_depth", "sample_count", "composite", "coordinates"),
    "observational-gradient": ("sampling_depth", "sample_count", "coordinates"),
    "time-series": ("sampling_timepoints", "sample_count", "coordinates"),
    "host-associated": ("host", "sample_count", "coordinates"),
    "enrichment-culture": ("treatments", "incubation_duration"),
}

AMENDMENTS = ("biochar", "compost", "manure", "sludge", "lime", "amendment", "fertiliser", "fertilizer")
HOSTS = ("sea star", "coral", "sponge", "fish", "gut", "root", "rhizosphere", "earthworm", "plant")


@dataclass(frozen=True)
class StudyKind:
    kind: str
    subtype: str | None
    evidence: list[str] = field(default_factory=list)
    required: tuple[str, ...] = ()
    present: list[str] = field(default_factory=list)
    missing: list[str] = field(default_factory=list)


def classify(*, title: str = "", protocol: dict | None = None,
             measurements: list[dict] | None = None,
             samples: list[dict] | None = None) -> StudyKind:
    """Infer the design kind from what the paper and the samples actually state."""
    protocol = protocol or {}
    text = " ".join(str(v.get("value") if isinstance(v, dict) else v) for v in protocol.values()).lower()
    title_l = (title or "").lower()
    haystack = f"{title_l} {text}"
    evidence: list[str] = []

    experimental = bool(protocol.get("mesocosm_count") or protocol.get("incubation_duration"))
    amended = any(word in haystack for word in AMENDMENTS)
    timepoints = bool(protocol.get("sampling_timepoints"))
    host = any(word in haystack for word in HOSTS)

    if host:
        kind, subtype = "host-associated", None
        evidence.append("host or host habitat named in title or protocol")
    elif experimental and amended:
        kind, subtype = "experimental-mesocosm", "amendment trial"
        evidence.append("mesocosms or incubation with an added amendment")
    elif experimental:
        kind, subtype = "experimental-mesocosm", None
        evidence.append("mesocosms or a stated incubation period")
    elif timepoints:
        kind, subtype = "time-series", None
        evidence.append("repeated sampling timepoints")
    elif samples and any(s.get("lat") and s.get("lon") for s in samples):
        kind, subtype = "observational-field", None
        evidence.append("coordinates per sample and no stated manipulation")
    else:
        kind, subtype = "observational-gradient", None
        evidence.append("no manipulation stated; design inferred from metadata only")

    required = REQUIRED.get(kind, ())
    present = [name for name in required if protocol.get(name)]
    if "coordinates" in required:
        have_coords = bool(samples) and any(s.get("lat") and s.get("lon") for s in samples)
        present = [n for n in present if n != "coordinates"] + (["coordinates"] if have_coords else [])
    missing = [name for name in required if name not in present]
    return StudyKind(kind=kind, subtype=subtype, evidence=evidence, required=required,
                     present=present, missing=missing)
