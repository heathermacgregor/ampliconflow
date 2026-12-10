"""The measurement path as an ordered set of stages, for drawing and for comparing studies.

Six stages cover what decides whether two releases can be compared: how the sample was stored, how
DNA was recovered, how the library was made, how it was sequenced, where it came from, and how the
reads were processed. A stage with no extracted value is kept and marked empty rather than dropped,
because a missing stage is itself comparable information.
"""

from __future__ import annotations

from dataclasses import dataclass

STAGES: tuple[tuple[str, str, tuple[str, ...]], ...] = (
    ("sample", "Sampling", ("sampling_depth", "composite", "sieving", "sample_count",
                            "replication", "controls_negative", "controls_positive", "read_depth")),
    ("storage", "Storage", ("storage",)),
    ("dna", "DNA extraction", ("extraction_kit",)),
    ("library", "Library", ("target_gene", "primers", "subfragment", "library_kit", "pcr_conditions")),
    ("sequencing", "Sequencing", ("platform", "platform_model", "read_length", "read_config",
                                  "sequencing_facility", "basecaller")),
    ("processing", "Processing", ("denoiser",)),
    ("taxonomy", "Taxonomy", ("reference_db", "databases", "classifier", "confidence")),
)


@dataclass(frozen=True)
class Stage:
    key: str
    label: str
    value: str | None
    fields: tuple[str, ...]
    filled: bool


def stages(protocol: dict, *, has_coordinates: bool = False) -> list[Stage]:
    """Ordered stages with the first available value per stage."""
    out: list[Stage] = []
    for key, label, fields in STAGES:
        values: list[str] = []
        for name in fields:
            item = protocol.get(name)
            value = item.get("value") if isinstance(item, dict) else item
            if value:
                values.append(str(value).strip())
        out.append(Stage(key=key, label=label, value=" · ".join(values) if values else None,
                         fields=fields, filled=bool(values)))
    return out


def signature(protocol: dict, *, has_coordinates: bool = False) -> str:
    """A short string that is equal for two studies with the same filled stages.

    Used to find studies whose extraction or sequencing differs, which is the first thing to check
    before pooling or comparing them.
    """
    parts = []
    for stage in stages(protocol, has_coordinates=has_coordinates):
        parts.append(f"{stage.key}={'y' if stage.filled else 'n'}")
    return "|".join(parts)
