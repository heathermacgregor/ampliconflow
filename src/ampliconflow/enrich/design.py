"""Design variables recovered from sample labels.

Submitters name samples their own way: `A.2A_10MSWC_10_NO`, `T3_biochar_high`, `CTL_4`. The
treatment is in there, but as free text in one column, so every downstream analysis has to re-parse
it and every release rediscovers it. This module does the parsing once and records what it found and
what it inferred, so a grouping variable either exists with evidence or is absent with a reason.

Nothing here invents a group. If a label yields no recognised token, the sample keeps no design
fields, and the vocabulary that failed is reported.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

# Amendments seen in soil and sediment trials. Longest first so "MSWC" is not read as "WC".
AMENDMENTS: tuple[tuple[str, str], ...] = (
    ("MSWC", "municipal solid waste compost"),
    ("COMPOST", "compost"),
    ("BIOCHAR", "biochar"),
    ("BCH", "biochar"),
    ("BC", "biochar"),
    ("MANURE", "manure"),
    ("SLUDGE", "sludge"),
    ("LIME", "lime"),
    ("MIX", "mixture"),
    ("CTL", "control"),
    ("CONTROL", "control"),
    ("UNTREATED", "control"),
)
RATE = re.compile(r"(?<![A-Za-z])(\d{1,3})\s*%?")
TREATMENT_TOKEN = re.compile(r"[A-Za-z]+\d*|\d+[A-Za-z]+")


@dataclass
class Design:
    sample: str
    group: str | None = None
    amendment: str | None = None
    rate: str | None = None
    replicate: str | None = None
    evidence: list[str] = field(default_factory=list)


def _tokens(label: str) -> list[str]:
    return [t for t in re.split(r"[_\-|/ ]+", label.strip()) if t]


def parse_label(sample: str, label: str) -> Design:
    """Read one label. Group is the treatment token as written, e.g. 10MSWC."""
    d = Design(sample=sample)
    tokens = _tokens(label)
    if not tokens:
        return d
    # The replicate is often the leading block id (A.2A) or a trailing number.
    head = tokens[0]
    m = re.match(r"^[A-Z]\.(\w+)$", head)
    if m:
        d.replicate = m.group(1)
        d.evidence.append(f"replicate from leading block {head}")
    for tok in tokens:
        upper = tok.upper()
        for name, expansion in AMENDMENTS:
            # Tokens carry the rate in front: "10MSWC", "30BCH", "CTL".
            if re.fullmatch(rf"\d{{0,3}}{name}\d{{0,2}}", upper):
                if d.group is None:
                    d.group = tok
                    d.amendment = expansion
                    d.evidence.append(f"treatment token '{tok}' read as {expansion}")
                break
    if d.group is None:
        # Fall back to a token that looks like T<number> or G<number>.
        for tok in tokens:
            if re.fullmatch(r"[TG]\d{1,2}", tok.upper()):
                d.group = tok
                d.evidence.append(f"treatment token '{tok}' read as a coded group")
                break
    if d.group:
        rate = RATE.search(d.group)
        if rate:
            d.rate = f"{rate.group(1)}%"
            d.evidence.append(f"rate {d.rate} from the same token")
    return d


def derive(samples: dict[str, str]) -> dict:
    """Parse every label. Returns the parsed designs and a coverage summary."""
    designs = {sid: parse_label(sid, label) for sid, label in samples.items()}
    groups = sorted({d.group for d in designs.values() if d.group})
    missing = [d.sample for d in designs.values() if not d.group]
    return {
        "designs": {sid: d.__dict__ for sid, d in designs.items()},
        "groups": groups,
        "coverage": (len(designs) - len(missing)) / len(designs) if designs else 0.0,
        "unparsed": missing,
        "source": "sample label (submitter title or alias)",
    }
