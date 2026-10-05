"""Fallback metadata providers, so one archive endpoint is not a single point of failure.

The ENA portal API is the primary metadata source. On 2026-10-04 it answered HTTP 500 for
every query while the rest of EBI stayed healthy, and a whole batch would have stalled on it
alone. The portal is not the only copy of the metadata, so this module reads the others:

1. the ENA browser XML API (a different EBI service, same archive), and
2. NCBI SRA through E-utilities (a different archive that mirrors the same runs).

`parse_sra_xml` returns rows in the portal `read_run` shape (the field names the callers
already read), so one parse path serves both the portal and the fallback.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
from typing import Any

NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# SRAFile entries to use as the run's data files: the original submitted reads, not the
# SRA-normalized or Lite derivatives.
_ORIGINAL = "Original"


def _text(element: ET.Element | None, path: str) -> str | None:
    if element is None:
        return None
    found = element.find(path)
    if found is None or found.text is None:
        return None
    value = found.text.strip()
    return value or None


def _fastq_files(run: ET.Element) -> tuple[list[str], list[str]]:
    """(urls, md5s) of a run's original fastq files, paired by position."""
    urls: list[str] = []
    md5s: list[str] = []
    for entry in run.findall("SRAFiles/SRAFile"):
        if (entry.get("semantic_name") or "").lower() != "fastq":
            continue
        if _ORIGINAL not in (entry.get("supertype") or ""):
            continue
        url = entry.get("url")
        if not url:
            continue
        # The portal stores the host-relative path; keep that shape.
        urls.append(url.split("://", 1)[-1])
        md5s.append(entry.get("md5") or "")
    return urls, md5s


def parse_sra_xml(text: str) -> list[dict[str, Any]]:
    """Rows in the portal `read_run` shape, from an SRA `EXPERIMENT_PACKAGE_SET` XML."""
    root = ET.fromstring(text)
    rows: list[dict[str, Any]] = []
    for package in root.findall("EXPERIMENT_PACKAGE"):
        experiment = package.find("EXPERIMENT")
        design = experiment.find("DESIGN/LIBRARY_DESCRIPTOR") if experiment is not None else None
        layout = None
        if design is not None and design.find("LIBRARY_LAYOUT") is not None:
            layout = "PAIRED" if design.find("LIBRARY_LAYOUT/PAIRED") is not None else "SINGLE"
        sample = package.find("SAMPLE")
        study = package.find("STUDY")
        run_set = package.findall("RUN_SET/RUN")
        for run in run_set:
            urls, md5s = _fastq_files(run)
            rows.append(
                {
                    "study_accession": study.get("accession") if study is not None else None,
                    "secondary_study_accession": study.get("accession") if study is not None else None,
                    "sample_accession": sample.get("accession") if sample is not None else None,
                    "experiment_accession": experiment.get("accession") if experiment is not None else None,
                    "run_accession": run.get("accession"),
                    "library_strategy": _text(design, "LIBRARY_STRATEGY"),
                    "library_source": _text(design, "LIBRARY_SOURCE"),
                    "library_selection": _text(design, "LIBRARY_SELECTION"),
                    "library_layout": layout,
                    "instrument_model": _text(package, "EXPERIMENT/PLATFORM//INSTRUMENT_MODEL"),
                    "read_count": run.get("total_spots"),
                    "base_count": run.get("total_bases"),
                    "fastq_ftp": ";".join(urls) or None,
                    "fastq_md5": ";".join(md5s) or None,
                    "experiment_title": _text(experiment, "TITLE"),
                    "sample_title": _text(sample, "TITLE"),
                    "study_title": _text(study, "DESCRIPTOR/STUDY_TITLE"),
                    "scientific_name": _text(sample, "SAMPLE_NAME/SCIENTIFIC_NAME"),
                }
            )
    return rows
