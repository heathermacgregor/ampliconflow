"""Optional downstream analysis (extra: ampflow[downstream]).

``analyze`` turns a released count table into alpha diversity, a rarefaction curve, a Bray-Curtis
PCoA and a composition summary, and writes them beside the table.
"""

from .analyze import (
    DEFAULT_DEPTHS,
    DEFAULT_DRAWS,
    DEFAULT_RANK,
    Analysis,
    alpha_counts,
    analysis_for,
    analyze_path,
    bray_curtis,
    composition,
    load_table,
    matrix,
    pcoa,
    rarefaction,
    write_report,
)

__all__ = [
    "DEFAULT_DEPTHS",
    "DEFAULT_DRAWS",
    "DEFAULT_RANK",
    "Analysis",
    "alpha_counts",
    "analysis_for",
    "analyze_path",
    "bray_curtis",
    "composition",
    "load_table",
    "matrix",
    "pcoa",
    "rarefaction",
    "write_report",
]
