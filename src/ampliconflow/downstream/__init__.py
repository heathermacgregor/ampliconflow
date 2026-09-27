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
    faith_pd,
    load_table,
    matrix,
    parse_newick,
    pcoa,
    phylogenetic,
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
    "faith_pd",
    "composition",
    "load_table",
    "matrix",
    "parse_newick",
    "phylogenetic",
    "pcoa",
    "rarefaction",
    "write_report",
]
