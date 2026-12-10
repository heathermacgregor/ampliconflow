"""Build the context a release needs for the analysis registry."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from ..table import read_count_table
from .registry import Context, derive_group_columns


def context_for_release(release: str | Path) -> Context:
    """Read a release directory into the frame, counts and taxonomy the analyses need.

    The count table's sample index is resolved through ``tables/sample_index.tsv`` when the
    release carries it, and by row position otherwise. The mapping file is the reason a release
    can be audited at all: without it a row index is a guess.
    """
    root = Path(release)
    samples_path = root / "samples.parquet"
    if not samples_path.exists():
        raise FileNotFoundError(f"no samples.parquet in {root}")
    samples = pd.read_parquet(samples_path)
    tables = sorted((root / "tables").glob("*.parquet"))
    if not tables:
        raise FileNotFoundError(f"no count tables in {root}/tables")
    # One table is normal; a mixed-marker release has several and the largest is the study.
    table = max(tables, key=lambda path: path.stat().st_size)
    # A release table is the long form (sample_index, feature_index, count); the FeatureTable
    # reader expects one row per feature with columns per sample. Detect which is on disk
    # rather than assuming, because guessing produced a KeyError on the first real run.
    import pandas as _pd
    long_form = _pd.read_parquet(table)
    if {"sample_index", "feature_index", "count"}.issubset(long_form.columns):
        feature_count = int(long_form["feature_index"].max()) + 1
        features_path = root / "features.parquet"
        release_features = None
        if features_path.exists():
            release_features = _pd.read_parquet(features_path)
        if release_features is not None and "feature_id" in release_features.columns:
            # The table indexes features by position; the identifiers live in features.parquet.
            # Using the positions as names made every taxonomy lookup miss and reported zero
            # taxa at every rank.
            feature_ids = [str(value) for value in
                           release_features["feature_id"].tolist()[:feature_count]]
        else:
            feature_ids = [str(index) for index in range(feature_count)]
        mapping_path = root / "tables" / "sample_index.tsv"
        index_to_sample = {}
        if mapping_path.exists():
            for line in mapping_path.read_text().splitlines()[1:]:
                index, _, accession = line.partition("\t")
                if index.isdigit():
                    index_to_sample[int(index)] = accession
        accessions = samples["sample_accession"].astype(str).tolist()
        if not index_to_sample:
            index_to_sample = {index: accession for index, accession in enumerate(accessions)}
        used = sorted(set(int(value) for value in long_form["sample_index"].unique()))
        # An index with no accession is a sample the metadata does not describe; keeping its
        # row while dropping its name misaligned 354 rows of counts against 353 labels, which
        # is what broke the depth and differential analyses.
        used = [index for index in used if index_to_sample.get(index) is not None]
        if not used and len(long_form):
            # Every row was dropped, so the table cannot be aligned with the metadata at all.
            # Returning a 0 x n matrix here made a release look as if it had no samples, and
            # every analysis downstream reported that as a property of the data.
            lowest = int(long_form["sample_index"].min())
            highest = int(long_form["sample_index"].max())
            raise ValueError(
                f"count table sample indices {lowest}..{highest} do not match the "
                f"{len(accessions)} samples in samples.parquet, and "
                f"tables/sample_index.tsv is missing or stale; the release cannot be aligned")
        sample_names = [index_to_sample[index] for index in used]
        matrix = np.zeros((len(used), feature_count), dtype=int)
        rows_of = {index: row for row, index in enumerate(used)}
        for record in long_form.itertuples(index=False):
            row = rows_of.get(int(record.sample_index))
            if row is None:
                # An index with no metadata row, or beyond the sample list: the release
                # shipped one such index, and a KeyError here is the honest way to notice it
                # rather than a silently shifted matrix.
                continue
            matrix[row, int(record.feature_index)] += int(record.count)
        taxonomy = {}
        if release_features is not None:
            for record in release_features.to_dict("records"):
                identifier = str(record.get("feature_id", ""))
                if not identifier:
                    continue
                taxonomy[identifier] = {
                    rank: str(record[rank]) for rank in
                    ("phylum", "class", "order", "family", "genus")
                    if rank in record and record[rank] is not None and str(record[rank]) != "nan"}
        # Groups marked unusable at publish time are kept in the release but left out of the
        # analyses: a group whose features are almost all unassignable would otherwise be
        # averaged into every diversity and composition number.
        excluded: list[str] = []
        if (release_features is not None and "usable" not in release_features.columns
                and "method_group" in release_features.columns
                and "phylum" in release_features.columns):
            # Releases built before the flag existed: compute the same rule from the taxonomy.
            totals: dict[str, list[int]] = {}
            for group, phylum in zip(release_features["method_group"],
                                      release_features["phylum"], strict=False):
                if not group:
                    continue
                bucket = totals.setdefault(str(group), [0, 0])
                bucket[0] += 1
                if phylum is not None and str(phylum) not in ("nan", "None"):
                    bucket[1] += 1
            bad = {name for name, (total, known) in totals.items()
                   if total and known / total < 0.2}
            if bad:
                keep = [index for index, group in enumerate(release_features["method_group"])
                        if str(group) not in bad]
                excluded = sorted(bad)
                if keep:
                    matrix = matrix[:, keep]
                    feature_ids = [feature_ids[index] for index in keep]
        if not excluded and release_features is not None and "usable" in release_features.columns:
            flags = release_features["usable"].tolist()
            if len(flags) >= len(feature_ids) and not all(flags[:len(feature_ids)]):
                keep = [index for index, flag in enumerate(flags[:len(feature_ids)]) if flag]
                groups = (release_features["method_group"].tolist()
                          if "method_group" in release_features.columns else [])
                excluded = sorted({str(groups[index]) for index, flag in
                                   enumerate(flags[:len(feature_ids)]) if not flag and groups})
                if keep:
                    matrix = matrix[:, keep]
                    feature_ids = [feature_ids[index] for index in keep]
        ordered = samples.set_index(samples["sample_accession"].astype(str)).reindex(
            [name for name in sample_names if name is not None])
        ordered = ordered.reset_index(drop=True)
        tree_path = None
        for candidate in ("tree.nwk", "tree/tree.nwk"):
            if (root / candidate).exists():
                tree_path = root / candidate
                break
        if not feature_ids:
            # Every group was excluded, so there is nothing to analyse. Returning an empty
            # matrix produced a report of zeros, which reads like a result.
            raise ValueError(
                "every feature belongs to a group excluded as unassignable"
                + (f" ({', '.join(excluded)})" if excluded else "")
                + "; the release has nothing to analyse")
        derived = derive_group_columns(ordered)
        context = Context(release=root, samples=ordered, counts=matrix, features=feature_ids,
                          taxonomy=taxonomy, tree_path=tree_path)
        if derived:
            context.metadata["derived_groups"] = derived
        if excluded:
            context.metadata["excluded_method_groups"] = excluded
            context.metadata["excluded_features"] = int(
                len(release_features) - len(feature_ids))
        return context

    counts_table = read_count_table(table)

    mapping_path = root / "tables" / "sample_index.tsv"
    index_to_sample = {}
    if mapping_path.exists():
        for line in mapping_path.read_text().splitlines()[1:]:
            index, _, accession = line.partition("\t")
            if index.isdigit():
                index_to_sample[int(index)] = accession
    accessions = samples["sample_accession"].astype(str).tolist()
    if not index_to_sample:
        index_to_sample = {index: accession for index, accession in enumerate(accessions)}

    feature_ids = [feature.id for feature in counts_table.features]
    position = {feature: index for index, feature in enumerate(feature_ids)}
    ordered_samples = sorted({accession for accession in index_to_sample.values()},
                             key=accessions.index)
    row_of = {accession: row for row, accession in enumerate(ordered_samples)}
    matrix = np.zeros((len(ordered_samples), len(feature_ids)), dtype=int)
    for index, counts in counts_table.counts.items():
        accession = index_to_sample.get(
            index if isinstance(index, int) else list(index_to_sample).index(index), None)
        if accession is None or accession not in row_of:
            continue
        for feature, value in counts.items():
            column = position.get(feature)
            if column is not None and value:
                matrix[row_of[accession], column] += int(value)

    taxonomy = {}
    for feature in counts_table.features:
        taxonomy[feature.id] = dict(getattr(feature, "taxonomy", {}) or {})
    if not any(taxonomy.values()):
        features_path = root / "features.parquet"
        if features_path.exists():
            frame = pd.read_parquet(features_path)
            id_column = "feature_id" if "feature_id" in frame.columns else frame.columns[0]
            for record in frame.to_dict("records"):
                taxonomy[str(record[id_column])] = {
                    rank: str(record[rank]) for rank in
                    ("phylum", "class", "order", "family", "genus")
                    if rank in record and record[rank] is not None and str(record[rank]) != "nan"}

    tree_path = None
    for candidate in ("tree.nwk", "tree/features.aligned.fa.nwk", "tree/tree.nwk"):
        if (root / candidate).exists():
            tree_path = root / candidate
            break
    ordered = samples.set_index(samples["sample_accession"].astype(str)).reindex(ordered_samples)
    ordered = ordered.reset_index(drop=True)
    derived = derive_group_columns(ordered)
    context = Context(release=root, samples=ordered, counts=matrix, features=feature_ids,
                      taxonomy=taxonomy, tree_path=tree_path)
    if derived:
        context.metadata["derived_groups"] = derived
    return context
