"""Inspect an .h5ad: shape, obs/var columns, count sanity. Read-only."""

from __future__ import annotations

import sys

import anndata as ad
import numpy as np


def summarise(path: str) -> None:
    adata = ad.read_h5ad(path)
    n_obs, n_vars = adata.shape
    x = adata.X
    total = float(x.sum())
    max_value = float(x.max()) if n_obs and n_vars else 0.0
    nnz = int((x > 0).sum()) if n_obs and n_vars else 0
    print(f"--- {path}")
    print(f"shape: {n_obs} samples x {n_vars} features")
    print(f"X: total={total:,.0f} max={max_value:,.0f} nonzero_cells={nnz:,}")
    print(f"obs columns: {list(adata.obs.columns)[:15]}")
    print(f"var columns: {list(adata.var.columns)[:15]}")
    print(f"obs index sample: {list(map(str, adata.obs_names[:3]))}")
    print(f"var index sample: {list(map(str, adata.var_names[:3]))}")
    for col in ("sample_accession", "study_accession", "latitude_deg", "longitude_deg"):
        if col in adata.obs.columns:
            values = adata.obs[col].head(3).tolist()
            print(f"  {col}: {values}")
    if "taxonomy" in adata.var.columns:
        print(f"  taxonomy sample: {adata.var['taxonomy'].head(2).tolist()}")
    print(f"uns keys: {list(adata.uns.keys())[:10]}")


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        try:
            summarise(arg)
        except Exception as exc:  # noqa: BLE001 - inspection tool
            print(f"--- {arg}\nFAILED: {exc}")
