"""Exercise the R bridge on data with a known answer."""

import random

from ampliconflow.rbridge import db_rda, nmds
from ampliconflow.transforms import bray_curtis


def build():
    table, meta = {}, {}
    rng = random.Random(5)
    for i in range(24):
        group = "A" if i < 12 else "B"
        base = {"f1": 100, "f2": 10} if group == "A" else {"f1": 10, "f2": 100}
        table[f"s{i}"] = {k: max(1, int(v * rng.uniform(0.9, 1.1))) for k, v in base.items()}
        meta[f"s{i}"] = {"group": group}
    return table, meta


def main() -> None:
    table, meta = build()
    names = list(table)
    distances, _ = bray_curtis(table)
    scaling = nmds(distances, names, seed=3)
    print("nmds", scaling.status, scaling.values.get("stress"), scaling.params.get("vegan"))
    assert scaling.status == "ok", scaling.reason
    assert scaling.values["stress"] < 0.1, scaling.values
    assert scaling.params["vegan"], "vegan version must be recorded"
    design = {"group": [meta[s]["group"] for s in names]}
    rda = db_rda(distances, names, design, permutations=99, seed=3)
    print("db_rda", rda.status, rda.values.get("r2"), rda.values.get("terms"))
    assert rda.status == "ok", rda.reason
    assert float(rda.values["r2"]) > 0.5, rda.values
    term = rda.values["terms"][0]
    assert term["term"].startswith("group"), term
    print("r bridge tests passed")


if __name__ == "__main__":
    main()
