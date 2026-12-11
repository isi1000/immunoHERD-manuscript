#!/usr/bin/env python3
"""Dataset composition, the de-leak audit, and the homology-aware check.

Produces the record counts quoted in Results and Methods, lists what the
de-leak removed and why, and verifies that no homology cluster is split
across cross-validation folds.

Writes output/dataset_counts.csv and output/deleak_by_host.csv.
"""

import sys

import pandas as pd

from _data import CORE, Table, done, load, out


def main() -> int:
    g = load("folds", "global_cv_folds.csv")
    rm = load("deleak", "deleaked_training_ids.csv")
    summ = load("individual", "all_hosts_summary.csv").drop_duplicates()

    # composition, before the de-leak
    comp = (g.pivot_table(index="species", columns="class", values="id",
                          aggfunc="count", fill_value=0)
              .rename_axis(None, axis=1))
    comp["total"] = comp.sum(axis=1)
    comp = comp.sort_values("total", ascending=False)
    comp.to_csv(out("dataset_counts.csv"))

    print(comp.to_string())
    print(f"\n{len(g):,} records, {g.species.nunique()} species, "
          f"{(g['class'] == 'positive').sum():,} positive")

    # de-leak: what came out, and does it land on the published sizes
    removed = set(zip(rm.species, rm.id))
    keep = g[[(s, i) not in removed for s, i in zip(g.species, g.id)]]

    # one row per external hit, so count distinct records, not rows
    uniq = rm.drop_duplicates(["species", "id"])
    by_host = (uniq.groupby(["species", "source"]).size()
                   .unstack(fill_value=0).reindex(CORE).fillna(0).astype(int))
    by_host["in_cv_table"] = [
        int(((uniq.species == h) & uniq.id.isin(g.id[g.species == h])).sum())
        for h in CORE]
    by_host.to_csv(out("deleak_by_host.csv"))
    print(f"\nde-leak: {len(rm)} rows, {len(uniq)} distinct records, "
          f"{len(removed & set(zip(g.species, g.id)))} of them in the CV table")
    print(by_host.to_string())

    sizes = Table("Dataset size after the de-leak")
    h = summ[summ.scheme == "homology"].set_index("host")
    for host in CORE:
        sub = keep[keep.species == host]
        sizes.add(f"{host} n", len(sub))
        sizes.add(f"{host} positives", int((sub["class"] == "positive").sum()))
        sizes.add(f"{host} negatives", int((sub["class"] == "negative").sum()))

    # the methodological claim: clusters do not straddle folds
    spread = g.groupby("cluster_rep").fold.nunique()
    integrity = Table("Homology-aware cross-validation")
    integrity.add("records", len(g))
    integrity.add("folds", g.fold.nunique())
    integrity.add("clusters split across folds", int((spread > 1).sum()))
    # not quoted in the manuscript; reported so the numbers exist somewhere
    integrity.add("species", g.species.nunique())
    integrity.add("homology clusters", len(spread))
    integrity.add("records removed by the de-leak", len(uniq))

    return done(sizes, integrity)


if __name__ == "__main__":
    sys.exit(main())
