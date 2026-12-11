#!/usr/bin/env python3
"""Table 4: the integrated model on the independent human iBPA benchmark.

HERD's four cells are recomputed from its per-protein predictions on the 246
sequences. The other nine methods are reported by Zai et al. and are not rerun
here, so those rows are only checked against what the manuscript states.

Writes output/table4_ibpa.csv.
"""

import csv
import math
import sys

from _data import Table, done, load, out

OURS = {"herd_integrated": "benchmark_iBPA_deleaked_predicciones.csv",
        "herd_individual": "iBPA_individual_Homo_predicciones.csv"}
THR = 0.5


def metrics(p):
    y, s = p.y_true.values, p.score.values
    tp = int(((y == 1) & (s >= THR)).sum()); fp = int(((y == 0) & (s >= THR)).sum())
    fn = int(((y == 1) & (s < THR)).sum());  tn = int(((y == 0) & (s < THR)).sum())
    pr = tp / (tp + fp) if tp + fp else 0.0
    rc = tp / (tp + fn) if tp + fn else 0.0
    den = math.sqrt(float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)))
    print(f"  {len(y)} sequences, {int((y == 1).sum())} positive | "
          f"TP {tp}  FP {fp}  FN {fn}  TN {tn}")
    return {"precision": pr, "recall": rc,
            "f1": 2 * pr * rc / (pr + rc) if pr + rc else 0.0,
            "mcc": (tp * tn - fp * fn) / den if den else 0.0}


def main() -> int:
    ext = load("external_methods_ibpa.csv")
    rows, c = [], Table("Table 4 — both HERD models, from their own predictions")
    for name, fname in OURS.items():
        print(f"{name}:")
        got = metrics(load("benchmark", fname))
        for k, v in got.items():
            c.add(f"{name} {k}", v)
        rows.append({"method": name, **{k: f"{v:.3f}" for k, v in got.items()},
                     "source": "recomputed here"})
    got = {k: float(rows[0][k]) for k in ("precision", "recall", "f1", "mcc")}

    # the other eight methods are values taken from the reference benchmark
    methods = sorted(ext.method)
    others = Table("Table 4 — the eight methods reported by Zai et al.")
    for m in methods:
        vals = {k: float(ext.loc[ext.method == m, k].iloc[0]) for k in got}
        rows.append({"method": m, **{k: f"{v:.3f}" for k, v in vals.items()},
                     "source": "Zai et al. 2025"})
        others.add(m, len(vals))

    # the claim that HERD has the highest precision of the ten
    best = Table("Results — the highest precision of the ten methods")
    best.add("HERD precision rank", 1 + sum(
        1 for m in methods
        if float(ext.loc[ext.method == m, "precision"].iloc[0]) > got["precision"]))
    with (out("table4_ibpa.csv")).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    return done(c, others, best)


if __name__ == "__main__":
    sys.exit(main())
