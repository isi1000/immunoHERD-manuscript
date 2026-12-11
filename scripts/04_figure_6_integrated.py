#!/usr/bin/env python3
"""Figure 6a-b: the integrated model, head by head.

Per-species metrics for the fifteen heads, recomputed from the out-of-fold
scores, plus the pooled AUROC and AUPRC quoted in Results. The multi-head
versus pooled ablation is in 12_ablation_pooled.py.

Writes output/figure6_integrated.csv and draws the whole of Figure 6, all six
panels, from the deposited predictions: panel d needs the Table 3 benchmark, so
02_table_3_benchmark.py has to have run first.
"""

import math
import sys

import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from _data import CORE, Table, done, load, out
from _figure6 import figure


def per_species(o, shipped):
    """Recompute each head's metrics from the out-of-fold scores."""
    rows = []
    for sp, g in o.groupby("species_true"):
        y, s = g.y_true.values, g.y_score_correct_head.values
        tp = int(((y == 1) & (s >= 0.5)).sum()); fp = int(((y == 0) & (s >= 0.5)).sum())
        fn = int(((y == 1) & (s < 0.5)).sum());  tn = int(((y == 0) & (s < 0.5)).sum())
        p = tp / (tp + fp) if tp + fp else 0.0
        rc = tp / (tp + fn) if tp + fn else 0.0
        den = math.sqrt(float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)))
        rows.append({"especie": sp, "n": len(g),
                     "AUROC": roc_auc_score(y, s),
                     "AUPRC": average_precision_score(y, s),
                     "Precision": p, "Recall": rc,
                     "F1": 2 * p * rc / (p + rc) if p + rc else 0.0,
                     "MCC": (tp * tn - fp * fn) / den if den else 0.0,
                     "Accuracy": (tp + tn) / len(g)})
    out = pd.DataFrame(rows)
    # tipo (core / auxiliary) is not derivable here
    return out.merge(shipped[["especie", "tipo"]], on="especie")


def main() -> int:
    o = load("integrated", "oof_MULTIHEAD_todas_las_heads.csv.gz")
    shipped = load("integrated", "metricas_por_especie_MULTIHEAD.csv")
    m = per_species(o, shipped)
    m.to_csv(out("figure6_integrated.csv"), index=False)

    t3 = out("table3_benchmark.csv")
    if t3.exists():
        b = pd.read_csv(t3)
        col = {c.lower(): c for c in b.columns}
        mcc = {(r[col["host"]], r[col["method"]]): float(r[col["mcc"]])
               for _, r in b.iterrows()}
        print(f"\nFigure 6 drawn to {figure(mcc).name}")
    else:
        print(f"\n{t3.name} is missing: run 02_table_3_benchmark.py to draw Figure 6")

    print("Figure 6 — integrated model, per species")
    print(m.round(4).to_string(index=False))

    # The three AUROCs quoted in Results are pooled over samples within each
    # subset, not macro averages over species. Recompute them from the
    # out-of-fold scores so the distinction is on the record.
    auc = lambda d: roc_auc_score(d.y_true, d.y_score_correct_head)
    print(f"\npooled over samples: all {auc(o):.4f}, core {auc(o[o.is_core]):.4f}, "
          f"auxiliary {auc(o[~o.is_core]):.4f}")
    print(f"macro over species:  core {m[m.tipo == 'core'].AUROC.mean():.4f}, "
          f"auxiliary {m[m.tipo != 'core'].AUROC.mean():.4f}")

    c = Table("Integrated model")
    c.add("pooled AUROC", auc(o))
    c.add("pooled AUPRC", average_precision_score(o.y_true, o.y_score_correct_head))
    c.add("pooled AUROC, core", auc(o[o.is_core]))
    c.add("pooled AUROC, auxiliary", auc(o[~o.is_core]))

    # the per-host integrated rows of Table 3 (Homo is not in that table)
    byname = m.set_index("especie")
    for h in CORE:
        for col, key in (("Precision", "precision"), ("Recall", "recall"),
                         ("F1", "f1"), ("MCC", "mcc")):
            c.add(f"{h} {key}", byname.loc[h, col])
    for h in ("Capra_hircus", "Ovis_aries"):
        c.add(f"{h} AUROC", byname.loc[h, "AUROC"])
    agree = Table("the shipped per-species file against this recomputation")
    sh = shipped.set_index("especie")
    for _, x in m.iterrows():
        for col in ("AUROC", "AUPRC", "MCC"):
            agree.add(f"{x.especie} {col}", x[col])

    aux = m[m.tipo != "core"].AUROC
    c.add("auxiliary AUROC, lowest", aux.min())
    c.add("auxiliary AUROC, highest", aux.max())
    return done(c, agree)


if __name__ == "__main__":
    sys.exit(main())
