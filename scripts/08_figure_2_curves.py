#!/usr/bin/env python3
"""Figure 2: the six individual models, fold by fold.

Panel a is the out-of-fold metrics per host, b the ROC curves of the five
homology-aware folds with the pooled curve over them, c the same for
precision-recall with the prevalence of each host marked.

Writes output/figure2_curves.csv and output/fig2_curves.png.
"""

import csv
import gzip
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import (average_precision_score, precision_recall_curve,
                             roc_auc_score, roc_curve)

from _data import CORE, DATA, HOST_COLOURS, Table, done, individual_summary, out

BLUE, SAND = "#198EB6", "#FBB058"
FOLD_COLOURS = ["#FBB058", "#58D2EB", "#198EB6", "#283238", "#9BC4D6"]
METRICS = ["auroc", "auprc", "precision", "recall", "f1", "mcc", "bacc"]


def oof():
    """host -> fold -> (scores, labels); fold "pooled" is every record."""
    d = defaultdict(lambda: defaultdict(lambda: ([], [])))
    with gzip.open(DATA / "individual" / "all_hosts_oof_predictions.csv.gz", "rt") as fh:
        for r in csv.DictReader(fh):
            if r["scheme"] != "homology":
                continue
            y, s = int(float(r["y_true"])), float(r["y_score"])
            for k in (r["homology_fold"], "pooled"):
                d[r["host"]][k][0].append(s)
                d[r["host"]][k][1].append(y)
    return d


def figure(d, t1):
    fig = plt.figure(figsize=(12, 9.5))
    gs = fig.add_gridspec(3, 6, height_ratios=[0.9, 1, 1], hspace=0.45, wspace=0.45)

    ax = fig.add_subplot(gs[0, :])
    x = np.arange(len(METRICS))
    w = 0.13
    for i, h in enumerate(CORE):
        ax.bar(x + (i - 2.5) * w, [t1[h][m] for m in METRICS], w,
               label=h.replace("_", " "), color=HOST_COLOURS[h])
    ax.axhline(0.5, color="0.6", lw=0.8, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels([m.upper() if m in ("auroc", "auprc", "mcc") else m.capitalize()
                        for m in METRICS], fontsize=8)
    ax.set_ylim(0, 1)
    ax.set_ylabel("value", fontsize=8)
    ax.legend(fontsize=7, frameon=False, ncol=6, loc="upper center",
              bbox_to_anchor=(0.5, 1.22))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.text(-0.04, 1.3, "a", transform=ax.transAxes, fontsize=13, fontweight="bold")

    for row, kind in ((1, "roc"), (2, "pr")):
        for col, h in enumerate(CORE):
            a = fig.add_subplot(gs[row, col])
            folds = sorted(k for k in d[h] if k != "pooled")
            for i, f in enumerate(folds):
                s, y = d[h][f]
                if kind == "roc":
                    fpr, tpr, _ = roc_curve(y, s)
                    a.plot(fpr, tpr, lw=0.8, color=FOLD_COLOURS[i % len(FOLD_COLOURS)])
                else:
                    pr, rc, _ = precision_recall_curve(y, s)
                    a.plot(rc, pr, lw=0.8, color=FOLD_COLOURS[i % len(FOLD_COLOURS)])
            s, y = d[h]["pooled"]
            if kind == "roc":
                fpr, tpr, _ = roc_curve(y, s)
                a.plot(fpr, tpr, lw=2, color=BLUE)
                a.plot([0, 1], [0, 1], lw=0.8, ls="--", color="0.6")
                a.set_xlabel("FPR", fontsize=7); a.set_ylabel("TPR", fontsize=7)
                a.set_title(f"{h.replace('_', ' ')}\nAUROC {roc_auc_score(y, s):.3f}",
                            fontsize=7.5, style="italic")
            else:
                pr, rc, _ = precision_recall_curve(y, s)
                a.plot(rc, pr, lw=2, color=BLUE)
                a.axhline(np.mean(y), lw=0.8, ls="--", color="0.6")
                a.set_xlabel("recall", fontsize=7); a.set_ylabel("precision", fontsize=7)
                a.set_title(f"AUPRC {average_precision_score(y, s):.3f}", fontsize=7.5)
            a.set_xlim(0, 1); a.set_ylim(0, 1.02)
            a.tick_params(labelsize=6)
            for sp in ("top", "right"):
                a.spines[sp].set_visible(False)
            if col == 0:
                a.text(-0.42, 1.12, "b" if kind == "roc" else "c",
                       transform=a.transAxes, fontsize=13, fontweight="bold")
    fig.savefig(out("fig2_curves.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    d = oof()
    summ = individual_summary().query("scheme == 'homology'").set_index("host")
    COL = {"auroc": "auc_roc", "auprc": "auc_pr"}

    t1, rows = {}, []
    for h in CORE:
        s, y = d[h]["pooled"]
        t1[h] = {m: float(summ.loc[h, COL.get(m, m)]) for m in METRICS}
        for f in sorted(d[h]):
            sf, yf = d[h][f]
            rows.append({"host": h, "fold": f, "n": len(yf), "n_pos": sum(yf),
                         "prevalence": f"{np.mean(yf):.4f}",
                         "auroc": f"{roc_auc_score(yf, sf):.4f}",
                         "auprc": f"{average_precision_score(yf, sf):.4f}"})

    c = Table("Figure 2b,c — the pooled curves against Table 1")
    for h in CORE:
        s, y = d[h]["pooled"]
        c.add(f"{h} AUROC", roc_auc_score(y, s))
        c.add(f"{h} AUPRC", average_precision_score(y, s))

    folds = Table("Figure 2b — five folds per host, and the prevalence line")
    for h in CORE:
        folds.add(f"{h} folds", len([k for k in d[h] if k != "pooled"]))
        s, y = d[h]["pooled"]
        n_pos = int(summ.loc[h, "n_pos"])
        folds.add(f"{h} prevalence", np.mean(y))
    with (out("figure2_curves.csv")).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    figure(d, t1)

    return done(c, folds)


if __name__ == "__main__":
    sys.exit(main())
