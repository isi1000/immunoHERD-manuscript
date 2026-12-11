#!/usr/bin/env python3
"""Figure 5: what each species-specific model does on the other five hosts.

Thirty cross-species evaluations plus the six host-matched ones, computed from
the per-protein predictions in data/transfer/crossspecies_predicciones.csv.gz
rather than read off the deposited summary, which is then checked against them.
Panels a and c are the MCC and AUROC matrices, b and d compare each host's own
model against the five trained elsewhere.

Writes output/figure5_transfer.csv and output/fig5_transfer.png.
"""

import csv
import gzip
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import pandas as pd
from sklearn.metrics import (average_precision_score, balanced_accuracy_score,
                             f1_score, matthews_corrcoef, precision_score,
                             recall_score, roc_auc_score)

from _data import CORE, DATA, Table, done, load, out


def metrics_from_predictions():
    """Every cell of Figure 5, recomputed from the per-protein scores."""
    g = {}
    with gzip.open(DATA / "transfer" / "crossspecies_predicciones.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            g.setdefault((r["modelo"], r["test"]), ([], []))
            g[(r["modelo"], r["test"])][0].append(int(r["y_true"]))
            g[(r["modelo"], r["test"])][1].append(float(r["score"]))
    rows = []
    for (mod, tgt), (y, s) in sorted(g.items()):
        y, s = np.array(y), np.array(s)
        yp = (s > 0.5).astype(int)
        rows.append({"Modelo": mod, "Test": tgt,
                     "Tipo": "ESPECIFICO" if mod == tgt else "CROSS-SPECIES",
                     "AUROC": roc_auc_score(y, s),
                     "AUPRC": average_precision_score(y, s),
                     "Precision": precision_score(y, yp, zero_division=0),
                     "Recall": recall_score(y, yp, zero_division=0),
                     "F1": f1_score(y, yp, zero_division=0),
                     "MCC": matthews_corrcoef(y, yp),
                     "BalAcc": balanced_accuracy_score(y, yp),
                     "N": int(len(y)), "N_pos": int(y.sum())})
    return pd.DataFrame(rows)

BLUE, SAND, SLATE = "#198EB6", "#FBB058", "#283238"
SHORT = {h: h.split("_")[0] for h in CORE}


def figure(m):
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.4))
    for col, metric in enumerate(("MCC", "AUROC")):
        mat = np.full((len(CORE), len(CORE)), np.nan)
        for i, mod in enumerate(CORE):
            for j, tgt in enumerate(CORE):
                v = m[(m.Modelo == mod) & (m.Test == tgt)][metric]
                if len(v):
                    mat[i, j] = v.iloc[0]
        ax = axes[0][col]
        im = ax.imshow(mat, cmap="YlGnBu", vmin=np.nanmin(mat), vmax=np.nanmax(mat))
        for i in range(len(CORE)):
            for j in range(len(CORE)):
                if not np.isnan(mat[i, j]):
                    ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center",
                            fontsize=7,
                            color="white" if mat[i, j] > np.nanmean(mat) else SLATE)
        ax.set_xticks(range(len(CORE)))
        ax.set_xticklabels([SHORT[h] for h in CORE], rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(len(CORE)))
        ax.set_yticklabels([SHORT[h] for h in CORE], fontsize=8)
        ax.set_xlabel("evaluated on", fontsize=8)
        ax.set_ylabel("trained on", fontsize=8)
        ax.set_title(metric, fontsize=9, color=BLUE)
        fig.colorbar(im, ax=ax, fraction=0.046)

        ax = axes[1][col]
        own, mean_other, lo, hi = [], [], [], []
        for h in CORE:
            d = m[m.Test == h]
            own.append(d[d.Modelo == h][metric].iloc[0])
            o = d[d.Modelo != h][metric]
            mean_other.append(o.mean()); lo.append(o.min()); hi.append(o.max())
        x = np.arange(len(CORE))
        ax.vlines(x, lo, hi, color="0.75", lw=3)
        ax.plot(x, mean_other, "o", color=SAND, ms=6, label="transferred (mean, range)")
        ax.plot(x, own, "D", color=BLUE, ms=6, label="host-matched")
        ax.set_xticks(x)
        ax.set_xticklabels([SHORT[h] for h in CORE], rotation=45, ha="right", fontsize=8)
        ax.set_ylabel(metric, fontsize=8)
        ax.legend(fontsize=7, frameon=False)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(out("fig5_transfer.png"), dpi=300)
    plt.close(fig)


def main() -> int:
    m = metrics_from_predictions()
    m = m[m.Modelo.isin(CORE) & m.Test.isin(CORE)]

    # the deposited summary has to agree with what the predictions give
    dep = load("transfer", "crossspecies_metrics.csv").set_index(["Modelo", "Test"])
    agree = Table("the deposited summary against this recomputation")
    for _, r in m.iterrows():
        if (r.Modelo, r.Test) not in dep.index:
            continue
        for col in ("AUROC", "AUPRC", "Precision", "Recall", "F1", "MCC", "BalAcc"):
            agree.add(f"{r.Modelo}->{r.Test} {col}", r[col])

    cross = m[m.Modelo != m.Test]
    c = Table("Results — the thirty cross-species evaluations")
    c.add("evaluations", len(cross))
    c.add("above chance", int((cross.AUROC > 0.5).sum()))
    c.add("AUROC min", cross.AUROC.min())
    c.add("AUROC max", cross.AUROC.max())
    c.add("AUROC median", cross.AUROC.median())

    beats = Table("Results — the matched model against the mean of the transferred")
    n = 0
    for h in CORE:
        d = m[m.Test == h]
        own = d[d.Modelo == h].AUROC.iloc[0]
        n += own > d[d.Modelo != h].AUROC.mean()
    beats.add("hosts where matched wins", n)

    # the three cases where one transferred model narrowly beats the matched one
    narrow = []
    for h in CORE:
        d = m[m.Test == h]
        own = d[d.Modelo == h].AUROC.iloc[0]
        for _, r in d[d.Modelo != h].iterrows():
            if r.AUROC > own:
                narrow.append((r.Modelo, h, r.AUROC, own))
    print("transferred models that beat the matched one:")
    for mod, tgt, a, o in narrow:
        print(f"  {mod} on {tgt}: {a:.3f} versus {o:.3f}  (+{a - o:.3f})")
    exc = Table("Results — in how many hosts a transferred model wins")
    exc.add("hosts", len({t for _, t, _, _ in narrow}))
    m.to_csv(out("figure5_transfer.csv"), index=False)
    figure(m)

    return done(c, beats, exc, agree)


if __name__ == "__main__":
    sys.exit(main())
