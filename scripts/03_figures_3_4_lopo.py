#!/usr/bin/env python3
"""Figures 3 and 4: how each source-pathogen group behaves, seen and unseen.

Every group is scored twice from the same out-of-fold file: under the
homology-aware scheme, where the group is in training, and under
leave-one-pathogen-out, where it is withheld. Figure 3 is the second of
those, Figure 4 is one against the other.

Writes output/lopo_by_pathogen.csv, output/fig3_lopo_by_pathogen.png and
output/fig4_seen_vs_withheld.png.
"""

import csv
import gzip
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score

from _data import CORE, DATA, Table, done, out

# manchabirds 'martin'
BLUE, LIGHT, SAND, SLATE = "#198EB6", "#58D2EB", "#FBB058", "#283238"
TOP_HOMO = 16          # Homo has 66 groups; the legend shows the largest 16


def by_group():
    """(host, scheme, group) -> list of (score, label)."""
    d = defaultdict(list)
    with gzip.open(DATA / "individual" / "all_hosts_oof_predictions.csv.gz", "rt") as fh:
        for r in csv.DictReader(fh):
            d[(r["host"], r["scheme"], r["pathogen"])].append(
                (float(r["y_score"]), int(float(r["y_true"]))))
    return d


def auc(pairs):
    y = [p[1] for p in pairs]
    return roc_auc_score(y, [p[0] for p in pairs]) if 0 < sum(y) < len(y) else float("nan")


def figures(rows):
    for n, (fname, title) in enumerate((("fig3_lopo_by_pathogen.png", "withheld"),
                                        ("fig4_seen_vs_withheld.png", "both"))):
        fig, axes = plt.subplots(2, 3, figsize=(13, 8))
        for ax, host in zip(axes.ravel(), CORE):
            r = [x for x in rows if x["host"] == host]
            r.sort(key=lambda x: -(x["auroc_lopo"] if title == "withheld"
                                   else x["auroc_homology"]))
            if host == "Homo_sapiens":
                r = sorted(r, key=lambda x: -x["n"])[:TOP_HOMO]
                r.sort(key=lambda x: -(x["auroc_lopo"] if title == "withheld"
                                       else x["auroc_homology"]))
            y = range(len(r))
            if title == "withheld":
                ax.barh(list(y), [x["auroc_lopo"] for x in r], 0.65, color=BLUE)
            else:
                ax.barh(list(y), [x["auroc_homology"] for x in r], 0.65,
                        color=LIGHT, label="in training")
                ax.plot([x["auroc_lopo"] for x in r], list(y), "o", ms=4,
                        color=SAND, label="withheld")
            ax.axvline(0.5, color="0.5", lw=0.8, ls="--")
            ax.set_yticks(list(y))
            ax.set_yticklabels([x["group"].replace("genus:", "").replace("family:", "")
                                for x in r], fontsize=6)
            ax.invert_yaxis()
            ax.set_xlim(0, 1)
            ax.set_title(host.replace("_", " "), fontsize=9, style="italic", color=BLUE)
            ax.set_xlabel("AUROC", fontsize=8)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
        if title != "withheld":
            axes[0][0].legend(fontsize=7, frameon=False, loc="lower right")
        fig.tight_layout()
        fig.savefig(out(fname), dpi=300)
        plt.close(fig)


def main() -> int:
    d = by_group()
    rows = []
    for host in CORE:
        groups = sorted({g for (h, s, g) in d if h == host and s == "lopo"})
        for g in groups:
            lopo, hom = d[(host, "lopo", g)], d[(host, "homology", g)]
            rows.append({"host": host, "group": g, "n": len(lopo),
                         "n_pos": sum(p[1] for p in lopo),
                         "auroc_lopo": auc(lopo), "auroc_homology": auc(hom)})

    chk = Table("Table 2 — groups withheld, and the pooled LOPO AUROC")
    for host in CORE:
        r = [x for x in rows if x["host"] == host]
        chk.add(f"{host} groups", len(r))
        pooled = [p for g in r for p in d[(host, "lopo", g["group"])]]
        chk.add(f"{host} pooled AUROC", auc(pooled))

    cover = Table("Figure 3 legend — what the sixteen largest Homo groups cover")
    homo = sorted((x for x in rows if x["host"] == "Homo_sapiens"),
                  key=lambda x: -x["n"])
    cover.add("share of records, %", 100 * sum(x["n"] for x in homo[:TOP_HOMO])
              / sum(x["n"] for x in homo))
    with (out("lopo_by_pathogen.csv")).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    figures(rows)

    return done(chk, cover)


if __name__ == "__main__":
    sys.exit(main())
