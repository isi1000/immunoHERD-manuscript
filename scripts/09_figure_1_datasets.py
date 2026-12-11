#!/usr/bin/env python3
"""Figure 1: what the datasets are made of.

Panel b is the composition of each host, split by where the positives came from,
with the de-leaked total marked. Panel c is the length distribution of positives
against negatives, pooled, with the two-sample Kolmogorov-Smirnov statistic.
Panel d is the taxonomic domain of each positive's source organism.

Panel a, the assay techniques of the 126 primary studies, is not reproducible
here: the per-study assay is not in the deposited metadata.

Writes output/figure1_composition.csv, output/figure1_domains.csv and
output/fig1_datasets.png.
"""

import csv
import sys
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import ks_2samp

from _data import ALIAS, CORE, DATA, Table, done, individual_summary, load, out

BLUE, LIGHT, SAND, SLATE, PALE = "#198EB6", "#58D2EB", "#FBB058", "#283238", "#DDE8F2"
DOMAINS = ["Eukaryotes", "Prokaryotes", "Viruses", "Unassigned"]
DOMAIN_COLOUR = dict(zip(DOMAINS, [BLUE, SAND, LIGHT, PALE]))
# el fichero de taxonomia escribe dos hosts sin la barra baja final


def composition():
    """Per host with a deposited metadata.tsv: where each positive came from."""
    out = {}
    for h in CORE:
        p = DATA / "sequences" / h / "metadata.tsv"
        if not p.exists():
            continue
        c = Counter()
        for r in csv.DictReader(p.open(), delimiter="\t"):
            if r["class"] == "negative":
                c["negatives"] += 1
            elif r["confidence_level"] == "bibliographic":
                c["literature"] += 1
            else:
                c["iedb"] += 1
        out[h] = c
    return out


def domains():
    """Per host: the domain of each positive's source organism."""
    cls = {}
    for r in csv.DictReader((DATA / "folds" / "global_cv_folds.csv").open()):
        cls[(r["species"], r["id"])] = r["class"]
    d = defaultdict(Counter)
    with (DATA / "taxonomy" / "source_organism_domain.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            host = ALIAS.get(r["host"], r["host"])
            if cls.get((host, r["id"])) == "positive":
                d[host][r["domain_group"]] += 1
    return d


def lengths():
    pos, neg = [], []
    for r in csv.DictReader((DATA / "folds" / "global_cv_folds.csv").open()):
        if r["species"] not in CORE:
            continue
        (pos if r["class"] == "positive" else neg).append(int(r["length"]))
    return np.array(pos), np.array(neg)


def figure(comp, dom, pos, neg, ks, deleaked):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))

    ax = axes[0]
    hosts = [h for h in CORE if h in comp]
    y = np.arange(len(hosts))
    left = np.zeros(len(hosts))
    for key, colour, label in (("literature", BLUE, "literature positives"),
                               ("iedb", LIGHT, "IEDB positives"),
                               ("negatives", SAND, "matched negatives")):
        v = np.array([comp[h][key] for h in hosts], float)
        ax.barh(y, v, 0.6, left=left, color=colour, label=label)
        left += v
    for i, h in enumerate(hosts):
        ax.plot([deleaked[h]], [i], marker="|", ms=14, color=SLATE, mew=2)
        ax.text(left[i] * 1.02, i, f"{int(left[i])} / {deleaked[h]}",
                va="center", fontsize=6.5)
    ax.set_yticks(y)
    ax.set_yticklabels([h.replace("_", " ") for h in hosts], fontsize=7.5, style="italic")
    ax.invert_yaxis()
    ax.set_xlabel("records", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False, loc="lower right")
    ax.set_title("b", loc="left", fontweight="bold", fontsize=13)

    ax = axes[1]
    bins = np.logspace(np.log10(min(pos.min(), neg.min())),
                       np.log10(max(pos.max(), neg.max())), 45)
    ax.hist(pos, bins=bins, alpha=0.65, color=BLUE, label="positives")
    ax.hist(neg, bins=bins, alpha=0.65, color=SAND, label="negatives")
    ax.set_xscale("log")
    ax.set_xlabel("length (aa)", fontsize=8)
    ax.set_ylabel("records", fontsize=8)
    ax.legend(fontsize=7, frameon=False)
    ax.text(0.97, 0.80, f"KS = {ks.statistic:.3f}", transform=ax.transAxes,
            ha="right", fontsize=7.5)
    ax.set_title("c", loc="left", fontweight="bold", fontsize=13)

    ax = axes[2]
    hosts = [h for h in CORE if h in dom]
    y = np.arange(len(hosts))
    left = np.zeros(len(hosts))
    for d in DOMAINS:
        v = np.array([100 * dom[h][d] / sum(dom[h].values()) for h in hosts])
        ax.barh(y, v, 0.6, left=left, color=DOMAIN_COLOUR[d], label=d)
        for i, h in enumerate(hosts):
            if v[i] >= 8:
                ax.text(left[i] + v[i] / 2, i, str(dom[h][d]), ha="center",
                        va="center", fontsize=6,
                        color="white" if d in ("Eukaryotes",) else SLATE)
        left += v
    ax.set_yticks(y)
    ax.set_yticklabels([h.replace("_", " ") for h in hosts], fontsize=7.5, style="italic")
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("% of that host's positives", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False, ncol=2, loc="lower right")
    ax.set_title("d", loc="left", fontweight="bold", fontsize=13)

    for a in axes:
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
        a.tick_params(labelsize=7)
    fig.tight_layout()
    fig.savefig(out("fig1_datasets.png"), dpi=300)
    plt.close(fig)


def main() -> int:

    comp, dom = composition(), domains()
    pos, neg = lengths()
    ks = ks_2samp(pos, neg)

    # las retiradas por el de-leak, separadas por clase: la composicion total las
    # incluye, los positivos de la Tabla 1 no.
    g = load("folds", "global_cv_folds.csv")
    cls = dict(zip(zip(g.species, g.id), g["class"]))
    rm_df = load("deleak", "deleaked_training_ids.csv").drop_duplicates(["species", "id"])
    rm = rm_df.species.value_counts().to_dict()
    rm_pos = rm_df[[cls.get((s, i)) == "positive"
                    for s, i in zip(rm_df.species, rm_df.id)]].species.value_counts().to_dict()
    summ = individual_summary().query("scheme == 'homology'").set_index("host")
    deleaked = {h: int(summ.loc[h, "n"]) for h in CORE}

    print("de-leak, by class")
    for h in CORE:
        print(f"  {h:<16} removed {rm.get(h, 0):>4}  of which positive {rm_pos.get(h, 0):>4}")

    print("\npanel b — composition of each deposited host")
    for h, c in comp.items():
        tot = sum(c.values())
        print(f"  {h:<16} literature {c['literature']:>4}  IEDB {c['iedb']:>4}  "
              f"negatives {c['negatives']:>4}  total {tot:>5}  de-leaked {deleaked[h]:>5}")
    print(f"\npanel c — Kolmogorov-Smirnov, positives against negatives: "
          f"D = {ks.statistic:.4f}, p = {ks.pvalue:.3g}")
    print("\npanel d — domain of the source organism, per host")
    for h in CORE:
        tot = sum(dom[h].values())
        print(f"  {h:<16} " + "  ".join(
            f"{d} {dom[h][d]} ({100 * dom[h][d] / tot:.1f}%)" for d in DOMAINS))

    c = Table("panel b — the composition adds up to the deposited total")
    for h in comp:
        c.add(f"{h} total", sum(comp[h].values()))
    d = Table("panel d — positives counted against Table 1")
    for h in CORE:
        d.add(f"{h} positives", sum(dom[h].values()))
    with (out("figure1_composition.csv")).open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["host", "literature", "iedb", "negatives", "total", "deleaked"])
        for h, x in comp.items():
            w.writerow([h, x["literature"], x["iedb"], x["negatives"],
                        sum(x.values()), deleaked[h]])
    with (out("figure1_domains.csv")).open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["host"] + DOMAINS)
        for h in CORE:
            w.writerow([h] + [dom[h][x] for x in DOMAINS])
    figure(comp, dom, pos, neg, ks, deleaked)

    with open(out("figure1_lengths.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["class", "length"])
        for v in pos:
            w.writerow(["positive", int(v)])
        for v in neg:
            w.writerow(["negative", int(v)])

    return done(c, d)


if __name__ == "__main__":
    sys.exit(main())
