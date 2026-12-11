#!/usr/bin/env python3
"""Supplementary Figure 1, drawn from the deposited corpus and host datasets.

  a) publication year of the primary studies, stacked by veterinary host
  b) distinct source genera among the positives, split by where they came from
  c) the fifteen best represented source genera across the core positives
  d) how close each host's matched negatives sit to its positives

Every number it works out is printed, and all four panels are written to
Figure_S1_source.csv.
"""
import csv, sys, collections
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import ks_2samp
from _data import DATA, Table, alias, done, out

BLUE, SKY, SAND, SLATE, GREY = "#198EB6", "#58D2EB", "#FBB058", "#283238", "#C9CFD3"

CORE = ["Homo_sapiens", "Bos_taurus", "Gallus_gallus",
        "Sus_scrofa", "Equus_caballus", "Canis_sp"]
VET = ["Bos_taurus", "Gallus_gallus", "Sus_scrofa", "Canis_sp", "Equus_caballus"]
BIB = "POS_SOURCE_ANTIGEN_BIBLIO"

# a reference whose antigens are filed under a combined id has no antigens of
# its own; two Canis references were dropped from the corpus after curation
MALFORMED = {"REF28; REF29", "REF31; REF32", "REF50"}
DROPPED = {"Canis_sp": {"REF-CANIS-025", "REF-CANIS-026"}}

NICE = {"Homo_sapiens": "Homo sapiens", "Bos_taurus": "Bos taurus",
        "Gallus_gallus": "Gallus gallus", "Sus_scrofa": "Sus scrofa",
        "Equus_caballus": "Equus caballus", "Canis_sp": "Canis sp."}


def meta(h):
    return pd.read_csv(DATA / "sequences" / alias(h) / "metadata.tsv", sep="\t")


def fasta(h):
    seq, cur = {}, None
    with open(DATA / "sequences" / alias(h) / "sequences.fasta") as f:
        for line in f:
            if line.startswith(">"):
                cur = line[1:].split()[0]; seq[cur] = []
            elif cur:
                seq[cur].append(line.strip())
    return {k: "".join(v) for k, v in seq.items()}


def studies():
    """The primary studies behind the curated corpus, with their year."""
    out = {}
    for h in VET:
        x = pd.ExcelFile(DATA / "corpus" / f"{h}.xlsx")
        have = {str(r).strip() for r in x.parse("ANTIGEN")["REF ID"].dropna()}
        keep = (have - MALFORMED) - DROPPED.get(h, set())
        r = x.parse("REFERENCE")
        r["REF ID"] = r["REF ID"].astype(str).str.strip()
        out[h] = r[r["REF ID"].isin(keep)].drop_duplicates("REF ID")
    return out


def genera(h):
    """Distinct source genera among the positives, by where the record came from."""
    p = meta(h).query("`class` == 'positive'")
    lit = set(p[p.label == BIB].genus.dropna())
    iedb = set(p[p.label != BIB].genus.dropna())
    return lit - iedb, lit & iedb, iedb - lit


def distances(h):
    """How far the matched negatives sit from the positives."""
    d, s = meta(h), fasta(h)
    pos = d.query("`class` == 'positive'"); neg = d.query("`class` == 'negative'")
    ks = ks_2samp(pos.length.values, neg.length.values).statistic
    aa = "ACDEFGHIKLMNPQRSTVWY"

    def profile(ids):
        c = collections.Counter()
        for i in ids:
            c.update(x for x in s.get(i, "") if x in aa)
        n = sum(c.values())
        return np.array([c[x] / n for x in aa])

    tv = 0.5 * np.abs(profile(pos.id) - profile(neg.id)).sum()
    return float(ks), float(tv)


def figure(ref, gen, top, dist):
    fig, ax = plt.subplots(2, 2, figsize=(13.0, 10.0), dpi=220)

    # a ── publication year, stacked by host
    col = {"Bos_taurus": SKY, "Gallus_gallus": SAND, "Sus_scrofa": BLUE,
           "Canis_sp": SLATE, "Equus_caballus": GREY}
    yrs = sorted({int(y) for r in ref.values() for y in r.YEAR.dropna()})
    base = np.zeros(len(yrs)); A = ax[0, 0]
    for h in VET:
        c = collections.Counter(int(y) for y in ref[h].YEAR.dropna())
        v = np.array([c[y] for y in yrs])
        A.bar(yrs, v, bottom=base, color=col[h], width=0.85,
              label=f"{NICE[h]} (n={len(ref[h])})")
        base += v
    A.set_xlabel("Publication year"); A.set_ylabel("Number of references")
    A.legend(frameon=False, fontsize=9, loc="upper left")

    # b ── distinct source genera among the positives
    B = ax[0, 1]
    order = sorted(gen, key=lambda h: -sum(gen[h]))
    y = np.arange(len(order))[::-1]
    left = np.zeros(len(order))
    for k, (lab, c) in enumerate((("Literature only", BLUE), ("Shared", SAND),
                                  ("IEDB only", SKY))):
        v = np.array([gen[h][k] for h in order])
        B.barh(y, v, left=left, color=c, height=0.55, label=lab)
        for yy, vv, ll in zip(y, v, left):
            if vv >= 6:
                B.text(ll + vv / 2, yy, str(vv), ha="center", va="center",
                       fontsize=9, color="white" if c != SAND else SLATE)
        left += v
    for yy, h in zip(y, order):
        B.text(left[list(order).index(h)] + 3, yy, str(sum(gen[h])),
               va="center", fontsize=9.5, color=SLATE)
    B.set_yticks(y); B.set_yticklabels([NICE[h] for h in order])
    B.set_xlabel("Distinct source genera among positives")
    B.set_xlim(0, max(sum(v) for v in gen.values()) * 1.18)
    B.legend(frameon=False, fontsize=9, ncol=3, loc="lower right")

    # c ── the fifteen best represented genera
    C = ax[1, 0]
    y = np.arange(len(top))[::-1]
    v = [n for _, n in top]
    sh = np.linspace(0, 1, len(top))
    cols = [matplotlib.colors.to_hex(np.array(matplotlib.colors.to_rgb(SLATE)) * (1 - t)
            + np.array(matplotlib.colors.to_rgb(BLUE)) * t) for t in sh]
    C.barh(y, v, color=cols, height=0.65)
    for yy, vv in zip(y, v):
        C.text(vv + max(v) * 0.015, yy, str(vv), va="center", fontsize=9.5, color=SLATE)
    C.set_yticks(y); C.set_yticklabels([g for g, _ in top], fontstyle="italic")
    C.set_xlabel("Number of positive immunogens"); C.set_xlim(0, max(v) * 1.15)

    # d ── positives against their matched negatives
    D = ax[1, 1]
    order = sorted(dist, key=lambda h: -dist[h][2])
    y = np.arange(len(order))[::-1]
    for off, k, c, lab in ((0.16, 0, SKY, "KS (length)"),
                           (-0.16, 1, SAND, "TV (amino-acid composition)")):
        v = [dist[h][k] for h in order]
        D.hlines(y + off, 0, v, color=c, lw=1.6)
        D.plot(v, y + off, "o", color=c, ms=8, label=lab)
    D.set_yticks(y); D.set_yticklabels([NICE[h] for h in order])
    D.set_xlabel("Distance between positive and negative classes")
    D.set_xlim(0, max(max(a, b) for a, b, _ in dist.values()) * 1.75)
    D.legend(frameon=False, fontsize=9, loc="upper right")

    for a in ax.ravel():
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(labelsize=9.5)
    for a, lab in zip(ax.ravel(), "abcd"):
        b = a.get_position()
        fig.text(b.x0 - 0.052, b.y1 + 0.028, lab, fontsize=15, fontweight="bold",
                 color=SLATE, va="top")
    fig.tight_layout(w_pad=3.0, h_pad=3.0, rect=[0.015, 0.01, 0.99, 0.97])
    fig.savefig(out("Figure_S1.png")); fig.savefig(out("Figure_S1.pdf"))
    plt.close(fig)


def main() -> int:
    c = Table("Supplementary Figure 1")

    ref = studies()
    print("a. primary studies behind the curated corpus\n")
    print(f"   {'host':<16}{'studies':>9}{'first':>7}{'last':>6}")
    for h in VET:
        r = ref[h]
        print(f"   {NICE[h]:<16}{len(r):>9}{int(r.YEAR.min()):>7}{int(r.YEAR.max()):>6}")
    tot = sum(len(r) for r in ref.values())
    print(f"   {'all five':<16}{tot:>9}")
    for h, want in zip(VET, (48, 15, 24, 23, 16)):
        c.add(f"studies, {NICE[h]}", len(ref[h]))
    c.add("studies in all", tot)

    gen = {h: tuple(len(x) for x in genera(h)) for h in CORE}
    print("\nb. distinct source genera among the positives\n")
    print(f"   {'host':<16}{'lit only':>9}{'shared':>8}{'IEDB only':>11}{'total':>7}")
    for h in sorted(gen, key=lambda k: -sum(gen[k])):
        v = gen[h]
        print(f"   {NICE[h]:<16}{v[0]:>9}{v[1]:>8}{v[2]:>11}{sum(v):>7}")
    for h, want in (("Bos_taurus", 37), ("Gallus_gallus", 30),
                    ("Sus_scrofa", 28), ("Equus_caballus", 23)):
        c.add(f"genera, {NICE[h]}", sum(gen[h]))

    cnt = collections.Counter()
    for h in CORE:
        cnt.update(meta(h).query("`class` == 'positive'").genus.dropna())
    top = cnt.most_common(15)
    print("\nc. the fifteen best represented source genera\n")
    for g, n in top:
        print(f"   {g:<20}{n:>5}")
    for k, (g, n) in enumerate(top, 1):
        c.add(f"rank {k}, {g}", n)

    dist = {}
    print("\nd. positives against their matched negatives\n")
    print(f"   {'host':<16}{'KS length':>11}{'TV composition':>16}{'n':>7}")
    for h in CORE:
        ks, tv = distances(h)
        dist[h] = (ks, tv, len(meta(h)))
        print(f"   {NICE[h]:<16}{ks:>11.4f}{tv:>16.4f}{dist[h][2]:>7}")

    figure(ref, gen, top, dist)
    with open(out("Figure_S1_source.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["panel", "host_or_genus", "measure", "value"])
        for h in VET:
            w.writerow(["a", NICE[h], "studies", len(ref[h])])
            for y, n in sorted(collections.Counter(int(x) for x in ref[h].YEAR.dropna()).items()):
                w.writerow(["a", NICE[h], f"studies_{y}", n])
        for h in CORE:
            for k, lab in enumerate(("literature_only", "shared", "iedb_only")):
                w.writerow(["b", NICE[h], lab, gen[h][k]])
        for g, n in top:
            w.writerow(["c", g, "positives", n])
        for h in CORE:
            w.writerow(["d", NICE[h], "ks_length", round(dist[h][0], 6)])
            w.writerow(["d", NICE[h], "tv_composition", round(dist[h][1], 6)])
    return done(c)


if __name__ == "__main__":
    sys.exit(main())
