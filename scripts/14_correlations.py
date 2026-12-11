#!/usr/bin/env python3
"""Three correlations over the hosts, computed from the predictions.

  1. discrimination against dataset size, excluding Homo sapiens
  2. fold-to-fold dispersion against dataset size
  3. group size against the homology-aware minus LOPO gap, pooled over the
     pathogen groups and within each host

Nothing here is read off a summary: every AUROC is computed from the
out-of-fold scores in data/individual/.
"""
import csv, gzip, sys, collections
import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from _data import DATA, Table, done, out

CORE = ["Homo_sapiens", "Bos_taurus", "Sus_scrofa", "Gallus_gallus",
        "Canis_sp", "Equus_caballus"]

def auc(rows):
    y = np.array([float(r["y_true"]) for r in rows])
    s = np.array([float(r["y_score"]) for r in rows])
    return roc_auc_score(y, s) if len(set(y)) > 1 else np.nan

def main() -> int:
    with gzip.open(DATA / "individual" / "all_hosts_oof_predictions.csv.gz", "rt") as f:
        oof = list(csv.DictReader(f))
    hom = collections.defaultdict(list); lop = collections.defaultdict(list)
    for r in oof:
        (hom if r["scheme"] == "homology" else lop)[r["host"]].append(r)

    c = Table("the three correlations")

    # 1 ── discrimination against dataset size, Homo excluded
    print("1. discrimination against dataset size (Homo sapiens excluded)\n")
    print(f"   {'host':<16}{'positives':>10}{'AUROC':>9}")
    npos, aur, filas = [], [], []
    for h in CORE:
        n = sum(1 for r in hom[h] if r["y_true"] == "1")
        a = auc(hom[h])
        print(f"   {h:<16}{n:>10}{a:>9.3f}")
        filas.append({"host": h, "positives": n, "AUROC": round(a, 4)})
        if h != "Homo_sapiens":
            npos.append(n); aur.append(a)
    rho6, p6 = spearmanr([r["positives"] for r in filas], [r["AUROC"] for r in filas])
    rho, p = spearmanr(npos, aur)
    print(f"\n   all six hosts        rho = {rho6:+.2f}, p = {p6:.2f}")
    print(f"   Homo sapiens excluded rho = {rho:+.2f}, p = {p:.2f}")

    c.add("rho, dataset size vs AUROC", round(rho, 2))
    c.add("p value", round(p, 2))
    smallest = min(filas[1:], key=lambda r: r["positives"])
    second = sorted(filas[1:], key=lambda r: r["positives"])[1]
    c.add("smallest set, positives", smallest["positives"])
    c.add("next smallest, positives", second["positives"])

    # 2 ── fold-to-fold dispersion
    print("\n2. dispersion across the five homology folds\n")
    print(f"   {'host':<16}{'sd AUROC':>10}")
    disp = {}
    for h in CORE:
        g = collections.defaultdict(list)
        for r in hom[h]:
            g[r["homology_fold"]].append(r)
        v = [auc(g[k]) for k in sorted(g)]
        disp[h] = float(np.std(v, ddof=1))
        print(f"   {h:<16}{disp[h]:>10.3f}")
        for r in filas:
            if r["host"] == h: r["sd_AUROC_folds"] = round(disp[h], 4)
    for h, want in (("Homo_sapiens", 0.008), ("Bos_taurus", 0.056), ("Canis_sp", 0.049)):
        c.add(f"sd across folds, {h}", round(disp[h], 3))

    # 3 ── group size against the homology-minus-LOPO gap
    print("\n3. group size against the homology-aware minus LOPO gap\n")
    tam, gap, porhost = [], [], collections.defaultdict(lambda: ([], []))
    for h in CORE:
        gh = collections.defaultdict(list); gl = collections.defaultdict(list)
        for r in hom[h]: gh[r["pathogen"]].append(r)
        for r in lop[h]: gl[r["pathogen"]].append(r)
        for k in gh:
            if k not in gl: continue
            a, b = auc(gh[k]), auc(gl[k])
            if np.isnan(a) or np.isnan(b): continue
            n = len(gh[k])
            tam.append(n); gap.append(a - b)
            porhost[h][0].append(n); porhost[h][1].append(a - b)
    rho3, p3 = spearmanr(tam, gap)
    print(f"   {len(tam)} pathogen groups")
    print(f"   Spearman rho = {rho3:.2f}, p = {p3:.4f}")
    c.add("rho, group size vs gap", round(rho3, 2))
    c.add("p value", p3)
    print(f"\n   {'host':<16}{'groups':>8}{'rho':>8}")
    pos = 0
    for h in CORE:
        n, g = porhost[h]
        r_, _ = spearmanr(n, g)
        pos += r_ > 0
        print(f"   {h:<16}{len(n):>8}{r_:>8.2f}")
    print(f"\n   positive in {pos} of {len(CORE)} hosts")
    c.add("hosts with a positive rho", pos)
    with open(out("correlations.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)
    return done(c)

if __name__ == "__main__":
    sys.exit(main())
