#!/usr/bin/env python3
"""Multi-head versus pooled ablation: the ΔAUROC per host and its interval.

Recomputed from the two sets of out-of-fold predictions with the original
procedure: paired resampling stratified by class, 2,000 draws, percentile
interval, and the per-host seed SEED + 100 + k over the host order the
training notebook used. Both ends of every interval are checked against
data/integrated/bootstrap_delta_multihead_vs_pooled.csv and the recomputed
values are written to output/ablation_pooled.csv.
"""
import csv, gzip, sys
import numpy as np
from sklearn.metrics import roc_auc_score
from _data import DATA, out

SEED, N_BOOT = 42, 2000
# the order the notebook iterated over, which fixes each host's seed
CORE = ["Bos_taurus", "Gallus_gallus", "Homo_sapiens",
        "Equus_caballus", "Sus_scrofa", "Canis_sp"]

def delta_ci(y, a, b, seed, B=N_BOOT):
    pos, neg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    if not len(pos) or not len(neg):
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    d = np.empty(B)
    for i in range(B):
        ii = np.concatenate([rng.choice(pos, len(pos), replace=True),
                             rng.choice(neg, len(neg), replace=True)])
        d[i] = roc_auc_score(y[ii], a[ii]) - roc_auc_score(y[ii], b[ii])
    lo, hi = np.quantile(d, [0.025, 0.975])
    return roc_auc_score(y, a) - roc_auc_score(y, b), float(lo), float(hi)

def main() -> int:
    with gzip.open(DATA / "integrated" / "oof_MULTIHEAD_todas_las_heads.csv.gz", "rt") as f:
        mh = list(csv.DictReader(f))
    po = list(csv.DictReader(open(DATA / "integrated" / "oof_POOLED_alineado.csv")))
    assert len(mh) == len(po) and all(
        x["global_index"] == z["global_index"] for x, z in zip(mh, po)), \
        "the two out-of-fold files are not aligned"

    sp = np.array([r["species_true"] for r in mh])
    y  = np.array([float(r["y_true"]) for r in mh])
    a  = np.array([float(r["y_score_correct_head"]) for r in mh])
    b  = np.array([float(r["y_score_pooled"]) for r in po])

    dep = {r["species"]: r for r in csv.DictReader(
        open(DATA / "integrated" / "bootstrap_delta_multihead_vs_pooled.csv"))}

    filas, fallos, peor, excluyen = [], 0, 0.0, 0
    print(f"{'host':<16}{'multi':>8}{'pooled':>8}{'delta':>10}"
          f"{'CI lo':>11}{'CI hi':>11}   vs deposited")
    for k, h in enumerate(CORE):
        m = sp == h
        am, bm = roc_auc_score(y[m], a[m]), roc_auc_score(y[m], b[m])
        d, lo, hi = delta_ci(y[m], a[m], b[m], seed=SEED + 100 + k)
        if lo > 0 or hi < 0:
            excluyen += 1
        r = dep[h]
        difs = [abs(d - float(r["delta_AUROC_correct_minus_pooled"])),
                abs(lo - float(r["CI95_lo"])), abs(hi - float(r["CI95_hi"]))]
        peor = max(peor, *difs)
        ok = max(difs) < 1e-9
        fallos += 0 if ok else 1
        print(f"{h:<16}{am:>8.3f}{bm:>8.3f}{d:>+10.4f}{lo:>+11.4f}{hi:>+11.4f}"
              f"   {'exact' if ok else 'DIFFERS'}")
        filas.append({"species": h, "AUROC_multihead": round(am, 6),
                      "AUROC_pooled": round(bm, 6), "delta": round(d, 6),
                      "CI95_lo": round(lo, 6), "CI95_hi": round(hi, 6),
                      "seed": SEED + 100 + k, "draws": N_BOOT})
    with open(out("ablation_pooled.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)

    print(f"\nintervals excluding zero: {excluyen} of {len(CORE)}")
    print(f"largest difference against the deposited file: {peor:.2e}")
    print("everything matches" if not fallos else f"{fallos} mismatch(es)")
    return 1 if fallos else 0

if __name__ == "__main__":
    sys.exit(main())
