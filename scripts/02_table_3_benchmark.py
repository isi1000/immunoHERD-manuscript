#!/usr/bin/env python3
"""Table 3: HERD against the two external tools that could still be run.

All four methods are scored on the same de-leaked dataset of each host,
each at its own threshold: 0.5 for HERD, 0 for IApred, 90 for Vaxign-ML.
Vaxign-ML drops a few sequences of its own accord, so its n is reported.

Writes output/table3_benchmark.csv.
"""

import csv
import gzip
import math
import sys

from _data import DATA, Table, done, load, out

VET = ["Bos_taurus", "Sus_scrofa", "Gallus_gallus", "Canis_sp", "Equus_caballus"]
METHODS = [("herd_integrated", "HERD (integrated)", 0.5),
           ("herd_individual", "HERD (individual)", 0.5),
           ("iapred", "IApred", 0.0),
           ("vaxign-ml", "Vaxign-ML", 90.0)]


def deleaked():
    """Per host: the records left after removing the external-set homologues."""
    g = load("folds", "global_cv_folds.csv")
    g = g[g.species.isin(VET)]
    keep = {h: dict(zip(d.id, d["class"])) for h, d in g.groupby("species")}
    for r in load("deleak", "deleaked_training_ids.csv").itertuples():
        keep.get(r.species, {}).pop(r.id, None)
    return keep


def scores():
    """Every method's per-protein score, by host."""
    s = {h: {} for h in VET}
    with gzip.open(DATA / "individual" / "all_hosts_oof_predictions.csv.gz", "rt") as fh:
        for r in csv.DictReader(fh):
            if r["host"] in VET and r["scheme"] == "homology":
                s[r["host"]].setdefault("herd_individual", {})[r["id"]] = float(r["y_score"])
    with gzip.open(DATA / "integrated" / "oof_MULTIHEAD_todas_las_heads.csv.gz", "rt") as fh:
        for r in csv.DictReader(fh):
            if r["species_true"] in VET:
                s[r["species_true"]].setdefault("herd_integrated", {})[r["id"]] = \
                    float(r["y_score_correct_head"])
    for h in VET:
        for key, col in (("iapred", "iapred_score"), ("vaxign-ml", "vaxignml_score")):
            name = "iapred" if key == "iapred" else "vaxignml"
            d = {}
            for r in csv.DictReader(open(DATA / "external" / f"{name}_{h}.csv")):
                d[r["id"]] = float(r[col])
            s[h][key] = d
    return s


def metrics(pairs, thr):
    tp = sum(1 for v, y in pairs if y == 1 and v >= thr)
    fp = sum(1 for v, y in pairs if y == 0 and v >= thr)
    fn = sum(1 for v, y in pairs if y == 1 and v < thr)
    tn = sum(1 for v, y in pairs if y == 0 and v < thr)
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {"n": len(pairs),
            "precision": p,
            "recall": r,
            "f1": 2 * p * r / (p + r) if p + r else 0.0,
            "mcc": (tp * tn - fp * fn) / den if den else 0.0}


def main() -> int:
    keep, sc = deleaked(), scores()
    chk = Table("Table 3 — HERD versus the runnable external tools")
    rows = []

    for h in VET:
        for key, label, thr in METHODS:
            pairs = [(v, 1 if keep[h][i] == "positive" else 0)
                     for i, v in sc[h][key].items() if i in keep[h]]
            m = metrics(pairs, thr)
            rows.append({"host": h, "method": label, "n": m["n"],
                         **{k: f"{m[k]:.3f}" for k in
                            ("precision", "recall", "f1", "mcc")}})
            for metric in ("precision", "recall", "f1", "mcc"):
                chk.add(f"{h} {label} {metric}", m[metric])

    cov = Table("Vaxign-ML coverage of each de-leaked set")
    for h in VET:
        n = sum(1 for i in sc[h]["vaxign-ml"] if i in keep[h])
        cov.add(f"{h}", n)
        cov.add(f"{h} de-leaked total", len(keep[h]))
    with (out("table3_benchmark.csv")).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    return done(chk, cov)


if __name__ == "__main__":
    sys.exit(main())
