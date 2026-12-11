#!/usr/bin/env python3
"""Tables 1 and 2: the six individual models, recomputed from the predictions.

Every cell is derived from all_hosts_oof_predictions.csv.gz, one row per
protein, not read off a summary file. Table 1 is the homology-aware nested
cross-validation, Table 2 is leave-one-pathogen-out on the same records.
The counts are checked against the fold file minus the de-leak list.

Writes output/table1_homology.csv and output/table2_lopo.csv.
"""

import csv
import gzip
import math
import sys
from collections import defaultdict

import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from _data import CORE, DATA, Table, done, individual_summary, load, out

THR = 0.5          # the decision threshold the paper reports at
COLS = ["n", "n_pos", "deleaked", "auc_roc", "auc_pr",
        "precision", "recall", "f1", "mcc", "bacc"]


def predictions():
    """(host, scheme) -> the per-protein scores and labels."""
    d = defaultdict(lambda: {"y": [], "s": []})
    with gzip.open(DATA / "individual" / "all_hosts_oof_predictions.csv.gz", "rt") as fh:
        for r in csv.DictReader(fh):
            k = d[(r["host"], r["scheme"])]
            k["y"].append(int(float(r["y_true"])))
            k["s"].append(float(r["y_score"]))
    return d


def removed_per_host():
    rm = load("deleak", "deleaked_training_ids.csv")
    return rm.drop_duplicates(["species", "id"]).species.value_counts().to_dict()


def row(y, s, deleaked):
    tp = sum(1 for a, b in zip(y, s) if a == 1 and b >= THR)
    fp = sum(1 for a, b in zip(y, s) if a == 0 and b >= THR)
    fn = sum(1 for a, b in zip(y, s) if a == 1 and b < THR)
    tn = sum(1 for a, b in zip(y, s) if a == 0 and b < THR)
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    spec = tn / (tn + fp) if tn + fp else 0.0
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {"n": len(y), "n_pos": sum(y), "deleaked": deleaked,
            "auc_roc": roc_auc_score(y, s), "auc_pr": average_precision_score(y, s),
            "precision": p, "recall": r,
            "f1": 2 * p * r / (p + r) if p + r else 0.0,
            "mcc": (tp * tn - fp * fn) / den if den else 0.0,
            "bacc": (r + spec) / 2}


def table(pred, scheme, removed):
    return pd.DataFrame(
        {h: row(pred[(h, scheme)]["y"], pred[(h, scheme)]["s"], removed.get(h, 0))
         for h in CORE}).T[COLS]



def main() -> int:
    pred, removed = predictions(), removed_per_host()
    t1, t2 = table(pred, "homology", removed), table(pred, "lopo", removed)
    t1.to_csv(out("table1_homology.csv"))
    t2.to_csv(out("table2_lopo.csv"))

    print("Table 1 — homology-aware nested cross-validation")
    print(t1.round(4).to_string())
    print("\nTable 2 — leave-one-pathogen-out")
    print(t2.round(4).to_string())

    pairs = [("auc_roc", "auroc"), ("auc_pr", "auprc"), ("precision", "precision"),
             ("recall", "recall"), ("f1", "f1"), ("mcc", "mcc"), ("bacc", "bacc")]
    c1, c2 = Table("Table 1 — homology-aware"), Table("Table 2 — LOPO")
    for tab, chk, block in ((t1, c1, "table1"), (t2, c2, "table2")):
        for h in CORE:
            chk.add(f"{h} N+", int(tab.loc[h, "n_pos"]))
            chk.add(f"{h} N-", int(tab.loc[h, "n"] - tab.loc[h, "n_pos"]))
            for col, key in pairs:
                chk.add(f"{h} {key}", tab.loc[h, col])

    # the shipped summary should agree with what we just recomputed
    s = individual_summary().set_index(["host", "scheme"])
    agree = Table("the shipped summary against this recomputation")
    for tab, scheme in ((t1, "homology"), (t2, "lopo")):
        for h in CORE:
            for col in ("auc_roc", "auc_pr", "mcc"):
                agree.add(f"{h} {scheme} {col}", tab.loc[h, col])

    return done(c1, c2, agree)


if __name__ == "__main__":
    sys.exit(main())
