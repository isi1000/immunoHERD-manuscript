#!/usr/bin/env python3
"""Cross-species transfer: regenerate the per-protein predictions.

Each host's final individual model is applied to every OTHER host's de-leaked
set; proteins shared between the two hosts are withheld from the test cell. The
diagonal is not computed from the final model, which saw all of its own host's
data: it is taken from the out-of-fold predictions of the nested CV. Writes one
row per (model, test host, protein) and checks the resulting metrics against
data/transfer/crossspecies_metrics.csv.

Needs the six model_final.keras under data/models/. They are not in the
repository because of their size; see README for where to fetch them.
"""
import csv, gzip, os, sys, collections
import numpy as np
from sklearn.metrics import (roc_auc_score, average_precision_score, f1_score,
                             matthews_corrcoef, precision_score, recall_score,
                             balanced_accuracy_score)
from _data import DATA, out

HOSTS = ["Homo_sapiens", "Bos_taurus", "Sus_scrofa", "Gallus_gallus",
         "Canis_sp", "Equus_caballus"]
MODELS = DATA / "models"

def main() -> int:
    if not MODELS.is_dir():
        print(f"missing {MODELS} — see the script docstring"); return 2
    os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
    import tensorflow as tf

    porsp = collections.defaultdict(set)
    for r in csv.DictReader(open(DATA / "deleak" / "deleaked_training_ids.csv")):
        porsp[r["species"]].add(r["id"])

    ds = {}
    for h in HOSTS:
        d = np.load(DATA / "embeddings" / f"{h}.npz", allow_pickle=True)
        ids = d["ids"].astype(str)
        k = ~np.isin(ids, list(porsp[h]))
        ds[h] = {"X": d["X"][k], "y": d["labels"][k].astype(int),
                 "ids": ids[k], "cv": d["cv_homology"][k].astype(str)}
    print(f"de-leaked total: {sum(len(v['y']) for v in ds.values()):,} (expected 10,977)")

    models = {h: tf.keras.models.load_model(MODELS / f"{h}.keras") for h in HOSTS}

    # the diagonal comes from the nested-CV out-of-fold scores
    oof = {}
    with gzip.open(DATA / "individual" / "all_hosts_oof_predictions.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            if r["scheme"] == "homology":
                oof[(r["host"], r["id"])] = float(r["y_score"])

    filas, met = [], {}
    for m in HOSTS:
        for t in HOSTS:
            d = ds[t]
            if m == t:
                keep = np.array([(t, i) in oof for i in d["ids"]])
                p = np.array([oof[(t, i)] for i in d["ids"][keep]])
            else:
                keep = ~np.isin(d["ids"], list(set(ds[m]["ids"]) & set(d["ids"])))
                p = models[m].predict(d["X"][keep], verbose=0).ravel()
            y, idz, cv = d["y"][keep], d["ids"][keep], d["cv"][keep]
            for i, s, yy, c in zip(idz, p, y, cv):
                filas.append((m, t, i, f"{s:.6f}", int(yy), c))
            yp = (p > 0.5).astype(int)
            met[(m, t)] = {
                "AUROC": roc_auc_score(y, p), "AUPRC": average_precision_score(y, p),
                "Precision": precision_score(y, yp, zero_division=0),
                "Recall": recall_score(y, yp, zero_division=0),
                "F1": f1_score(y, yp, zero_division=0), "MCC": matthews_corrcoef(y, yp),
                "BalAcc": balanced_accuracy_score(y, yp),
                "N": int(len(y)), "Retirados": int((~keep).sum())}
    dest = out("crossspecies_predicciones.csv.gz")
    with gzip.open(dest, "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(["modelo", "test", "id", "score", "y_true", "cv_homology"])
        w.writerows(filas)
    print(f"\n{len(filas):,} per-protein predictions -> {dest.name}")

    cols = ["Modelo", "Test", "N", "Retirados", "AUROC", "AUPRC",
            "Precision", "Recall", "F1", "MCC", "BalAcc"]
    with open(out("crossspecies_metrics.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(cols)
        for (m, t), v in sorted(met.items()):
            w.writerow([m, t] + [v[c] if isinstance(v[c], int) else round(v[c], 6)
                                 for c in cols[2:]])
    print(f"{len(met)} cells -> crossspecies_metrics.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
