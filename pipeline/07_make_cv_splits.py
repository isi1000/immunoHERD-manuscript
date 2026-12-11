#!/usr/bin/env python3
# ============================================================
# 07_make_cv_splits.py   (pipeline DEFINITIVO)
# ============================================================
#
# Genera DOS esquemas de validación cruzada sobre el dataset curado
# (positivos + negativos emparejados). No hay test "por evidencia":
# cada fold actúa como test rotatorio.
#
#   1) cv_homology.tsv  -> k-fold (K) por CLUSTERS de homología (del paso 06),
#      estratificado por clase y longitud. Sin fuga de homología entre folds.
#
#   2) cv_lopo.tsv      -> leave-one-pathogen-out a nivel de GÉNERO.
#      Cada negativo hereda el género de su positivo emparejado (matching.tsv).
#      Géneros con < MIN_GROUP secuencias se agregan a familia -> orden -> OTHER_RARE.
#      Cada 'group' es un fold (se deja fuera entero).
#
# Drago (env bioinfo, ete3).
#
# Uso:
#   python 07_make_cv_splits.py --species-dir species/Gallus_gallus
#
# Entradas:
#   <sd>/curated/sequences.tsv
#   <sd>/splits/clusters.tsv            (paso 06)
#   <sd>/negative_pool/matching.tsv     (paso 05)
#   <sd>/negative_pool/proteome_plan.tsv (paso 03, remap taxid)
# Salidas:
#   <sd>/splits/cv_homology.tsv
#   <sd>/splits/cv_lopo.tsv
#   <sd>/splits/cv_summary.txt
# ============================================================

import argparse
import csv
import os
import random
from collections import Counter, defaultdict

from ete3 import NCBITaxa


def read_tsv(path):
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def to_int(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return None


def first_taxid(raw):
    if not raw:
        return None
    for t in str(raw).replace("|", " ").split():
        if t and t != "NA":
            return to_int(t)
    return None


def length_bin(n):
    n = to_int(n) or 0
    if n <= 15:  return "L01_very_short"
    if n <= 30:  return "L02_short_peptide"
    if n <= 60:  return "L03_long_peptide"
    if n <= 150: return "L04_short_protein"
    if n <= 400: return "L05_medium_protein"
    return "L06_long_protein"


def main():
    ap = argparse.ArgumentParser(description="Genera CV homology-aware y leave-one-pathogen-out")
    ap.add_argument("--species-dir", required=True)
    ap.add_argument("--folds", type=int, default=5, help="K para el CV homology-aware")
    ap.add_argument("--min-group", type=int, default=10, help="mínimo de POSITIVOS por grupo LOPO")
    ap.add_argument("--seed", type=int, default=123)
    args = ap.parse_args()
    random.seed(args.seed)

    sd = args.species_dir
    seq_file = os.path.join(sd, "curated", "sequences.tsv")
    clusters_file = os.path.join(sd, "splits", "clusters.tsv")
    matching_file = os.path.join(sd, "negative_pool", "matching.tsv")
    plan_file = os.path.join(sd, "negative_pool", "proteome_plan.tsv")
    splits_dir = os.path.join(sd, "splits")
    os.makedirs(splits_dir, exist_ok=True)

    for f in (seq_file, clusters_file):
        if not os.path.isfile(f):
            raise SystemExit(f"No existe: {f}")

    # remap taxid -> real (del plan)
    remap = {}
    if os.path.isfile(plan_file):
        for row in read_tsv(plan_file):
            if row.get("status") in ("resolved", "uniprotkb_taxon"):
                pt, ot = to_int(row.get("proteome_taxid")), to_int(row.get("taxid"))
                if pt and ot:
                    remap[ot] = pt

    # neg_id -> pos_id (del matching)
    neg2pos = {}
    if os.path.isfile(matching_file):
        for row in read_tsv(matching_file):
            nid = row.get("negative_id")
            if nid and nid != "NA":
                neg2pos[nid] = row.get("positive_id")

    # clusters: member -> representante
    rep_of = {}
    with open(clusters_file, encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                rep_of[parts[1]] = parts[0]

    # secuencias
    records = read_tsv(seq_file)
    print(f"[1/4] secuencias: {len(records)}")

    # ── genealogía (genus/family/order) por taxid real ───────────────────────
    ncbi = NCBITaxa()
    chain_cache = {}

    def chain_for(taxid):
        if taxid is None:
            return {"genus": None, "family": None, "order": None}
        if taxid in chain_cache:
            return chain_cache[taxid]
        out = {"genus": None, "family": None, "order": None}
        try:
            lin = ncbi.get_lineage(taxid)
            ranks = ncbi.get_rank(lin)
            names = ncbi.get_taxid_translator(lin)
            for t in lin:
                r = ranks.get(t)
                if r in out:
                    out[r] = names.get(t, str(t))
        except Exception:  # noqa: BLE001
            pass
        chain_cache[taxid] = out
        return out

    # cadena por POSITIVO (vía su taxid real)
    pos_chain = {}
    for r in records:
        if r.get("class") == "positive":
            ot = first_taxid(r.get("taxid"))
            real = remap.get(ot, ot)
            pos_chain[r["id"]] = chain_for(real)

    # cadena por secuencia (negativos heredan la de su positivo)
    chains = {}
    for r in records:
        sid = r["id"]
        if r.get("class") == "positive":
            chains[sid] = pos_chain.get(sid, {"genus": None, "family": None, "order": None})
        else:
            pid = neg2pos.get(sid)
            if pid and pid in pos_chain:
                chains[sid] = pos_chain[pid]
            else:
                chains[sid] = chain_for(remap.get(first_taxid(r.get("taxid")),
                                                  first_taxid(r.get("taxid"))))

    # ── 2) LOPO por género con agregación de raros (umbral por POSITIVOS) ─────
    print("[2/4] LOPO por género (agregando raros por nº de positivos)")
    ids = [r["id"] for r in records]
    is_pos = {r["id"]: (r.get("class") == "positive") for r in records}

    def pos_sizes(grp):
        c = Counter()
        for sid in ids:
            if is_pos[sid] and grp[sid] is not None:
                c[grp[sid]] += 1
        return c

    group = {}
    for sid in ids:
        g = chains[sid]["genus"]
        group[sid] = f"genus:{g}" if g else None

    # subir de rango los grupos con < min_group POSITIVOS (genus -> family -> order)
    for level in ("family", "order"):
        sizes = pos_sizes(group)
        labels = {v for v in group.values() if v is not None}
        small = {lab for lab in labels if sizes.get(lab, 0) < args.min_group}
        for sid in ids:
            if group[sid] is None or group[sid] in small:
                v = chains[sid][level]
                if v:
                    group[sid] = f"{level}:{v}"
    sizes = pos_sizes(group)
    labels = {v for v in group.values() if v is not None}
    small = {lab for lab in labels if sizes.get(lab, 0) < args.min_group}
    for sid in ids:
        if group[sid] is None or group[sid] in small:
            group[sid] = "OTHER_RARE"

    n_lopo_groups = len(set(group.values()))
    print(f"  grupos LOPO (folds): {n_lopo_groups}")

    by_id = {r["id"]: r for r in records}
    with open(os.path.join(splits_dir, "cv_lopo.tsv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["id", "class", "taxid", "genus", "family", "order", "group"])
        for sid in sorted(ids):
            r = by_id[sid]
            ch = chains[sid]
            w.writerow([sid, r.get("class", "NA"), r.get("taxid", "NA"),
                        ch["genus"] or "NA", ch["family"] or "NA", ch["order"] or "NA",
                        group[sid]])

    # ── 1) homology-aware k-fold por clusters ────────────────────────────────
    print(f"[3/4] CV homology-aware ({args.folds} folds por clusters)")
    for r in records:
        r["_lbin"] = length_bin(r.get("length"))
        r["_rep"] = rep_of.get(r["id"], r["id"])

    clusters = defaultdict(list)
    for r in records:
        clusters[r["_rep"]].append(r)

    cstats = []
    for rep, members in clusters.items():
        cl = Counter(m["class"] for m in members)
        lb = Counter(m["_lbin"] for m in members)
        cstats.append({"rep": rep, "members": members, "size": len(members),
                       "n_pos": cl.get("positive", 0), "n_neg": cl.get("negative", 0),
                       "lbin": lb.most_common(1)[0][0]})
    random.shuffle(cstats)
    cstats.sort(key=lambda x: x["size"], reverse=True)

    total = len(records)
    tot_pos = sum(1 for r in records if r["class"] == "positive")
    tot_neg = total - tot_pos
    t_total, t_pos, t_neg = total / args.folds, max(tot_pos, 1) / args.folds, max(tot_neg, 1) / args.folds
    tot_lb = Counter(r["_lbin"] for r in records)
    t_lb = {k: max(v / args.folds, 1) for k, v in tot_lb.items()}

    folds = [{"name": f"fold_{i+1}", "n": 0, "pos": 0, "neg": 0, "lb": Counter()}
             for i in range(args.folds)]

    def score(fold, c):
        s = fold["n"] / max(t_total, 1)
        if c["n_pos"]:
            s += 3 * fold["pos"] / t_pos
        if c["n_neg"]:
            s += 3 * fold["neg"] / t_neg
        s += fold["lb"][c["lbin"]] / t_lb.get(c["lbin"], 1)
        return s

    assign = {}
    for c in cstats:
        fb = min(folds, key=lambda fo: score(fo, c))
        fb["n"] += c["size"]; fb["pos"] += c["n_pos"]; fb["neg"] += c["n_neg"]
        fb["lb"][c["lbin"]] += c["size"]
        assign[c["rep"]] = fb["name"]

    with open(os.path.join(splits_dir, "cv_homology.tsv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["id", "class", "length_bin", "cluster_id", "fold"])
        for r in sorted(records, key=lambda x: x["id"]):
            w.writerow([r["id"], r["class"], r["_lbin"], r["_rep"], assign[r["_rep"]]])

    # ── resumen ──────────────────────────────────────────────────────────────
    print("[4/4] resumen")
    with open(os.path.join(splits_dir, "cv_summary.txt"), "w", encoding="utf-8") as f:
        f.write("CV splits summary\n=================\n\n")
        f.write(f"Secuencias: {total} (pos {tot_pos}, neg {tot_neg})\n\n")
        f.write(f"[Homology-aware] {args.folds} folds, {len(clusters)} clusters\n")
        for fo in folds:
            f.write(f"  {fo['name']}: total={fo['n']} pos={fo['pos']} neg={fo['neg']}\n")
        f.write(f"\n[LOPO género] {n_lopo_groups} folds (min_group={args.min_group})\n")
        gc = Counter(group.values())
        gpos = Counter(group[r["id"]] for r in records if r["class"] == "positive")
        for grp, c in gc.most_common():
            f.write(f"  {grp}: total={c} pos={gpos.get(grp,0)}\n")

    print(f"  cv_homology.tsv  ({args.folds} folds)")
    print(f"  cv_lopo.tsv      ({n_lopo_groups} folds)")
    for fo in folds:
        print(f"    {fo['name']}: total={fo['n']} pos={fo['pos']} neg={fo['neg']}")
    print(f"  resumen: {os.path.join(splits_dir, 'cv_summary.txt')}")


if __name__ == "__main__":
    main()
