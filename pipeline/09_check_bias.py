#!/usr/bin/env python3
# ============================================================
# 09_check_bias.py   (pipeline DEFINITIVO - QC)
# ============================================================
#
# Auditoría de sesgos del dataset curado (positivos vs negativos) y de los
# folds de CV. Busca atajos que el modelo podría aprender en vez de la
# inmunogenicidad real:
#
#   - Longitud pos vs neg (KS + por bin).
#   - Composición de aminoácidos pos vs neg (distancia de variación total).
#   - Organismo/taxón: reparto de match_level y solape de taxones.
#   - Duplicados de secuencia y conflictos pos/neg (MD5 en ambas clases).
#   - Fuga de secuencia entre folds homology; balance de clases por fold/grupo.
#   - Fuente de los positivos (IEDB vs bibliografía EXT_).
#
# Drago/local. Sin red, sin dependencias externas (stdlib).
#
# Uso:
#   python 09_check_bias.py --species-dir species/Gallus_gallus
#
# Salida: imprime el informe y lo guarda en <sd>/qc/bias_report.txt
# ============================================================

import argparse
import bisect
import csv
import os
from collections import Counter, defaultdict

AAS = "ACDEFGHIKLMNPQRSTVWY"


def read_tsv(path):
    if not os.path.isfile(path):
        return []
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def to_int(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return None


def quantiles(vals, qs=(0, 0.25, 0.5, 0.75, 1.0)):
    if not vals:
        return {q: None for q in qs}
    s = sorted(vals)
    out = {}
    for q in qs:
        idx = min(len(s) - 1, max(0, int(round(q * (len(s) - 1)))))
        out[q] = s[idx]
    return out


def ks_stat(a, b):
    if not a or not b:
        return None
    a, b = sorted(a), sorted(b)
    na, nb = len(a), len(b)
    d = 0.0
    for v in sorted(set(a) | set(b)):
        d = max(d, abs(bisect.bisect_right(a, v) / na - bisect.bisect_right(b, v) / nb))
    return d


def aa_comp(seqs):
    """Media de la frecuencia por secuencia de cada AA (no pondera por longitud)."""
    acc = Counter()
    n = 0
    for s in seqs:
        L = len(s)
        if L == 0:
            continue
        c = Counter(s)
        for aa in AAS:
            acc[aa] += c.get(aa, 0) / L
        n += 1
    return ({aa: acc[aa] / n for aa in AAS} if n else {aa: 0.0 for aa in AAS}), n


def main():
    ap = argparse.ArgumentParser(description="Auditoría de sesgos del dataset")
    ap.add_argument("--species-dir", required=True)
    args = ap.parse_args()
    sd = args.species_dir

    seqs = read_tsv(os.path.join(sd, "curated", "sequences.tsv"))
    homo = read_tsv(os.path.join(sd, "splits", "cv_homology.tsv"))
    lopo = read_tsv(os.path.join(sd, "splits", "cv_lopo.tsv"))
    matching = read_tsv(os.path.join(sd, "negative_pool", "matching.tsv"))
    if not seqs:
        raise SystemExit("No hay curated/sequences.tsv")

    out = []
    def p(*a):
        line = " ".join(str(x) for x in a)
        print(line)
        out.append(line)

    pos = [r for r in seqs if r.get("class") == "positive"]
    neg = [r for r in seqs if r.get("class") == "negative"]
    pos_seqs = [r.get("sequence", "") for r in pos if r.get("sequence") not in ("", "NA", None)]
    neg_seqs = [r.get("sequence", "") for r in neg if r.get("sequence") not in ("", "NA", None)]

    p("=" * 60)
    p(f"AUDITORÍA DE SESGOS — {sd}")
    p("=" * 60)

    # A. Balance de clases
    p("\n[A] Balance de clases")
    p(f"  positivos: {len(pos)} | negativos: {len(neg)} | ratio neg/pos: {len(neg)/max(len(pos),1):.2f}")

    # B. Longitud
    p("\n[B] Longitud (aa) — pos vs neg")
    pl = [to_int(r.get("length")) or len(r.get("sequence", "")) for r in pos]
    nl = [to_int(r.get("length")) or len(r.get("sequence", "")) for r in neg]
    qp, qn = quantiles(pl), quantiles(nl)
    p(f"  pos  min/Q1/med/Q3/max: {qp[0]}/{qp[0.25]}/{qp[0.5]}/{qp[0.75]}/{qp[1.0]}")
    p(f"  neg  min/Q1/med/Q3/max: {qn[0]}/{qn[0.25]}/{qn[0.5]}/{qn[0.75]}/{qn[1.0]}")
    ks = ks_stat(pl, nl)
    flag = "  <-- REVISAR (distribuciones distintas)" if ks and ks > 0.2 else "  OK"
    p(f"  KS(longitud) = {ks:.3f}{flag}" if ks is not None else "  KS: NA")
    p("  por length_bin (pos | neg):")
    bins = sorted(set(r.get("length_bin", "NA") for r in seqs))
    cb_pos = Counter(r.get("length_bin", "NA") for r in pos)
    cb_neg = Counter(r.get("length_bin", "NA") for r in neg)
    for b in bins:
        p(f"    {b:22s} {cb_pos.get(b,0):6d} | {cb_neg.get(b,0):6d}")

    # C. Composición de aminoácidos
    p("\n[C] Composición de aminoácidos — pos vs neg")
    cp, _ = aa_comp(pos_seqs)
    cn, _ = aa_comp(neg_seqs)
    tv = 0.5 * sum(abs(cp[a] - cn[a]) for a in AAS)
    p(f"  distancia variación total (TV) = {tv:.4f} " +
      ("<-- REVISAR (>0.05)" if tv > 0.05 else "OK"))
    diffs = sorted(((cp[a] - cn[a], a) for a in AAS), key=lambda x: abs(x[0]), reverse=True)
    p("  top diferencias (AA: pos% vs neg%):")
    for d, a in diffs[:6]:
        p(f"    {a}: {cp[a]*100:5.2f}  vs {cn[a]*100:5.2f}   (Δ {d*100:+.2f})")

    # D. Organismo / taxón (match_level + solape)
    p("\n[D] Organismo / taxón")
    if matching:
        lv = Counter(r.get("match_level", "NA") for r in matching)
        tot = sum(lv.values())
        for k in ("same_taxid", "same_lineage", "length_only", "failed"):
            p(f"  match_level {k:12s}: {lv.get(k,0):6d} ({100*lv.get(k,0)/max(tot,1):.1f}%)")
        lo = lv.get("length_only", 0) + lv.get("failed", 0)
        p("  -> " + ("REVISAR: muchos negativos no son del organismo del positivo"
                     if lo / max(tot, 1) > 0.2 else "OK: mayoría emparejados por taxón/linaje"))
    else:
        p("  (sin matching.tsv)")
    pos_tax = set(r.get("taxid") for r in pos if r.get("taxid") not in ("", "NA", None))
    neg_tax = set(r.get("taxid") for r in neg if r.get("taxid") not in ("", "NA", None))
    p(f"  taxones distintos: pos={len(pos_tax)} neg={len(neg_tax)} compartidos={len(pos_tax & neg_tax)}")

    # E. Duplicados y conflictos pos/neg
    p("\n[E] Duplicados de secuencia y conflictos")
    md5_class = defaultdict(set)
    md5_count = Counter()
    for r in seqs:
        m = r.get("sequence_md5")
        if m and m != "NA":
            md5_class[m].add(r.get("class"))
            md5_count[m] += 1
    dups = sum(1 for m, c in md5_count.items() if c > 1)
    conflicts = [m for m, cls in md5_class.items() if "positive" in cls and "negative" in cls]
    p(f"  secuencias (MD5) duplicadas (>1 fila): {dups}")
    p(f"  CONFLICTOS pos/neg (misma secuencia en ambas clases): {len(conflicts)} " +
      ("<-- CRÍTICO" if conflicts else "OK"))
    for m in conflicts[:5]:
        ids = [r["id"] for r in seqs if r.get("sequence_md5") == m]
        p(f"    md5 {m[:10]}…: {ids[:6]}")

    # F. Fuente de positivos
    p("\n[F] Fuente de positivos")
    src = Counter(("EXT_bibliografia" if r["id"].startswith("EXT_") else "IEDB") for r in pos)
    for k, v in src.most_common():
        p(f"  {k}: {v}")

    # G. CV homology: balance y fuga
    p("\n[G] CV homology-aware")
    if homo:
        fold_of = {r["id"]: r.get("fold") for r in homo}
        cls_of = {r["id"]: r.get("class") for r in homo}
        per_fold = defaultdict(lambda: Counter())
        for r in homo:
            per_fold[r.get("fold")][r.get("class")] += 1
        for fo in sorted(per_fold):
            c = per_fold[fo]
            p(f"  {fo}: pos={c.get('positive',0)} neg={c.get('negative',0)}")
        # fuga: misma secuencia (md5) en >1 fold
        md5_folds = defaultdict(set)
        id2md5 = {r["id"]: r.get("sequence_md5") for r in seqs}
        for r in homo:
            m = id2md5.get(r["id"])
            if m and m != "NA":
                md5_folds[m].add(r.get("fold"))
        leak = sum(1 for m, fs in md5_folds.items() if len(fs) > 1)
        p(f"  fuga (MD5 en >1 fold): {leak} " + ("<-- REVISAR" if leak else "OK"))
    else:
        p("  (sin cv_homology.tsv)")

    # H. CV LOPO: balance por grupo y comprobación de género único por fold
    p("\n[H] CV leave-one-pathogen-out (género)")
    if lopo:
        per_grp = defaultdict(lambda: Counter())
        grp_genus = defaultdict(set)
        for r in lopo:
            per_grp[r.get("group")][r.get("class")] += 1
            grp_genus[r.get("group")].add(r.get("genus"))
        p(f"  grupos (folds): {len(per_grp)}")
        for g in sorted(per_grp, key=lambda x: -sum(per_grp[x].values())):
            c = per_grp[g]
            p(f"    {g:28s} pos={c.get('positive',0):4d} neg={c.get('negative',0):5d}")
        # cada género debería estar en un solo grupo
        genus_groups = defaultdict(set)
        for r in lopo:
            if r.get("genus") not in ("NA", "", None):
                genus_groups[r.get("genus")].add(r.get("group"))
        split_genus = {g: grps for g, grps in genus_groups.items() if len(grps) > 1}
        p(f"  géneros en >1 grupo (debería ser 0): {len(split_genus)} " +
          ("<-- REVISAR" if split_genus else "OK"))
    else:
        p("  (sin cv_lopo.tsv)")

    qc_dir = os.path.join(sd, "qc")
    os.makedirs(qc_dir, exist_ok=True)
    rep = os.path.join(qc_dir, "bias_report.txt")
    with open(rep, "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")
    p("\n" + "=" * 60)
    p(f"Informe guardado en: {rep}")


if __name__ == "__main__":
    main()
