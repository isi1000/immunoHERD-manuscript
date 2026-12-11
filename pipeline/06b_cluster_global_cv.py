#!/usr/bin/env python3
# ============================================================
# cluster_global_cv.py   (pipeline DEFINITIVO — global)
# ============================================================
#
# Versión GLOBAL del paso 06+07: clusteriza TODAS las especies
# juntas (positivos + negativos) con DIAMOND linclust y reparte
# los clusters en K folds equilibrados.
#
# Problema que resuelve: el reparto por especie independiente
# no controla la fuga entre especies en el integrated model.
# Al clusterizar globalmente, proteínas homólogas de distintas
# especies quedan en el mismo fold → no hay fuga en el tronco
# compartido.
#
# Uso (desde IMMUNO_MODEL_DEF):
#   python pipeline/06b_cluster_global_cv.py
#   python pipeline/06b_cluster_global_cv.py --exclude Anseriformes Fish
#   python pipeline/06b_cluster_global_cv.py --folds 5 --threads 16
#
# Requisitos: diamond en PATH (conda activate bioinfo)
#
# Entradas por especie:
#   species/<sp>/curated/fasta/all.fasta
#   species/<sp>/curated/sequences.tsv
#
# Salidas por especie:
#   species/<sp>/splits/cv_homology_global.tsv
#
# Salida global:
#   tmp/global_clustering/global_cv_summary.txt
# ============================================================

import argparse
import csv
import os
import random
import subprocess
import sys
from collections import Counter, defaultdict


# ── configuración por defecto ────────────────────────────────────────────────

# Excluidas por defecto (degeneradas / muy pequeñas — mismo criterio que el notebook)
DEFAULT_EXCLUDE = {"Anseriformes", "Felis_catus_cat_", "Fish"}

N_FOLDS = 5
SEED    = 123


# ── funciones auxiliares ─────────────────────────────────────────────────────

def read_tsv(path):
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def length_bin(n):
    try:
        n = int(float(n))
    except (TypeError, ValueError):
        n = 0
    if n <= 15:  return "L01_very_short"
    if n <= 30:  return "L02_short_peptide"
    if n <= 60:  return "L03_long_peptide"
    if n <= 150: return "L04_short_protein"
    if n <= 400: return "L05_medium_protein"
    return "L06_long_protein"


def copy_fasta_with_prefix(in_path, out_f, sp):
    """
    Escribe las secuencias de in_path en out_f prefijando cada
    cabecera con 'sp::' para evitar colisiones de IDs entre especies.
    '>id desc' → '>sp::id desc'
    """
    with open(in_path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                rest = line[1:].rstrip("\n")
                sid  = rest.split()[0]
                desc = rest[len(sid):]
                out_f.write(f">{sp}::{sid}{desc}\n")
            else:
                out_f.write(line)


def run_linclust(fasta_path, out_tsv, tmp_dir, threads, mem_gb=30):
    """Llama a diamond linclust con los mismos parámetros que 06_cluster_sequences.sh."""
    cmd = [
        "diamond", "linclust",
        "--db",          fasta_path,
        "--out",         out_tsv,
        "--approx-id",   "0",
        "--member-cover","0",
        "--memory-limit",f"{mem_gb}G",
        "--threads",     str(threads),
        "--tmpdir",      tmp_dir,
    ]
    print("  $", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(result.stderr[-2000:])
        sys.exit(f"ERROR: diamond linclust falló (código {result.returncode})")
    print(result.stdout[-500:] if result.stdout else "  (sin salida stdout)")


def assign_folds(records, rep_of, n_folds, seed):
    """
    Mismo algoritmo de equilibrado que 07_make_cv_splits.py:
      score = n/t_total + 3*pos/t_pos + 3*neg/t_neg + lb[lbin]/t_lb[lbin]
    Asigna cada cluster al fold con menor score.
    Devuelve dict id -> fold_name.
    """
    random.seed(seed)

    for r in records:
        r["_lbin"] = length_bin(r.get("length", 0))
        r["_rep"]  = rep_of.get(r["id"], r["id"])

    clusters = defaultdict(list)
    for r in records:
        clusters[r["_rep"]].append(r)

    cstats = []
    for rep, members in clusters.items():
        cl = Counter(m["class"] for m in members)
        lb = Counter(m["_lbin"] for m in members)
        cstats.append({
            "rep":     rep,
            "members": members,
            "size":    len(members),
            "n_pos":   cl.get("positive", 0),
            "n_neg":   cl.get("negative", 0),
            "lbin":    lb.most_common(1)[0][0],
        })
    random.shuffle(cstats)
    cstats.sort(key=lambda x: x["size"], reverse=True)

    total   = len(records)
    tot_pos = sum(1 for r in records if r["class"] == "positive")
    tot_neg = total - tot_pos
    t_total = total  / n_folds
    t_pos   = max(tot_pos, 1) / n_folds
    t_neg   = max(tot_neg, 1) / n_folds
    tot_lb  = Counter(r["_lbin"] for r in records)
    t_lb    = {k: max(v / n_folds, 1) for k, v in tot_lb.items()}

    folds = [
        {"name": f"fold_{i+1}", "n": 0, "pos": 0, "neg": 0, "lb": Counter()}
        for i in range(n_folds)
    ]

    def score(fold, c):
        s = fold["n"] / max(t_total, 1)
        if c["n_pos"]: s += 3 * fold["pos"] / t_pos
        if c["n_neg"]: s += 3 * fold["neg"] / t_neg
        s += fold["lb"][c["lbin"]] / t_lb.get(c["lbin"], 1)
        return s

    assign = {}
    for c in cstats:
        fb = min(folds, key=lambda fo: score(fo, c))
        fb["n"]   += c["size"]
        fb["pos"] += c["n_pos"]
        fb["neg"] += c["n_neg"]
        fb["lb"][c["lbin"]] += c["size"]
        assign[c["rep"]] = fb["name"]

    fold_map = {r["id"]: assign[r["_rep"]] for r in records}
    return fold_map, folds


# ── main ─────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(
        description="Clustering global de homología → folds CV coordinados para el integrated model."
    )
    ap.add_argument("--base",     default=".",
                    help="Directorio IMMUNO_MODEL_DEF (default: .)")
    ap.add_argument("--folds",    type=int, default=N_FOLDS,
                    help=f"Número de folds (default {N_FOLDS})")
    ap.add_argument("--threads",  type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", 16)),
                    help="Threads para diamond (default: $SLURM_CPUS_PER_TASK o 16)")
    ap.add_argument("--seed",     type=int, default=SEED)
    ap.add_argument("--exclude",  nargs="*", default=list(DEFAULT_EXCLUDE),
                    help="Especies a excluir del clustering global")
    ap.add_argument("--out-name", default="cv_homology_global.tsv",
                    help="Nombre del archivo de salida dentro de splits/ (default: cv_homology_global.tsv)")
    args = ap.parse_args()

    base    = os.path.abspath(args.base)
    sp_root = os.path.join(base, "species")
    tmp_dir = os.path.join(base, "tmp", "global_clustering")
    os.makedirs(tmp_dir, exist_ok=True)

    exclude = set(args.exclude)

    # Verificar que diamond está disponible
    if subprocess.run(["which", "diamond"], capture_output=True).returncode != 0:
        sys.exit("ERROR: diamond no está en PATH. Ejecuta: conda activate bioinfo")

    # ── 1. Detectar especies con datos disponibles ───────────────────────────
    available = sorted([
        d for d in os.listdir(sp_root)
        if os.path.isdir(os.path.join(sp_root, d))
        and d not in exclude
        and os.path.isfile(os.path.join(sp_root, d, "curated", "fasta", "all.fasta"))
        and os.path.isfile(os.path.join(sp_root, d, "curated", "sequences.tsv"))
    ])

    print(f"\n{'='*65}")
    print(f"BASE      : {base}")
    print(f"Folds     : {args.folds}  |  Threads: {args.threads}  |  Seed: {args.seed}")
    print(f"Excluidas : {sorted(exclude)}")
    print(f"Especies  : {len(available)}")
    for sp in available:
        print(f"  · {sp}")
    print(f"{'='*65}\n")

    # ── 2. Concatenar FASTAs con prefijo de especie ──────────────────────────
    combined_fasta = os.path.join(tmp_dir, "all_species_combined.fasta")
    print(f"[1/4] Concatenando FASTAs → {combined_fasta}")
    total_seqs = 0
    with open(combined_fasta, "w", encoding="utf-8") as out_f:
        for sp in available:
            fasta = os.path.join(sp_root, sp, "curated", "fasta", "all.fasta")
            n = sum(1 for line in open(fasta, encoding="utf-8", errors="replace")
                    if line.startswith(">"))
            copy_fasta_with_prefix(fasta, out_f, sp)
            print(f"  {sp:35s}  {n:5d} seqs")
            total_seqs += n
    print(f"  TOTAL combinado: {total_seqs} secuencias\n")

    # ── 3. DIAMOND linclust global ───────────────────────────────────────────
    global_clusters_tsv = os.path.join(tmp_dir, "global_clusters.tsv")
    print(f"[2/4] DIAMOND linclust global → {global_clusters_tsv}")
    run_linclust(combined_fasta, global_clusters_tsv, tmp_dir, args.threads)

    # Leer clusters (IDs con prefijo "sp::id")
    rep_of_prefixed = {}
    with open(global_clusters_tsv, encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                rep_of_prefixed[parts[1]] = parts[0]
    n_clusters = len(set(rep_of_prefixed.values()))
    print(f"  Clusters únicos globales: {n_clusters}\n")

    # ── 4. Cargar secuencias y construir records globales ────────────────────
    print(f"[3/4] Asignando folds ({args.folds} folds, seed={args.seed})")
    sp_records = {}
    global_records = []
    for sp in available:
        seq_file = os.path.join(sp_root, sp, "curated", "sequences.tsv")
        recs = read_tsv(seq_file)
        sp_records[sp] = recs
        for r in recs:
            # ID global con prefijo para evitar colisiones
            global_records.append({
                "id":      f"{sp}::{r['id']}",
                "class":   r.get("class", "negative"),
                "length":  r.get("length", 0),
                "_sp":     sp,
                "_loc_id": r["id"],
            })

    # rep_of para IDs globales prefijados
    rep_of_global = {
        r["id"]: rep_of_prefixed.get(r["id"], r["id"])
        for r in global_records
    }

    fold_map, fold_stats = assign_folds(global_records, rep_of_global, args.folds, args.seed)

    for fo in fold_stats:
        print(f"  {fo['name']}: total={fo['n']:5d}  pos={fo['pos']:4d}  neg={fo['neg']:4d}")

    # ── 5. Escribir cv_homology_global.tsv por especie ───────────────────────
    print(f"\n[4/4] Escribiendo {args.out_name} por especie")
    for sp in available:
        out_path = os.path.join(sp_root, sp, "splits", args.out_name)
        # Construir mapa local_id -> (lbin, global_rep, fold)
        loc_data = {
            r["_loc_id"]: {
                "lbin": r["_lbin"],
                "rep":  rep_of_global[r["id"]],
                "fold": fold_map[r["id"]],
            }
            for r in global_records if r["_sp"] == sp
        }
        with open(out_path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["id", "class", "length_bin", "global_cluster_id", "fold"])
            for r in sorted(sp_records[sp], key=lambda x: x["id"]):
                d = loc_data[r["id"]]
                w.writerow([r["id"], r.get("class", "NA"),
                             d["lbin"], d["rep"], d["fold"]])
        print(f"  {sp:35s}  → {out_path}")

    # ── Resumen global ───────────────────────────────────────────────────────
    summary_path = os.path.join(tmp_dir, "global_cv_summary.txt")
    with open(summary_path, "w", encoding="utf-8") as f:
        f.write("Global CV splits summary\n========================\n\n")
        f.write(f"Especies procesadas : {len(available)}\n")
        f.write(f"Secuencias totales  : {total_seqs}\n")
        f.write(f"Clusters globales   : {n_clusters}\n")
        f.write(f"Folds               : {args.folds}  |  Seed: {args.seed}\n\n")
        for fo in fold_stats:
            f.write(f"  {fo['name']}: total={fo['n']} pos={fo['pos']} neg={fo['neg']}\n")
        f.write(f"\nEspecies incluidas:\n")
        for sp in available:
            f.write(f"  {sp}\n")
        f.write(f"\nEspecies excluidas:\n")
        for sp in sorted(exclude):
            f.write(f"  {sp}\n")

    print(f"\nResumen → {summary_path}")
    print("\n=== LISTO ===")
    print(f"\nUso en el notebook/script de entrenamiento:")
    print(f"  Cambiar cv_homology.tsv → {args.out_name} en la carga de splits.")


if __name__ == "__main__":
    main()
