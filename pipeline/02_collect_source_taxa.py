#!/usr/bin/env python3
# ============================================================
# 02_collect_source_taxa.py   (pipeline DEFINITIVO - negativos)
# ============================================================
#
# Por host: lee el metadata.tsv de positivos y lista los TAXONES DE ANTÍGENO
# distintos con su nº de positivos. Insumo para decidir qué proteomas descargar
# (paso 03) y el umbral K.
#
# NO usa red. Solo lectura. Sin dependencias externas (csv stdlib).
#
# El taxid de un positivo puede venir con varios valores separados por " | "
# (la minería agrupa). Se separan y se cuenta cada taxón por separado; un mismo
# positivo cuenta una vez por cada taxón al que pertenece.
#
# Uso (en Drago, env con python3):
#   python 02_collect_source_taxa.py --species-dir species/Gallus_gallus
#
# Entrada : <species-dir>/input/metadata.tsv
# Salida  : <species-dir>/negative_pool/source_taxa.tsv
#           (taxid  n_pos  organisms  length_min/median/max)
# ============================================================

import argparse
import csv
import os
import statistics
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser(description="Lista taxones de antígeno de los positivos de un host")
    ap.add_argument("--species-dir", required=True, help="species/<host> (con input/metadata.tsv)")
    args = ap.parse_args()

    meta = os.path.join(args.species_dir, "input", "metadata.tsv")
    if not os.path.isfile(meta):
        raise SystemExit(f"No existe: {meta}")

    out_dir = os.path.join(args.species_dir, "negative_pool")
    os.makedirs(out_dir, exist_ok=True)
    out_taxa = os.path.join(out_dir, "source_taxa.tsv")

    print(f"Leyendo: {meta}")

    n_pos_rows = 0
    n_pos_sin_taxid = 0
    # por taxón: nº de positivos, set de organismos, lista de longitudes
    tax_npos = defaultdict(int)
    tax_orgs = defaultdict(set)
    tax_lens = defaultdict(list)

    with open(meta, newline="", encoding="utf-8", errors="replace") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if (row.get("class") or "").strip() != "positive":
                continue
            n_pos_rows += 1

            raw_tax = (row.get("taxid") or "").strip()
            taxids = [t.strip() for t in raw_tax.split("|")]
            taxids = [t for t in taxids if t and t != "NA"]

            if not taxids:
                n_pos_sin_taxid += 1
                continue

            organism = (row.get("organism") or "").strip()
            try:
                length = int(float(row.get("length") or ""))
            except (ValueError, TypeError):
                length = None

            for t in taxids:
                tax_npos[t] += 1
                if organism and organism != "NA":
                    tax_orgs[t].add(organism)
                if length is not None:
                    tax_lens[t].append(length)

    # ordenar por nº de positivos desc
    taxa = sorted(tax_npos.keys(), key=lambda t: tax_npos[t], reverse=True)

    with open(out_taxa, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["taxid", "n_pos", "organisms",
                    "length_min", "length_median", "length_max"])
        for t in taxa:
            lens = tax_lens[t]
            lmin = min(lens) if lens else "NA"
            lmed = int(statistics.median(lens)) if lens else "NA"
            lmax = max(lens) if lens else "NA"
            orgs = " | ".join(sorted(tax_orgs[t]))
            w.writerow([t, tax_npos[t], orgs, lmin, lmed, lmax])

    # resumen
    print("\n--- Resumen taxones de antígeno ---")
    print(f"Filas positivas      : {n_pos_rows}")
    print(f"Positivos sin taxid  : {n_pos_sin_taxid}")
    print(f"Taxones distintos    : {len(taxa)}")
    for k in (1, 2, 3, 5, 10, 20):
        sel = [t for t in taxa if tax_npos[t] >= k]
        cubren = sum(tax_npos[t] for t in sel)
        print(f"  taxones con >= {k:2d} positivos: {len(sel):4d}  (cubren {cubren} positivos)")

    print("\nTop 15 taxones:")
    print(f"  {'taxid':>10}  {'n_pos':>6}  organism")
    for t in taxa[:15]:
        org = next(iter(sorted(tax_orgs[t])), "")
        print(f"  {t:>10}  {tax_npos[t]:>6}  {org}")

    print(f"\nGuardado: {out_taxa}")


if __name__ == "__main__":
    main()
