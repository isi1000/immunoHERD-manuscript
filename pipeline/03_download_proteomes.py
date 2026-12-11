#!/usr/bin/env python3
# ============================================================
# 03_download_proteomes.py   (pipeline DEFINITIVO - negativos)
# ============================================================
#
# Por host: resuelve cada taxón de antígeno con >= K positivos a su
# REFERENCE PROTEOME de UniProt y descarga el FASTA a una CACHÉ COMPARTIDA.
#
#   - Resolución cepa -> especie/género con ete3 (un strain rara vez tiene
#     reference proteome propio; lo tiene su especie).
#   - Caché compartida por UPID: si el proteoma ya está, NO se vuelve a bajar.
#   - Caché de resolución (taxid -> UPID): evita repetir llamadas a la API
#     entre hosts y reejecuciones.
#
# Necesita INTERNET -> ejecutar en el nodo de login de Drago (no en job sin red).
# Dependencias: ete3 (lineaje) + stdlib urllib/json/gzip. NO usa 'requests'.
#
# La cola larga (taxones con < K positivos) NO se descarga aquí: se empareja
# en el paso 05 por linaje/longitud contra los proteomas ya bajados (el
# "ancestro" sale de la lógica de matching).
#
# Uso (en login de Drago, env bioinfo):
#   python 03_download_proteomes.py --species-dir species/Gallus_gallus --min-pos 3
#
# Entrada : <species-dir>/negative_pool/source_taxa.tsv   (del paso 02)
# Salida:
#   databases/proteomes/<UPID>.fasta.gz             FASTA del proteoma (compartido)
#   databases/proteomes/_resolution.tsv             taxid -> UPID resuelto (compartido)
#   <species-dir>/negative_pool/proteome_plan.tsv      plan/resultado por taxón
#   <species-dir>/negative_pool/proteomes_needed.txt   proteomas que necesita el host
# ============================================================

import argparse
import csv
import gzip
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from collections import OrderedDict

from ete3 import NCBITaxa

UNIPROT = "https://rest.uniprot.org"
USER_AGENT = "immuno-model-thesis/1.0 (proteome downloader)"
REFERENCE_TYPE = "Reference proteome"           # valor de proteomeType en el JSON
REFERENCE_FILTER = "proteome_type:REFERENCE"    # filtro de query (facet, en mayúsculas)


# ── HTTP ────────────────────────────────────────────────────────────────────

def http_get(url, retries=4, timeout=120):
    """GET con reintentos. Devuelve bytes o lanza la última excepción."""
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            last = e
            wait = 2 ** attempt
            print(f"    aviso: fallo GET ({e}); reintento en {wait}s", file=sys.stderr)
            time.sleep(wait)
    raise last


def reference_proteomes_for_taxid(taxid):
    """Reference proteomes para un organism_id (subárbol), filtrado en servidor.

    Usa el endpoint 'search' acotado (size) y el filtro proteome_type:REFERENCE,
    así no se traen miles de proteomas de taxones grandes (E. coli, etc.).
    """
    params = urllib.parse.urlencode({
        "format": "json",
        "size": "10",
        # taxonomy_id = búsqueda por subárbol: encuentra el reference aunque esté
        # registrado en un taxid de cepa (descendiente del taxón consultado).
        "query": f"(taxonomy_id:{taxid}) AND ({REFERENCE_FILTER})",
    })
    url = f"{UNIPROT}/proteomes/search?{params}"
    data = http_get(url)
    try:
        return json.loads(data).get("results", [])
    except json.JSONDecodeError:
        return []


def pick_reference(results):
    """Elige el reference proteome (el de mayor protein_count si hubiera varios)."""
    if not results:
        return None
    refs = [r for r in results if r.get("proteomeType") == REFERENCE_TYPE] or results
    return sorted(refs, key=lambda r: r.get("proteinCount", 0) or 0, reverse=True)[0]


# ── Fallback por NOMBRE (para taxids internos de IEDB, p.ej. >= 10^7) ────────

def taxonomy_search(name):
    """Busca un nombre de organismo en la taxonomía de UniProt."""
    params = urllib.parse.urlencode({"format": "json", "size": "5", "query": name})
    url = f"{UNIPROT}/taxonomy/search?{params}"
    try:
        return json.loads(http_get(url)).get("results", [])
    except Exception:  # noqa: BLE001
        return []


def name_to_taxid(organism):
    """Resuelve un nombre de organismo a un taxid NCBI real.

    Los nombres de IEDB suelen traer cepa/aislado (p.ej. 'Newcastle disease
    virus (strain La Sota)', 'Pasteurella multocida X-73'). Se prueban nombres
    cada vez más generales y se elige el resultado cuyo scientificName CONTENGA
    la query (para no coger un clado equivocado).
    """
    organism = (organism or "").split("|")[0].strip()   # primer organismo si hay varios
    if not organism:
        return None

    base = organism.split("(")[0].strip()               # corta en el primer paréntesis
    cands = []
    for c in (organism, base):
        if c and c not in cands:
            cands.append(c)
    toks = base.split()                                 # ir quitando sufijos de cepa/aislado
    while len(toks) > 2:
        toks = toks[:-1]
        c = " ".join(toks)
        if c not in cands:
            cands.append(c)

    for q in cands:
        results = taxonomy_search(q)
        time.sleep(0.2)
        ql = q.lower()
        for r in results:                               # 1) nombre que contiene la query
            sn = (r.get("scientificName") or "").lower()
            if ql and ql in sn:
                return str(r.get("taxonId"))
        for r in results:                               # 2) si no, un rango species
            if r.get("rank") == "species":
                return str(r.get("taxonId"))
    return None


# ── Resolución taxón -> reference proteome ──────────────────────────────────

def candidate_taxids(ncbi, taxid):
    """taxón propio, luego ancestro de rango species, luego genus (en ese orden)."""
    cands = [taxid]
    try:
        lin = ncbi.get_lineage(int(taxid))
    except Exception:  # noqa: BLE001
        return cands
    if not lin:
        return cands
    ranks = ncbi.get_rank(lin)
    for want in ("species", "genus"):
        for t in reversed(lin):           # del más específico al más general
            if ranks.get(t) == want and str(t) != str(taxid):
                cands.append(str(t))
                break
    return cands


def resolve_proteome(ncbi, taxid, res_cache):
    """Devuelve dict(upid, proteome_taxid, protein_count, level, status).

    Solo se cachean las resoluciones exitosas; los 'no_proteome' se reintentan
    en cada ejecución (son pocos y evita fijar un fallo transitorio).
    """
    cached = res_cache.get(taxid)
    if cached and cached.get("status") == "resolved":
        return cached

    result = {"upid": "", "proteome_taxid": "", "protein_count": "",
              "level": "", "status": "no_proteome"}
    for level, cand in zip(("self", "species", "genus"), candidate_taxids(ncbi, taxid)):
        results = reference_proteomes_for_taxid(cand)
        time.sleep(0.2)
        ref = pick_reference(results)
        if ref:
            tax = ref.get("taxonomy", {}) or {}
            result = {
                "upid": ref.get("id", ""),
                "proteome_taxid": str(tax.get("taxonId", cand)),
                "protein_count": ref.get("proteinCount", "") or "",
                "level": level,
                "status": "resolved",
            }
            break

    if result["status"] == "resolved":
        res_cache[taxid] = result
    return result


def resolve_taxon(ncbi, taxid, organism, res_cache):
    """Resuelve por taxid; si falla, reintenta por NOMBRE del organismo."""
    cached = res_cache.get(taxid)
    if cached and cached.get("status") == "resolved":
        return cached

    res = resolve_proteome(ncbi, taxid, res_cache)
    if res["status"] == "resolved":
        return res

    nm_taxid = name_to_taxid(organism)
    if nm_taxid and nm_taxid != taxid:
        res2 = resolve_proteome(ncbi, nm_taxid, res_cache)
        if res2["status"] == "resolved":
            res = dict(res2)
            res["level"] = "name:" + res2["level"]
            res_cache[taxid] = res          # cachear también bajo el taxid original
    return res


# ── Descarga de proteoma ────────────────────────────────────────────────────

def download_proteome(upid, cache_dir):
    """Descarga el FASTA del proteoma a cache_dir/<upid>.fasta.gz si falta."""
    dest = os.path.join(cache_dir, f"{upid}.fasta.gz")
    if os.path.isfile(dest) and os.path.getsize(dest) > 0:
        return dest, "cached"
    q = urllib.parse.quote(f"(proteome:{upid})")
    url = f"{UNIPROT}/uniprotkb/stream?compressed=true&format=fasta&query={q}"
    data = http_get(url, timeout=600)
    tmp = dest + ".part"
    with open(tmp, "wb") as f:
        f.write(data)
    # validar que es gzip y tiene al menos una secuencia
    try:
        with gzip.open(tmp, "rt") as f:
            first = f.readline()
        if not first.startswith(">"):
            os.remove(tmp)
            return dest, "empty"
    except OSError:
        os.remove(tmp)
        return dest, "bad_gzip"
    os.replace(tmp, dest)
    return dest, "downloaded"


# ── Fallback UniProtKB (taxones SIN reference proteome) ─────────────────────

def ncbi_real_taxid(ncbi, taxid, organism):
    """Mejor taxid NCBI real (para el fallback UniProtKB): el propio si es real,
    si no, el resuelto por nombre del organismo."""
    try:
        t = int(taxid)
        if t < 10_000_000 and ncbi.get_lineage(t):
            return t
    except Exception:  # noqa: BLE001
        pass
    nm = name_to_taxid(organism)
    try:
        return int(nm) if nm else None
    except (TypeError, ValueError):
        return None


def uniprotkb_count(taxid):
    """Nº de proteínas UniProtKB para un taxón (subárbol)."""
    params = urllib.parse.urlencode({"query": f"(taxonomy_id:{taxid})", "size": "0", "format": "list"})
    url = f"{UNIPROT}/uniprotkb/search?{params}"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=120) as r:
            total = r.headers.get("x-total-results")
        return int(total) if total else None
    except Exception:  # noqa: BLE001
        return None


def download_uniprotkb_by_taxon(taxid, cache_dir):
    """Descarga TODAS las proteínas UniProtKB de un taxón (subárbol) como pool."""
    upid = f"TAX{taxid}"
    dest = os.path.join(cache_dir, f"{upid}.fasta.gz")
    if os.path.isfile(dest) and os.path.getsize(dest) > 0:
        return upid, dest, "cached"
    q = urllib.parse.quote(f"(taxonomy_id:{taxid})")
    url = f"{UNIPROT}/uniprotkb/stream?compressed=true&format=fasta&query={q}"
    data = http_get(url, timeout=600)
    tmp = dest + ".part"
    with open(tmp, "wb") as f:
        f.write(data)
    try:
        with gzip.open(tmp, "rt") as f:
            first = f.readline()
        if not first.startswith(">"):
            os.remove(tmp)
            return upid, dest, "empty"
    except OSError:
        os.remove(tmp)
        return upid, dest, "bad_gzip"
    os.replace(tmp, dest)
    return upid, dest, "downloaded"


# ── Caché de resolución (TSV) ───────────────────────────────────────────────

def load_res_cache(path):
    cache = {}
    if not os.path.isfile(path):
        return cache
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            cache[row["taxid"]] = {
                "upid": row.get("upid", ""),
                "proteome_taxid": row.get("proteome_taxid", ""),
                "protein_count": row.get("protein_count", ""),
                "level": row.get("level", ""),
                "status": row.get("status", "no_proteome"),
            }
    return cache


def save_res_cache(path, cache):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["taxid", "upid", "proteome_taxid", "protein_count", "level", "status"])
        for taxid, r in cache.items():
            w.writerow([taxid, r["upid"], r["proteome_taxid"],
                        r["protein_count"], r["level"], r["status"]])


# ── Main ────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description="Resuelve y descarga reference proteomes por host")
    ap.add_argument("--species-dir", required=True, help="species/<host> (con negative_pool/source_taxa.tsv)")
    ap.add_argument("--cache", default="databases/proteomes", help="caché compartida de proteomas")
    ap.add_argument("--min-pos", type=int, default=3, help="K: taxones con >= K positivos a descargar")
    ap.add_argument("--no-uniprotkb-fallback", dest="ukb_fallback", action="store_false",
                    help="no usar UniProtKB cuando un taxón no tiene reference proteome")
    ap.add_argument("--ukb-max", type=int, default=100000,
                    help="máx. proteínas para el fallback UniProtKB (evita descargas enormes)")
    ap.set_defaults(ukb_fallback=True)
    args = ap.parse_args()

    taxa_path = os.path.join(args.species_dir, "negative_pool", "source_taxa.tsv")
    if not os.path.isfile(taxa_path):
        raise SystemExit(f"No existe: {taxa_path} (¿corriste el paso 02?)")

    cache_dir = args.cache
    os.makedirs(cache_dir, exist_ok=True)
    res_cache_path = os.path.join(cache_dir, "_resolution.tsv")
    res_cache = load_res_cache(res_cache_path)

    host_neg_dir = os.path.join(args.species_dir, "negative_pool")
    out_plan = os.path.join(host_neg_dir, "proteome_plan.tsv")
    out_needed = os.path.join(host_neg_dir, "proteomes_needed.txt")

    # leer taxones del host
    taxa_rows = []
    with open(taxa_path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            row["n_pos"] = int(row["n_pos"])
            taxa_rows.append(row)

    primary = [r for r in taxa_rows if r["n_pos"] >= args.min_pos]
    print(f"Taxones totales: {len(taxa_rows)}")
    print(f"Taxones a descargar (>= {args.min_pos} positivos): {len(primary)}")
    print(f"Caché: {cache_dir}\n")

    ncbi = NCBITaxa()

    plan = []
    needed_upids = OrderedDict()
    n_dl = n_cached = n_noproteome = n_ukb = 0

    for i, r in enumerate(primary, 1):
        taxid = r["taxid"]
        res = resolve_taxon(ncbi, taxid, r.get("organisms", ""), res_cache)
        status = res["status"]
        upid = res["upid"]
        dl_status = ""

        if status == "resolved" and upid:
            dest, dl_status = download_proteome(upid, cache_dir)
            if dl_status == "downloaded":
                n_dl += 1
            elif dl_status == "cached":
                n_cached += 1
            needed_upids[upid] = True
        elif args.ukb_fallback:
            # sin reference proteome -> bajar todo UniProtKB de ese taxón
            real = ncbi_real_taxid(ncbi, taxid, r.get("organisms", ""))
            cnt = uniprotkb_count(real) if real else None
            if real and (cnt is None or 0 < cnt <= args.ukb_max):
                upid, dest, dl_status = download_uniprotkb_by_taxon(real, cache_dir)
                if dl_status in ("downloaded", "cached"):
                    n_ukb += 1 if dl_status == "downloaded" else 0
                    n_cached += 1 if dl_status == "cached" else 0
                    needed_upids[upid] = True
                    res = {"upid": upid, "proteome_taxid": str(real),
                           "protein_count": str(cnt or ""), "level": "uniprotkb",
                           "status": "uniprotkb_taxon"}
                    status = "uniprotkb_taxon"
                else:
                    n_noproteome += 1
            else:
                n_noproteome += 1
                if real and cnt and cnt > args.ukb_max:
                    print(f"    UniProtKB de {real} omitido: {cnt} > ukb_max={args.ukb_max}", file=sys.stderr)
        else:
            n_noproteome += 1

        plan.append({
            "taxid": taxid,
            "n_pos": r["n_pos"],
            "organism": r.get("organisms", ""),
            "upid": upid,
            "proteome_taxid": res["proteome_taxid"],
            "protein_count": res["protein_count"],
            "resolved_level": res["level"],
            "status": status,
            "download": dl_status,
        })
        print(f"  [{i}/{len(primary)}] taxid {taxid} (n={r['n_pos']}) -> "
              f"{upid or 'NA'} [{res['level'] or '-'}/{dl_status or status}]")

    # guardar caché de resolución actualizada
    save_res_cache(res_cache_path, res_cache)

    # plan del host
    with open(out_plan, "w", newline="", encoding="utf-8") as f:
        cols = ["taxid", "n_pos", "organism", "upid", "proteome_taxid",
                "protein_count", "resolved_level", "status", "download"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(plan)

    # lista de proteomas que necesita este host (para el paso 04)
    with open(out_needed, "w", encoding="utf-8") as f:
        for upid in needed_upids:
            f.write(os.path.join(cache_dir, f"{upid}.fasta.gz") + "\n")

    print("\n--- Resumen ---")
    print(f"Descargados (reference): {n_dl}")
    print(f"UniProtKB (fallback)   : {n_ukb}")
    print(f"Ya en caché            : {n_cached}")
    print(f"Sin proteoma           : {n_noproteome}")
    print(f"Proteomas únicos host: {len(needed_upids)}")
    print(f"\nPlan:     {out_plan}")
    print(f"Needed:   {out_needed}")
    print(f"Resol.:   {res_cache_path}")


if __name__ == "__main__":
    main()
