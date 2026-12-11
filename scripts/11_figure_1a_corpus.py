#!/usr/bin/env python3
"""Fuente de la Figura 1a: un estudio por fila, con su grupo de tecnica.

Conjunto de estudios = referencias con al menos un antigeno curado, con dos
ajustes documentados:
  - Canis: 025 y 026 repiten las proteinas de 018 y 017 (N de CDV, VP2 de
    CPV-2); el dataset guarda un solo registro, asi que no se cuentan dos veces.
  - Bos: la celda 'REF31; REF32' del tsv archiva el VP4 a medias; se separa y
    REF32 entra como estudio propio. 'REF28; REF29' y 'REF50' no son estudios
    nuevos (REF28, REF29 y REF49 ya estan contados).

Grupos: Immunoproteomics = gel, blot o espectrometria. ELISA. Microarray.
Other = lo que no es ninguno de los tres. Un estudio cuenta en cada grupo que
cumple, por eso las asignaciones superan al numero de estudios.
"""
import csv, re, sys, openpyxl, collections
from _data import DATA, out

CORPUS = sys.argv[1] if len(sys.argv) > 1 else DATA / "corpus"
HOSTS = ["Bos_taurus", "Sus_scrofa", "Canis_sp", "Equus_caballus", "Gallus_gallus"]

EXCLUIR = {"Canis_sp": {"REF-CANIS-025", "REF-CANIS-026"}}
ANADIR  = {"Bos_taurus": {"REF32"}}
MALFORMADOS = {"REF28; REF29", "REF31; REF32", "REF50"}

OVERRIDE = {
    "REF-GALLUS-005": ["Other"],   # inmunoprecipitacion sola
    "REF-EQUUS-011":  ["Other"],   # phage display sin blot
    "REF-16":         ["Other"],   # inmunoprecipitacion sola (Sus)
    "REF53":          ["Other"],   # cribado de libreria sin blot ni MS (Bos)
    "REF47":          ["ELISA"],   # recombinante concreto, el blot confirma (Bos)
    "REF32":          ["Other"],   # fragmento recombinante VP8/VP4 (Bos)
}

IP = (r"2-de|2-dge|2d-page|2d |1-de|sds-page|electrophoresis|\bpage\b|mass spec|"
      r"maldi|lc-ms|ms/ms|\bms\b|proteomic|immunoblot|western|blot|immunoprec|"
      r"radioinmuno|phage|expression library|immunoscreening|library screening|"
      r"genomic expression")

def grupos(tec):
    s = tec.lower(); g = []
    if re.search(IP, s): g.append("Immunoproteomics")
    if "elisa" in s:     g.append("ELISA")
    if "array" in s:     g.append("Microarray")
    return g or ["Other"]

filas, tot = [], collections.Counter()
est = collections.Counter()
for h in HOSTS:
    rows = list(csv.DictReader(open(f"{CORPUS}/{h}_sequences.tsv"), delimiter="\t"))
    con = {r["ref_id"].strip() for r in rows if r["ref_id"].strip()} - MALFORMADOS
    con = (con - EXCLUIR.get(h, set())) | ANADIR.get(h, set())
    wb = openpyxl.load_workbook(f"{CORPUS}/{h}.xlsx", read_only=True, data_only=True)
    ws = wb["REFERENCE"]; it = ws.iter_rows(values_only=True); hdr = list(next(it))
    ri, ti = hdr.index("REF ID"), hdr.index("TECHNIQUE")
    yi, pi, di = hdr.index("YEAR"), hdr.index("PATHOGEN"), hdr.index("DOI")
    for r in it:
        if r[ri] is None: continue
        k = str(r[ri]).strip()
        if k not in con: continue
        tec = str(r[ti] or "")
        g = OVERRIDE.get(k) or grupos(tec)
        est[h] += 1
        for x in g: tot[(h, x)] += 1
        filas.append({"host": h, "ref_id": k, "year": r[yi], "pathogen": r[pi],
                      "doi": r[di], "technique": tec, "groups": "; ".join(g),
                      "override": "si" if k in OVERRIDE else ""})

with open(out("Figure_1a_source.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(filas[0]))
    w.writeheader(); w.writerows(filas)

G = ["Immunoproteomics", "Microarray", "ELISA", "Other"]
print(f"{'':<16}" + "".join(f"{g[:12]:>14}" for g in G) + f"{'estudios':>10}")
for h in HOSTS:
    print(f"{h:<16}" + "".join(f"{tot[(h,g)]:>14}" for g in G) + f"{est[h]:>10}")
print(f"{'TOTAL':<16}" + "".join(f"{sum(tot[(h,g)] for h in HOSTS):>14}" for g in G)
      + f"{sum(est.values()):>10}")
print(f"\nasignaciones: {sum(tot.values())}   filas escritas: {len(filas)}")
