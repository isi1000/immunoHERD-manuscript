#!/usr/bin/env bash
# ============================================================
# run_pipeline.sh   (pipeline DEFINITIVO - runner)
# ============================================================
#
# Ejecuta el pipeline de negativos + splits + embeddings para UN host,
# eligiendo especie y ratio neg:pos. Encadena los pasos 02 -> 09.
#
# REQUISITO PREVIO: los positivos ya deben existir (pasos 00 y 01, en local + sync):
#   species/<HOST>/input/metadata.tsv
#   species/<HOST>/input/pos.fasta
#
# Entorno: ejecutar en Drago con `conda activate bioinfo` (python3+ete3, diamond, seqkit).
# El paso 03 necesita INTERNET (nodo de login). Usa --skip-download si ya está la
# caché de proteomas (p. ej. para correr 04->09 como job en un nodo sin red).
#
# Uso:
#   bash pipeline/run_pipeline.sh -s Gallus_gallus -r 10
#   bash pipeline/run_pipeline.sh --species Gallus_gallus --ratio 1 --min-pos 1
#   bash pipeline/run_pipeline.sh -s Gallus_gallus -r 10 --positives tmp/all_species_positives.fasta
#   bash pipeline/run_pipeline.sh -s Gallus_gallus -r 10 --skip-download
# ============================================================

set -euo pipefail

# ── Valores por defecto ───────────────────────────────────────────────────────
SPECIES=""
RATIO=1            # negativos por positivo (paso 05)
MIN_POS=1          # K: taxones con >=K positivos a descargar (paso 03)
FOLDS=5            # folds CV homology-aware (paso 07)
MIN_GROUP=10       # mínimo de positivos por grupo LOPO (paso 07)
POSITIVES=""       # FASTA de positivos GLOBAL para filtro de homología (paso 04); vacío = se construye automáticamente concatenando los pos de TODAS las especies
SKIP_DOWNLOAD=0    # 1 = saltar paso 03 (usar caché ya descargada)
RUN_BIAS=1         # 1 = ejecutar 09_check_bias

# ── Parseo de argumentos ──────────────────────────────────────────────────────
usage() {
    cat <<EOF
Uso: bash pipeline/run_pipeline.sh -s <HOST> [opciones]

  -s, --species     Carpeta del host bajo species/ (p. ej. Gallus_gallus)   [requerido]
  -r, --ratio       Negativos por positivo (paso 05)                         [def: $RATIO]
  -k, --min-pos     K: taxones con >=K positivos a descargar (paso 03)       [def: $MIN_POS]
  -f, --folds       Folds del CV homology-aware (paso 07)                    [def: $FOLDS]
  -g, --min-group   Mínimo de positivos por grupo LOPO (paso 07)             [def: $MIN_GROUP]
  -p, --positives   FASTA de positivos GLOBAL para homología (paso 04)       [def: auto = pos de TODAS las especies]
      --skip-download   Saltar paso 03 (usar caché de proteomas existente)
      --no-bias         No ejecutar el QC de sesgos (paso 09)
  -h, --help        Esta ayuda
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -s|--species)    SPECIES="$2"; shift 2 ;;
        -r|--ratio)      RATIO="$2"; shift 2 ;;
        -k|--min-pos)    MIN_POS="$2"; shift 2 ;;
        -f|--folds)      FOLDS="$2"; shift 2 ;;
        -g|--min-group)  MIN_GROUP="$2"; shift 2 ;;
        -p|--positives)  POSITIVES="$2"; shift 2 ;;
        --skip-download) SKIP_DOWNLOAD=1; shift ;;
        --no-bias)       RUN_BIAS=0; shift ;;
        -h|--help)       usage; exit 0 ;;
        *) echo "Argumento desconocido: $1"; usage; exit 1 ;;
    esac
done

if [[ -z "$SPECIES" ]]; then
    echo "ERROR: falta --species"; usage; exit 1
fi

# ── Situarse en la raíz del proyecto (padre de pipeline/) ──────────────────────
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(dirname "$SCRIPT_DIR")"
cd "$PROJECT_ROOT"

SPECIES_DIR="species/$SPECIES"
META="$SPECIES_DIR/input/metadata.tsv"
POS="$SPECIES_DIR/input/pos.fasta"

# ── Prechequeos ───────────────────────────────────────────────────────────────
echo "============================================================"
echo "  PIPELINE DEFINITIVO — $SPECIES"
echo "  raíz proyecto : $PROJECT_ROOT"
echo "  ratio neg:pos : 1:$RATIO   | min-pos(K): $MIN_POS"
echo "  folds: $FOLDS | min-group LOPO: $MIN_GROUP"
echo "  positivos homología: ${POSITIVES:-auto (pos de TODAS las especies)}"
echo "  skip-download: $SKIP_DOWNLOAD | bias QC: $RUN_BIAS"
echo "============================================================"

for f in "$META" "$POS"; do
    [[ -f "$f" ]] || { echo "ERROR: no existe $f (¿corriste 00/01 y sincronizaste?)"; exit 1; }
done
for t in python diamond seqkit; do
    command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' no está en PATH (conda activate bioinfo)"; exit 1; }
done

# ── Ayudante: ejecuta un paso con banner + cronómetro ─────────────────────────
run_step() {
    local titulo="$1"; shift
    echo
    echo "------------------------------------------------------------"
    echo ">>> $titulo"
    echo "    \$ $*"
    echo "------------------------------------------------------------"
    local t0=$SECONDS
    "$@"
    echo "    [OK] $titulo  (${SECONDS}s acumulados, +$((SECONDS - t0))s)"
}

# ── Pipeline ──────────────────────────────────────────────────────────────────
run_step "02 · Recoger taxones de antígeno" \
    python pipeline/02_collect_source_taxa.py --species-dir "$SPECIES_DIR"

if [[ "$SKIP_DOWNLOAD" -eq 0 ]]; then
    run_step "03 · Resolver + descargar reference proteomes (NECESITA INTERNET)" \
        python pipeline/03_download_proteomes.py --species-dir "$SPECIES_DIR" --min-pos "$MIN_POS"
else
    echo; echo ">>> 03 · OMITIDO (--skip-download): se usa la caché databases/proteomes existente"
fi

# ── FASTA común de positivos de TODAS las especies (homología cruzada) ────────
# Si el usuario no pasó --positives, se construye automáticamente concatenando
# species/*/input/pos.fasta. Así el paso 04 elimina del pool de negativos las
# secuencias homólogas a los positivos de CUALQUIER especie, no solo del host.
if [[ -z "$POSITIVES" ]]; then
    GLOBAL_POS="tmp/all_species_positives.fasta"
    mkdir -p tmp
    echo
    echo ">>> Construyendo FASTA común de positivos (todas las especies) -> $GLOBAL_POS"
    : > "$GLOBAL_POS"
    n_sp=0
    for pf in species/*/input/pos.fasta; do
        [[ -f "$pf" ]] || continue
        cat "$pf" >> "$GLOBAL_POS"
        n_sp=$((n_sp + 1))
        echo "    + $pf"
    done
    if [[ "$n_sp" -eq 0 ]]; then
        echo "ERROR: no se encontró ningún species/*/input/pos.fasta"; exit 1
    fi
    # Quitar IDs duplicados (mismo epítopo presente en varias especies) para que
    # 'diamond makedb' no falle por accesiones repetidas. Mantiene la 1ª aparición.
    seqkit rmdup -n "$GLOBAL_POS" -o "$GLOBAL_POS.dedup" 2>/dev/null && mv "$GLOBAL_POS.dedup" "$GLOBAL_POS"
    N_GP=$(grep -c "^>" "$GLOBAL_POS" || true)
    echo "    especies con pos.fasta: $n_sp | positivos únicos (por ID): $N_GP"
    POSITIVES="$GLOBAL_POS"
fi

POS_ARGS=()
[[ -n "$POSITIVES" ]] && POS_ARGS=(--positives "$POSITIVES")
run_step "04 · Construir pool de negativos (dedup + homología)" \
    bash pipeline/04_build_negative_pool.sh --species-dir "$SPECIES_DIR" "${POS_ARGS[@]}"

run_step "05 · Emparejar negativos (ratio 1:$RATIO)" \
    python pipeline/05_match_negatives.py --species-dir "$SPECIES_DIR" --ratio "$RATIO"

run_step "06 · Clustering de homología (DIAMOND linclust)" \
    bash pipeline/06_cluster_sequences.sh --species-dir "$SPECIES_DIR"

run_step "07 · Splits CV (homology-aware + LOPO)" \
    python pipeline/07_make_cv_splits.py --species-dir "$SPECIES_DIR" --folds "$FOLDS" --min-group "$MIN_GROUP"

run_step "08 · Metadata + FASTA para embeddings ESM2" \
    python pipeline/08_make_embedding_metadata.py --species-dir "$SPECIES_DIR"

if [[ "$RUN_BIAS" -eq 1 ]]; then
    run_step "09 · Auditoría de sesgos (QC)" \
        python pipeline/09_check_bias.py --species-dir "$SPECIES_DIR"
fi

# ── Resumen ───────────────────────────────────────────────────────────────────
echo
echo "============================================================"
echo "  PIPELINE COMPLETO — $SPECIES (ratio 1:$RATIO)  en ${SECONDS}s"
echo "============================================================"
echo "Salidas principales:"
echo "  $SPECIES_DIR/negative_pool/candidates.no_homology.fasta"
echo "  $SPECIES_DIR/negative_pool/matched_negatives.fasta + matching.tsv"
echo "  $SPECIES_DIR/curated/sequences.tsv + curated/fasta/all.fasta"
echo "  $SPECIES_DIR/splits/cv_homology.tsv + cv_lopo.tsv"
echo "  $SPECIES_DIR/embeddings/esm2/all_sequences.fasta + all_embedding_metadata.tsv"
[[ "$RUN_BIAS" -eq 1 ]] && echo "  $SPECIES_DIR/qc/bias_report.txt"
