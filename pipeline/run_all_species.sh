#!/usr/bin/env bash
# ============================================================
# run_all_species.sh   (wrapper sobre run_pipeline.sh)
# ============================================================
#
# Corre run_pipeline.sh para TODAS las especies bajo species/*,
# reutilizando un unico FASTA global de positivos (en vez de que
# cada especie lo reconstruya por su cuenta) y sin abortar el
# lote completo si UNA especie falla (p. ej. en el paso 07).
#
# Uso:
#   bash pipeline/run_all_species.sh
#   bash pipeline/run_all_species.sh -r 10
#   bash pipeline/run_all_species.sh -r 10 --skip-download
#
# NOTA: por defecto corre las especies EN SECUENCIA (una detras de
# otra). No lo paralelizo aqui porque no se conoce cuantos
# cores/memoria/GPU hay disponibles en Drago para este job; si
# quieres correrlo en paralelo (background jobs o SLURM array),
# dimelo y lo adaptamos - la parte que lo permite (positivos
# globales precalculados UNA vez) ya esta lista para eso.
# ============================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(dirname "$SCRIPT_DIR")"
cd "$PROJECT_ROOT"

# ── Valores por defecto (mismos nombres/flags que run_pipeline.sh) ───────────
RATIO=1
MIN_POS=1
FOLDS=5
MIN_GROUP=10
SKIP_DOWNLOAD=0
RUN_BIAS=1

usage() {
    cat <<EOF
Uso: bash pipeline/run_all_species.sh [opciones]
  -r, --ratio       Negativos por positivo (paso 05)                 [def: $RATIO]
  -k, --min-pos     K: taxones con >=K positivos a descargar (03)    [def: $MIN_POS]
  -f, --folds       Folds del CV homology-aware (07)                 [def: $FOLDS]
  -g, --min-group   Minimo de positivos por grupo LOPO (07)           [def: $MIN_GROUP]
      --skip-download   Saltar paso 03 (usar cache de proteomas existente)
      --no-bias         No ejecutar el QC de sesgos (paso 09)
  -h, --help        Esta ayuda

Aplica los mismos parametros a TODAS las especies encontradas en species/*/.
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -r|--ratio)      RATIO="$2"; shift 2 ;;
        -k|--min-pos)    MIN_POS="$2"; shift 2 ;;
        -f|--folds)      FOLDS="$2"; shift 2 ;;
        -g|--min-group)  MIN_GROUP="$2"; shift 2 ;;
        --skip-download) SKIP_DOWNLOAD=1; shift ;;
        --no-bias)       RUN_BIAS=0; shift ;;
        -h|--help)       usage; exit 0 ;;
        *) echo "Argumento desconocido: $1"; usage; exit 1 ;;
    esac
done

# ── 1. FASTA global de positivos: UNA sola vez para todas las especies ───────
#    (antes, run_pipeline.sh lo reconstruye cada vez que se invoca; aqui lo
#    fijamos una vez y lo pasamos con --positives a cada especie, para no
#    repetir el trabajo N veces y para evitar que ejecuciones concurrentes
#    escriban a la vez sobre el mismo tmp/all_species_positives.fasta)
GLOBAL_POS="tmp/all_species_positives.fasta"
mkdir -p tmp
echo "============================================================"
echo ">>> Construyendo FASTA global de positivos (una sola vez) -> $GLOBAL_POS"
: > "$GLOBAL_POS"
n_sp=0
for pf in species/*/input/pos.fasta; do
    [[ -f "$pf" ]] || continue
    cat "$pf" >> "$GLOBAL_POS"
    n_sp=$((n_sp + 1))
    echo "    + $pf"
done
if [[ "$n_sp" -eq 0 ]]; then
    echo "ERROR: no se encontro ningun species/*/input/pos.fasta"; exit 1
fi
seqkit rmdup -n "$GLOBAL_POS" -o "$GLOBAL_POS.dedup" 2>/dev/null && mv "$GLOBAL_POS.dedup" "$GLOBAL_POS"
N_GP=$(grep -c "^>" "$GLOBAL_POS" || true)
echo "    especies con pos.fasta: $n_sp | positivos unicos (por ID): $N_GP"
echo "============================================================"

# ── 2. Recorrer todas las especies con input ya preparado (pasos 00/01) ──────
FAILED=()
OK=()
SKIPPED=()

for dir in species/*/; do
    sp="$(basename "$dir")"
    META="$dir/input/metadata.tsv"
    POS="$dir/input/pos.fasta"
    if [[ ! -f "$META" || ! -f "$POS" ]]; then
        echo ">>> SKIP $sp (falta input/metadata.tsv o input/pos.fasta - corre 00/01 primero)"
        SKIPPED+=("$sp")
        continue
    fi

    echo
    echo "################################################################"
    echo "### ESPECIE: $sp"
    echo "################################################################"

    ARGS=(-s "$sp" -r "$RATIO" -k "$MIN_POS" -f "$FOLDS" -g "$MIN_GROUP" -p "$GLOBAL_POS")
    [[ "$SKIP_DOWNLOAD" -eq 1 ]] && ARGS+=(--skip-download)
    [[ "$RUN_BIAS" -eq 0 ]] && ARGS+=(--no-bias)

    # OJO: run_pipeline.sh tiene 'set -e' propio; si falla a mitad (p. ej. en
    # el paso 07 por un grupo LOPO por debajo de --min-group), NO queremos que
    # eso mate el bucle entero - lo capturamos con '|| ...' y seguimos con la
    # siguiente especie, dejando constancia de cual fallo.
    if bash pipeline/run_pipeline.sh "${ARGS[@]}"; then
        OK+=("$sp")
    else
        echo ">>> FALLO en $sp (revisa el log de arriba, especialmente el paso 07) - continuo con la siguiente especie"
        FAILED+=("$sp")
    fi
done

# ── 3. Resumen final ──────────────────────────────────────────────────────────
echo
echo "============================================================"
echo "  RESUMEN run_all_species.sh"
echo "============================================================"
echo "Completadas OK (${#OK[@]}): ${OK[*]:-ninguna}"
echo "Con fallo     (${#FAILED[@]}): ${FAILED[*]:-ninguna}"
echo "Omitidas      (${#SKIPPED[@]}): ${SKIPPED[*]:-ninguna}"
echo "============================================================"

[[ "${#FAILED[@]}" -eq 0 ]]
