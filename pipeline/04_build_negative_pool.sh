#!/usr/bin/env bash
#SBATCH --job-name=neg_pool
#SBATCH --partition=express
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/neg_pool_%j.out
#SBATCH --error=logs/neg_pool_%j.err
#
# ============================================================
# 04_build_negative_pool.sh   (pipeline DEFINITIVO - negativos)
# ============================================================
#
# Por host: a partir de los reference proteomes descargados (paso 03),
# construye el POOL de candidatos negativos:
#   1. Une los proteomas del host (proteomes_needed.txt).
#   2. Quita secuencias idénticas (SeqKit rmdup -s).
#   3. Quita las homólogas a CUALQUIER positivo (DIAMOND blastp).
#      -> esto elimina también las que SON un positivo (identidad 100%).
#
# NO necesita internet -> job SLURM (express) o bash en login.
# Requiere: diamond y seqkit en el PATH (p.ej. conda activate bioinfo) o
# cargar los módulos correspondientes (ver abajo).
#
# Uso:
#   bash pipeline/04_build_negative_pool.sh --species-dir species/Gallus_gallus
#
#   # filtro de homología GLOBAL (recomendado): pasar un FASTA con los positivos
#   # de TODAS las especies en --positives. Por defecto usa input/pos.fasta del host.
#   bash pipeline/04_build_negative_pool.sh --species-dir species/Gallus_gallus \
#        --positives tmp/all_species_positives.fasta
#
#   sbatch pipeline/04_build_negative_pool.sh --species-dir species/Gallus_gallus
#
# Entrada : <species-dir>/negative_pool/proteomes_needed.txt   (del paso 03)
#           <species-dir>/input/pos.fasta  (o --positives global)
# Salida  : <species-dir>/negative_pool/candidates.no_homology.fasta
# ============================================================

set -euo pipefail

# ── Parámetros de homología (revisables) ────────────────────────────────────
EVALUE=0.05
MIN_ID=20          # identidad mínima (%)
MIN_QCOV=30        # cobertura de query mínima (%)

# ── Argumentos ──────────────────────────────────────────────────────────────
SPECIES_DIR=""
POSITIVES=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --species-dir) SPECIES_DIR="$2"; shift 2 ;;
        --positives)   POSITIVES="$2";   shift 2 ;;
        --evalue)      EVALUE="$2";       shift 2 ;;
        --min-id)      MIN_ID="$2";       shift 2 ;;
        --min-qcov)    MIN_QCOV="$2";     shift 2 ;;
        *) echo "Argumento desconocido: $1"; exit 1 ;;
    esac
done

if [[ -z "$SPECIES_DIR" ]]; then
    echo "Uso: $0 --species-dir species/<host> [--positives <global_pos.fasta>]"
    exit 1
fi

NEEDED="$SPECIES_DIR/negative_pool/proteomes_needed.txt"
OUTDIR="$SPECIES_DIR/negative_pool"
[[ -z "$POSITIVES" ]] && POSITIVES="$SPECIES_DIR/input/pos.fasta"

THREADS="${SLURM_CPUS_PER_TASK:-8}"

# ── Módulos (descomentar/ajustar si no usas conda) ──────────────────────────
# module load DIAMOND
# module load SeqKit

for tool in diamond seqkit; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "ERROR: '$tool' no está en el PATH. Activa el entorno (conda activate bioinfo) o carga el módulo."
        exit 1
    fi
done

for f in "$NEEDED" "$POSITIVES"; do
    [[ -f "$f" ]] || { echo "ERROR: no existe $f"; exit 1; }
done

TMPDIR="$SPECIES_DIR/tmp/negative_pool"
mkdir -p "$OUTDIR" "$TMPDIR"

RAW="$TMPDIR/pool.raw.fasta"
CLEAN="$TMPDIR/pool.clean.fasta"
DB="$TMPDIR/positives_db"
HITS="$TMPDIR/hits.tsv"
HOMOLOGS="$TMPDIR/homologous_ids.txt"
OUT_FASTA="$OUTDIR/candidates.no_homology.fasta"
SUMMARY="$OUTDIR/pool_summary.txt"

echo "========================================"
echo "  Construyendo pool de negativos"
echo "  needed     : $NEEDED"
echo "  positives  : $POSITIVES"
echo "  out-dir    : $OUTDIR"
echo "  threads    : $THREADS"
echo "  homología  : evalue<=$EVALUE id>=$MIN_ID qcov>=$MIN_QCOV"
echo "========================================"

# ── 1. Unir proteomas del host ──────────────────────────────────────────────
echo "[1/5] Uniendo proteomas..."
: > "$RAW"
n_files=0
while IFS= read -r f; do
    [[ -z "$f" ]] && continue
    if [[ -s "$f" ]]; then
        zcat "$f" >> "$RAW"
        n_files=$((n_files + 1))
    else
        echo "  aviso: falta o vacío: $f" >&2
    fi
done < "$NEEDED"
N_RAW=$(grep -c "^>" "$RAW" || true)
echo "  proteomas unidos: $n_files | secuencias: $N_RAW"

# ── 2. Quitar duplicados exactos ────────────────────────────────────────────
echo "[2/5] Quitando duplicados exactos (rmdup -s)..."
seqkit rmdup -s "$RAW" -o "$CLEAN" 2> "$TMPDIR/rmdup.log" || true
N_CLEAN=$(grep -c "^>" "$CLEAN" || true)
echo "  tras dedup: $N_CLEAN"

# ── 3. Base DIAMOND de positivos ────────────────────────────────────────────
echo "[3/5] Creando base DIAMOND de positivos..."
diamond makedb --in "$POSITIVES" -d "$DB" >/dev/null 2> "$TMPDIR/makedb.log"
N_POS=$(grep -c "^>" "$POSITIVES" || true)
echo "  positivos en la base: $N_POS"

# ── 4. Buscar homólogos a positivos ─────────────────────────────────────────
echo "[4/5] DIAMOND blastp (pool vs positivos)..."
diamond blastp \
    -q "$CLEAN" \
    -d "$DB" \
    -o "$HITS" \
    --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore qcovhsp scovhsp \
    --evalue "$EVALUE" \
    --id "$MIN_ID" \
    --query-cover "$MIN_QCOV" \
    --max-target-seqs 1 \
    --threads "$THREADS" \
    >/dev/null 2> "$TMPDIR/blastp.log"

cut -f1 "$HITS" | sort -u > "$HOMOLOGS"
N_HOMOLOGS=$(wc -l < "$HOMOLOGS")
echo "  candidatos homólogos a positivos: $N_HOMOLOGS"

# ── 5. Quitar homólogos -> pool final ───────────────────────────────────────
echo "[5/5] Eliminando homólogos..."
if [[ -s "$HOMOLOGS" ]]; then
    seqkit grep -v -f "$HOMOLOGS" "$CLEAN" -o "$OUT_FASTA" 2> "$TMPDIR/grep.log"
else
    cp "$CLEAN" "$OUT_FASTA"
fi
N_FINAL=$(grep -c "^>" "$OUT_FASTA" || true)

# ── Resumen ─────────────────────────────────────────────────────────────────
cat > "$SUMMARY" <<EOF
Negative pool summary
=====================
Needed list : $NEEDED
Positives   : $POSITIVES ($N_POS secuencias)
Homology    : evalue<=$EVALUE id>=$MIN_ID qcov>=$MIN_QCOV

Proteomes joined         : $n_files
Raw sequences            : $N_RAW
After exact dedup        : $N_CLEAN
Homologous to positives  : $N_HOMOLOGS
Final candidate pool     : $N_FINAL

Output: $OUT_FASTA
EOF

echo
echo "OK"
echo "Pool: $OUT_FASTA ($N_FINAL secuencias)"
echo "Resumen: $SUMMARY"
