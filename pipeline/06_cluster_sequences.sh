#!/usr/bin/env bash
#SBATCH --job-name=cluster
#SBATCH --partition=express
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/cluster_%j.out
#SBATCH --error=logs/cluster_%j.err
#
# ============================================================
# 06_cluster_sequences.sh   (pipeline DEFINITIVO)
# ============================================================
#
# Agrupa por homología TODAS las secuencias curadas (positivos + negativos)
# con DIAMOND linclust, para el CV homology-aware (sin fuga entre folds).
#
#   approx-id 0 / member-cover 0  -> agrupa cualquier par que comparta semillas
#   de k-meros (muy agresivo), evitando fuga incluso por debajo del 30% id.
#
# Uso:
#   bash pipeline/06_cluster_sequences.sh --species-dir species/Gallus_gallus
#
# Entrada : <species-dir>/curated/fasta/all.fasta   (del paso 05)
# Salida  : <species-dir>/splits/clusters.tsv        (representante <TAB> miembro)
# ============================================================

set -euo pipefail

SPECIES_DIR=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --species-dir) SPECIES_DIR="$2"; shift 2 ;;
        *) echo "Argumento desconocido: $1"; exit 1 ;;
    esac
done
[[ -z "$SPECIES_DIR" ]] && { echo "Uso: $0 --species-dir species/<host>"; exit 1; }

command -v diamond >/dev/null 2>&1 || { echo "ERROR: diamond no está en PATH (conda activate bioinfo)"; exit 1; }

THREADS="${SLURM_CPUS_PER_TASK:-16}"
ALL_FASTA="$SPECIES_DIR/curated/fasta/all.fasta"
SPLITS_DIR="$SPECIES_DIR/splits"
TMP_DIR="$SPECIES_DIR/tmp/clustering"
CLUSTERS="$SPLITS_DIR/clusters.tsv"
SUMMARY="$SPLITS_DIR/clustering_summary.txt"

[[ -f "$ALL_FASTA" ]] || { echo "ERROR: no existe $ALL_FASTA"; exit 1; }
mkdir -p "$SPLITS_DIR" "$TMP_DIR"

N=$(grep -c "^>" "$ALL_FASTA" || true)
echo "Secuencias a clusterizar: $N"

diamond linclust \
    --db "$ALL_FASTA" \
    --out "$CLUSTERS" \
    --approx-id 0 \
    --member-cover 0 \
    --memory-limit 30G \
    --threads "$THREADS" \
    --tmpdir "$TMP_DIR"

N_REPS=$(cut -f1 "$CLUSTERS" | sort -u | wc -l)
N_MEMBERS=$(cut -f2 "$CLUSTERS" | sort -u | wc -l)
LARGEST=$(cut -f1 "$CLUSTERS" | sort | uniq -c | sort -rn | head -1 | awk '{print $1}')

cat > "$SUMMARY" <<EOF
Clustering summary
==================
Species dir : $SPECIES_DIR
Input       : $ALL_FASTA ($N secuencias)
Clusters    : $CLUSTERS

Representantes (clusters) : $N_REPS
Miembros                  : $N_MEMBERS
Cluster mayor             : $LARGEST
EOF

echo
echo "OK"
echo "Clusters: $CLUSTERS"
cat "$SUMMARY"
