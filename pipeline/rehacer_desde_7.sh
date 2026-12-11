#!/usr/bin/env bash
# Rehace todas las especies desde el paso 7 en adelante.
for dir in species/*/; do
    sp="$(basename "$dir")"
    echo "### $sp"
    bash pipeline/run_pipeline.sh -s "$sp" -t 7 || echo "### FALLO en $sp"
done
