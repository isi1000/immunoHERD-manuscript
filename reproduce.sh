#!/usr/bin/env bash
# Recompute every number, figure and table the paper reports.
#
# Needs only what this repository ships, and no GPU. Each script prints what it
# works out and writes its figures and tables under output/.
#
#   bash reproduce.sh
#
# Everything but the training runs here, 13_transfer_predictions.py included: it
# loads the six models and scores every host against every other, which takes
# longer than all the rest together.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/scripts"

for s in 00_*.py 01_*.py 02_*.py 03_*.py 04_*.py 05_*.py 06_*.py 07_*.py \
         08_*.py 09_*.py 11_*.py 12_*.py 13_*.py 14_*.py 15_*.py; do
    printf '\n=== %s ===\n' "$s"
    python3 "$s"
done

printf '\n=== 10_source_data.py ===\n'
python3 10_source_data.py

printf '\nDone. Figures in output/figures, tables in output/tables.\n'
