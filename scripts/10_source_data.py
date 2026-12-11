#!/usr/bin/env python3
"""Source Data: one workbook, one sheet per display item.

Gathers what the other scripts wrote into output/, so run them first. Each sheet
carries the numbers behind one figure or table, plus a first sheet listing where
each came from.

Writes output/Source_Data.xlsx.
"""

import subprocess
import sys

import pandas as pd

from _data import out

# sheet name -> (file in output/, what it is)
SHEETS = [
    ("Figure 1a", "Figure_1a_source.csv", "the 126 primary studies and their technique"),
    ("Figure 1b", "figure1_composition.csv", "composition of each deposited host"),
    ("Figure 1c", "figure1_lengths.csv", "length of every positive and matched negative"),
    ("Figure 1d", "figure1_domains.csv", "taxonomic domain of each host's positives"),
    ("Figure 2", "figure2_curves.csv", "per-fold and pooled AUROC and AUPRC"),
    ("Figures 3-4", "lopo_by_pathogen.csv", "each source-pathogen group, seen and withheld"),
    ("Figure 5", "figure5_transfer.csv", "every model on every host"),
    ("Figure 6", "figure6_integrated.csv", "the fifteen heads of the integrated model"),
    ("Table 1", "table1_homology.csv", "homology-aware nested cross-validation"),
    ("Table 2", "table2_lopo.csv", "leave-one-pathogen-out"),
    ("Table 3", "table3_benchmark.csv", "HERD against IApred and Vaxign-ML"),
    ("Table 4", "table4_ibpa.csv", "the independent human iBPA benchmark"),
    ("Table 5", "table5_vaccine_panel.csv", "the licensed-vaccine antigen panel"),
    ("Figure S1", "Figure_S1_source.csv", "the corpus over time, its breadth, and the class distances"),
    ("Ablation", "ablation_pooled.csv", "multi-head against pooled, with the bootstrap interval"),
    ("Correlations", "correlations.csv", "dataset size, fold dispersion and discrimination"),
]

SCRIPTS = ["01_tables_1_2.py", "02_table_3_benchmark.py", "03_figures_3_4_lopo.py",
           "04_figure_6_integrated.py", "05_table_4_ibpa.py", "06_table_5_vaccines.py",
           "07_figure_5_transfer.py", "08_figure_2_curves.py", "09_figure_1_datasets.py",
           "11_figure_1a_corpus.py", "12_ablation_pooled.py", "14_correlations.py",
           "15_figure_s1.py"]


def main() -> int:
    missing = [f for _, f, _ in SHEETS if not out(f).exists()]
    if missing:
        if "--run" not in sys.argv:
            print("missing from output/: " + ", ".join(missing))
            print("run the scripts that write them, or pass --run to do it now")
            return 1
        for s in SCRIPTS:
            print(f"  {s}")
            subprocess.run([sys.executable, s], check=True,
                           cwd=__file__.rsplit("/", 1)[0], capture_output=True)

    index = pd.DataFrame([{"sheet": n, "contents": d, "written by": f}
                          for n, f, d in SHEETS])
    dest = out("Source_Data.xlsx")
    with pd.ExcelWriter(dest, engine="openpyxl") as xl:
        index.to_excel(xl, sheet_name="Index", index=False)
        for name, fname, _ in SHEETS:
            df = pd.read_csv(out(fname))
            df.to_excel(xl, sheet_name=name, index=False)
            print(f"  {name:<14} {len(df):>5} rows, {len(df.columns)} columns")

    print(f"\n{dest}  ({dest.stat().st_size / 1024:.0f} kB, "
          f"{len(SHEETS) + 1} sheets)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
