"""Shared loading for the reproduction scripts.

all_hosts_summary.csv ships each row twice; drop_duplicates handles it.
"""

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "output"
FIGURES = OUT / "figures"
TABLES = OUT / "tables"


def out(name):
    """Where a generated file goes: figures and tables each in their own folder."""
    low = name.lower()
    if low.endswith((".png", ".pdf", ".svg")):
        d = FIGURES
    elif low.endswith((".csv", ".tsv", ".csv.gz", ".tsv.gz")):
        d = TABLES
    else:
        d = OUT
    d.mkdir(parents=True, exist_ok=True)
    return d / name

HOST_COLOURS = {   # manchabirds 'martin', ampliada a seis
    "Homo_sapiens": "#198EB6", "Equus_caballus": "#FBB058",
    "Gallus_gallus": "#58D2EB", "Sus_scrofa": "#D9531E",
    "Bos_taurus": "#0E5A73", "Canis_sp": "#283238",
}

# two hosts carry a trailing underscore in some deposited files
ALIAS = {"Macaca_sp": "Macaca_sp_", "Rattus_sp": "Rattus_sp_"}


def alias(h):
    """The name a host goes by in the deposited files."""
    return ALIAS.get(h, h)


CORE = ["Homo_sapiens", "Equus_caballus", "Gallus_gallus",
        "Sus_scrofa", "Bos_taurus", "Canis_sp"]


def load(*parts):
    p = DATA.joinpath(*parts)
    if p.suffix == ".json":
        return json.loads(p.read_text())
    return pd.read_csv(p)


def individual_summary():
    """Per-host metrics, homology-aware and LOPO."""
    return load("individual", "all_hosts_summary.csv").drop_duplicates()


def folds():
    return load("folds", "global_cv_folds.csv")


class Table:
    """Collects what a script works out and prints it as one table."""

    def __init__(self, title):
        self.title = title
        self.rows = []

    def add(self, label, value):
        self.rows.append((label, value))

    def report(self):
        print()
        print(self.title)
        for label, value in self.rows:
            if value is None:
                shown = "-"
            elif isinstance(value, str):
                shown = value
            elif float(value).is_integer():
                shown = f"{int(value):,}"
            else:
                shown = f"{value:.4f}"
            print(f"  {label:<40}{shown:>14}")


def done(*tables):
    for t in tables:
        t.report()
    return 0
