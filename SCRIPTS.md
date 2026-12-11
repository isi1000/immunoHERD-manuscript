# What each script does, and what it starts from

Three stages, in this order, on different machines. Only the third runs on what
this repository ships.

```
pipeline/   cluster, CPU, needs network   →  curated datasets and CV splits
training/   Colab, GPU                    →  predictions and weights
scripts/    any laptop                    →  tables and figures
```

---

## `pipeline/` — building the datasets

Per host, in order. `run_pipeline.sh` chains 02–09 for one host,
`run_all_species.sh` loops it over all of them, `rehacer_desde_7.sh` redoes just
the splits. Steps 04 and 06 are SLURM scripts; step 03 needs internet.

| | reads | writes |
|---|---|---|
| `00_mine_iedb_positives.R` | the IEDB export | `input/metadata.tsv`, `input/pos.fasta` |
| `01_integrate_bibliography.R` | 00 + `sequences_bibliographic.tsv` | the same, updated |
| `02_collect_source_taxa.py` | `input/metadata.tsv` | `negative_pool/source_taxa.tsv` |
| `03_download_proteomes.py` | 02 | `databases/proteomes/<UPID>.fasta.gz`, `proteome_plan.tsv` |
| `04_build_negative_pool.sh` | 03 + the positives | `candidates.no_homology.fasta` |
| `05_match_negatives.py` | 01, 03, 04 | `matched_negatives.fasta`, `matching.tsv`, `curated/sequences.tsv` |
| `06_cluster_sequences.sh` | 05 | `splits/clusters.tsv` |
| `06b_cluster_global_cv.py` | 05, every host at once | `splits/cv_homology_global.tsv` |
| `07_make_cv_splits.py` | 03, 05, 06 | `splits/cv_homology.tsv`, `splits/cv_lopo.tsv` |
| `08_make_embedding_metadata.py` | 05, 07 | `embeddings/esm2/all_sequences.fasta` + metadata |
| `09_check_bias.py` | the curated dataset and the splits | `qc/bias_report.txt` |
| `10_complete_source_domains.py` | `taxonomy/domain_assignments.tsv` | applies the 1,242 domains the taxid lookup could not resolve; the assignments are in that file, one row per organism, with the grounds for each |

Step 05 pairs each positive with a negative from the reference proteome of its own
source organism, within length bins, preferring `same_taxid`, then `same_lineage`,
then length alone.

Steps 06/07 split within each host, which is what the individual models used.
Step 06b clusters every host at once, which the integrated model needs because it
shares a trunk. Step 07 also writes the leave-one-pathogen-out grouping, at genus
level; each negative inherits the genus of the positive it was paired with.

Needs R, Python, DIAMOND, `ete3`.

---

## `training/` — fitting the models

Colab, GPU. `00` produces the `embeddings.npz` that `01`–`03` read. Each of those
removes the proteins homologous to the external evaluation sets at load time,
before fitting.

| | reads | writes | feeds |
|---|---|---|---|
| `00_esm2_embeddings.ipynb` | `all_sequences.fasta` + metadata from `pipeline/08` | `embeddings.npz` per host | everything below |
| `01_individual_models.ipynb` | `embeddings.npz` | `all_hosts_oof_predictions.csv.gz`, per-host folders | Tables 1–2, Figures 3–4 |
| `02_integrated_model.ipynb` | `embeddings.npz` | `global_cv_folds.csv`, `oof_MULTIHEAD_*`, `deleaked_*_ids.csv`, `modelo_final_deleaked.keras` | Figure 6, Table 4, the de-leak audit |
| `03_cross_species_transfer.ipynb` | `embeddings.npz` | `crossspecies_*.csv` | Figure 5 |

`00` uses `esm2_t33_650M_UR50D`, mean of layer 33, sequences truncated at 1,022
residues.

`02` excludes `Anseriformes`, `Felis_catus` and `Fish`, which is what leaves
fifteen heads. Its inner search stops on `val_auc`, not the loss, which carries
`sample_weight` in training but not in validation; each outer fold is then refitted
on its four training folds for the epoch count the search reached, without touching
the test fold.

Needs TensorFlow, Optuna, `fair-esm`, a GPU. The recorded run used an NVIDIA L4
(`data/entorno.json`).

---

## `scripts/` — the numbers and the figures

Each works its part out from the per-protein predictions, prints what it gets,
and writes its figures to `output/figures/` and its tables to `output/tables/`.
Run one at a time, or all of them with `reproduce.sh`.

| | reads | produces |
|---|---|---|
| `00_dataset_counts.py` | `folds/`, `deleak/` | the sizes, that the de-leak reproduces every published N, that no cluster is split across folds |
| `01_tables_1_2.py` | `individual/` | Tables 1 and 2, 114 cells |
| `02_table_3_benchmark.py` | both OOF files + `external/` | Table 3, 80 cells |
| `03_figures_3_4_lopo.py` | `individual/` | the 125 withheld-genus groups |
| `04_figure_6_integrated.py` | `integrated/` | the fifteen heads, the routing, the permutation test |
| `05_table_4_ibpa.py` | `benchmark/` | Table 4: both HERD rows recomputed, the other eight are Zai et al.'s |
| `06_table_5_vaccines.py` | `benchmark/` | Table 5, the 23 panel antigens and what they recover |
| `07_figure_5_transfer.py` | `transfer/` | Figure 5, the thirty cross-species evaluations |
| `08_figure_2_curves.py` | `individual/` | Figure 2, the per-fold ROC and PR curves |
| `09_figure_1_datasets.py` | `sequences/`, `folds/`, `taxonomy/` | Figure 1b–d: composition, lengths, source domains |
| `10_source_data.py` | `output/` | gathers the above into `Source_Data.xlsx`, one sheet per display item |
| `11_figure_1a_corpus.py` | `data/corpus/` | Figure 1a: the 126 primary studies and their technique groups, one row per study to `output/tables/Figure_1a_source.csv` |
| `12_ablation_pooled.py` | `data/integrated/` | multi-head vs pooled ablation: recomputes each host's ΔAUROC and its paired, class-stratified 95% CI (2,000 resamples) from the two OOF files |
| `13_transfer_predictions.py` | `data/embeddings/`, `data/models/` | regenerates the 36 cross-species transfer cells from the six final models and writes the per-protein predictions. Needs the weights, which are deposited separately (see README); everything else runs without them |
| `14_correlations.py` | `data/individual/` | the three correlations Results states: discrimination against dataset size, fold-to-fold dispersion, and group size against the LOPO gap |
| `15_figure_s1.py` | `data/corpus/`, `data/sequences/` | Supplementary Figure 1 a-d, and `Figure_S1_source.csv` |

Figure 1a, the assay techniques of the 126 primary studies, is not reproducible
here: the per-study assay is not in the deposited metadata.

`_data.py` holds the paths, the loaders, the `Table` class that prints a block of
values, and `out()`, which sends a figure to `output/figures/` and a table to
`output/tables/`.

Needs `pandas`, `matplotlib`, `scikit-learn`, and `tensorflow` for script 13.

---

## Not here

- The IEDB export. *Homo sapiens* and the nine auxiliary hosts derive from it;
  `pipeline/00` rebuilds them. The five veterinary datasets are in
  `data/sequences/`.
- The reference proteomes; `pipeline/03` downloads them.
- The `embeddings.npz` files; `training/00` produces them.
- Bit-identical retraining: `data/entorno.json` records
  `op_determinism: false`.
