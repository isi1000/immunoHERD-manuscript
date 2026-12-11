# immunoHERD-manuscript

Research compendium for **HERD**, a pan-species, host-aware deep learning
framework for protein immunogenicity prediction. Everything the article reports
is reproduced here from the deposited data.

The prediction tool for end users is a separate repository (`pip install
immunoHERD`). This one is frozen with the article.

## Quick start

```bash
pip install -r requirements.txt
bash reproduce.sh
```

That recomputes every figure, table and interval in the paper and checks each
one against what the manuscript says. It needs no GPU, and
takes about a minute. If anything stops agreeing with the article, the run stops
there and says which number.

The rest of this file follows the article from the data to the results, and says
for each stage **what you need to run and what you do not**.

---

## 1. The datasets

### 1.1 How they were built — `pipeline/`

Eleven steps, from mining IEDB to assigning the cross-validation folds.

| step | does |
|---|---|
| `00_mine_iedb_positives.R` | B-cell records from IEDB into per-host positives |
| `01_integrate_bibliography.R` | adds the literature-curated antigens; drops short, non-canonical, duplicate and IEDB-redundant sequences |
| `02_collect_source_taxa.py` | the source organism of every positive |
| `03_download_proteomes.py` | the reference proteome of each source organism |
| `04_build_negative_pool.sh` | removes proteins homologous to any positive |
| `05_match_negatives.py` | pairs each positive with a length- and taxon-matched negative |
| `06_cluster_sequences.sh`, `06b_cluster_global_cv.py` | homology clusters, per host and global |
| `07_make_cv_splits.py` | the folds, so no cluster spans two folds |
| `08_make_embedding_metadata.py` | the metadata the training reads |
| `09_check_bias.py` | the length and composition controls of Figure 1c |

**You do not need to run this.** It is a cluster job: it downloads proteomes,
needs R, DIAMOND 2.1.9 and SeqKit, and takes hours. Its output is deposited.

### 1.2 What came out — `data/sequences/`

Fifteen host datasets, 21,963 records, FASTA plus metadata: the six core hosts
of the article and nine auxiliary ones that only widened the trunk's repertoire.
`data/corpus/` holds the curated literature workbooks the five veterinary hosts
were built from, `data/folds/` the global fold assignment, `data/deleak/` which
protein was withheld from training, against which benchmark and at what
identity, and `data/taxonomy/` the source organism and domain of every record.

Two fold assignments coexist on purpose: the per-host one the individual models
used, inside each `metadata.tsv`, and the global one the integrated model needed,
in `data/folds/global_cv_folds.csv`.

### 1.3 Reproducing what the article says about them

| script | reproduces |
|---|---|
| `scripts/00_dataset_counts.py` | the dataset sizes, the de-leaking and Table S3 |
| `scripts/09_figure_1_datasets.py` | Figure 1b, 1c and 1d |
| `scripts/11_figure_1a_corpus.py` | Figure 1a and Table S1: the 126 primary studies and their techniques, one row per study |

---

## 2. The training

### 2.1 The notebooks — `training/`

| notebook | fits |
|---|---|
| `00_esm2_embeddings.ipynb` | ESM-2 `esm2_t33_650M_UR50D`, mean of layer 33, sequences truncated at 1,022 residues |
| `01_individual_models.ipynb` | the six host-specific models, homology-aware nested CV |
| `02_integrated_model.ipynb` | the pan-species multi-head model, the pooled ablation and the paired bootstrap |
| `03_cross_species_transfer.ipynb` | each host's model on the other five |

**You do not need to run these either.** They need a GPU, and training is not
deterministic (`op_determinism` off), so retraining will not reproduce the
weights bit for bit. `data/entorno.json` records the environment and the seed,
`requirements-training.txt` pins the versions, and `data/training_configs/` holds
the Optuna trials per fold and the final configuration.

### 2.2 What came out

`data/embeddings/` has the ESM-2 embeddings of the six core hosts, so the models
can be run without a GPU. `data/individual/`, `data/integrated/` and
`data/transfer/` hold the predictions — one score and one label per protein —
which is what every result below is recomputed from.

### 2.3 If you do want to run the models

`data/models/` holds the six final models, 19 MB each, refit on all of their
host's de-leaked data once the cross-validation was done.

`scripts/13_transfer_predictions.py` is the only script that uses them. It
rebuilds all 36 cells of the cross-species matrix and lands within 5 × 10⁻⁶ of
the deposited predictions. `reproduce.sh` leaves it out because it is slow, not
because anything is missing.

---

## 3. The results

Every metric is computed from the per-protein predictions, never read off a
summary. Each script prints what it works out and writes its figures to
`output/figures/` and its tables to `output/tables/`.

| script | reproduces |
|---|---|
| `01_tables_1_2.py` | Tables 1 and 2: the individual models and the per-pathogen LOPO |
| `02_table_3_benchmark.py` | Table 3: HERD against IApred and Vaxign-ML on the de-leaked sets |
| `03_figures_3_4_lopo.py` | Figures 3 and 4 |
| `04_figure_6_integrated.py` | Figure 6, all six panels, and the integrated model's metrics |
| `05_table_4_ibpa.py` | Table 4: the iBPA benchmark against nine other methods |
| `06_table_5_vaccines.py` | Table 5: the licensed-vaccine panel |
| `07_figure_5_transfer.py` | Figure 5: the 36 transfer cells |
| `08_figure_2_curves.py` | Figure 2: the ROC and PR curves |
| `12_ablation_pooled.py` | the multi-head versus pooled ΔAUROC and its interval |
| `13_transfer_predictions.py` | the 36 transfer cells, from the six models |
| `14_correlations.py` | three correlations over the hosts |
| `15_figure_s1.py` | Supplementary Figure 1: the corpus over time, its taxonomic breadth, and how close the negatives sit to the positives |
| `10_source_data.py` | gathers all of it into `Source_Data.xlsx` |

`data/taxonomy/domain_assignments.tsv` carries the source domain of the 1,242
records whose taxid the NCBI dump could not match, one row per organism, with
the grounds for each. `pipeline/10_complete_source_domains.py` applies it; to
change an assignment, edit the file and run that script again.

`data/external_methods_ibpa.csv` holds the precision, recall, F1 and MCC of the
eight other predictors on the iBPA set. Those are published values taken from
Zai et al. 2025, not something this repository can recompute; everything else in
Table 4 and in Figure 6e is worked out from the deposited predictions.

**[SCRIPTS.md](SCRIPTS.md)** lists every script with its inputs and outputs.

---

## Computational reproducibility

The repository provides the datasets, trained model weights, cross-validation partitions, predictions and analysis scripts underlying the reported results.

All reported metrics, figures and bootstrap confidence intervals can be reproduced from the deposited predictions using the documented software environment. Random seeds are fixed throughout the statistical analyses.

Independent model retraining may yield numerical differences owing to non-deterministic GPU operations. The original model weights and homology-aware fold assignments are therefore provided to preserve the exact experimental configuration used in the manuscript.

Dataset construction used DIAMOND v2.1.9 (50% sequence identity and 50% coverage thresholds) and UniProt reference proteomes release 2026_03. Random seeds were set to 42 for model training and 123 for fold assignment.

## Licence

MIT, see `LICENSE`. The sequences come from UniProt and IEDB and keep their own
terms.
