# Computational workflows and script reference

This guide documents the workflows supporting the HERD manuscript, their inputs and outputs, and the distinction between reproducing reported analyses, repeating inference, rebuilding datasets and retraining models.

For installation and the recommended starting point, see [README.md](README.md).

## 1. Workflow overview

```text
External resources + curated literature
                  │
                  ▼
 pipeline/       Dataset construction and evaluation partitions
                  │
                  ▼
 training/       ESM-2 embeddings, model fitting and evaluation
                  │
                  ▼
 data/           Deposited datasets, predictions, weights and metadata
                  │
                  ▼
 scripts/        Statistical analyses, plots and source tables
                  │
                  ▼
 output/         Generated figures, CSV files and Source_Data.xlsx
```

Only the final analysis stage is required to reproduce the results from the deposited artefacts. Dataset reconstruction and model retraining have additional external dependencies and are not invoked by `reproduce.sh`.

## 2. Manuscript analyses (`scripts/`)

From the repository root, install the analysis dependencies and run:

```bash
python -m pip install -r requirements.txt
bash reproduce.sh
```

The shell runner executes scripts in this order:

```text
00 → 01 → 02 → 03 → 04 → 05 → 06 → 07 → 08 → 09
   → 11 → 12 → 13 → 14 → 15 → 10
```

The numbering is intentional: `10_source_data.py` runs last, after its input tables are generated. `13_transfer_predictions.py` requires TensorFlow and the deposited individual-model weights; no model retraining is performed.

The tables below list input paths relative to `data/` unless explicitly indicated. Generated CSV and compressed CSV files are placed in `output/tables/`, figures in `output/figures/`, and the Excel workbook in `output/`.

### 2.1 Main results

| Script | Main inputs | Generated outputs / analysis |
| --- | --- | --- |
| [`00_dataset_counts.py`](scripts/00_dataset_counts.py) | `folds/global_cv_folds.csv`, `deleak/deleaked_training_ids.csv`, `individual/all_hosts_summary.csv` | `dataset_counts.csv`, `deleak_by_host.csv`; counts before/after exclusions and global fold-cluster integrity diagnostics. Supports Table S3. |
| [`01_tables_1_2.py`](scripts/01_tables_1_2.py) | `individual/all_hosts_oof_predictions.csv.gz` | `table1_homology.csv`, `table2_lopo.csv`; individual-model metrics under nested homology-aware CV and LOPO. |
| [`02_table_3_benchmark.py`](scripts/02_table_3_benchmark.py) | Individual and integrated OOF predictions; `external/` | `table3_benchmark.csv`; veterinary benchmark using saved HERD, IApred and Vaxign-ML scores. |
| [`03_figures_3_4_lopo.py`](scripts/03_figures_3_4_lopo.py) | `individual/all_hosts_oof_predictions.csv.gz` | `lopo_by_pathogen.csv`, `fig3_lopo_by_pathogen.png`, `fig4_seen_vs_withheld.png`; comparisons over 125 source-pathogen groups. |
| [`04_figure_6_integrated.py`](scripts/04_figure_6_integrated.py) | `integrated/`, `individual/`, `benchmark/`, `external_methods_ibpa.csv`, generated `table3_benchmark.csv` | `figure6_integrated.csv`, `Figure_6.png`, `Figure_6.pdf`; integrated-model metrics and all six panels of Figure 6. Uses helper `_figure6.py`. Run script 02 first for the complete figure. |
| [`05_table_4_ibpa.py`](scripts/05_table_4_ibpa.py) | `benchmark/benchmark_iBPA_deleaked_predicciones.csv`, `benchmark/iBPA_individual_Homo_predicciones.csv`, `external_methods_ibpa.csv` | `table4_ibpa.csv`; recalculated HERD metrics and literature-reported comparator results on iBPA. |
| [`06_table_5_vaccines.py`](scripts/06_table_5_vaccines.py) | `benchmark/panel_vacunas_predicciones.csv` | `table5_vaccine_panel.csv`; scores and recovery of 23 vaccine antigens, overall and by host. |
| [`07_figure_5_transfer.py`](scripts/07_figure_5_transfer.py) | `transfer/crossspecies_predicciones.csv.gz`, `transfer/crossspecies_metrics.csv` | `figure5_transfer.csv`, `fig5_transfer.png`; recalculates the 36 host/model combinations from saved scores and summarises the 30 off-diagonal transfer evaluations. |
| [`08_figure_2_curves.py`](scripts/08_figure_2_curves.py) | `individual/all_hosts_oof_predictions.csv.gz` | `figure2_curves.csv`, `fig2_curves.png`; individual-model ROC/PR curves and fold-level and pooled performance summaries. |
| [`09_figure_1_datasets.py`](scripts/09_figure_1_datasets.py) | `sequences/`, `folds/global_cv_folds.csv`, `taxonomy/source_organism_domain.tsv` | `figure1_composition.csv`, `figure1_domains.csv`, `figure1_lengths.csv`, `fig1_datasets.png`; data supporting Figure 1b–d. |
| [`11_figure_1a_corpus.py`](scripts/11_figure_1a_corpus.py) | `corpus/` (workbooks and sequence TSV files) | `Figure_1a_source.csv`; study-level source table and printed assay-group counts for the 126 primary studies. The script does not draw the final panel. |

### 2.2 Additional analyses and workbook export

| Script | Main inputs | Generated outputs / analysis |
| --- | --- | --- |
| [`12_ablation_pooled.py`](scripts/12_ablation_pooled.py) | `integrated/oof_MULTIHEAD_todas_las_heads.csv.gz`, `integrated/oof_POOLED_alineado.csv`, `integrated/bootstrap_delta_multihead_vs_pooled.csv` | `ablation_pooled.csv`; paired, class-stratified bootstrap of host-specific ΔAUROC between multi-head and pooled models. Checks alignment by global index and numerical agreement with the deposited intervals. |
| [`13_transfer_predictions.py`](scripts/13_transfer_predictions.py) | `embeddings/`, `models/`, `deleak/deleaked_training_ids.csv`, individual OOF predictions | `crossspecies_predicciones.csv.gz`, `crossspecies_metrics.csv`; repeats off-diagonal inference and takes the diagonal from OOF scores. |
| [`14_correlations.py`](scripts/14_correlations.py) | `individual/all_hosts_oof_predictions.csv.gz` | `correlations.csv`; Spearman associations involving dataset size, discrimination, fold dispersion and the homology-aware–LOPO performance gap. |
| [`15_figure_s1.py`](scripts/15_figure_s1.py) | `corpus/`, `sequences/` | `Figure_S1_source.csv`, `Figure_S1.png`, `Figure_S1.pdf`; supplementary figure on study years, taxonomic breadth and class matching. |
| [`10_source_data.py`](scripts/10_source_data.py) | Selected CSV files produced by the analysis scripts | `output/Source_Data.xlsx`; indexed workbook with 16 data sheets and one index sheet. Run after generating the required CSV files. |

### 2.3 Shared modules

- [`_data.py`](scripts/_data.py): repository-relative paths, data loaders, host naming aliases, output routing and printed numerical summaries. Its `Table` and `done()` helpers report results; they do not automatically assert agreement with the manuscript.
- [`_figure6.py`](scripts/_figure6.py): plotting functions for the six panels of Figure 6, using OOF predictions, deposited performance summaries, external comparator results and the Table 3 output.

### 2.4 Running individual analyses

Scripts can be executed directly from the repository root:

```bash
# Individual-model metrics
python scripts/01_tables_1_2.py

# Full integrated-model figure (requires Table 3 output)
python scripts/02_table_3_benchmark.py
python scripts/04_figure_6_integrated.py

# Transfer matrix from the original saved predictions
python scripts/07_figure_5_transfer.py

# Repeat inference with the six individual models
python scripts/13_transfer_predictions.py

# Export the workbook once the necessary tables exist
python scripts/10_source_data.py
```

`python scripts/10_source_data.py --run` also runs the required analysis scripts when one or more workbook input tables are missing. This is not a forced refresh if all input tables already exist; use `reproduce.sh` for the full rerun. The workbook helper does not run the optional model-inference analysis (script 13) or the dataset-count diagnostic (script 00).

### 2.5 Interpretation and verification

- **Saved predictions versus new inference:** script 07 reconstructs Figure 5 from the deposited scores, whereas script 13 generates a separate set of scores in `output/tables/`. The latter does not overwrite the deposited data or automatically test all metrics against the reference matrix.
- **Cross-host filtering:** script 13 removes records listed in the external-benchmark exclusion file, and excludes shared protein identifiers for each off-diagonal source–target pair. This is an identifier-based filter, not an exhaustive cross-host homology search.
- **Ablation:** script 12 compares AUROC differences and both confidence-interval endpoints with the deposited reference values at a tolerance of `1e-9`. The bootstrap uses 2,000 paired, class-stratified draws and host-specific seeds derived from 42. A mismatch returns a non-zero exit status.
- **Dataset integrity:** script 00 reports the number of homology clusters spanning multiple global folds. This is a diagnostic output, not a hard assertion of cluster integrity.
- **External methods:** script 02 recalculates metrics from saved external predictions; methods that rejected sequences may have evaluated fewer proteins. Script 05 imports eight comparator rows from Zai et al. (2025) and recalculates the two HERD rows. These external methods are not retrained or executed by the reproduction runner.
- **Vaccine panel:** script 06 assesses recovery of known positives from the saved model scores. It does not evaluate protective efficacy or specificity on this panel.
- **Source Data coverage:** the workbook contains the source tables listed in script 10. Figure 2's worksheet contains performance summaries rather than every ROC/PR coordinate, and Figure 6's worksheet contains the integrated host-level metrics rather than the complete numerical inputs to every panel. The underlying per-protein predictions and other plot inputs remain available in `data/`.

## 3. Dataset construction (`pipeline/`)

These scripts document the construction of the deposited datasets. They are intended for independent reconstruction in an appropriately configured environment. They do not operate solely on the deposited FASTA files: the raw IEDB B-cell export and reference proteome resources must be obtained separately.

| Script | Role and main inputs | Main outputs |
| --- | --- | --- |
| [`00_mine_iedb_positives.R`](pipeline/00_mine_iedb_positives.R) | Mines positive protein-level records from the IEDB B-cell export (`bcell_full_v3.csv` by default). | `species/<host>/input/metadata.tsv`, `pos.fasta`, QC and summary tables. |
| [`01_integrate_bibliography.R`](pipeline/01_integrate_bibliography.R) | Adds the literature-derived sequences to the IEDB positives for a selected host; applies filtering and deduplication. Requires `--species-dir` and `--bib`. | Updated positive metadata and FASTA; backup of the preceding input. |
| [`02_collect_source_taxa.py`](pipeline/02_collect_source_taxa.py) | Extracts source taxa from positive metadata. | `negative_pool/source_taxa.tsv`. |
| [`03_download_proteomes.py`](pipeline/03_download_proteomes.py) | Resolves source taxa to reference proteomes and downloads sequences. | Cached proteome FASTA files and `proteome_plan.tsv`. |
| [`04_build_negative_pool.sh`](pipeline/04_build_negative_pool.sh) | Filters candidate negatives against positive sequences using DIAMOND. | `candidates.no_homology.fasta`. |
| [`05_match_negatives.py`](pipeline/05_match_negatives.py) | Selects putative negatives using sequence length and taxonomic matching. | `matched_negatives.fasta`, `matching.tsv`, curated sequence tables. |
| [`06_cluster_sequences.sh`](pipeline/06_cluster_sequences.sh) | Constructs within-host homology clusters. | `splits/clusters.tsv`. |
| [`06b_cluster_global_cv.py`](pipeline/06b_cluster_global_cv.py) | Constructs cross-host clusters and global CV partitions for integrated/pooled training. | Global homology-aware CV tables. |
| [`07_make_cv_splits.py`](pipeline/07_make_cv_splits.py) | Constructs within-host CV partitions and LOPO groups. | `splits/cv_homology.tsv`, `splits/cv_lopo.tsv`. |
| [`08_make_embedding_metadata.py`](pipeline/08_make_embedding_metadata.py) | Prepares the sequences and metadata needed by the embedding notebook. | `embeddings/esm2/all_sequences.fasta` and associated metadata. |
| [`09_check_bias.py`](pipeline/09_check_bias.py) | Diagnoses length/composition and split-related characteristics of the constructed datasets. | QC reports. |
| [`10_complete_source_domains.py`](pipeline/10_complete_source_domains.py) | Applies the curated source-domain assignments from `data/taxonomy/domain_assignments.tsv`. | Updated source-organism domain annotations. |

Negative matching prioritises the effective source taxon (`same_taxid`), followed by shared lineage (`same_lineage`) and then length-only matching when necessary. The deposited sequences and metadata are the reference for the analyses; these fallback rules should not be described as guaranteed exact-organism matching for every pair.

Within-host and global fold construction use separate clustering stages. Use the original partitions for reproduction. The default negative-pool alignment settings and the `linclust` clustering settings are specified in their respective scripts; they are distinct from the manuscript's 50%-identity/50%-coverage external-benchmark exclusion criterion.

### Pipeline runners

| File | Purpose |
| --- | --- |
| [`run_pipeline.sh`](pipeline/run_pipeline.sh) | Chains steps 02–09 for one host after the positive inputs from steps 00–01 have been prepared. |
| [`run_all_species.sh`](pipeline/run_all_species.sh) | Runs the per-host construction workflow across hosts. |
| [`rehacer_desde_7.sh`](pipeline/rehacer_desde_7.sh) | Reruns the later splitting and preparation stages. |

The global clustering and source-domain annotation stages are listed separately. Some scripts use the original HPC/SLURM setup. Review paths, input locations, software dependencies and resource settings before running them in another environment. The historical pipeline is not a single turnkey command for recreating the deposited data from scratch.

## 4. Model development (`training/`)

The notebooks provide the workflow for sequence embedding extraction, model development and evaluation. They were developed for GPU-assisted execution. The original environment is documented in `data/entorno.json`.

| Notebook | Inputs and purpose | Principal artefacts |
| --- | --- | --- |
| [`00_esm2_embeddings.ipynb`](training/00_esm2_embeddings.ipynb) | FASTA and metadata from pipeline step 08; extracts mean-pooled layer-33 representations from `esm2_t33_650M_UR50D`, truncating sequences at 1,022 residues. | Per-host embedding archives (`embeddings.npz` in the training workflow; core-host archives under `data/embeddings/` in this compendium). |
| [`01_individual_models.ipynb`](training/01_individual_models.ipynb) | Core-host embeddings, metadata and exclusion records; individual-model fitting, nested CV and LOPO. | Individual OOF predictions, metrics and final individual models. |
| [`02_integrated_model.ipynb`](training/02_integrated_model.ipynb) | Embeddings across the selected host groups, global CV partitions and exclusion records; integrated multi-head and pooled models and ablation analysis. | Integrated/pooled OOF scores, optimisation configurations, bootstrap results and final integrated model generated during training. |
| [`03_cross_species_transfer.ipynb`](training/03_cross_species_transfer.ipynb) | Core-host embeddings and individual models/evaluation data; cross-host evaluation. | Cross-host predictions and performance summaries. |

The integrated modelling workflow uses a shared trainable network operating on precomputed ESM-2 embeddings, with a separate output head for each host group. The pooled control uses a single output head. Both use the global cross-validation framework for the ablation comparison.

Rebuilding the embeddings for all host groups and re-running these notebooks requires additional computational resources and adaptation of the original notebook paths. The original run used an NVIDIA L4 GPU according to `data/entorno.json`. The individual-model weights and core-host embeddings support inference-level reproduction; the integrated-model results in the analysis stage are reproduced from saved predictions rather than rerunning the final integrated model.

## 5. Environment and reproducibility boundaries

| Workflow | Environment / dependencies |
| --- | --- |
| Manuscript analysis | Python, NumPy, pandas, SciPy, scikit-learn, Matplotlib, openpyxl; see `requirements.txt`. |
| Repeated transfer inference | Analysis environment plus TensorFlow/Keras and deposited core-host embeddings and models. |
| Dataset construction | R and the packages imported by the R scripts, Python (including `ete3`), DIAMOND, SeqKit, source data and network/HPC resources as required. |
| Embedding and training | Python, PyTorch/fair-esm, TensorFlow/Keras, Optuna and the original notebook dependencies; a GPU is recommended. |

`data/entorno.json` records the original training versions and seed. `requirements-training.txt` documents training packages, but Python must be installed separately, not through pip. The analysis requirements use minimum versions; they do not guarantee a bit-identical environment across machines.

The deposited artefacts are the reference for the reported results. Non-deterministic GPU operations and different clustering execution settings may produce differences on independent retraining or reconstruction. Bootstrap seeds are fixed, but numerical and rendering differences may occur with different software versions. The runner is designed to regenerate analysis outputs and to stop on script errors; it is not an exhaustive automated manuscript verification suite.

For questions about an analysis, please open an issue including the relevant script, environment information and error/output log.
