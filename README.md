# HERD — manuscript research compendium

**HERD** (Host-aware Estimation of antigen immunogenicity and Ranking through Deep-learning) is a sequence-based framework for whole-protein immunogenicity prediction across host species. It combines a shared representation of protein sequences with host-specific prediction heads, allowing information to be shared across hosts while retaining host-associated predictive differences.

This repository contains the datasets, computational workflows and analysis code supporting the HERD manuscript. Its purpose is to make the scientific analyses auditable and reproducible; it is not the end-user prediction package.

**Want to predict immunogenicity in your own proteins or proteomes?** Visit [herd.irec.es](https://herd.irec.es) for the web platform, no-code workflows, installation instructions and documentation for integrating HERD into existing computational pipelines.

## Quick start: reproduce the manuscript analyses

Clone the repository and create an isolated Python environment. The commands below assume a Unix-like shell (Linux, macOS or WSL).

```bash
git clone https://github.com/isi1000/immunoHERD-manuscript.git
cd immunoHERD-manuscript
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash reproduce.sh
```

Use a Python version compatible with the listed dependencies, including TensorFlow. The original training environment is recorded in [`data/entorno.json`](data/entorno.json).

The reproduction workflow uses the deposited data, predictions and individual model weights; it does not retrain the neural networks, download reference proteomes or require a GPU. It executes the numbered analysis scripts, including the transfer-inference script, and builds the Source Data workbook last. The runtime depends on the machine, particularly for model inference and bootstrap resampling.

Outputs are written to:

| Location | Contents |
| --- | --- |
| `output/figures/` | Regenerated plots |
| `output/tables/` | Numerical results, source CSV files and regenerated transfer predictions |
| `output/Source_Data.xlsx` | Indexed workbook collecting the source tables selected by the export script |

Most analysis scripts print and export results for comparison with the manuscript. The multi-head versus pooled bootstrap additionally checks its estimates and confidence intervals against the deposited reference values. The workflow does not automatically compare every manuscript value against the original manuscript document.

See [SCRIPTS.md](SCRIPTS.md) for a script-by-script guide, including dependencies, inputs, outputs and the scope of each analysis.

## Repository structure

```text
immunoHERD-manuscript/
├── data/                     # Deposited datasets and experimental artefacts
│   ├── benchmark/            # iBPA and vaccine-antigen panel sequences and scores
│   ├── corpus/               # Literature-curated workbooks and sequence tables
│   ├── deleak/               # External-benchmark exclusion records
│   ├── embeddings/           # Precomputed ESM-2 embeddings for the six core hosts
│   ├── external/             # Veterinary predictions from external methods
│   ├── folds/                # Global cross-validation assignments and fold statistics
│   ├── individual/           # Individual-model predictions and summaries
│   ├── integrated/           # Multi-head and pooled predictions and summaries
│   ├── models/               # Six final individual Keras models
│   ├── sequences/            # FASTA files and sequence metadata by host
│   ├── taxonomy/             # Source-organism and domain assignments
│   ├── training_configs/     # Integrated-model optimisation records
│   └── transfer/             # Deposited cross-host predictions and metrics
├── pipeline/                 # Dataset construction and partitioning
├── training/                 # Embedding, training and transfer notebooks
├── scripts/                  # Manuscript analysis and figure-generation scripts
├── output/                   # Generated results and Source Data workbook
├── reproduce.sh              # Main reproduction entry point
├── requirements.txt          # Analysis dependencies (including transfer inference)
└── requirements-training.txt # Recorded training dependencies
```

## Datasets and evaluation partitions

The study covers 15 host groups, including six core hosts (*Homo sapiens*, *Bos taurus*, *Sus scrofa*, *Gallus gallus*, *Canis* sp. and *Equus caballus*) and nine additional groups included in the integrated model.

| Dataset | Before external-benchmark exclusions | After exclusions |
| --- | ---: | ---: |
| Six core hosts | 11,267 | 10,977 |
| All 15 host groups | 21,963 | 21,235 |

The datasets combine literature-derived and IEDB-derived positive records with proteome-derived putative negatives. Negative selection prioritises length and taxonomic matching; the construction code documents the fallback rules. These negatives are not equivalent to experimentally confirmed non-immunogens.

Records sharing sequence similarity with either the independent iBPA benchmark or the vaccine-antigen panel were excluded before fitting both individual and integrated models. The exclusion lists are provided in `data/deleak/`. The manuscript's external-benchmark exclusion criterion was at least 50% sequence identity over at least 50% coverage in either direction; this should not be confused with the settings used for negative selection or homology clustering.

Two cross-validation assignments are retained deliberately:

- **Individual models:** host-level partitions supplied in the corresponding `metadata.tsv` files.
- **Integrated and pooled models:** global homology-aware partitions in [`data/folds/global_cv_folds.csv`](data/folds/global_cv_folds.csv), used consistently for the multi-head versus pooled comparison.

The deposited partitions should be used when reproducing the manuscript results rather than generating new partitions. LOPO (leave-one-pathogen-out) groupings are also recorded in the host metadata and evaluation artefacts.

## Reproduction levels

### 1. Analyse the deposited predictions (no retraining)

The numbered scripts in `scripts/` recalculate metrics and statistical analyses, generate plots and export source tables. This is the recommended starting point for reviewing the manuscript.

For example, to reproduce the individual-model performance and cross-host transfer matrix directly from saved scores:

```bash
python scripts/01_tables_1_2.py
python scripts/07_figure_5_transfer.py
```

The multi-head versus pooled analysis can be run independently:

```bash
python scripts/12_ablation_pooled.py
```

The script uses aligned out-of-fold predictions, a paired class-stratified bootstrap (2,000 resamples) and fixed host-specific seeds.

### 2. Repeat cross-host model inference

```bash
python scripts/13_transfer_predictions.py
```

This step loads the six individual Keras models and the deposited ESM-2 embeddings. Off-diagonal cells are generated by applying a final model to a different host's evaluation set, excluding identifiers shared with the source-host dataset. Diagonal cells use the corresponding nested-CV out-of-fold predictions, not in-sample predictions from the final model.

The regenerated predictions and metrics are saved under `output/tables/`. The deposited reference files under `data/transfer/` are not overwritten. Figure 5 is generated independently from the deposited predictions; script 13 is an additional inference-level reproduction step and does not automatically replace those inputs.

### 3. Rebuild datasets and retrain models

The dataset construction scripts are in `pipeline/` and the model-development notebooks are in `training/`. These are supplied for methodological transparency and independent repetition of the modelling procedure, not as prerequisites for the quick start.

Dataset reconstruction requires the original IEDB B-cell export, reference proteomes, network access, R, Python, DIAMOND and SeqKit. Some scripts were designed for a SLURM/HPC environment and require adaptation of local paths or job settings. The original IEDB export and downloaded proteome collection are not bundled; the resulting curated sequence datasets are deposited instead.

The training notebooks cover ESM-2 embedding extraction, individual models, integrated and pooled models, and cross-host evaluation. A suitable GPU environment is recommended for embedding extraction and training. Precomputed embeddings are supplied for the six core hosts; reproducing the integrated training requires embeddings for the additional host groups as well.

The original software environment is recorded in [`data/entorno.json`](data/entorno.json) and [`requirements-training.txt`](requirements-training.txt). Install the Python interpreter separately (the recorded Python version is environment metadata, not a pip-installable dependency). The requirements files document the relevant packages; they are not a complete cross-platform environment lock.

## Scope and provenance of reproduced results

| Manuscript item | Analysis |
| --- | --- |
| Figure 1 | Literature-assay source table (1a); dataset composition, length and domain plots (1b–d) |
| Figure 2 | Individual-model ROC/PR plots and associated performance summaries |
| Figures 3–4 | Pathogen-group LOPO and homology-aware comparisons |
| Figure 5 | Cross-host transfer matrix and host-matched comparisons |
| Figure 6 | Integrated-model performance, ROC curves, external comparisons and iBPA ranking |
| Tables 1–5 | Individual-model evaluation, external comparisons and vaccine-antigen recovery |
| Supplementary Figure 1 | Temporal coverage, taxonomic breadth and matching quality |
| Supplementary Tables S1/S3 | Supporting corpus and dataset-count/exclusion analyses |
| Multi-head vs pooled ablation | Host-level AUROC differences and bootstrap intervals |
| Correlation analyses | Dataset size, fold dispersion and LOPO performance gaps |

Some figures are assembled using both recalculated quantities and deposited summary tables. The Figure 1a script exports study-level assay data, rather than drawing the final panel. The Source Data workbook collects selected numerical tables; additional plot inputs remain available in the deposited datasets and predictions.

The veterinary external-method comparisons use saved IApred and Vaxign-ML scores. The eight non-HERD method rows in the iBPA comparison are values from Zai et al. (2025), provided in `data/external_methods_ibpa.csv`, rather than new executions of those tools. Both HERD rows are calculated from the deposited per-protein predictions. The vaccine panel is a positive-control recovery analysis, not a new experimental efficacy assessment.

## Computational reproducibility

The repository preserves the original sequence datasets, evaluation partitions, predictions, available model weights and training configurations used in the manuscript analyses.

Statistical resampling uses fixed seeds. The bootstrap script explicitly compares the recalculated AUROC differences and interval endpoints with the deposited values using a numerical tolerance of `1e-9`. Other outputs may show minor numerical or plotting differences across package versions and platforms.

Independent model retraining need not produce bit-identical weights: the original training used non-deterministic GPU operations (`op_determinism: false`). Homology clustering can also depend on execution settings, which is why the original fold assignments are retained. The analysis workflow does not require either operation to be repeated.

The recorded training seed is 42, and the fold-assignment seed is 123. Dataset construction used DIAMOND v2.1.9 and UniProt reference proteomes (release 2026_03). Consult the corresponding scripts and the manuscript Methods for the distinct alignment, clustering and matching parameters used at each stage.

## Citation, licence and support

If you use the compendium or its results, please cite the associated HERD manuscript and the corresponding version of this repository. Repository citation metadata is provided in [`CITATION.cff`](CITATION.cff).

The repository code is distributed under the [MIT licence](LICENSE). Third-party data and resources remain subject to their respective source terms and should be attributed accordingly.

For reproducibility questions or issues with this repository, use the [GitHub issue tracker](https://github.com/isi1000/immunoHERD-manuscript/issues). For end-user prediction workflows and documentation, visit [herd.irec.es](https://herd.irec.es).
