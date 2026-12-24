# Machine-learning identification of Type VI secretion system (T6SS) effectors

This repository contains the code used to identify T6SS effectors with a
machine-learning classifier: the scripts that extract the features of each
gene, and the model that is trained on them.

---

## Requirements

`requirements.txt` covers **the model only** (`t6ss_model.py`). The feature
extraction was run separately, on a compute cluster — see
[Feature extraction](#feature-extraction) below.

**Install the dependencies before running the model.**

```bash
python -m venv .venv

# Windows (PowerShell)
.venv\Scripts\Activate.ps1
# macOS / Linux
source .venv/bin/activate

python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

The file pins the exact package versions used for the published analysis,
including the version of XGBoost. Installing other versions may produce
slightly different numbers. Python 3.13 is recommended; this is the version
the analysis was run with.

---

## Repository contents

### Feature extraction

**These scripts were run on the compute cluster of the Hebrew University of
Jerusalem**, where a local copy of the IMG/M genome annotations is held. They
are bash and Python scripts that read those annotation files directly; they do
not use `requirements.txt`, and they cannot be run without access to the
annotation data (see [Input data](#input-data)).

| Script | Feature produced |
|---|---|
| `master_t6ss_features.sh` | master script: runs every step below and merges the results |
| `extract_pfam_ids.sh` | Pfam domain IDs and names per gene |
| `domain__presence.py` | binary domain features: toxic, eukaryotic-like, mobile element, abundant and structural domains |
| `signal_p_presence_feature.sh` | signal peptide presence |
| `extract_close_genes.sh` | Pfam domains of the two neighbouring genes |
| `extract_pfam_choords.sh` | start and end position of each domain along the protein |
| `COGs_extraction.sh` | COG annotation per gene |
| `dis_from_core_t6ss_new.sh` | genomic distance from the nearest T6SS core component |
| `chemical_properties_csv.py` | sequence-based physicochemical properties and the glycine-zipper feature |
| `merge_feature_files.py` | merges all of the above into one feature table |

The output of this stage is a single feature table, one row per gene.

### Model

| File | Purpose |
|---|---|
| `t6ss_model_f.py` | trains the classifier, evaluates it and classifies new genes |
| `model_requirements.txt` | the package versions this script needs |

The model takes the feature table as input and runs on an ordinary computer.

---

## Input data

### Genome annotations (feature extraction)

The feature-extraction scripts read genome annotation files from the
[IMG/M database](https://img.jgi.doe.gov/) (Integrated Microbial Genomes).
The expected layout is one directory per genome, named by its IMG genome ID:

```
<IMG_DATA_DIR>/
    2501234/
        2501234.gff
        2501234.cog.tab.txt
        2501234.pfam.tab.txt
        2501234.signalp.tab.txt
    2509876/
        ...
```

**These annotation files are not included in this repository.** They are
obtained from IMG/M, which requires a user account.

**The feature extraction was run on the compute cluster of the Hebrew
University of Jerusalem, on a local copy of this annotation data.** The scripts
take the path to that data as an argument, so they can be run on any machine
that holds a copy of it:

```bash
export IMG_DATA_DIR=/path/to/IMG
./run_feature_extraction.sh pos positive_effectors.faa
```

or by passing the directory to each script directly:

```bash
./extract_cog.sh genes.txt output.txt /path/to/IMG
```

### Reference files

The domain lists used by `domain_features.py` and `merge_feature_files.py` are
in `reference_files/`:

```
reference_files/
    fifty_most_abundant_non_toxic_pfams_with_enr.csv
    strucrural_domains_type6_validated_by_asaf.csv
    toxinome_toxic_pfams.txt
    eukaryotic_like_domains.csv
    transposon_PF_list
    plasmid_PF_list
    phage_PF_list
    cog-20.def.tsv
    toxinome_pfams.csv
```

Both scripts take `--ref_dir` if these files are kept elsewhere.

---

## Running the model

The model works on the feature table produced by the extraction pipeline. Once
that table exists, this stage runs on an ordinary computer: no cluster and no
access to the IMG annotation data are needed. This is the stage
`model_requirements.txt` is for.

```bash
python t6ss_model_f.py --data_dir . --output_dir results
```

Useful options:

| Option | Meaning |
|---|---|
| `--labelled FILE` | labelled feature table, with a `binary_label` column |
| `--predict FILE` | feature table of the genes to classify |
| `--existing_train FILE --existing_test FILE` | reuse an existing train/test split instead of making a new one |
| `--skip_predict` | train and evaluate only |
| `--help` | the full list |

### What the model does

1. Loads the labelled feature table and removes duplicate genes.
2. Holds out a stratified test set, which is used only for the final evaluation.
3. Estimates performance by stratified five-fold cross-validation.
4. Refits the classifier on the complete training set; this is the model that
   is saved and used for prediction.
5. Evaluates on the held-out test set: confusion matrix, ROC and
   precision-recall curves.
6. Classifies the unlabelled genes.

### Outputs

Written to `--output_dir`:

| File | Contents |
|---|---|
| `type6_classifier.pkl` | the trained model |
| `t6ss_pos_predictions_all.csv` | genes classified as effectors |
| `t6ss_pos_70proba_predictions_all.csv` | genes predicted with probability above 0.7 |
| `t6ss_all_genes_scores.csv` | every gene, with its prediction and probability |
| `t6ss_all_genes_predictions.csv` | the full table, including all features |
| `confusion_matrix_test.png` | confusion matrix on the held-out test set |
| `roc_and_pr_curves.png` | ROC and precision-recall curves |
| `predicted_probability_distribution.png` | distribution of the predicted probabilities |

---

## Order of execution

```
1. Extract the features     ./run_feature_extraction.sh <label> <fasta>
                            on the cluster, with the IMG annotation data
                            -> produces the feature table

2. Install the model's      python -m pip install -r requirements.txt
   dependencies             on whichever machine runs the model

3. Train and classify       python t6ss_model_f.py
```

---

## Notes on reproducibility

* All random seeds are fixed (`--random_state`, default 42), so the train/test
  split and the model are reproducible.
* Package versions are pinned in `requirements.txt`; XGBoost in particular can
  give slightly different trees across versions.
* The feature-extraction scripts depend on the IMG/M annotation release that
  was used; a later release may annotate some genes differently.

---

## Contact

Questions about the code can be sent to the corresponding author of the paper.
