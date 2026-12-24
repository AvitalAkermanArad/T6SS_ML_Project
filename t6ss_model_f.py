#!/usr/bin/env python3
###############################################################################
# t6ss_model.py
#
# Trains and applies the XGBoost classifier that distinguishes T6SS effectors
# from non-effectors, using the feature table produced by the feature
# extraction pipeline (run_feature_extraction.sh).
#
# This is the command-line version of the Colab notebook: it takes no Colab
# or Google Drive dependency and reads every path from the command line.
#
# Steps:
#   1. Load the labelled feature table and apply the paper's feature names.
#   2. Hold out a test set (or reuse an existing split), never used for training.
#   3. Cross-validate the classifier to estimate its performance.
#   4. Refit on the complete training set and save that model.
#   5. Evaluate on the held-out test set: confusion matrix, ROC and PR curves.
#   6. Classify the unlabelled genes and write the predictions.
#
# Usage:
#   python t6ss_model.py --data_dir data/ --output_dir results/
#
#   # reuse the split that produced the published results
#   python t6ss_model.py --existing_train train_original.csv \
#                        --existing_test  TEST_DATA_original.csv
#
# Requirements: python 3, pandas, numpy, scikit-learn, xgboost, matplotlib,
#               seaborn
###############################################################################

import os
import pickle
import argparse

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")          # write figures to file; no display needed
import matplotlib.pyplot as plt
import seaborn as sns
import xgboost as xgb
from sklearn.model_selection import train_test_split, StratifiedKFold
from sklearn.metrics import (accuracy_score, precision_score, recall_score,
                             f1_score, confusion_matrix, roc_curve, auc,
                             precision_recall_curve, average_precision_score)

# =============================================================================
# Command-line arguments
# =============================================================================
parser = argparse.ArgumentParser(
    description="Train and apply the T6SS effector classifier",
    formatter_class=argparse.ArgumentDefaultsHelpFormatter)

parser.add_argument("--data_dir", default=".", help="Directory holding the input tables")
parser.add_argument("--output_dir", default=".", help="Directory for all generated files")

parser.add_argument("--labelled", default="updated_data_set_with_all_features_with_MIX_FIX_18_5_26_f.csv",
                    help="Labelled feature table, with a binary_label column")
parser.add_argument("--predict", default="all_data_to_predict_11_5_26.csv",
                    help="Unlabelled feature table to classify")

parser.add_argument("--existing_train", default=None,
                    help="Reuse this training table instead of making a new split")
parser.add_argument("--existing_test", default=None,
                    help="Reuse this test table instead of making a new split")

parser.add_argument("--test_size", type=float, default=0.05,
                    help="Fraction held out when a new split is made")
parser.add_argument("--random_state", type=int, default=42, help="Random seed")
parser.add_argument("--n_splits", type=int, default=5, help="Cross-validation folds")
parser.add_argument("--proba_cutoff", type=float, default=0.7,
                    help="High-confidence probability threshold")

parser.add_argument("--skip_predict", action="store_true",
                    help="Train and evaluate only; do not classify the unlabelled table")

args = parser.parse_args()

os.makedirs(args.output_dir, exist_ok=True)
inp = lambda f: os.path.join(args.data_dir, f)
out = lambda f: os.path.join(args.output_dir, f)

# Output file names
TEST_FILE     = "TEST_DATA_NOT_TO_TOUCH_18_5_26.csv"
TRAIN_FILE    = "train_and_test_data_set_for_type6_final_version_18_5_26.csv"
MODEL_FILE    = "type6_classifier.pkl"
PRED_FILE     = "t6ss_pos_predictions_all.csv"
PRED_FILE_70  = "t6ss_pos_70proba_predictions_all.csv"
ALL_PRED_FILE = "t6ss_all_genes_predictions.csv"
SCORES_FILE   = "t6ss_all_genes_scores.csv"

print("reading from :", os.path.abspath(args.data_dir))
print("writing to   :", os.path.abspath(args.output_dir))


# =============================================================================
# Helper functions
# =============================================================================

def prepare_features(df, lst):
    """Return the feature matrix and the label vector.

    Parameters
    ----------
    df  : dataframe of data
    lst : list of names of features

    Returns
    -------
    2D numpy array of features, 1D array of binary labels
    """
    print("effectors in table:", len(df[df["binary_label"] == 1]))
    df = df.drop_duplicates(lst)
    return np.array(df[lst]), np.array(df["binary_label"])


def saveModel(model, file_name):
    """Write a fitted model to disk as a pickle."""
    with open(file_name, "wb") as f:
        pickle.dump(model, f)


# =============================================================================
# Feature names
# The pipeline writes short column names; these are the names used in the paper
# and in the figures.
# =============================================================================
name_mapping = {
    'popular_non_toxic_domain_presence': 'Presence of Most Common Domains Found Across T6SS+ Genomes',
    'mean_hydrophobicity': 'Mean Hydrophobicity',
    'signal_p': 'Signal Peptide Presence',
    'toxic_domains': 'Toxic Domains Presence',
    'mobily_elements': 'Mobile Elements Presence',
    'mean_mw': 'Mean Molecular Weight',
    'mean_aromaty': 'Mean Aromaticity',
    'eld': 'Eukaryotic Domain Presence',
    'g_zypper': 'Glycine Zipper Presence',
    'num_immunity_domains_next_to_gene': 'Presence of Immunity Domain Next to Gene',
    'struct_pfam_contain': 'Core T6SS Domain Presence',
    'potentially_evolved': 'Potentially Evolved Protein',
    'dist_cog_pfam': 'Genomic Distance from Nearest Structural T6SS Domain',
    'sequence_length': 'Sequance Length',
    'mean_order': 'Mean Order',
    'mean_disorder': 'Mean Disorder',
    'mean_charge': 'Mean Charge',
    "A": 'COG Category A: RNA Processing and Modification',
    "D": 'COG Category D: Cell Cycle Control, Cell Division, Chromosome Partitioning',
    "C": "COG Category C:Energy Production and Conversion",
    "E": 'COG Category E: Amino Acid Transport and Metabolism',
    "F": 'COG Category F:Nucleotide Transport and Metabolism',
    "G": "COG Category G:Carbohydrate transport and metabolism",
    "H": "COG Category H:Coenzyme Transport and Metabolism",
    "I": "COG Category I:Lipid Transport and Metabolism",
    "J": "COG Category J: Translation, Ribosomal Structure and Biogenesis",
    "K": "COG Category K: Transcription",
    "L": 'COG Category L:Replication, Recombination and Repair',
    "M": "COG Category M:Cell wall/Membrane/Envelope Biogenesis",
    "N": "COG Category N: Cell Motility",
    "O": 'COG Category O: Posttranslational Modification, Protein Turnover, Chaperone ',
    "P": 'COG Category P: Inorganic Ion Transport and Metabolism',
    "Q": 'COG Category Q: Secondary Metabolites Biosynthesis, Transport and Catabolism',
    "R": 'COG Category R: General Function Prediction Only',
    "S": 'COG Category S: Function unknown',
    "T": 'COG Category T: Signal transduction mechanisms',
    "V": 'COG Category V: Defense mechanisms',
    "W": 'COG Category W: Extracellular structures',
    "X": 'COG Category X:Mobilome: prophages, transposons',
    "Z": 'COG Category Z:Cytoskeleton',
    "is_MIX": "Presence of MIX domain",
    "is_FIX": "Presence of FIX domain"}

COG_FEATURES = [
    'COG Category A: RNA Processing and Modification',
    'COG Category C:Energy Production and Conversion',
    'COG Category D: Cell Cycle Control, Cell Division, Chromosome Partitioning',
    'COG Category E: Amino Acid Transport and Metabolism',
    'COG Category F:Nucleotide Transport and Metabolism',
    'COG Category G:Carbohydrate transport and metabolism',
    'COG Category H:Coenzyme Transport and Metabolism',
    'COG Category I:Lipid Transport and Metabolism',
    'COG Category J: Translation, Ribosomal Structure and Biogenesis',
    'COG Category K: Transcription',
    'COG Category L:Replication, Recombination and Repair',
    'COG Category M:Cell wall/Membrane/Envelope Biogenesis',
    'COG Category N: Cell Motility',
    'COG Category O: Posttranslational Modification, Protein Turnover, Chaperone ',
    'COG Category P: Inorganic Ion Transport and Metabolism',
    'COG Category Q: Secondary Metabolites Biosynthesis, Transport and Catabolism',
    'COG Category R: General Function Prediction Only',
    'COG Category S: Function unknown',
    'COG Category T: Signal transduction mechanisms',
    'COG Category V: Defense mechanisms',
    'COG Category W: Extracellular structures',
    'COG Category X:Mobilome: prophages, transposons',
    'COG Category Z:Cytoskeleton']

# The model's features, IN THE ORDER THE MODEL EXPECTS. The model is trained on
# a plain numeric matrix, which carries no column names, so the same order must
# be used for training and for prediction. One list is used everywhere.
FEATURES = [
    'Sequance Length',
    'Potentially Evolved Protein',
    'Eukaryotic Domain Presence',
    'Toxic Domains Presence',
    'Core T6SS Domain Presence',
    'Presence of Immunity Domain Next to Gene',
    'Genomic Distance from Nearest Structural T6SS Domain',
    'Glycine Zipper Presence',
    'Presence of Most Common Domains Found Across T6SS+ Genomes',
    'Mean Hydrophobicity',
    'Mean Charge',
    'Mean Order',
    'Mean Molecular Weight',
    'Signal Peptide Presence',
    'Mean Aromaticity',
    'Mean Disorder',
    'Mobile Elements Presence'] + COG_FEATURES + [
    "Presence of MIX domain",
    "Presence of FIX domain"]

# Tables written by an earlier version of the pipeline use three different
# spellings for the same features.
OLD_TO_NEW = {
    'Structural T6SS Domain Presence': 'Core T6SS Domain Presence',
    'G Zipper Presence':               'Glycine Zipper Presence',
    'Sequence Length':                 'Sequance Length',
}


def standardize(df):
    """Apply the paper's feature names, accepting the older spellings too."""
    return df.rename(columns=name_mapping).rename(columns=OLD_TO_NEW)


def check_features(df, label):
    """Stop with a clear message if a table is missing any model feature."""
    missing = [c for c in FEATURES if c not in df.columns]
    if missing:
        raise SystemExit(f"{label}: {len(missing)} feature column(s) missing:\n  "
                         + "\n  ".join(missing)
                         + "\n\navailable columns:\n  " + "\n  ".join(df.columns))
    print(f"{label}: all {len(FEATURES)} features present")


print("number of model features:", len(FEATURES))


# =============================================================================
# 1. Training and test sets
# =============================================================================
if args.existing_train and args.existing_test:
    # Reuse the split that produced the published results. Nothing is written,
    # so the original files cannot be overwritten.
    features_df = standardize(pd.read_csv(inp(args.existing_train)))
    test_data   = standardize(pd.read_csv(inp(args.existing_test)))
    check_features(features_df, args.existing_train)
    check_features(test_data,   args.existing_test)
    print(f"\nreusing the existing split: {len(features_df)} training genes, "
          f"{len(test_data)} held-out genes")

elif args.existing_train or args.existing_test:
    raise SystemExit("--existing_train and --existing_test must be given together")

else:
    data_set = standardize(pd.read_csv(inp(args.labelled)))
    print("\nrows          :", len(data_set))
    print("effectors     :", len(data_set[data_set["binary_label"] == 1]))
    print("non-effectors :", len(data_set[data_set["binary_label"] == 0]))
    check_features(data_set, args.labelled)

    # Remove genes identical across every model feature, so that the same
    # protein cannot land on both sides of the split
    data_set = data_set.drop_duplicates(FEATURES)
    print("rows after removing duplicates:", len(data_set))

    # Stratified split: the effector ratio is preserved in both parts
    X_train1, X_test1, _, _ = train_test_split(
        data_set, data_set["binary_label"],
        random_state=args.random_state, test_size=args.test_size,
        stratify=data_set["binary_label"])

    X_test1.to_csv(out(TEST_FILE), index=False)
    X_train1.to_csv(out(TRAIN_FILE), index=False)
    features_df = pd.read_csv(out(TRAIN_FILE))
    test_data   = X_test1
    print(f"new split written to {args.output_dir}")

x, y = prepare_features(features_df, FEATURES)
print(f"training matrix: {x.shape[0]} genes, {x.shape[1]} features")


# =============================================================================
# 2. Cross-validation: performance estimate only
#
# Hyperparameters are defined once, so the cross-validated estimate and the
# final model are guaranteed to use identical settings. A fresh model is fitted
# in every fold and discarded; none of them is kept or used for prediction.
# =============================================================================
XGB_PARAMS = dict(
    seed=args.random_state,
    n_estimators=100,
    objective='binary:logistic',
    gamma=0.1,
    learning_rate=0.14,
    max_depth=5,
    min_child_weight=7,
    reg_lambda=4.29,
    reg_alpha=1.7,
    scale_pos_weight=1,
    subsample=0.75,
    colsample_bytree=0.518,
    eval_metric='aucpr',
)

stratified_kfold = StratifiedKFold(n_splits=args.n_splits, shuffle=True,
                                   random_state=args.random_state)

precision_scores, recall_scores, accuracy_scores, f1_scores = [], [], [], []
oof_proba = np.zeros(len(y))     # out-of-fold scores, for the curves below

print()
for fold, (train_idx, val_idx) in enumerate(stratified_kfold.split(x, y)):
    X_train_fold, X_val_fold = x[train_idx], x[val_idx]
    y_train_fold, y_val_fold = y[train_idx], y[val_idx]

    fold_model = xgb.XGBClassifier(**XGB_PARAMS)
    fold_model.fit(X_train_fold, y_train_fold)

    y_pred       = fold_model.predict(X_val_fold)
    y_pred_train = fold_model.predict(X_train_fold)
    oof_proba[val_idx] = fold_model.predict_proba(X_val_fold)[:, 1]

    # A large gap between the two is the sign of overfitting
    print(f"Fold {fold + 1}: Train F1 = {f1_score(y_train_fold, y_pred_train):.3f}, "
          f"Val F1 = {f1_score(y_val_fold, y_pred):.3f}")

    precision_scores.append(precision_score(y_val_fold, y_pred))
    recall_scores.append(recall_score(y_val_fold, y_pred))
    accuracy_scores.append(accuracy_score(y_val_fold, y_pred))
    f1_scores.append(f1_score(y_val_fold, y_pred))

print("\nCross-validated performance (mean over folds, +/- SD)")
print(f"  Precision : {np.mean(precision_scores):.3f} +/- {np.std(precision_scores):.3f}")
print(f"  Recall    : {np.mean(recall_scores):.3f} +/- {np.std(recall_scores):.3f}")
print(f"  Accuracy  : {np.mean(accuracy_scores):.3f} +/- {np.std(accuracy_scores):.3f}")
print(f"  F1 Score  : {np.mean(f1_scores):.3f} +/- {np.std(f1_scores):.3f}")
print(f"  ROC AUC (out-of-fold)          : {auc(*roc_curve(y, oof_proba)[:2]):.3f}")
print(f"  Average precision (out-of-fold): {average_precision_score(y, oof_proba):.3f}")


# =============================================================================
# 3. Final model: refit on the ENTIRE training set
#
# The cross-validation above estimated how well this configuration performs;
# the model saved here is trained on all available training data.
# =============================================================================
clf_xgb = xgb.XGBClassifier(**XGB_PARAMS)
clf_xgb.fit(x, y)

saveModel(clf_xgb, out(MODEL_FILE))
print(f"\nfinal model trained on all {x.shape[0]} training genes -> {out(MODEL_FILE)}")


# =============================================================================
# 4. Evaluate on the held-out test set
#
# These genes played no part in training or in the choice of hyperparameters.
#   Precision - of the genes called effectors, how many really are.
#   Recall    - of the real effectors, how many were found.
# =============================================================================
check_features(test_data, "test set")

X_test_final = np.array(test_data[FEATURES])
y_true  = test_data["binary_label"].values
y_pred  = clf_xgb.predict(X_test_final)
y_proba = clf_xgb.predict_proba(X_test_final)[:, 1]

print(f"\nheld-out test set: {len(y_true)} genes, {int(y_true.sum())} effectors")
print(f"  precision : {precision_score(y_true, y_pred):.3f}")
print(f"  recall    : {recall_score(y_true, y_pred):.3f}")
print(f"  F1        : {f1_score(y_true, y_pred):.3f}")

# --- Confusion matrix --------------------------------------------------------
cm = confusion_matrix(y_true, y_pred)
labels = ["not effector", "effector"]

fig, ax = plt.subplots(figsize=(6.5, 5.5))
sns.heatmap(cm, annot=True, fmt="d", cmap="Greens", cbar=True,
            linewidths=1, linecolor="black", annot_kws={"size": 15},
            xticklabels=labels, yticklabels=labels, ax=ax)
ax.set_title("Confusion matrix - held-out test set", fontsize=15)
ax.set_xlabel("Predicted label", fontsize=12)
ax.set_ylabel("True label", fontsize=12)
plt.setp(ax.get_yticklabels(), rotation=0)
plt.tight_layout()
plt.savefig(out("confusion_matrix_test.png"), dpi=300)
plt.close(fig)

tn, fp, fn, tp = cm.ravel()
print(f"  true positives {tp} | false positives {fp} | "
      f"false negatives {fn} | true negatives {tn}")

# --- ROC curve and precision-recall curve ------------------------------------
# The precision-recall curve matters here: the classes are imbalanced, and ROC
# AUC flatters a classifier when the negatives greatly outnumber the positives.
fpr, tpr, _ = roc_curve(y_true, y_proba)
roc_auc = auc(fpr, tpr)

prec, rec, _ = precision_recall_curve(y_true, y_proba)
ap = average_precision_score(y_true, y_proba)
baseline = y_true.mean()          # precision of a random classifier

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

axes[0].plot(fpr, tpr, color="#1f6f3f", lw=2, label=f"AUC = {roc_auc:.3f}")
axes[0].plot([0, 1], [0, 1], color="grey", lw=1, linestyle="--", label="random")
axes[0].set_xlabel("False positive rate")
axes[0].set_ylabel("True positive rate")
axes[0].set_title("ROC curve")
axes[0].legend(loc="lower right")

axes[1].plot(rec, prec, color="#1f6f3f", lw=2, label=f"AP = {ap:.3f}")
axes[1].axhline(baseline, color="grey", lw=1, linestyle="--",
                label=f"random = {baseline:.3f}")
axes[1].set_xlabel("Recall")
axes[1].set_ylabel("Precision")
axes[1].set_title("Precision-recall curve")
axes[1].legend(loc="upper right")

for a in axes:
    a.set_xlim(-0.02, 1.02)
    a.set_ylim(-0.02, 1.02)

plt.tight_layout()
plt.savefig(out("roc_and_pr_curves.png"), dpi=300)
plt.close(fig)

print(f"  ROC AUC           : {roc_auc:.3f}")
print(f"  Average precision : {ap:.3f}   (random baseline {baseline:.3f})")
print(f"  figures written to {args.output_dir}")


# =============================================================================
# 5. Classify the unlabelled genes
# =============================================================================
if args.skip_predict:
    print("\ndone (prediction skipped)")
    raise SystemExit(0)

complet_data = standardize(pd.read_csv(inp(args.predict)))
print(f"\n{len(complet_data)} genes read from {inp(args.predict)}")
check_features(complet_data, args.predict)

classification_data = np.array(complet_data[FEATURES])
complet_data["xg_predictions"] = clf_xgb.predict(classification_data)
complet_data["xg_probas"]      = clf_xgb.predict_proba(classification_data)[:, 1]

pred_pos    = complet_data[complet_data["xg_predictions"] == 1]
pred_pos_70 = complet_data[complet_data["xg_probas"] > args.proba_cutoff]

print(f"  predicted effectors            : {len(pred_pos)}")
print(f"  with probability > {args.proba_cutoff}        : {len(pred_pos_70)}")

pred_pos.to_csv(out(PRED_FILE), index=False)
pred_pos_70.to_csv(out(PRED_FILE_70), index=False)

# Every gene, not only those called effectors: the full table, and a slim one
# with identifiers and scores only, which is what model comparisons need.
complet_data.to_csv(out(ALL_PRED_FILE), index=False)
id_cols = [c for c in ("genome_id", "gene_id") if c in complet_data.columns]
complet_data[id_cols + ["xg_predictions", "xg_probas"]].to_csv(out(SCORES_FILE), index=False)

for f in (PRED_FILE, PRED_FILE_70, ALL_PRED_FILE, SCORES_FILE):
    print("  written:", out(f))

# --- Distribution of the predicted probabilities -----------------------------
fig = plt.figure(figsize=(8, 4))
plt.hist(complet_data["xg_probas"], bins=50, color="#4C72B0", edgecolor="white")
plt.axvline(args.proba_cutoff, color="crimson", linestyle="--",
            label=f"cutoff = {args.proba_cutoff}")
plt.xlabel("predicted probability of being an effector")
plt.ylabel("number of genes")
plt.yscale("log")
plt.legend()
plt.tight_layout()
plt.savefig(out("predicted_probability_distribution.png"), dpi=300)
plt.close(fig)


print("\ndone")
