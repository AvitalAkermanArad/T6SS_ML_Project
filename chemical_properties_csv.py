#!/usr/bin/env python3
###############################################################################
# chemical_properties.py
#
# Description:
#   Computes sequence-based physicochemical features for every protein in a
#   FASTA file. These features are used as input for the T6SS effector
#   classification model.
#
#   Features computed per protein:
#     - sequence length
#     - mean hydrophobicity (Kyte-Doolittle scale)
#     - mean charge (D/E = -1; R/H/K = +1)
#     - mean molecular weight per residue
#     - fraction of aromatic residues (F, W, Y)
#     - mean order score and fraction of disorder-promoting residues
#     - isoelectric point (Biopython ProteinAnalysis)
#     - presence of a glycine-zipper-like motif (G...G) in the first 50 residues
#
# Input:
#   fasta_file  : protein FASTA file. Headers are expected to contain the gene
#                 ID and genome ID separated by a space or underscore.
#   label       : string used as the output file prefix (e.g. "pos" / "neg").
#   --output_dir: (optional) directory for the output file.
#                 Default: current working directory.
#
# Output:
#   <output_dir>/<label>_set_chemical_properties.csv
#   One row per protein, one column per feature.
#
# Usage:
#   python chemical_properties.py <fasta_file> <label> [--output_dir DIR]
#
# Example:
#   python chemical_properties.py positive.faa pos --output_dir results/
#
# Requirements: Python 3, biopython, pandas, numpy
###############################################################################

import os
import re
from Bio import SeqIO
import pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import numpy as np
import argparse
from collections import Counter

# --- Command-line arguments --------------------------------------------------
parser = argparse.ArgumentParser(
    description="Compute physicochemical features for proteins in a FASTA file.")
parser.add_argument("file", help="Path to the input protein FASTA file")
parser.add_argument("word", help="Label used as output file prefix (e.g. pos / neg)")
parser.add_argument("--output_dir", default=".",
                    help="Directory for the output CSV (default: current directory)")
args = parser.parse_args()

fasta_file_path = args.file
pos_or_neg = args.word
output_dir = args.output_dir
os.makedirs(output_dir, exist_ok=True)


# =============================================================================
# Feature functions
# Each function takes a protein sequence and returns a value normalised by
# sequence length (i.e. a per-residue mean or a fraction).
# 'X' (unknown residue) is assigned 0; any other unrecognised character is
# reported and ignored in the sum (but still counted in the length).
# =============================================================================

def calc_hyd(fastaseq):
    """
    Mean hydrophobicity of the protein, using the Kyte-Doolittle scale.
    INPUT:  str  - amino acid sequence
    OUTPUT: float - sum of hydrophobicity values divided by sequence length
    """
    # Kyte-Doolittle hydropathy values
    hyddic = {'A': 1.80,
             'I': 4.50,
             'L': 3.80,
             'M': 1.90,
             'V': 4.20,
             'F': 2.80,
             'W': -0.90,
             'Y': -1.30,
             'N': -3.50,
             'C': 2.50,
             'Q': -3.50,
             'S': -0.80,
             'T': -0.70,
             'D': -3.50,
             'E': -3.50,
             'R': -4.50,
             'H': -3.20,
             'K': -3.90,
             'G': -0.40,
             'P': -1.60,
              "X":0}
    running_sum = 0
    unrecognized_characters = 0
    for i in fastaseq:
        if i in hyddic:
            running_sum = running_sum + hyddic[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)

def calc_charge(fastaseq):
    """
    Mean charge of the protein (D, E = -1; R, H, K = +1; all others = 0).
    INPUT:  str  - amino acid sequence
    OUTPUT: float - net charge divided by sequence length
    """
    ch_aa = {'A': 0,
             'I': 0,
             'L': 0,
             'M': 0,
             'V': 0,
             'F': 0,
             'W': 0,
             'Y': 0,
             'N': 0,
             'C': 0,
             'Q': 0,
             'S': 0,
             'T': 0,
             'D': -1,
             'E': -1,
             'R': 1,
             'H': 1,
             'K': 1,
             'G': 0,
             'P': 0,
             "X":0}

    running_sum = 0
    unrecognized_characters = 0
    for i in fastaseq:
      if i in ch_aa:
         running_sum = running_sum + ch_aa[i]
      else:
          unrecognized_characters = unrecognized_characters + 1
          print("unrecognized character!", i)
      # NOTE: this return is inside the loop (original indentation kept),
      # so only the first residue is evaluated. See accompanying notes.
      return running_sum/len(fastaseq)

def calc_mw(fastaseq):
    """
    Mean molecular weight per residue (free amino acid masses, Da).
    INPUT:  str  - amino acid sequence
    OUTPUT: float - summed molecular weight divided by sequence length
    """
    mol_w = {'A': 89.1,
           'I': 131.2,
           'L': 131.2,
           'M': 149.2,
           'V': 117.1,
           'F': 165.2,
           'W': 204.2,
           'Y': 181.2,
           'N': 132.1,
           'C': 121.2,
           'Q': 146.2,
           'S': 105.1,
           'T': 119.1,
           'D': 133.1,
           'E': 147.1,
           'R': 174.2,
           'H': 155.2,
           'K': 146.2,
           'G': 75.1,
           'P': 115.1,
           "X":0 }

    running_sum = 0
    unrecognized_characters = 0
    for i in fastaseq:
        if i in mol_w:
            running_sum = running_sum + mol_w[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)


def calc_aromaty(fastaseq):
    """
    Fraction of aromatic residues (F, W, Y).
    INPUT:  str  - amino acid sequence
    OUTPUT: float - number of aromatic residues divided by sequence length
    """
    arom_aa = {'A': 0,
             'I': 0,
             'L': 0,
             'M': 0,
             'V': 0,
             'F': 1,
             'W': 1,
             'Y': 1,
             'N': 0,
             'C': 0,
             'Q': 0,
             'S': 0,
             'T': 0,
             'D': 0,
             'E': 0,
             'R': 0,
             'H': 0,
             'K': 0,
             'G': 0,
             'P': 0,
             "X":0}

    running_sum = 0
    unrecognized_characters = 0
    for i in fastaseq:
        if i in arom_aa:
            running_sum = running_sum + arom_aa[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)

def calc_order(fastaseq):
    """
    Mean order/disorder score: disorder-promoting residues = +1,
    order-promoting residues = -1, ambiguous residues = 0.
    INPUT:  str  - amino acid sequence
    OUTPUT: float - summed score divided by sequence length
    """
    ch_aa = {'A': 1,
             'I': -1,
             'L': -1,
             'M': -1,
             'V': -1,
             'F': -1,
             'W': 0,
             'Y': -1,
             'N': 0,
             'C': -1,
             'Q': 1,
             'S': 1,
             'T': 0,
             'D': 0,
             'E': 1,
             'R': 1,
             'H': 0,
             'K': 1,
             'G': 1,
             'P': 1,
             "X":0}

    running_sum = 0
    unrecognized_characters = 0
    for i in fastaseq:
        if i in ch_aa:
            running_sum = running_sum + ch_aa[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)

def calc_disorder(fastaseq):
    """
    Fraction of disorder-promoting residues (A, Q, S, E, R, K, G, P).
    INPUT:  str  - amino acid sequence
    OUTPUT: float - number of disorder-promoting residues divided by length
    """
    ch_aa = {'A': 1,
             'I': 0,
             'L': 0,
             'M': 0,
             'V': 0,
             'F': 0,
             'W': 0,
             'Y': 0,
             'N': 0,
             'C': 0,
             'Q': 1,
             'S': 1,
             'T': 0,
             'D': 0,
             'E': 1,
             'R': 1,
             'H': 0,
             'K': 1,
             'G': 1,
             'P': 1,
             "X":0}

    running_sum = 0
    unrecognized_characters = 0
    for i in fastaseq:
        if i in ch_aa:
            running_sum = running_sum + ch_aa[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)


def pi_calc(fastaseq):
    """
    Isoelectric point (pI) of the protein, computed with Biopython.
    INPUT:  str  - amino acid sequence
    OUTPUT: float - isoelectric point
    """
    analysis = ProteinAnalysis(fastaseq)
    isoelectric_point = analysis.isoelectric_point()
    return isoelectric_point


# =============================================================================
# Main: build a feature table, one row per protein in the FASTA file
# =============================================================================
df = pd.DataFrame(columns=["gene_id","genome_id","sequence","sequence_length","mean_hydrophobicity","mean_charge","mean_mw","mean_aromaty","mean_order","mean_disorder","pi"])

records = SeqIO.parse(fasta_file_path, "fasta")
number = 1
for record in records:
    # Split the FASTA header on spaces/underscores to extract IDs.
    # If the header has more than two fields, the gene ID is built from the
    # first two fields; the second field is used as the genome ID.
    header = re.split(r'[ _]', record.description)
    if len(header) > 2:
        gene_id = header[0] + "_" + header[1]
    else:
        gene_id = header[0]
    number = number + 1
    print(number)  # progress counter

    # Compute all features and append them as a new row.
    df.loc[len(df)] = [gene_id,header[1],str(record.seq),len(str(record.seq)),calc_hyd(record.seq),calc_charge(record.seq),calc_mw(record.seq),calc_aromaty(record.seq),calc_order(record.seq),calc_disorder(record.seq),pi_calc(record.seq)]

# --- Glycine-zipper-like motif ------------------------------------------------
# Binary feature: 1 if a G-x-x-x-G motif occurs within the first 50 residues
# of the protein, otherwise 0.
df["g_zypper"] = df["sequence"].apply(lambda x: len(re.findall("G...G", x[:50])) > 0)
df["g_zypper"] = df["g_zypper"].astype(int)

# --- Save output --------------------------------------------------------------
output_path = os.path.join(output_dir, str(pos_or_neg) + "_set_chemical_properties.csv")
df.to_csv(output_path)
print("done!")
