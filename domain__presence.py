#!/usr/bin/env python3
###############################################################################
# domain__presence.py
#
# Description:
#   Computes binary Pfam-domain-based features for each gene, used as input
#   for the T6SS effector classification model. For every gene, the script
#   checks whether its Pfam domains include:
#     - one of the 50 most abundant non-toxic Pfams   (popular_non_toxic_domain_presence)
#     - a T6SS structural (core) domain               (struct_pfam_contain)
#     - a eukaryotic-like domain (ELD)                (eld)
#     - a known toxic domain (from the Toxinome)      (toxic_domains)
#     - a mobile-element domain (transposon, plasmid
#       or phage)                                     (mobile_elemnts)
#   Each feature is 1 if present and 0 otherwise.
#
# Input:
#   name_output_file : output CSV file name/path.
#   input_file       : path to a space-delimited file with no header, columns:
#                          <genome_id> <gene_id> <pfam_ids> <pfam_names>
#   --ref_dir        : (optional) directory containing the reference domain
#                      lists (see below). Default: "reference_files" next to
#                      this script.
#
# Reference files expected in --ref_dir:
#   fifty_most_abundant_non_toxic_pfams_with_enr.csv  (column "pfam")
#   strucrural_domains_type6_validated_by_asaf.csv    (column "pfam_id")
#   toxinome_toxic_pfams.txt                          (one Pfam per line)
#   eukaryotic_like_domains.csv                       (one Pfam per line)
#   transposon_PF_list                                (one Pfam per line)
#   plasmid_PF_list                                   (one Pfam per line)
#   phage_PF_list                                     (one Pfam per line)
#
# Output:
#   CSV with the input columns plus the five binary feature columns.
#
# Usage:
#   python domain__presence.py <output_file> <input_file> [--ref_dir DIR]
#
# Example:
#   python domain__presence.py pos_domains.csv pos_pfam.txt --ref_dir reference_files/
###############################################################################

import os
import pandas as pd
import argparse

# --- Command-line arguments --------------------------------------------------
parser = argparse.ArgumentParser(description="Compute Pfam-domain-based features per gene")
parser.add_argument("name_output_file", type=str, help="Output file name")
parser.add_argument("input_file", type=str, help="Path to the input file")
parser.add_argument("--ref_dir", type=str,
                    default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "reference_files"),
                    help="Directory containing the reference Pfam lists "
                         "(default: reference_files/ next to this script)")
args = parser.parse_args()
output_file = args.name_output_file
input_file = args.input_file
ref_dir = args.ref_dir


def ref(name):
    """Return the full path of a reference file inside ref_dir."""
    return os.path.join(ref_dir, name)


# =============================================================================
# Load reference domain lists
# =============================================================================

# 50 most abundant non-toxic Pfams (lower-cased for matching)
abundant_df = pd.read_csv(ref('fifty_most_abundant_non_toxic_pfams_with_enr.csv'))
pntd = abundant_df["pfam"].tolist()
pntd = [z.lower() for z in pntd]

# T6SS structural (core) domains
strucrural_domains_df = pd.read_csv(ref('strucrural_domains_type6_validated_by_asaf.csv'), encoding='latin1')
cores = strucrural_domains_df["pfam_id"].tolist()

# Toxic domains from the Toxinome
with open(ref('toxinome_toxic_pfams.txt'), 'r') as toxic_list:
    toxic_PF_list = [line.strip() for line in toxic_list]

# Eukaryotic-like domains (ELDs)
with open(ref('eukaryotic_like_domains.csv'), 'r') as eld_list:
    eld_PF_list = [line.strip() for line in eld_list]

# Mobile-element domains: transposon, plasmid and phage lists combined
with open(ref('transposon_PF_list'), 'r') as transposon_list:
    transposon_PF_list = [line.strip() for line in transposon_list]

with open(ref('plasmid_PF_list'), 'r') as plasmid_list:
    plasmid_PF_list = [line.strip() for line in plasmid_list]

with open(ref('phage_PF_list'), 'r') as phage_list:
    phage_PF_list = [line.strip() for line in phage_list]

combined_list = transposon_PF_list + plasmid_PF_list + phage_PF_list

# =============================================================================
# Read input: one row per gene, with its Pfam IDs
# =============================================================================
df = pd.read_csv(input_file, sep=" ",
                 header=None,
                 names=["genome_id", "gene_id", "pfam_ids", "pfam_names"])

# =============================================================================
# Feature computation (1 = domain category present in the gene, 0 = absent)
# =============================================================================

# --- 50 most abundant non-toxic Pfams (Pfam IDs split on ',') ---------------
df["popular_non_toxic_domain_presence"] = df["pfam_ids"].apply(lambda x: True if any(pfam in pntd for pfam in str(x).split(',')) else False)
df["popular_non_toxic_domain_presence"] = df["popular_non_toxic_domain_presence"].astype(int)

# --- T6SS structural domains -------------------------------------------------
print(cores)
def check_struct_contain(lst):
    """Return True if any Pfam ID in the comma-separated string is a T6SS
    structural domain."""
    if pd.isna(lst):  # genes without Pfam annotation
        return False
    items = lst.split(',')
    for x in items:
        if x.strip().lower() in cores:
            return True
    return False

df['struct_pfam_contain'] = df['pfam_ids'].apply(check_struct_contain)
df["struct_pfam_contain"] = df["struct_pfam_contain"].astype(int)

# --- Eukaryotic-like domains (Pfam IDs split on '_') ------------------------
df["eld"] = df["pfam_ids"].apply(lambda x: 1 if any(pfam in eld_PF_list for pfam in str(x).split('_')) else 0)
df["eld"] = df["eld"].astype(int)

# --- Toxic domains (Pfam IDs split on '_') ----------------------------------
df["toxic_domains"] = df["pfam_ids"].apply(lambda x: 1 if any(pfam in toxic_PF_list for pfam in str(x).split('_')) else 0)
df["toxic_domains"] = df["toxic_domains"].astype(int)

# --- Mobile-element domains (Pfam IDs split on '_') -------------------------
df["mobile_elemnts"] = df["pfam_ids"].apply(lambda x: 1 if any(pfam in combined_list for pfam in str(x).split('_')) else 0)
df["mobile_elemnts"] = df["mobile_elemnts"].astype(int)
print(df["mobile_elemnts"].value_counts())

# --- Save output --------------------------------------------------------------
df.to_csv(output_file, index=False)
