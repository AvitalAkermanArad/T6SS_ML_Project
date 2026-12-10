#!/bin/bash
###############################################################################
# pfam_ids_and_names.sh
#
# Description:
#   For each gene in an input list, retrieves the IDs and the names of all Pfam
#   domains annotated on the protein. The output is the per-gene domain
#   annotation table used downstream (e.g. by domain_features.py) to derive the
#   domain-based features of the T6SS effector classification model.
#
# Input:
#   input_txt     : text file, each line "<gene_id> <genome_id>".
#                   Non-numeric characters are removed from both IDs.
#   output_file   : output file. Lines are APPENDED in the format:
#                       <genome_id> <gene_id> <pfam_ids> <pfam_names>
#                   pfam_ids and pfam_names are underscore-separated lists,
#                   one entry per annotated domain, in file order
#                   (empty if the gene has no Pfam annotation).
#   img_data_dir  : (optional) root directory of the IMG data, containing one
#                   subdirectory per genome (named by IMG genome ID), each with
#                   a *pfam* annotation file.
#                   Can alternatively be set via the IMG_DATA_DIR environment
#                   variable.
#
# Usage:
#   ./pfam_ids_and_names.sh <input_txt> <output_file> [img_data_dir]
#
# Example:
#   ./pfam_ids_and_names.sh positive_genes.txt pos_pfam.txt /path/to/IMG
###############################################################################

# --- Argument validation ------------------------------------------------------
if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then
    echo "Usage: $0 <input_txt> <output_file> [img_data_dir]"
    exit 1
fi

txt="$1"            # Input list of gene IDs and genome IDs
output_file="$2"    # Output file (results are appended)

# IMG data directory: 3rd argument, or the IMG_DATA_DIR environment variable.
IMG_DIR="${3:-$IMG_DATA_DIR}"
if [ -z "$IMG_DIR" ]; then
    echo "Error: IMG data directory not specified (3rd argument or IMG_DATA_DIR)."
    exit 1
fi
if [ ! -d "$IMG_DIR" ]; then
    echo "Error: IMG data directory '$IMG_DIR' does not exist."
    exit 1
fi

echo started
date

# --- Main loop: process each gene in the input file --------------------------
while read line
do
  # Column 2: genome ID, reduced to digits only (matches the directory name)
  GENOME=$(echo $line | awk '{print $2}' | sed 's/[^0-9]//g')

  # Column 1: gene ID, reduced to digits only
  GENE=$(echo $line | awk '{print $1}' | sed 's/[^0-9]//g')
  #echo $GENOME
  #echo $GENE

  # Progress output: the gene's Pfam IDs, comma-separated
  grep $GENE "$IMG_DIR"/$GENOME/*pfam* | awk '{print $9}' |tr '\n' '\,'

  # Pfam IDs (column 9 of the IMG Pfam table), joined with underscores
  PFAMS_ID=$(grep $GENE "$IMG_DIR"/$GENOME/*pfam* | awk '{print $9}' |tr '\n' '\_'|sed 's/_$//')

  # Pfam domain names (column 10), joined with underscores, in the same order
  PFAMS_names=$(grep $GENE "$IMG_DIR"/$GENOME/*pfam* | awk '{print $10}' |tr '\n' '\_'|sed 's/_$//')

  echo $PFAMS_ID

  # Append the result: genome ID, gene ID, domain IDs, domain names
  echo $GENOME $GENE $PFAMS_ID $PFAMS_names >> "$output_file"

done < "$txt"

echo done
