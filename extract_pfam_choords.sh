#!/bin/bash
###############################################################################
# pfam_coordinates.sh
#
# Description:
#   For each gene in an input list, retrieves the coordinates of every Pfam
#   domain annotated on the protein, i.e. the start and end positions of each
#   domain along the amino acid sequence. These positions describe where the
#   domains sit within the protein and are used as a feature for the T6SS
#   effector classification model.
#
# Input:
#   input_txt     : text file, each line "<gene_id> <genome_id>".
#                   Non-numeric characters in the gene ID are removed.
#   output_file   : output file. Lines are APPENDED in the format:
#                       <genome_id> <gene_id> <domain_coordinates>
#                   domain_coordinates is a comma-separated list of
#                   "<start>..<end>" pairs, one per annotated domain
#                   (empty if the gene has no Pfam annotation).
#   img_data_dir  : (optional) root directory of the IMG data, containing one
#                   subdirectory per genome (named by IMG genome ID), each with
#                   a *pfam* annotation file.
#                   Can alternatively be set via the IMG_DATA_DIR environment
#                   variable.
#
# Usage:
#   ./pfam_coordinates.sh <input_txt> <output_file> [img_data_dir]
#
# Example:
#   ./pfam_coordinates.sh positive_genes.txt pos_coords.txt /path/to/IMG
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

echo started pulling data
date

# --- Main loop: process each gene in the input file --------------------------
while read line
do
  # Column 2: genome ID (used as the genome directory name)
  GENOME=$(echo $line | awk '{print $2}')

  # Column 1: gene ID, reduced to digits only
  GENE=$(echo $line | awk '{print $1}' | sed 's/[^0-9]//g')
  echo $GENOME $GENE

  # Find all Pfam annotation lines for this gene and format the domain
  # boundaries as "start..end" (columns 3 and 4 of the IMG Pfam table),
  # joining the pairs of all domains with commas.
  PFAMS_COORDS=$(grep $GENE "$IMG_DIR"/$GENOME/*pfam* | awk '//{printf "%s..%s\n", $3, $4}' |tr '\n' '\,' )

  echo $PFAMS_COORDS

  # Append the result: genome ID, gene ID, domain coordinates
  echo $GENOME $GENE $PFAMS_COORDS >> "$output_file"

done < "$txt"

date
