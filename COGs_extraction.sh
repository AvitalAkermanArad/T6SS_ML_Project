#!/bin/bash
###############################################################################
# extract_cog.sh
#
# Description:
#   For each gene in an input list, retrieves its COG (Clusters of Orthologous
#   Groups) annotation from the IMG genome annotation files. The output is used
#   as one of the features for the T6SS effector classification model.
#
# Input:
#   input_txt     : Tab/space-delimited text file. Each line contains:
#                       <gene_id> <genome_id>
#                   Non-numeric characters in the genome ID are removed
#                   (e.g. "IMG_2501234" -> "2501234").
#   output_file   : Output file name. Results are APPENDED (not overwritten),
#                   one line per gene, in the format:
#                       <genome_id> <gene_id> <cog_id>
#                   Genes from genomes without a COG annotation file are
#                   assigned "NONE".
#   img_data_dir  : (optional) Root directory of the IMG data. It must contain
#                   one subdirectory per genome, named by the IMG genome ID,
#                   each holding a COG annotation file (*cog*).
#                   Can alternatively be set via the IMG_DATA_DIR environment
#                   variable.
#
# Expected directory structure:
#   img_data_dir/
#       2501234/
#           2501234.cog.tab.txt
#       2509876/
#           2509876.cog.tab.txt
#       ...
#
# Usage:
#   ./extract_cog.sh <input_txt> <output_file> [img_data_dir]
#
# Example:
#   ./extract_cog.sh positive_genes.txt positive_cog.txt /path/to/IMG
###############################################################################

# --- Argument validation ------------------------------------------------------
# The script requires 2 arguments (input, output); the 3rd (data dir) is optional.
if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then
    echo "Usage: $0 <input_txt> <output_file> [img_data_dir]"
    exit 1
fi

txt="$1"            # Input list of gene IDs and genome IDs
output_file="$2"    # Output file (results are appended)

# Use the 3rd argument if given; otherwise fall back to the IMG_DATA_DIR
# environment variable.
IMG_DIR="${3:-$IMG_DATA_DIR}"

# Make sure a data directory was provided and that it exists.
if [ -z "$IMG_DIR" ]; then
    echo "Error: IMG data directory not specified (3rd argument or IMG_DATA_DIR)."
    exit 1
fi
if [ ! -d "$IMG_DIR" ]; then
    echo "Error: IMG data directory '$IMG_DIR' does not exist."
    exit 1
fi

# --- Main loop: process each gene in the input file --------------------------
while read line
do
    # Column 2: genome ID. Strip any non-digit characters so that it matches
    # the numeric IMG genome directory names.
    GENOME=$(echo $line | awk '{print $2}' | sed 's/[^0-9]//g')

    # Column 1: gene ID (IMG gene object ID).
    GENE=$(echo $line | awk '{print $1}')
    echo gene: $GENE

    # Check whether a COG annotation file exists for this genome.
    if [ ! -f "$IMG_DIR"/$GENOME/*cog* ]
    then
        # No COG file available for this genome -> mark as NONE.
        echo case1
        COG=NONE
    else
        # Search the genome's COG file for the gene ID and extract the COG
        # identifier, which is located in column 10 of the IMG COG table.
        COG=$(grep $GENE "$IMG_DIR"/$GENOME/*cog* | awk '{print $10}')
    fi

    # Append the result: genome ID, gene ID, COG ID (or NONE).
    echo $GENOME $GENE $COG >> "$output_file"
done < "$txt"
