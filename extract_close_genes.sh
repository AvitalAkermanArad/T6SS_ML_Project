#!/bin/bash
###############################################################################
# extract_close_genes.sh
#
# Description:
#   For each gene in an input list, retrieves the Pfam domains annotated on its
#   two immediate genomic neighbours (the gene directly upstream and the gene
#   directly downstream, as ordered in the genome's GFF file). The resulting
#   domain list describes the genomic neighbourhood of the gene and is used as
#   a context feature for the T6SS effector classification model.
#
# Input:
#   input_txt     : text file, each line "<gene_id> <genome_id>".
#                   Non-numeric characters in the gene ID are removed.
#   output_file   : output file. Lines are APPENDED in the format:
#                       <genome_id> <gene_id> <neighbour_domains>
#                   neighbour_domains is a comma-separated list of Pfam IDs;
#                   "0"  = neighbours have no Pfam annotation,
#                   "-7" = the genome has no Pfam annotation file.
#   img_data_dir  : (optional) root directory of the IMG data, containing one
#                   subdirectory per genome (named by IMG genome ID), each with
#                   *gff* and *pfam* annotation files.
#                   Can alternatively be set via the IMG_DATA_DIR environment
#                   variable.
#
# Side output:
#   log.txt in the current directory: the neighbour gene IDs retrieved for each
#   gene, and a message for every genome whose Pfam file is missing.
#
# Usage:
#   ./extract_close_genes.sh <input_txt> <output_file> [img_data_dir]
#
# Example:
#   ./extract_close_genes.sh positive_genes.txt pos_neighbors.txt /path/to/IMG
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

echo started pulling data for duf4157 up down
date

# --- Main loop: process each gene in the input file --------------------------
while read line
do
  # Column 2: genome ID (used as the genome directory name)
  GENOME=$(echo $line | awk '{print $2}')

  # Column 1: gene ID, reduced to digits only
  GENE=$(echo $line | awk '{print $1}' | sed 's/[^0-9]//g')
  echo "$GENOME $GENE"

  # Identify the flanking genes: find the query gene in the GFF file, take the
  # line before and the line after it (-B 1 -A 1), extract the gene IDs from
  # the attribute field (column 9, "ID=..."), drop the query gene itself, and
  # join the remaining IDs with "|" so they can be used as a grep pattern.
  echo grep $GENE -A 1 -B 1 "$IMG_DIR"/$GENOME/*gff* | awk '{print $9}' | sed 's/\;/\t/g' | sed 's/ID=//g' | awk '{print $1}' | grep -v $GENE | tr '\n' '\|' | sed 's/.$//g'
  grep $GENE -A 1 -B 1 "$IMG_DIR"/$GENOME/*gff* | awk '{print $9}' | sed 's/\;/\t/g' | sed 's/ID=//g' | awk '{print $1}' | grep -v $GENE | tr '\n' '\|' | sed 's/.$//g' >> log.txt
  UPDOWN=$(grep $GENE -A 1 -B 1 "$IMG_DIR"/$GENOME/*gff* | awk '{print $9}' | sed 's/\;/\t/g' | sed 's/ID=//g' | awk '{print $1}' | grep -v $GENE | tr '\n' '\|' | sed 's/.$//g')
  echo $UPDOWN >> log.txt

  # Look up the Pfam annotations of the flanking genes
  if [ ! -f "$IMG_DIR"/$GENOME/*pfam* ]
  then
    # No Pfam annotation file for this genome -> sentinel value -7
    echo "file $IMG_DIR/$GENOME/*pfam* not found" >> log.txt
    NUM_DUF_UPD='-7'
  else
    # Pfam IDs of the flanking genes (column 10 of the IMG Pfam table)
    grep -E $UPDOWN "$IMG_DIR"/$GENOME/*pfam* | awk '{print $10}' |tr '\n' '\,'

    # Product descriptions of the flanking genes (from the GFF "product=" field)
    PRODUCT=$(grep -E $UPDOWN "$IMG_DIR"/$GENOME/*gff* | awk -F 'product=' '{print $2}'|tr '\n' '\,' )
    echo $PRODUCT

    # Comma-separated list of neighbour Pfam domains
    DOMAINS_UP_DOWN=$(grep -E $UPDOWN "$IMG_DIR"/$GENOME/*pfam* | awk '{print $10}' |tr '\n' '\,')
  echo $DOMAINS_UP_DOWN
  fi

  # Neighbours with no Pfam annotation -> 0
  if [ -z "$DOMAINS_UP_DOWN" ]
  then
    DOMAINS_UP_DOWN='0'
  fi

  # Append the result: genome ID, gene ID, neighbour domains
  echo $GENOME $GENE $DOMAINS_UP_DOWN >> "$output_file"

done < "$txt"

echo done
date
