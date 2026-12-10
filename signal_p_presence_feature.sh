#!/bin/bash
###############################################################################
# signal_p_presence_feature.sh
#
# Description:
#   For each gene in an input list, checks whether a signal peptide was
#   predicted for the protein, using the SignalP results that accompany the
#   IMG genome annotation. The feature is the number of matching lines found
#   in the genome's SignalP file for that gene, i.e. 0 when no signal peptide
#   was predicted and 1 (or more) when one was.
#
# Input:
#   input_txt     : text file, each line "<gene_id> <genome_id>".
#                   Non-numeric characters in the gene ID are removed.
#   output_file   : output file. Lines are APPENDED in the format:
#                       <genome_id> <gene_id> <signal_p>
#                   signal_p = number of SignalP hits for the gene, or
#                   -7 when the genome has no SignalP file.
#   img_data_dir  : (optional) root directory of the IMG data, containing one
#                   subdirectory per genome (named by IMG genome ID), each with
#                   a *signalp* file.
#                   Can alternatively be set via the IMG_DATA_DIR environment
#                   variable.
#
# Side output:
#   log.txt in the current directory: the genes processed, the grep command
#   issued for each, its output, and a message for every genome whose SignalP
#   file is missing.
#
# Usage:
#   ./signal_p_presence_feature.sh <input_txt> <output_file> [img_data_dir]
#
# Example:
#   ./signal_p_presence_feature.sh positive_genes.txt pos_signal_p.txt /path/to/IMG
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

echo started pulling signal p presence
date
echo started pulling signal p presence >> log.txt
date >> log.txt


# --- Main loop: process each gene in the input file --------------------------
while read line
do
  # Column 2: genome ID (used as the genome directory name)
  GENOME=$(echo $line | awk '{print $2}')

  # Column 1: gene ID, reduced to digits only
  GENE=$(echo $line | awk '{print $1}'| sed 's/[^0-9]//g')
  #echo "$GENE $GENOME"
  echo "$GENE $GENOME" >> log.txt


  # Path of the genome's SignalP file, kept for the log message below
  FILE=$(echo "$IMG_DIR"/$GENOME/*signal*)

  if [ ! -f  "$IMG_DIR"/$GENOME/*signalp* ]; then
    # No SignalP file for this genome -> sentinel value -7
    echo "$FILE does not exists." >> log.txt

    P='-7'
  else
    # Log the lookup and its result, then count the matching lines:
    # 0 = no signal peptide predicted, >0 = signal peptide predicted
    echo grep $GENE "$IMG_DIR"/$GENOME/*signalp* >> log.txt
    grep $GENE "$IMG_DIR"/$GENOME/*signalp* >> log.txt


    P=$(grep $GENE "$IMG_DIR"/$GENOME/*signalp* | wc -l)
    if [ -z $P ]
    then
      P='0'
    fi
  fi

  # Append the result: genome ID, gene ID, signal peptide feature
  echo $GENOME $GENE $P>> "$output_file"
done < "$txt"

echo done
date
