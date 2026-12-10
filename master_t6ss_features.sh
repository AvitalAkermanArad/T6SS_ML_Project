#!/bin/bash
###############################################################################
# run_feature_extraction.sh
#
# Description:
#   Master pipeline script. Given a protein FASTA file, it runs all feature
#   extraction steps of the T6SS effector classification pipeline and finally
#   merges their outputs into a single feature table.
#
#   Steps:
#     1. Build a gene-to-genome mapping file from the FASTA headers.
#     2. Extract Pfam IDs and names per gene            -> <name>_pfam.txt
#     3. Domain presence features (mobile elements,
#        toxic, abundant, structural, eukaryotic-like)  -> <name>_pfam_domain_presence.csv
#     4. SignalP presence feature                       -> <name>_signal_p.txt
#     5. Pfam domains of neighbouring genes             -> <name>_close_genes.txt
#     6. Pfam domain coordinates                        -> <name>_pfam_choords.txt
#     7. COG annotations                                -> <name>_COGs_list.txt
#     8. Distance from T6SS core domains                -> distance_from_cog_pfam_t6ss_core_<name>.txt
#     9. Physicochemical properties and glycine zipper  -> <name>_set_chemical_properties.csv
#    10. RPS-BLAST and the mixed/fixed domain feature
#    11. Merge all feature files into the final table
#
# Input:
#   name        : label for this dataset (e.g. "pos" / "neg"); used as the
#                 prefix of all output files.
#   fasta_file  : protein FASTA file. Headers must be of the form
#                 ">GENOMEID_GENEID".
#
# Environment variables:
#   SCRIPT_DIR    : directory containing the individual feature extraction
#                   scripts. Default: the directory of this script.
#   IMG_DATA_DIR  : root directory of the IMG data, passed on to the scripts
#                   that read IMG annotation files. Must be set (or the
#                   individual scripts will stop with an error).
#
# Usage:
#   IMG_DATA_DIR=/path/to/IMG ./run_feature_extraction.sh <name> <fasta_file>
#
# Example:
#   IMG_DATA_DIR=/path/to/IMG ./run_feature_extraction.sh pos positive.faa
###############################################################################

# Check if exactly two arguments are provided
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <name> <fasta_file>"
    exit 1
fi

# Get the arguments (label, and fasta file with the genome id then "_" and
# gene id as the header)
name="$1"
fasta_file="$2"

# Directory holding the individual feature extraction scripts.
# Defaults to the directory in which this script itself resides, so the
# pipeline runs from any location once the repository has been cloned.
SCRIPT_DIR="${SCRIPT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"

# IMG data directory, exported so the called scripts pick it up.
export IMG_DATA_DIR

if [ ! -f "$fasta_file" ]; then
    echo "Error: FASTA file '$fasta_file' not found."
    exit 1
fi

# --- 1. Gene-to-genome mapping -----------------------------------------------
# Make a txt file that maps the gene number to the genome id for all sequences
# in the FASTA file. Headers are split on "_": field 2 is the gene id and
# field 1 is the genome id, so each output line is "<gene_id> <genome_id>".
echo "Making txt of the presence of genenumber space and genome number"
awk '/^>/ {split($1, a, "_"); print a[2], a[1]}' "$fasta_file" | sed 's/>//g' > "$name"_gene_genome.txt
# The last row needs to end with a newline so that the downstream scripts read
# it and perform the analysis on it.
echo >> ""$name"_gene_genome.txt made"


### PFAM id extract
# Running bash script for extracting the Pfam IDs and names per gene.
bash_script_path="$SCRIPT_DIR/extract_pfam_ids.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_pfam.txt
else
    echo "Bash script not found: $bash_script_path"
fi
# The output is a txt file with genome, gene, pfam, pfam_name in that order.
# The pfams are separated with "_".

## Mobile elements, toxic, house keeping, abundant, structural and
## eukaryotic-like domain presence
# Running the python script that turns the Pfam table into binary features.
python_script_path="$SCRIPT_DIR/domain__presence.py"
if [ -f "$python_script_path" ]; then
    echo "Running Bash script for eld pfams "
    python3 "$python_script_path" "$name"_pfam_domain_presence.csv "$name"_pfam.txt
else
    echo "Bash script not found: $python_script_path"
fi
## Write if every time...
echo "Finsed the eld feature , in the file ""$name"_pfam.txt" "
# The output is a txt file with genome, gene, pfam, pfam id and 1 if there is
# an eld + toxic + mobile pfam, 0 if not, in that order. The pfam id and pfam
# name are separated with "_".

## Signal P
# Signal peptide presence feature.
bash_script_path="$SCRIPT_DIR/signal_p_presence_feature.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_signal_p.txt
else
    echo "Bash script not found: $bash_script_path"
fi

# Run script for close genes pfams
# Pfam domains annotated on the immediate genomic neighbours of each gene.
bash_script_path="$SCRIPT_DIR/new_close_genes.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_close_genes.txt
else
    echo "Bash script not found: $bash_script_path"
fi

# Run script for pfam coords
# Start/end positions of each Pfam domain along the protein.
bash_script_path="$SCRIPT_DIR/extract_pfam_choords.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_pfam_choords.txt
else
    echo "Bash script not found: $bash_script_path"
fi

# Run script for COGs extraction
# COG annotation per gene.
bash_script_path="$SCRIPT_DIR/COGs_extraction.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_COGs_list.txt
else
    echo "Bash script not found: $bash_script_path"
fi

# Run script for distance from t6ss structural domains
# Genomic distance from the nearest T6SS core component.
bash_script_path="$SCRIPT_DIR/dis_from_core_t6ss_new.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"
else
    echo "Bash script not found: $bash_script_path"
fi

# Run script for chemical properties analysis and g_zypper
# Sequence-based physicochemical features, computed directly from the FASTA.
python_script_path="$SCRIPT_DIR/chemical_properties_csv.py"
if [ -f "$python_script_path" ]; then
    echo "Running Bash script for eld pfams "
    python3 "$python_script_path" $fasta_file $name
else
    echo "Bash script not found: $python_script_path"
fi
## Write if every time...
echo "Finsed the eld feature , in the file ""$name"_pfam.txt""

# Run script for mix fix domains
# RPS-BLAST search against the conserved domain database.
bash_script_path="$SCRIPT_DIR/dor_salmon_analysis/rpsblast.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path"
else
    echo "Bash script not found: $bash_script_path"
fi    # <-- NOTE: this "fi" was missing in the original script (see notes)

# Run script for mix fix domains
# Mixed/fixed domain feature, derived from the RPS-BLAST output.
python_script_path="$SCRIPT_DIR/mix_fix_feature.py"
if [ -f "$python_script_path" ]; then
    echo "Running Bash script for eld pfams "
    python3 "$python_script_path" $name
else
    echo "Bash script not found: $python_script_path"
fi    # <-- NOTE: this "else" branch was empty and the "fi" was missing
      #     in the original script (see notes)

# Merge all feature files into the final feature table.
python_script_path="$SCRIPT_DIR/merge_feature_files.py"
if [ -f "$python_script_path" ]; then
    echo "Running Bash script for eld pfams "
    python3 "$python_script_path" $name
else
    echo "Bash script not found: $python_script_path"
fi
## Write if every time...
echo "Finsed the eld feature , in the file ""$name"_pfam.txt""
