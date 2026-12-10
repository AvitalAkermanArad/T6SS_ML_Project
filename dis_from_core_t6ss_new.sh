#!/bin/bash
###############################################################################
# distance_from_t6ss_core.sh
#
# Description:
#   For each gene in an input list, computes its genomic distance from the
#   nearest T6SS core component encoded on the same scaffold. T6SS core genes
#   are identified by their COG or Pfam annotations (lists defined below).
#   Distance is measured as the number of lines (annotated features) between
#   the gene and the T6SS core gene in the genome's GFF file.
#   The result is used as a genomic-context feature for the T6SS effector
#   classification model.
#
# Input:
#   input_txt     : text file, each line "<gene_id> <genome_id>".
#                   Non-numeric characters in the genome ID are removed.
#   label         : string used in the output file name (e.g. "pos" / "neg").
#   img_data_dir  : (optional) root directory of the IMG data, containing one
#                   subdirectory per genome (named by IMG genome ID), each with
#                   *gff*, *cog* and *pfam* annotation files.
#                   Can alternatively be set via the IMG_DATA_DIR environment
#                   variable.
#
# Output:
#   distance_from_cog_pfam_t6ss_core_<label>.txt  (in the current directory)
#   Lines are APPENDED in the format:
#       <genome_id> <gene_id> <distance>
#   distance = -1 if the genome's GFF/COG files are missing, or if no T6SS
#   core gene is found on the same scaffold.
#
# Usage:
#   ./distance_from_t6ss_core.sh <input_txt> <label> [img_data_dir]
#
# Example:
#   ./distance_from_t6ss_core.sh positive_genes.txt pos /path/to/IMG
###############################################################################

# --- Argument validation ------------------------------------------------------
if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then
    echo "Usage: $0 <input_file> <word> [img_data_dir]"
    exit 1
fi

txt="$1"     # Input file containing gene and genome IDs
word="$2"    # String identifier (pos/neg), used in the output file name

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

# --- Helper: combine the COG-based and Pfam-based distances -------------------
# Returns the smaller of the two distances, ignoring -1 (= not found).
# Returns -1 only if neither annotation type yielded a distance.
compare_distances() {
    local min_dist_pfam=$1
    local min_dist_cog=$2

    # Neither COG nor Pfam found a T6SS core gene
    if [ "$min_dist_pfam" = "-1" ] && [ "$min_dist_cog" = "-1" ]; then
        echo "-1"
        return
    fi

    # Only one of them found a T6SS core gene: return that one
    if [ "$min_dist_pfam" = "-1" ]; then
        echo "$min_dist_cog"
        return
    fi
    if [ "$min_dist_cog" = "-1" ]; then
        echo "$min_dist_pfam"
        return
    fi

    # Both found one: return the smaller distance
    if [ "$min_dist_pfam" -lt "$min_dist_cog" ]; then
        echo "$min_dist_pfam"
    else
        echo "$min_dist_cog"
    fi
}

# --- T6SS core component annotations ------------------------------------------
# COG and Pfam families that define T6SS core (structural) components.
# Written as grep alternation patterns ("\|" = OR).
cog_t6ss_list="COG0542\|COG3157\|COG3455\|COG3456\|COG3501\|COG3515\|COG3516\|COG3517\|COG3518\|COG3519\|COG3520\|COG3521\|COG3522\|COG3523\|COG3913\|COG4455"
pfam_t6ss_list="pfam06996\|pfam05943\|pfam06812\|pfam05936\|pfam13296\|pfam12486\|pfam04717\|pfam17642\|pfam14331\|pfam16989\|pfam17541\|pfam05591\|pfam21070\|pfam09850\|pfam05488\|pfam05638\|pfam09994\|pfam12790\|pfam05947\|pfam06744\|pfam17555\|pfam04965\|pfam17561\|pfam05954\|pfam02861\|pfam03527\|pfam05936\|pfam06715\|pfam07024\|pfam06812\|pfam09867\|pfam09937\|pfam10106\|pfam10431\|pfam11319\|pfam12486\|pfam13296\|pfam13503"
output_file="distance_from_cog_pfam_t6ss_core_${word}.txt"

# --- Main loop: process each gene in the input file --------------------------
while IFS= read -r line; do
    # Initial value for the running minimum (a very large number)
    MIN=10000000000000

    # Extract genome ID (digits only) and gene ID
    GENOME=$(echo "$line" | awk '{print $2}' | sed 's/[^0-9]//g')
    GENE=$(echo "$line" | awk '{print $1}')
    echo "Processing gene: $GENE"

    # Skip genomes that lack a GFF or COG annotation file (distance = -1)
    if [ ! -f "$IMG_DIR/$GENOME/"*gff* ] ||
       [ ! -f "$IMG_DIR/$GENOME/"*cog* ]; then
        echo "$GENOME $GENE -1" >> "$output_file"
        continue
    fi

    # Scaffold (contig) on which the query gene is located (GFF column 1)
    SCAFF=$(grep "$GENE" "$IMG_DIR"/"$GENOME"/*gff* | awk '{print $1}')

    # ---- Distance to nearest T6SS core gene identified by COG ----
    # 1) Gene IDs in this genome annotated with a T6SS core COG
    GENE_OIDS_cog=$(grep "$cog_t6ss_list" "$IMG_DIR"/"$GENOME"/*cog* | awk '{print $1}')
    if [ -n "$GENE_OIDS_cog" ]; then
        # 2) Keep only those on the same scaffold as the query gene, and take
        #    their IDs from the GFF attribute field (column 9, "ID=...")
        SCAFFOLD_COG_GENES=$(grep -f <(echo "$GENE_OIDS_cog") "$IMG_DIR"/"$GENOME"/*gff* |
                            grep "$SCAFF" | awk -F';' '{print $1}' | awk '{print $9}' | sed 's/ID=//')
        MIN_DIST_cog=-1
        if [ -n "$SCAFFOLD_COG_GENES" ]; then
            # 3) For each T6SS core gene, compute the distance (difference in
            #    GFF line numbers) to the query gene and keep the minimum.
            #    Distance 0 (the gene itself) is excluded.
            while IFS= read -r n; do
                GENE_LINE_NUMBER=$(grep -n "$GENE" "$IMG_DIR"/"$GENOME"/*gff* | cut -d: -f1)
                line_number=$(grep -n "$n" "$IMG_DIR"/"$GENOME"/*gff* | cut -d: -f1)
                diff=$((GENE_LINE_NUMBER - line_number))
                DIST=${diff#-}    # absolute value
                if [ "$DIST" -gt 0 ] && [ "$DIST" -lt "$MIN" ]; then
                    MIN=$DIST
                fi
            done < <(echo "$SCAFFOLD_COG_GENES")
            MIN_DIST_cog=$MIN
        fi
    else
        MIN_DIST_cog=-1
    fi

    # ---- Distance to nearest T6SS core gene identified by Pfam ----
    # Same procedure as above, using the Pfam annotation file.
    GENE_OIDS_pfam=$(grep "$pfam_t6ss_list" "$IMG_DIR"/"$GENOME"/*pfam* | awk '{print $1}')
    if [ -n "$GENE_OIDS_pfam" ]; then
        SCAFFOLD_pfam_GENES=$(grep -f <(echo "$GENE_OIDS_pfam") "$IMG_DIR"/"$GENOME"/*gff* |
                             grep "$SCAFF" | awk -F';' '{print $1}' | awk '{print $9}' | sed 's/ID=//')
        MIN_DIST_pfam=-1
        if [ -n "$SCAFFOLD_pfam_GENES" ]; then
            while IFS= read -r n; do
                GENE_LINE_NUMBER=$(grep -n "$GENE" "$IMG_DIR"/"$GENOME"/*gff* | cut -d: -f1)
                line_number=$(grep -n "$n" "$IMG_DIR"/"$GENOME"/*gff* | cut -d: -f1)
                diff=$((GENE_LINE_NUMBER - line_number))
                DIST=${diff#-}
                if [ "$DIST" -gt 0 ] && [ "$DIST" -lt "$MIN" ]; then
                    MIN=$DIST
                fi
            done < <(echo "$SCAFFOLD_pfam_GENES")
            MIN_DIST_pfam=$MIN
        fi
    else
        MIN_DIST_pfam=-1
    fi

    # ---- Final distance: the smaller of the COG- and Pfam-based distances ----
    MIN_DIST_tot=$(compare_distances "$MIN_DIST_pfam" "$MIN_DIST_cog")
    echo "$GENOME $GENE $MIN_DIST_tot" >> "$output_file"

done < "$txt"
