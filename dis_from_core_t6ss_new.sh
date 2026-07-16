#!/bin/bash

# Check if exactly two arguments are provided
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <input_file> <word>"
    exit 1
fi

# Get the arguments
txt="$1"     # Input file containing genome and gene IDs
word="$2"    # String identifier (pos/neg)

compare_distances() {
    local min_dist_pfam=$1
    local min_dist_cog=$2

    # If both are -1, return -1
    if [ "$min_dist_pfam" = "-1" ] && [ "$min_dist_cog" = "-1" ]; then
        echo "-1"
        return
    fi

    # If one is -1, return the other
    if [ "$min_dist_pfam" = "-1" ]; then
        echo "$min_dist_cog"
        return
    fi
    if [ "$min_dist_cog" = "-1" ]; then
        echo "$min_dist_pfam"
        return
    fi

    # Return the smallest distance
    if [ "$min_dist_pfam" -lt "$min_dist_cog" ]; then
        echo "$min_dist_pfam"
    else
        echo "$min_dist_cog"
    fi
}

# Define T6SS-related COG and Pfam lists
cog_t6ss_list="COG0542\|COG3157\|COG3455\|COG3456\|COG3501\|COG3515\|COG3516\|COG3517\|COG3518\|COG3519\|COG3520\|COG3521\|COG3522\|COG3523\|COG3913\|COG4455"
pfam_t6ss_list="pfam06996\|pfam05943\|pfam06812\|pfam05936\|pfam13296\|pfam12486\|pfam04717\|pfam17642\|pfam14331\|pfam16989\|pfam17541\|pfam05591\|pfam21070\|pfam09850\|pfam05488\|pfam05638\|pfam09994\|pfam12790\|pfam05947\|pfam06744\|pfam17555\|pfam04965\|pfam17561\|pfam05954\|pfam02861\|pfam03527\|pfam05936\|pfam06715\|pfam07024\|pfam06812\|pfam09867\|pfam09937\|pfam10106\|pfam10431\|pfam11319\|pfam12486\|pfam13296\|pfam13503"
output_file="distance_from_cog_pfam_t6ss_core_${word}.txt"

while IFS= read -r line; do
    MIN=10000000000000
    
    # Extract genome and gene IDs
    GENOME=$(echo "$line" | awk '{print $2}' | sed 's/[^0-9]//g')
    GENE=$(echo "$line" | awk '{print $1}')
    echo "Processing gene: $GENE"

    # Check if required files exist
    if [ ! -f "/sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/"*gff* ] || 
       [ ! -f "/sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/"*cog* ]; then
        echo "$GENOME $GENE -1" >> "$output_file"
        continue
    fi

    # Get scaffold information
    SCAFF=$(grep "$GENE" /sci/labs/asafle/alexlevylab/icore-data/IMG/"$GENOME"/*gff* | awk '{print $1}')
    
    # Process COG genes
    GENE_OIDS_cog=$(grep "$cog_t6ss_list" /sci/labs/asafle/alexlevylab/icore-data/IMG/"$GENOME"/*cog* | awk '{print $1}')
    if [ -n "$GENE_OIDS_cog" ]; then
        SCAFFOLD_COG_GENES=$(grep -f <(echo "$GENE_OIDS_cog") /sci/labs/asafle/alexlevylab/icore-data/IMG/"$GENOME"/*gff* | 
                            grep "$SCAFF" | awk -F';' '{print $1}' | awk '{print $9}' | sed 's/ID=//')
        MIN_DIST_cog=-1
        if [ -n "$SCAFFOLD_COG_GENES" ]; then
            while IFS= read -r n; do
                GENE_LINE_NUMBER=$(grep -n "$GENE" /sci/labs/asafle/alexlevylab/icore-data/IMG/"$GENOME"/*gff* | cut -d: -f1)
                line_number=$(grep -n "$n" /sci/labs/asafle/alexlevylab/icore-data/IMG/"$GENOME"/*gff* | cut -d: -f1)
                diff=$((GENE_LINE_NUMBER - line_number))
                DIST=${diff#-}
                if [ "$DIST" -gt 0 ] && [ "$DIST" -lt "$MIN" ]; then
                    MIN=$DIST
                fi
            done < <(echo "$SCAFFOLD_COG_GENES")
            MIN_DIST_cog=$MIN
        fi
    else
        MIN_DIST_cog=-1
    fi

    # Process Pfam genes
    GENE_OIDS_pfam=$(grep "$pfam_t6ss_list" /sci/labs/asafle/alexlevylab/icore-data/IMG/"$GENOME"/*pfam* | awk '{print $1}')
    if [ -n "$GENE_OIDS_pfam" ]; then
        SCAFFOLD_pfam_GENES=$(grep -f <(echo "$GENE_OIDS_pfam") /sci/labs/asafle/alexlevylab/icore-data/IMG/"$GENOME"/*gff* |
                             grep "$SCAFF" | awk -F';' '{print $1}' | awk '{print $9}' | sed 's/ID=//')
        MIN_DIST_pfam=-1
        if [ -n "$SCAFFOLD_pfam_GENES" ]; then
            while IFS= read -r n; do
                GENE_LINE_NUMBER=$(grep -n "$GENE" /sci/labs/asafle/alexlevylab/icore-data/IMG/"$GENOME"/*gff* | cut -d: -f1)
                line_number=$(grep -n "$n" /sci/labs/asafle/alexlevylab/icore-data/IMG/"$GENOME"/*gff* | cut -d: -f1)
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

    # Calculate final distance
    MIN_DIST_tot=$(compare_distances "$MIN_DIST_pfam" "$MIN_DIST_cog")
    echo "$GENOME $GENE $MIN_DIST_tot" >> "$output_file"

done < "$txt"
