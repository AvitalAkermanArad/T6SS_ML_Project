#!/bin/bash

# Check if exactly two arguments are provided
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <arg1> <arg2>"
    exit 1
fi

# Get the arguments (word and fasta file whit the genome id then "_" and gene id  as the header )
name="$1"
fasta_file="$2"

#Make a txt file that mapes the genes number to genome id of all the fasta file 
echo "Making txt of the presence of genenumber space and genome number"
awk '/^>/ {split($1, a, "_"); print a[2], a[1]}' $fasta_file | sed 's/>//g' > "$name"_gene_genome.txt
#last row needs to end with ENTER so that the scripts will read ut and preform the analysis on it
echo >> ""$name"_gene_genome.txt made"


### PFAM id extract 
#runing bash script for extracting the pfams 
bash_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/extract_pfam_ids.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_pfam.txt
else
    echo "Bash script not found: $bash_script_path"
fi
#The output is a txt file whit genome gene pfam pfma_name in that order. the pfam are seprated whit "_".

##mobile elements, toxic, house keeping, abundant ,strucrural and eukaryotic like doman presence 
#runing python script 
python_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/domain__presence.py"
if [ -f "$python_script_path" ]; then
    echo "Running Bash script for eld pfams "
    python3 "$python_script_path" "$name"_pfam_domain_presence.csv "$name"_pfam.txt
else
    echo "Bash script not found: $python_script_path"
fi
## Write if every time...
echo "Finsed the eld feature , in the file ""$name"_pfam.txt" "
#The output is a txt file whit genome gene pfam pfam id an 1 if there is eld +toxic+ mobile pfam 0 if not in that order. the pfam id and pfam name are seprated whit "_".

##Signal P 
bash_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/signal_p_presence_feature.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_signal_p.txt
else
    echo "Bash script not found: $bash_script_path"
fi
#Run script for close genes pfams
bash_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/new_close_genes.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_close_genes.txt
else
    echo "Bash script not found: $bash_script_path"
fi
# Run script for pfam coords
bash_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/extract_pfam_choords.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_pfam_choords.txt
else
    echo "Bash script not found: $bash_script_path"
fi
# Run script for COGs extraction
bash_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/COGs_extraction.sh"
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"_COGs_list.txt
else
    echo "Bash script not found: $bash_script_path"
fi
#Run script for distance from t6ss stractual domains
bash_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/dis_from_core_t6ss_new.sh" 
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path" "$name"_gene_genome.txt "$name"
else
    echo "Bash script not found: $bash_script_path"
fi
#Run script for chemical propertis analysis and g_zypper
python_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/chemical_properties_csv.py"
if [ -f "$python_script_path" ]; then
    echo "Running Bash script for eld pfams "
    python3 "$python_script_path" $fasta_file $name
else
    echo "Bash script not found: $python_script_path"
fi
## Write if every time...
echo "Finsed the eld feature , in the file ""$name"_pfam.txt""
#Run script for mix fix domains
bash_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/dor_salmon_analysis/rpsblast.sh" 
if [ -f "$bash_script_path" ]; then
    echo "Running Bash script for extracting the pfams "
    bash "$bash_script_path"
else
    echo "Bash script not found: $bash_script_path"
#Run script for mix fix domains
python_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/mix_fix_feature.py"
if [ -f "$python_script_path" ]; then
    echo "Running Bash script for eld pfams "
    python3 "$python_script_path" $name
else
python_script_path="/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/merge_feature_files.py"
if [ -f "$python_script_path" ]; then
    echo "Running Bash script for eld pfams "
    python3 "$python_script_path" $name
else
    echo "Bash script not found: $python_script_path"
fi
## Write if every time...
echo "Finsed the eld feature , in the file ""$name"_pfam.txt""
