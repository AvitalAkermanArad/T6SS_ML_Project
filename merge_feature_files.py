#!/usr/bin/env python3

import pandas as pd
import numpy as np
import argparse


# Create an ArgumentParser object
parser = argparse.ArgumentParser(description="Process a file and a word.")

# Add arguments
parser.add_argument("word", help="A word")

# Parse the command-line arguments
args = parser.parse_args()

# Access the values of the arguments
name = args.word


df_pfam_domain_presence=pd.read_csv(f"{name}_pfam_domain_presence.csv")
df_signal_p=pd.read_csv(f"{name}_signal_p.txt",sep=" ",header=None,names=["genome_id","gene_id","signal_p"])
df_merge_signal_p_pfams=df_pfam_domain_presence.merge(df_signal_p,on=["gene_id","genome_id"],how="left")

df_close_genes=pd.read_csv(f"{name}_close_genes.txt",header=None,sep=" ",names=["genome_id","gene_id","close_genes_pfams"])
df_merge_signal_p_pfams_close=df_merge_signal_p_pfams.merge(df_close_genes,on=["gene_id","genome_id"],how="left")

df_COGs_list=pd.read_csv(f"{name}_COGs_list.txt",header=None,sep=" ",names=["genome_id","gene_id","cog","1"], on_bad_lines="warn" ) 
df_COGs_list.drop(columns=['1'], inplace=True)
df_merge__signal_p_pfams_close_COGs=df_merge_signal_p_pfams_close.merge(df_COGs_list,on=["gene_id","genome_id"],how="left") 

##COGs featurev
headers = ['cog','cog_latter']
cToCat = pd.read_csv("/sci/labs/asafle/alexlevylab/icore-data/alex/workspace/HA_vs_NHA/misc_metadata/cog-20.def.tsv", sep = '\t', names=headers)

df_merge__signal_p_pfams_close_COGs_latter=df_merge__signal_p_pfams_close_COGs.merge(cToCat,how="left",on="cog")

# Function to convert strings to list of letters
def string_to_list(value):
    if pd.notna(value) and value != '':  # Check if the cell is not NaN and not an empty string
        return list(value)  # Convert the string to a list of letters
    else:
        return value  # Return the original value (empty string or NaN)

df_merge__signal_p_pfams_close_COGs_latter['cog_latter'] = df_merge__signal_p_pfams_close_COGs_latter['cog_latter'].apply(string_to_list)
def safe_pipe_join(x):
    # If x is missing (NaN or None)
    if x is None or (isinstance(x, float) and pd.isna(x)):
        return None
    # If x is a string, just return it
    if isinstance(x, str):
        return x
    # If x is iterable (list/tuple/set), join elements (and convert any non-strings)
    if isinstance(x, (list, tuple, set)):
        return "|".join([str(val) for val in x])
    return str(x)  # covers all other types

df_merge__signal_p_pfams_close_COGs_latter["cog_letter_str"] = (
    df_merge__signal_p_pfams_close_COGs_latter.cog_latter.apply(safe_pipe_join)
)
dummies = df_merge__signal_p_pfams_close_COGs_latter["cog_letter_str"].str.get_dummies()
dummies1 = dummies.loc[:, (dummies != 0).any(axis=0)]
df_merge__signal_p_pfams_close_COGs_latter_1 = pd.concat([df_merge__signal_p_pfams_close_COGs_latter,dummies], axis = 1)

df_choords=pd.read_csv(f"{name}_pfam_choords.txt",header=None,sep=" ",names=["genome_id","gene_id","pfam_coords"])
df_merge__signal_p_pfams_close_COGs_latter_1_choords=df_merge__signal_p_pfams_close_COGs_latter_1.merge(df_choords,on=["gene_id","genome_id"],how="left") 

df_dist=pd.read_csv(f"distance_from_cog_pfam_t6ss_core_{name}.txt",header=None,sep=" ",names=["genome_id","gene_id","dist"]) 
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist=df_merge__signal_p_pfams_close_COGs_latter_1_choords.merge(df_dist,on=["gene_id","genome_id"],how="left")
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist['dist'] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist['dist'].replace(10000000000000, -1)


df_chemical_properties=pd.read_csv(f"{name}_set_chemical_properties.csv") 
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties=df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist.merge(df_chemical_properties,on=["gene_id","genome_id"],how="left")


###potentially evolved feature
cores = "T6SS_HCP,PAAR_Motif,VGRG,Phage_GPD"
cores_id="pfam05638,pfam05488,pfam05954"
cores_list = cores.lower().split(",")
def check_struct(d):
    count = 0

    if d.lower() in cores_list:
        count += 1


    return count > 0
def last_core_domain_index(s):
    pfams = str(s).lower().split("_")[:-1]
    #print(pfams)
    cor = [x for x in pfams if check_struct(x)]
    if len(cor) > 0:
        print("debuug",cor)

    if len(cor) != 0:

        i_max = 0
        for each in cor:
            for c in range(pfams.count(each)):
                if (each in pfams[i_max+1:]) and (i_max!=0) :
                    i = pfams.index(each, i_max+1)
                    if i_max < i:
                        i_max = i
                elif (each in pfams[i_max:]) and (i_max==0) and c == 0:
                    i = pfams.index(each, i_max)
                    if i_max < i:
                        i_max = i
                elif (each in pfams[i_max+1:]) and (i_max==0) and c != 0:
                    i = pfams.index(each, i_max+1)
                    if i_max < i:
                        i_max = i
    else:
        i_max = -1
    #print(i_max)
    return i_max
#print(df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["pfam_coord"])
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_index"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["pfam_ids"].apply(last_core_domain_index)
# Removed the problematic line that was corrupting pfam_coords_list:
# complet_data["pfam_coords_list"] = complet_data["pfam_coords_list"].apply(lambda s: str(s).split(",")[:-1])
#complet_data["pfam_coords_list"] = complet_data["pfam_coords_list"].str.rstrip(",") # This line seems incorrect based on data types
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties.to_csv(f"{name}_features.csv")
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_coords"] = [
    a[b] if b >= 0 and b < len(a) else 0
    for a, b in df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties[
        ["pfam_coords_list", "last_core_domain_index"]
    ].to_numpy()
]
# Modified the lambda to robustly extract numeric part and handle non-string types
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_coord"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_coords"].apply(
    lambda x: re.search(r'\d+', str(x).split('..')[-1]).group() if isinstance(x, str) and '..' in x else '0'
)
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["n_term_no_aa"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["sequence_length"] -df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_coord"].astype("int")
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties.loc[df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["n_term_no_aa"]== df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["sequence_length"], "n_term_no_aa"] = 0
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["n_term_no_aa"].apply(lambda s: True if s>100 else False)
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"]  = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"] & df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["struct_pfam_contain"]
print(df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties)
print(df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"].value_counts())
##old
#df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_index"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["pfam_names"].apply(last_core_domain_index)
#df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["pfam_coords_list"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["pfam_coords"].apply(lambda s: str(s).split(",")[:-1])
#df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_coord"] = [a[b] if b >= 0 and b < len(a) else 0 for a, b in df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties[["pfam_coords_list", "last_core_domain_index"]].to_numpy() ]

#df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_coord"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_coord"].apply(lambda x: str(x)[str(x).find("..")+2:] if (str(x) != "nan" and str(x) != "0") else False)
#df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["n_term_no_aa"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["sequence_length"] - df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["last_core_domain_coord"].astype("int")
#df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties.loc[df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["n_term_no_aa"]== df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["sequence_length"], "n_term_no_aa"] = 0
#df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["n_term_no_aa"].apply(lambda s: True if s>100 else False)
#df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"]  = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"] & df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["struct_pfam_contain"]
#df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"]=df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"].astype(int)
#print(df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties)
#print(df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["potentially_evolved"].value_counts())

#%% number of immunity domains close to genes
toxic_pfms = pd.read_csv("toxinome_pfams.csv")
immunity_pfms = toxic_pfms[toxic_pfms["pfam_toxity"] == "immunity"]
immunity_pfms_list = list(immunity_pfms["pfam_real_name"])
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["num_immunity_domains_next_to_gene"] = df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["close_genes_pfams"].astype(str).apply(lambda x: sum([1 if (each in immunity_pfms_list) else 0 for each in x.split(",")[:-1] ]) if (x!="") else 0)
print(df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties["num_immunity_domains_next_to_gene"].value_counts())
df_mix_fix=pd.read_csv(f"{name}_mix_fix.csv")
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties_mix_fix=df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties.merge(df_mix_fix,on=["gene_id","genome_id"],how="left") 
df_merge__signal_p_pfams_close_COGs_latter_1_choords_dist_chemical_properties_mix_fix.to_csv(f"{name}_features.csv")
