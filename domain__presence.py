#!/usr/bin/env python3
import pandas as pd
import argparse

parser = argparse.ArgumentParser(description="Receive values from the user")
parser.add_argument("name_output_file", type=str, help="Output file name")
parser.add_argument("input_file", type=str, help="Input file name")
args = parser.parse_args()
output_file = args.name_output_file
input_file = args.input_file

#fifty most abundant non toxic pfams csv file
abundant_df = pd.read_csv('/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/fifty_most_abundant_non_toxic_pfams_with_enr.csv')
pntd = abundant_df["pfam"].tolist()
pntd = [z.lower() for z in pntd]

##house keeping dommains pfams csv file
house_keeping_df=pd.read_csv('/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/house_keeping_pfams_for_type6_pfamid.csv')
house_keeping = house_keeping_df["pfam_id"].str.lower().tolist()

##strucrural domains pfams csv file
strucrural_domains_df = pd.read_csv('/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/strucrural_domains_type6_validated_by_asaf.csv', encoding='latin1')
cores = strucrural_domains_df["pfam_id"].tolist()

#toxic domains from toxinome txt file 
with open('/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/toxinome_toxic_pfams.txt', 'r') as toxic_list:
    toxic_PF_list = [line.strip() for line in toxic_list]

#eukaryotic like domain csv file 
with open('/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/eukaryotic_like_domains.csv', 'r') as eld_list:
    eld_PF_list = [line.strip() for line in eld_list]

#mobile elemnts 3 files intergated in 1 list
with open('/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/transposon_PF_list', 'r') as transposon_list:
    transposon_PF_list = [line.strip() for line in transposon_list]

with open('/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/plasmid_PF_list', 'r') as plasmid_list:
    plasmid_PF_list = [line.strip() for line in plasmid_list]

with open('/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/phage_PF_list', 'r') as phage_list:
    phage_PF_list = [line.strip() for line in phage_list]

combined_list = transposon_PF_list + plasmid_PF_list + phage_PF_list

#read the input file as data fream
df = pd.read_csv("/sci/labs/asafle/vita_26/insecticidal_proteins/scriprs/t6ss/" + input_file,sep=" ",
                 header=None,
                 names=["genome_id", "gene_id", "pfam_ids", "pfam_names"])


#fifty most abundant non toxic pfams in column popular_non_toxic_domain_presence
df["popular_non_toxic_domain_presence"] = df["pfam_ids"].apply(lambda x: True  if any(pfam in pntd for pfam in str(x).split(',')) else False)
df["popular_non_toxic_domain_presence"] = df["popular_non_toxic_domain_presence"].astype(int)


#house keeping dommains presence in gene
df["house_kp_pfams_presence"] = df["pfam_ids"].apply(lambda x: x in house_keeping)
df["house_kp_pfams_presence"] = df["house_kp_pfams_presence"].astype(int)

#strucrural domains presence in gene

print(cores)
def check_struct_contain(lst):
    if pd.isna(lst):  # handle NaN values
        return False
    items = lst.split(',')  # split the comma-separated string into a list
    for x in items:
        if x.strip().lower() in cores:  # strip spaces around each value
            return True
    return False

df['struct_pfam_contain'] = df['pfam_ids'].apply(check_struct_contain)
df["struct_pfam_contain"] = df["struct_pfam_contain"].astype(int)

#eukaryotic like domain in eld column
df["eld"] = df["pfam_ids"].apply(lambda x: 1 if any(pfam in eld_PF_list for pfam in str(x).split('_')) else 0)
df["eld"] = df["eld"].astype(int)


#toxic presence in gene
df["toxic_domains"] = df["pfam_ids"].apply(lambda x: 1 if any(pfam in toxic_PF_list for pfam in str(x).split('_')) else 0)
df["toxic_domains"] = df["toxic_domains"].astype(int)


#mobile elemnts presence in gene
df["mobile_elemnts"] = df["pfam_ids"].apply(lambda x: 1 if any(pfam in combined_list for pfam in str(x).split('_')) else 0)
df["mobile_elemnts"] = df["mobile_elemnts"].astype(int)
print(df["mobile_elemnts"].value_counts())

df.to_csv(output_file, index=False)
