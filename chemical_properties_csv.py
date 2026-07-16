#!/usr/bin/env python3

import os
import re
from Bio import SeqIO
import pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import numpy as np
import argparse
from collections import Counter

# Create an ArgumentParser object
parser = argparse.ArgumentParser(description="Process a file and a word.")

# Add arguments
parser.add_argument("file", help="Path to the file")
parser.add_argument("word", help="A word")

# Parse the command-line arguments
args = parser.parse_args()

# Access the values of the arguments
fasta_file_path = args.file
pos_or_neg = args.word



def calc_hyd(fastaseq):
    """
    A function that calculates the hydrophobicity of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: hydropobicty devated by seq length
    """
    hyddic = {'A': 1.80,
             'I': 4.50,
             'L': 3.80,
             'M': 1.90,
             'V': 4.20,
             'F': 2.80,
             'W': -0.90,
             'Y': -1.30,
             'N': -3.50,
             'C': 2.50,
             'Q': -3.50,
             'S': -0.80,
             'T': -0.70,
             'D': -3.50,
             'E': -3.50,
             'R': -4.50,
             'H': -3.20,
             'K': -3.90,
             'G': -0.40,
             'P': -1.60,
              "X":0}   
    running_sum = 0
    unrecognized_characters = 0   
    for i in fastaseq:
        if i in hyddic:
            
            running_sum = running_sum + hyddic[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)

def calc_charge(fastaseq):
    """
    A function that calculates the charge of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: charge devated by seq length
    """
    ch_aa = {'A': 0,
             'I': 0,
             'L': 0,
             'M': 0,
             'V': 0,
             'F': 0,
             'W': 0,
             'Y': 0,
             'N': 0,
             'C': 0,
             'Q': 0,
             'S': 0,
             'T': 0,
             'D': -1,
             'E': -1,
             'R': 1,
             'H': 1,
             'K': 1,
             'G': 0,
             'P': 0,
             "X":0}
    
    
    running_sum = 0
    unrecognized_characters = 0
    for i in fastaseq:
      if i in ch_aa:
            
         running_sum = running_sum + ch_aa[i]
      else:
          unrecognized_characters = unrecognized_characters + 1
          print("unrecognized character!", i)
      return running_sum/len(fastaseq)
        
def calc_mw(fastaseq):
    """
    A function that calculates the molecular weight of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: molecular weight devated by seq length
    """
    mol_w = {'A': 89.1,
           'I': 131.2,
           'L': 131.2,
           'M': 149.2,
           'V': 117.1,
           'F': 165.2,
           'W': 204.2,
           'Y': 181.2,
           'N': 132.1,
           'C': 121.2,
           'Q': 146.2,
           'S': 105.1,
           'T': 119.1,
           'D': 133.1,
           'E': 147.1,
           'R': 174.2,
           'H': 155.2,
           'K': 146.2,
           'G': 75.1,
           'P': 115.1,
           "X":0 }
    
    
    running_sum = 0
    unrecognized_characters = 0
        
    
    for i in fastaseq:
        if i in mol_w:
            
            running_sum = running_sum + mol_w[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)


def calc_aromaty(fastaseq):
    """
    A function that calculates the precents of aromaty amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of aromaty amino acids devated by seq length
    """
    arom_aa = {'A': 0,
             'I': 0,
             'L': 0,
             'M': 0,
             'V': 0,
             'F': 1,
             'W': 1,
             'Y': 1,
             'N': 0,
             'C': 0,
             'Q': 0,
             'S': 0,
             'T': 0,
             'D': 0,
             'E': 0,
             'R': 0,
             'H': 0,
             'K': 0,
             'G': 0,
             'P': 0,
             "X":0}
    
    
    running_sum = 0
    unrecognized_characters = 0
        
    
    for i in fastaseq:
        if i in arom_aa:
            
            running_sum = running_sum + arom_aa[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)
def calc_order(fastaseq):
    """
    A function that calculates the precents of orderd amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of orderd amino acids devated by seq length
    """
    ch_aa = {'A': 1,
             'I': -1,
             'L': -1,
             'M': -1,
             'V': -1,
             'F': -1,
             'W': 0,
             'Y': -1,
             'N': 0,
             'C': -1,
             'Q': 1,
             'S': 1,
             'T': 0,
             'D': 0,
             'E': 1,
             'R': 1,
             'H': 0,
             'K': 1,
             'G': 1,
             'P': 1,
             "X":0}
    
    running_sum = 0
    unrecognized_characters = 0

    for i in fastaseq:
        if i in ch_aa:
            
            running_sum = running_sum + ch_aa[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)

def calc_disorder(fastaseq):
    """
    A function that calculates the precents of disorderd amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of disorderd amino acids devated by seq length
    """
    ch_aa = {'A': 1,
             'I': 0,
             'L': 0,
             'M': 0,
             'V': 0,
             'F': 0,
             'W': 0,
             'Y': 0,
             'N': 0,
             'C': 0,
             'Q': 1,
             'S': 1,
             'T': 0,
             'D': 0,
             'E': 1,
             'R': 1,
             'H': 0,
             'K': 1,
             'G': 1,
             'P': 1,
             "X":0}
    
    running_sum = 0
    unrecognized_characters = 0

    for i in fastaseq:
        if i in ch_aa:
            
            running_sum = running_sum + ch_aa[i]
        else:
            unrecognized_characters = unrecognized_characters + 1
            print("unrecognized character!", i)
    return running_sum/len(fastaseq)



def calc_Alanine(fastaseq):
    """
    A function that calculates the precents of Alanine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Alanine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="A":
            
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Arginine(fastaseq):
    """
    A function that calculates the precents of Arginine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Arginine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="R":  
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Asparagine(fastaseq):
    """
    A function that calculates the precents of Asparagine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Asparagine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="N":      
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Aspartic_acid(fastaseq):
    """
    A function that calculates the precents of Aspartic acid amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Aspartic acid  amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="D":
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)     

def calc_Cysteine(fastaseq):
    """
    A function that calculates the precents of Cysteine acid amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Cysteine acid  amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="C":
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Glutamine(fastaseq):
    """
    A function that calculates the precents of Glutamine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Glutamine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="Q": 
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Glutamic_acid(fastaseq):
    """
    A function that calculates the precents of Glutamine acid amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Glutamine acid amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="E":         
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Glycine(fastaseq):
    """
    A function that calculates the precents of Glycine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Glycine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="G":
            running_sum = running_sum + 1
    return running_sum/len(fastaseq) 


def calc_Histidine(fastaseq):
    """
    A function that calculates the precents of Histidine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Histidine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="H":           
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Isoleucine(fastaseq):
    """
    A function that calculates the precents of Isoleucine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Isoleucine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="I":        
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Leucine(fastaseq):
    """
    A function that calculates the precents of Leucine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Leucine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="L":          
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Lysine(fastaseq):
    """
    A function that calculates the precents of Lysine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Lysine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="K":         
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)     

def calc_Methionine(fastaseq):
    """
    A function that calculates the precents of Methionine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Methionine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="M":        
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Phenylalanine(fastaseq):
    """
    A function that calculates the precents of Phenylalanine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Phenylalanine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="F":          
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Proline(fastaseq):
    """
    A function that calculates the precents of Proline amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Proline amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="P":          
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Serine(fastaseq):
    """
    A function that calculates the precents of Serine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Serine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="S":      
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Threonine(fastaseq):
    """
    A function that calculates the precents of Threonine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Threonine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="T":      
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)  

def calc_Tryptophan(fastaseq):
    """
    A function that calculates the precents of Tryptophan amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Tryptophan amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="W":         
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Tyrosine(fastaseq):
    """
    A function that calculates the precents of Tyrosine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Tyrosine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="Y":
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)

def calc_Valine(fastaseq):
    """
    A function that calculates the precents of Valine amino acids of the protein in its distribution along the length of the protein.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: precents of Valine amino acids devated by seq length
    """
    running_sum = 0
    for i in fastaseq:
        if i =="V": 
            running_sum = running_sum + 1
    return running_sum/len(fastaseq)    

def pi_calc(fastaseq)  :
    """
    A function that calculates the isoelectric point.
    INPUT:
    str : seq of amino acids 
    OUTPUT:
    int: The isoelectric point of the protein
    """
    analysis = ProteinAnalysis(fastaseq)
    isoelectric_point = analysis.isoelectric_point()
    return isoelectric_point

## making the datafream from fasta whit the headers
df = pd.DataFrame(columns=["gene_id","genome_id","sequence","sequence_length","mean_hydrophobicity","mean_charge","mean_mw","mean_aromaty","mean_order","mean_disorder","Alanine","Arginine","Asparagine","Aspartic_acid","Cysteine","Glutamine","Glutamic acid","Glycine","Histidine","Isoleucine","Leucine","Lysine","Methionine","Phenylalanine","Proline","Serine","Threonine","Tryptophan","Tyrosine","Valine","pi"])
records=SeqIO.parse(fasta_file_path ,"fasta")
number=1
for record in records:
    
    header=re.split(r'[ _]', record.description)
    if len(header)>2 :
        gene_id=header[0]+"_"+header[1]
    else :
        gene_id=header[0]
    number=number+1
    print(number)
    df.loc[len(df)] =[gene_id,header[1],str(record.seq),len(str(record.seq)),calc_hyd(record.seq),calc_charge(record.seq),calc_mw(record.seq),calc_aromaty(record.seq),calc_order(record.seq),calc_disorder(record.seq),calc_Alanine(record.seq),calc_Arginine(record.seq),calc_Asparagine(record.seq),calc_Aspartic_acid(record.seq),calc_Cysteine(record.seq),calc_Glutamine(record.seq),calc_Glutamic_acid(record.seq),calc_Glycine(record.seq),calc_Histidine(record.seq),calc_Isoleucine(record.seq),calc_Leucine(record.seq),calc_Lysine(record.seq),calc_Methionine(record.seq),calc_Phenylalanine(record.seq),calc_Proline(record.seq),calc_Serine(record.seq),calc_Threonine(record.seq),calc_Tryptophan(record.seq),calc_Tyrosine(record.seq),calc_Valine(record.seq),pi_calc(record.seq)]

#%% glycine zipper
import re

df["g_zypper"] = df["sequence"].apply(lambda x: len(re.findall("G...G", x[:50]))>0)
df["g_zypper"]=df["g_zypper"].astype(int)
df.to_csv(str(pos_or_neg)+"_set_chemical_properties.csv")
print("done!")
