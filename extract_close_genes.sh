#!/bin/bash
echo started pulling data for duf4157 up down
date

while read line
do
  
  GENOME=$(echo $line | awk '{print $2}')
  GENE=$(echo $line | awk '{print $1}' | sed 's/[^0-9]//g')
  echo "$GENOME $GENE"
  echo grep $GENE -A 1 -B 1 /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*gff* | awk '{print $9}' | sed 's/\;/\t/g' | sed 's/ID=//g' | awk '{print $1}' | grep -v $GENE | tr '\n' '\|' | sed 's/.$//g' 
  grep $GENE -A 1 -B 1 /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*gff* | awk '{print $9}' | sed 's/\;/\t/g' | sed 's/ID=//g' | awk '{print $1}' | grep -v $GENE | tr '\n' '\|' | sed 's/.$//g' >> log.txt
  UPDOWN=$(grep $GENE -A 1 -B 1 /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*gff* | awk '{print $9}' | sed 's/\;/\t/g' | sed 's/ID=//g' | awk '{print $1}' | grep -v $GENE | tr '\n' '\|' | sed 's/.$//g')
  echo $UPDOWN >> log.txt
  if [ ! -f /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*pfam* ]
  then
    echo "file /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*pfam* not found" >> log.txt
    NUM_DUF_UPD='-7'
  else
    grep -E $UPDOWN /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*pfam* | awk '{print $10}' |tr '\n' '\,'
    PRODUCT=$(grep -E $UPDOWN /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*gff* | awk -F 'product=' '{print $2}'|tr '\n' '\,' ) 
    echo $PRODUCT
    DOMAINS_UP_DOWN=$(grep -E $UPDOWN /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*pfam* | awk '{print $10}' |tr '\n' '\,')
  echo $DOMAINS_UP_DOWN
  fi
  if [ -z "$DOMAINS_UP_DOWN" ]
  then 
    DOMAINS_UP_DOWN='0'
  fi
  echo $GENOME $GENE $DOMAINS_UP_DOWN >> $2
  

done < $1

echo done
date
