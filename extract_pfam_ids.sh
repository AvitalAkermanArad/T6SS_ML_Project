echo started
date


while read line
do

  GENOME=$(echo $line | awk '{print $2}' | sed 's/[^0-9]//g')
  GENE=$(echo $line | awk '{print $1}' | sed 's/[^0-9]//g')
  #echo $GENOME
  #echo $GENE
  grep $GENE /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*pfam* | awk '{print $9}' |tr '\n' '\,'
  
  PFAMS_ID=$(grep $GENE /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*pfam* | awk '{print $9}' |tr '\n' '\_'|sed 's/_$//')
  PFAMS_names=$(grep $GENE /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*pfam* | awk '{print $10}' |tr '\n' '\_'|sed 's/_$//')
  
  echo $PFAMS_ID
  echo $GENOME $GENE $PFAMS_ID $PFAMS_names >> $2

done < $1

echo done 
