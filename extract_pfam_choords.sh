echo started pulling data
date
while read line
do

  GENOME=$(echo $line | awk '{print $2}')
  GENE=$(echo $line | awk '{print $1}' | sed 's/[^0-9]//g')
  echo $GENOME $GENE
  PFAMS_COORDS=$(grep $GENE /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*pfam* | awk '//{printf "%s..%s\n", $3, $4}' |tr '\n' '\,' )

  echo $PFAMS_COORDS
  echo $GENOME $GENE $PFAMS_COORDS >> $2

done < $1



date

