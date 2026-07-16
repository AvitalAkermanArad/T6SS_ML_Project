echo started pulling signal p presence
date
echo started pulling signal p presence >> log.txt
date >> log.txt


while read line
do

  GENOME=$(echo $line | awk '{print $2}')
  GENE=$(echo $line | awk '{print $1}'| sed 's/[^0-9]//g')
  #echo "$GENE $GENOME"
  echo "$GENE $GENOME" >> log.txt

  
  FILE=$(echo /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*signal*)
  if [ ! -f  /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*signalp* ]; then
    echo "$FILE does not exists." >> log.txt

    P='-7'
  else
    echo grep $GENE /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*signalp* >> log.txt
    grep $GENE /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*signalp* >> log.txt

 
    P=$(grep $GENE /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*signalp* | wc -l)
    if [ -z $P ]
    then 
      P='0'
    fi
  fi
  echo $GENOME $GENE $P>> $2
done < $1

echo done
date
