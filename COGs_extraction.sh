! #bin/bash
# Check if exactly two arguments are provided
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <arg1> <arg2>"
    exit 1
fi
# Get the arguments (word and txt file whit the genome id space and gene id )
#Second  argument is the str ois/neg
output_file="$2"
#First  argument is the txt file 
txt="$1"

while read line
do
    GENOME=$(echo $line | awk '{print $2}'| sed 's/[^0-9]//g')
    GENE=$(echo $line | awk '{print $1}' )
    echo gene: $GENE 
    if [ ! -f /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*cog* ] #1
    then
        echo case1
        COG=NONE
    else #1
        COG=$(grep $GENE /sci/labs/asafle/alexlevylab/icore-data/IMG/$GENOME/*cog* | awk '{print $10}')
    fi #1
    echo $GENOME $GENE $COG >> $2
done < $1