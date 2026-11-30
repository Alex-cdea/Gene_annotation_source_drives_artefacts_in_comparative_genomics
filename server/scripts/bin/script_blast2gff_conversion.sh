#!/bin/bash
###################################################
## Alex cdea
###################################################
# Help page
###################################################
Help()
{
   # Display Help
   echo
   echo "# For blastx/p/n output to gff annotation file conversion"
   echo "# Make sure that your blastx output is in tabular format (-outfmt \"6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qframe sframe\" blastx option)"
   echo
   echo "Syntax: script_blast2gff_conversion.sh -i input.file -o output.gff [-i|o]"
   echo "options:"
   echo "-i     Input file (in -outfmt 6 format)."
   echo "-o     Output file."
   echo "-b     build gff file on the query or the target. -b QUERY (default) or -b TARGET."
   echo "-h     Print this Help."
   echo
   echo "See you. Alex"
   echo
}
####################################################
# Option handling
####################################################
while getopts ":h:i:o:b:" option; do
   case $option in
      h) # display Help
         Help
         exit;;
      i) # intput
         input=${OPTARG};;
      o) # output
         output=${OPTARG};; 
      b) # build option
         build=${OPTARG};;
     \?) # Invalid option
         echo "Error: Invalid option"
         echo "Use the syntax: script_blast2gff_conversion.sh -i input.file -o output.gff [-i|o]"
         echo "use -h option to print the help page"
         exit;; 
   esac
done
####################################################
# Main program
####################################################
# print help if input and output empty
if [ -z "${input}" ] && [ -z "${output}"  ] ; then
Help
else
# check if the input file exists
if [[ ! -f "${input}" ]]; then
echo "Error: ${input} is not a file or does not exist."
echo ""
Help
else
# check build option
if [[ ! -z "${build}" ]] && [[ "${build}" != "QUERY" ]] && [[ "${build}" != "TARGET" ]] ; then
echo "Error: you have not specified a correct build option."
echo ""
Help
exit
elif [[ "${build}" == "TARGET" ]] ; then
SEQ_col="2"
START_col="9"
END_col="10"
ID_col="1"
FRAME_col="14"
elif [[ "${build}" == "QUERY" ]] || [[ -z "${build}" ]] ; then
SEQ_col="1"
START_col="7"
END_col="8"
ID_col="2"
FRAME_col="13"
fi

#####################################################
# Aborts if it finds an error
#####################################################
abort()
{
echo >&2 '
###########
# Aborted 
###########
'
echo "An error occured"
echo "please check your input format"
echo ""
Help >&2

exit 1
}

trap 'abort' 0
set -e # Any subsequent(*) commands which fail will cause the shell script to exit immediately
#########################################################
# Build gff file
#########################################################
echo "Please, make sure that your blastx output is in tabular format (-outfmt \"6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qframe sframe\" blastx option)"
ID_query=$(cut -f $SEQ_col $input)
METHOD=$(for ((i=1; i<=$(wc -l $input | cut -d " " -f 1); i++)); do echo "BLAST" ; done)
NATURE=$(for ((i=1; i<=$(wc -l $input | cut -d " " -f 1); i++)); do echo "match" ; done)
#######
START=$(for(( i=1; i<=$(wc -l $input | cut -d " " -f 1); i++ )); do 
COL7=$(cut -f $START_col $input | sed -n "$i"p) 
COL8=$(cut -f $END_col $input | sed -n "$i"p) 
if [ "$COL7" -lt "$COL8" ] ; then 
echo $COL7 
elif  [ "$COL7" -gt "$COL8" ] ; then 
echo $COL8 
else 
echo "Error" 
fi
done)
#######
END=$(for(( i=1; i<=$(wc -l $input | cut -d " " -f 1); i++ )); do 
COL7=$(cut -f $START_col $input | sed -n "$i"p)
COL8=$(cut -f $END_col $input | sed -n "$i"p)
if [ "$COL7" -gt "$COL8" ]; then
echo $COL7
elif  [ "$COL7" -lt "$COL8" ]; then
echo $COL8
else
echo "Error"
fi
done)
#######
EVALUE=$(cut -f 11 $input)
STRAND=$(awk -v start=$START_col -v end=$END_col '{ if ($start < $end) print "+" ; else print "-" }' $input)
#FRAME=$(for ((i=1;i<=`wc -l $input | cut -d" " -f1`;i++)); do echo "." ; done)
FRAME=$(awk -v frame=$FRAME_col '{if ($frame == "1" || $frame == "-1") {print "0"} else if ($frame == "2" || $frame == "-2") {print "1"} else if ($frame == "3" || $frame == "-3") {print "2"} else if ($frame == "" ) {print "."}}' $input)
ID_subject=$(awk -v name=$ID_col '{print"name="$name}' $input)
HEADER=$(echo "##gff")

######################################
# gff file creation
######################################
echo $HEADER > ${output}
paste <(echo "$ID_query") <(echo "$METHOD") <(echo "$NATURE") <(echo "$START") <(echo "$END") <(echo "$EVALUE") <(echo "$STRAND") <(echo "$FRAME") <(echo "$ID_subject") >> ${output}

trap : 0
echo "# Done"
fi
fi