#!/bin/bash

########### Do not modify the following
#-------------------------------------------------------------------------------------------------------------

####################################################
# Error handler
####################################################
EH() {
# exit when any command fails
set -e
# keep track of the last executed command
trap 'last_command=$current_command; current_command=$BASH_COMMAND' DEBUG
# echo an error message before exiting
trap 'echo "\"${last_command}\" command filed with exit code $?."' EXIT
}
####################################################
# HELP
####################################################
HELP() {
  echo ""
  echo ""
  echo "syntax = parallel_launcher.sh -l SLURM -s PATH/SCRIPT/1_STEP.sh -g PATH/GENOME/list.tsv -n JOB -t 1 -m 1G -p partition"
  echo "    -l STRING            Scheduler (SLURM or SGE)."
  echo "    -s STRING            Script to be executed."
  echo "    -g STRING            Genome file (in the form of dataformat tsv genome output)."
  echo "    -n STRING            Job's name (default is script's name)."
  echo "    -t NUMBER            Number of CPUs (-n 1 by default)."
  echo "    -m NUMBER(M/G/T)     Memory required (-m 10G by default)."
  echo "    -p PARTITION         Name of the partition to use."
  echo "    -h                   Will display this help."
  echo ""
}

####################################################
# Option handler
####################################################
while getopts ":hl:s:g:n:t:m:p:" option; do
   case $option in
      h) # display Help
         HELP
         exit;;
      l) # SCHEDULER
         SCHEDULER=${OPTARG};;
      s) # SCRIPT
         SCRIPT=${OPTARG};;
      g) # GENOMEFILE
         GENOME_FILE=${OPTARG};;
      n) # JOB'S NAME
         NAME=${OPTARG};;
      t) # CPUs
         CPUs=${OPTARG};;
      m) # MEMORY
         MEMORY=${OPTARG};;
      p) # PARTITION
         PARTITION=${OPTARG};;
     \?) # Invalid option
         echo "Error: Invalid option"
         echo "Use the syntax = parallel_launcher.sh -l SLURM -s PATH/SCRIPT/1_STEP.sh -g PATH/GENOME/list.tsv -n JOB -t 1 -m 10G"
         echo "use -h option to print the help page"
         exit 2;;
   esac
done
####################################################

#SCHEDULER=$1
#SCRIPT=$2
#GENOME_FILE=$3
#NAME=$4
#CPUs=$5
#MEMORY=$6


if [ -z "$SCHEDULER" ]
then
echo "Setting SLURM by default."
SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/____parallel_scheduler_SLURM.sh
fi

if [ "$SCHEDULER" == "SLURM" ]
then
SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/____parallel_scheduler_SLURM.sh
elif [ "$SCHEDULER" == "SGE" ]
then
SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/____parallel_scheduler_SGE.sh
else
echo "Wrong scheduler precised. You can choose SLURM or SGE."
echo "Setting SLURM by default."
SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/____parallel_scheduler_SLURM.sh
fi

if [ -z "$SCRIPT" ]
then
echo "Script to execute is missing."
EH
exit
fi

if [ -z "$GENOME_FILE" ]
then
echo "Genome file is missing. Genome file must be in the form of dataformat tsv genome output."
echo "How to generate the genome file"
echo "Example for sharks genomes:"
echo "datasets summary genome taxon 'sharks' --assembly-level chromosome --as-json-lines | dataformat tsv genome"
echo "Then, filter the output in order to have only one line per accession number." 
echo "The ouput can be parsed/filtered/etc, but the column order musn't change."
EH
exit
fi

if [ -z "$PARTITION" ]
then
echo "ERROR at $(date): you must precise which partition you want to use."
EH
exit
fi

#echo $SCHEDULER $SCRIPT $GENOME_FILE $NAME $CPUs $MEMORY

for((LOOP=1;LOOP<=$(grep . $GENOME_FILE | wc -l);LOOP++))
do
SPECIES=$(sed -n "${LOOP}"p $GENOME_FILE | cut -f 1 -d ",")
GENOME=$(sed -n "${LOOP}"p $GENOME_FILE | cut -f 2 -d ",")
GFF=$(sed -n "${LOOP}"p $GENOME_FILE | cut -f 3 -d ",")

if [ -z "$SCRIPT_LAUNCH" ]
then
echo "ERROR"
exit
fi

#echo $SCRIPT_LAUNCH $SCRIPT $SPECIES $GENOME $GFF $NAME $CPUs $MEMORY $PARTITION
$SCRIPT_LAUNCH $SCRIPT $SPECIES $GENOME $GFF $NAME $CPUs $MEMORY $PARTITION

done
