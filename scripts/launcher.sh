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
  echo "syntax = launcher.sh -l SLURM -s PATH/SCRIPT/1_STEP.sh -n JOB -t 1 -m 1G -p partition"
  echo "    -l STRING            Scheduler (SLURM or SGE)."
  echo "    -s STRING            Script to be executed."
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
while getopts ":hl:s:n:t:m:p:" option; do
   case $option in
      h) # display Help
         HELP
         exit;;
      l) # SCHEDULER
         SCHEDULER=${OPTARG};;
      s) # SCRIPT
         SCRIPT=${OPTARG};;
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
         echo "Use the syntax = launcher.sh -l SLURM -s PATH/SCRIPT/1_STEP.sh -n JOB -t 1 -m 1G -p hive1d"
         echo "use -h option to print the help page"
         exit 2;;
   esac
done
####################################################

#SCRIPT=$1
#NAME=$2
#CPUs=$3
#MEMORY=$4

if [ -z "$SCRIPT" ]
then
echo "ERROR at $(date): you must provide a script to be executed."
EH
exit
fi

if [ -z "$NAME" ]
then
NAME=$(basename $SCRIPT)
fi

if [ -z "$CPUs" ]
then
CPUs=1
fi

if [ -z "$MEMORY" ]
then
MEMORY=10G
fi

if [ -z "$PARTITION" ]
then
echo "ERROR at $(date): you must precise which partition you want to use."
EH
exit
fi

if [ -z "$SCHEDULER" ]
then
echo "Setting SLURM by default."
SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/____scheduler_SLURM.sh
fi

if [ "$SCHEDULER" == "SLURM" ]
then
SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/____scheduler_SLURM.sh
elif [ "$SCHEDULER" == "SGE" ]
then
SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/____scheduler_SGE.sh
else
echo "Wrong scheduler precised. You can choose SLURM or SGE."
echo "Setting SLURM by default."
SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/____scheduler_SLURM.sh
fi

$SCRIPT_LAUNCH $SCRIPT $NAME $CPUs $MEMORY $PARTITION
