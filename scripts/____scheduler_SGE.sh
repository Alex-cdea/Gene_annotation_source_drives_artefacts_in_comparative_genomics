#!/bin/bash

SCRIPT=$1
NAME=$2
CPUs=$3
MEMORY=$4

if [ -z "$SCRIPT" ]
then
echo "ERROR at $(date): you must provide a script to be executed."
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

SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/$(echo $SCRIPT | sed "s+.*scripts/++")

#MEMORY="10G"
#CPUs=1
TIME="500:00:00"
TMP_MEM="10G"
JOB_NAME=$NAME
LOG=$HOME/log
DATE_LOG=$(date '+%d-%m-%Y_%H-%M')

cat << EOF > $LOG/___qsub_${JOB_NAME}.sh
#!/bin/bash -l
# Batch script to run a serial job under SGE.
#$ -l h_vmem=$MEMORY
#$ -pe smp $CPUs
#$ -l h_rt=$TIME
#$ -l tmem=$MEMORY
#$ -l tscratch=$TMP_MEM
#$ -N $JOB_NAME
#$ -wd $LOG
#$ -e $LOG/${JOB_NAME}.${JOB_ID}.${DATE_LOG}.err
#$ -o $LOG/${JOB_NAME}.${JOB_ID}.${DATE_LOG}.out
### run script

echo "$JOB_NAME"$'\t'"$JOB_ID"$'\t'"$SPECIES"$'\t'"$GENOME"$'\t'"$(date)"$'\t'"$CPUs"$'\t'"$MEMORY"$'\t'"$TIME" \
>> $HOME/log/job_table.tbl

echo "Running script $SCRIPT at $(date)"$'\n'
. $SCRIPT_LAUNCH $CPUs $JOB_NAME

EOF

qsub $LOG/___qsub_${JOB_NAME}.sh

##$ -l tmem=$MEMORY #hpc
##$ -l tmpfs=$TMP_MEM #myriad
##$ -l tscratch=$TMP_MEM #hpc
