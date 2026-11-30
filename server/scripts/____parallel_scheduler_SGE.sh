#!/bin/bash

SCRIPT=$1
SPECIES=$2
GENOME=$3
GFF=$4
NAME=$5
CPUs=$6
MEMORY=$7

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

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
MEMORY="10G"
fi

SCRIPT_PATH=$HOME/scripts
SCRIPT_LAUNCH=$SCRIPT_PATH/$(echo $SCRIPT | sed "s+.*scripts/++")


#MEMORY="50G"
#CUPs=5
TIME="200:00:00"
TMP_MEM=$MEMORY
JOB_NAME=${NAME}
LOG=$HOME/log
DATE_LOG=$(date '+%d-%m-%Y_%H-%M')
TEMP=$HOME/DATA/tmp

if [ ! -d "$TEMP/log" ] || [ ! -d "$TEMP/scripts" ]
then
  mkdir -p $TEMP/log
  mkdir -p $TEMP/scripts
fi

cat << EOF > $TEMP/scripts/qsub_${JOB_NAME}_${BASENAME_GENOME}.sh
#!/bin/bash -l
# Batch script to run a serial job under SGE.
#$ -l h_vmem=$MEMORY
#$ -pe smp $CPUs
#$ -l h_rt=$TIME
#$ -l tmem=$MEMORY
#$ -l tscratch=$TMP_MEM
#$ -N $JOB_NAME
#$ -wd $TEMP/log/
#$ -e $TEMP/log/${JOB_NAME}.${JOB_ID}.${BASENAME_GENOME}.${DATE_LOG}.log.err
#$ -o $TEMP/log/${JOB_NAME}.${JOB_ID}.${BASENAME_GENOME}.${DATE_LOG}.log.out
### run script

echo "$JOB_NAME"$'\t'"$JOB_ID"$'\t'"$SPECIES"$'\t'"$GENOME"$'\t'"$(date)"$'\t'"$CPUs"$'\t'"$MEMORY"$'\t'"$TIME" \
>> $HOME/log/job_table.tbl

echo "Running script $SCRIPT at $(date)"$'\n'
. $SCRIPT_LAUNCH $SPECIES $GENOME $GFF $CPUs $JOB_NAME

EOF

qsub $TEMP/scripts/qsub_${JOB_NAME}_${BASENAME_GENOME}.sh


##$ -l tmem=$MEMORY #hpc
##$ -l tmpfs=$TMP_MEM #myriad
##$ -l tscratch=$TMP_MEM #hpc
