#!/bin/bash

SCRIPT=$1
SPECIES=$2
GENOME=$3
GFF=$4
NAME=$5
CPUs=$6
MEMORY=$7
PARTITION=$8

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

if [ -z "$PARTITION" ]
then
PARTITION="hive1d"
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

EXCLUDE="bee77,bee81,bee87,bee88,bee93,bee94,bee137,bee139,bee143"
DRAIN=$(sinfo --Node | grep "drain" | cut -d " " -f1 | sort | uniq)

EXCLUDE_NODES=$(cat <(echo "$EXCLUDE") <(grep -v $(echo "$EXCLUDE" | sed "s/,/\\\|/g") <<< $DRAIN) | tr "\n" "," | sed "s/,$//")

cat << EOF > $TEMP/scripts/sbatch_${JOB_NAME}_${BASENAME_GENOME}.sh
#!/bin/bash -l
#SBATCH -p $PARTITION
#SBATCH --exclude=$EXCLUDE_NODES
#SBATCH -n 1
#SBATCH --mem=$MEMORY
#SBATCH --cpus-per-task=$CPUs
##SBATCH --time=$TIME
#SBATCH --output="$TEMP/log/${JOB_NAME}.%A.${BASENAME_GENOME}.${DATE_LOG}.log"
#SBATCH -J $JOB_NAME
### run script

TIME=\$(squeue -h -j \$SLURM_JOB_ID -o "%l")

echo "$JOB_NAME"$'\t'"\$SLURM_JOB_ID"$'\t'"$SPECIES"$'\t'"$GENOME"$'\t'"$(date)"$'\t'"$CPUs"$'\t'"$MEMORY"$'\t'"\$TIME"$'\t'"\$SLURMD_NODENAME"$'\t'"$PARTITION" \
>> $HOME/log/job_table.tbl

echo "Running script $SCRIPT at $(date)"$'\n'
. $SCRIPT_LAUNCH $SPECIES $GENOME $GFF $CPUs $JOB_NAME

sacct -j \$SLURM_JOB_ID --format=user%10,jobname%10,node%10,start%10,end%10,elapsed%10,CPUTime,MaxRS,AllocTRES%32

end_time="$(date)"

sed -i "/\$SLURM_JOB_ID/s/$/\t\$end_time/" $HOME/log/job_table.tbl

#top -u$USER > $HOME/log/top.tbl

EOF

sbatch $TEMP/scripts/sbatch_${JOB_NAME}_${BASENAME_GENOME}.sh

