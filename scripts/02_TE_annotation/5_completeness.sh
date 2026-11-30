#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=02_TE_annotation
prefix="_NEW"


BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
TE_DIR=$WORKDIR/$STEP$prefix
TEMP=$WORKDIR/tmp/$STEP
#GENOMEFILE_SOURCE=$WORKDIR/00_DATA$prefix/genomelist.tsv.source
GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
SCRIPTS=$HOME/scripts/02_TE_annotation/
PROTEIN_DIR=$WORKDIR/01_QC/longuest_isoforms/

for dirs in $TE_DIR/ $TEMP/
do
  if [ ! -d "$dirs" ]
  then
	mkdir -p $dirs
  fi
done

#if [ ! -f "$GENOMEFILE_SOURCE" ]
#then
#	echo "Error: $GENOMEFILE_SOURCE is not a file"
#	exit
#fi

if [ -z "$THREADS" ]
then
THREADS=1
fi

#### Options -------------------------------------------------------------------------------------

DB=$WORKDIR/databases
DB_NAME=hymenoptera
DB_V=odb10

FILTER_THRESHOLD=( 10 10 5 ) # missing fragmented duplicated
BUSCO_PARAM_P=$(echo "-m prot -c $THREADS -f -e 1e-03 -l $DB_NAME --datasets_version $DB_V --download_path $DB/busco --offline")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# Unzipping
UNZ_GFFFASTA(){
GFF_FASTA=$1

. $BIN/UNZ_GFFFASTA.sh ${GENOME} ${GFF} ${GFF_FASTA}
}
# TE filtration
PROT_COMPLETE(){
for DIR_OUT in 1_HiTE 2_RM
do

if [ "$DIR_OUT" == "1_HiTE" ]
then
OUT_TBL="HiTE.tbl"
OUT_GFF="HiTE.gff"
elif [ "$DIR_OUT" == "2_RM" ]
then
OUT_TBL="RM.tbl"
OUT_GFF="RM.gff"
fi

for DIRS in $TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome $TE_DIR/$DIR_OUT/long_iso_filtered/passed
do

if [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done


MODULES_LOAD BUSCO

if [ ! -f "$TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt" ]
then
  echo $'\n'"Running BUSCO on proteomes at $(date)."

  busco -i $TE_DIR/$DIR_OUT/long_iso_filtered/${BASENAME_GENOME}.faa \
  -o ${BASENAME_GENOME} \
  --out_path $TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome \
  $BUSCO_PARAM_P

  for files in $(ls -d $TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/*/ | xargs -n1 basename)
  do
    tar czvf \
    $TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/${files}.tar.gz \
    $TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/${files}/
    rm -r $TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/${files}/
  done
  echo "busco finished at $(date)."
fi


MISSING_BUSCO=$(grep "C:" $TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*M://;s/%.*//")
DUPLICATED_BUSCO=$(grep "C:" $TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*D://;s/%.*//")
FRAGMENTED_BUSCO=$(grep "C:" $TE_DIR/$DIR_OUT/long_iso_filtered/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*F://;s/%.*//")

if (( $(bc <<<"$MISSING_BUSCO < ${FILTER_THRESHOLD[0]} && $FRAGMENTED_BUSCO < ${FILTER_THRESHOLD[1]} && $DUPLICATED_BUSCO < ${FILTER_THRESHOLD[2]}") ))
then
  echo ${BASENAME_GENOME} \
  >> $TE_DIR/$DIR_OUT/long_iso_filtered/passed/busco_passed.txt
fi
done
}
### running
PROT_COMPLETE
