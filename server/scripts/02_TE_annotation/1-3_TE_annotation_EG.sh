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
TE_DIR=$WORKDIR/$STEP$prefix/3_EG
TEMP=$WORKDIR/tmp/$STEP
GENOMEFILE_SOURCE=$WORKDIR/00_DATA$prefix/genomelist.tsv.source
GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
SCRIPTS=$HOME/scripts/02_TE_annotation/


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


#### Options -------------------------------------------------------------------------------------

DB_PATH=$WORKDIR/databases/
TE_LIB=$DB_PATH/dfam/dfam38_repeatmasker.metazoa.curated.fa

PASSED=$WORKDIR/01_QC$prefix/busco_passed/busco_genome_passed.csv

#THREADS=5
EG_PARAM=$(echo "-t $THREADS -d yes -e yes -m yes -r arthropoda -l $TE_LIB")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# CLEANUP
TPM_CLEAN(){
rm -r $TEMP/
}
# Unzipping
UNZ_GFFFASTA(){
GFF_FASTA=$1

. $BIN/UNZ_GFFFASTA.sh ${GENOME} ${GFF} ${GFF_FASTA}
}
# HiTe on genomes
TE_ANNOT(){
MODULES_LOAD EARLGREY

UNZ_GFFFASTA

if [ -z "$(grep $(basename $GENOME) $PASSED)" ]
then
echo "WARNING: $(basename $INPUT_GEN) didn't pass thresholds."
#exit
fi

if [ ! -f "$TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.txt" ] || [ ! -s "$TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.txt" ] || [ ! -f "$TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.gff" ] || [ ! -s "$TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.gff" ]
then

  if [ -d "$TE_DIR/$(basename ${INPUT_GEN/.fna/})/" ]
  then
    rm -r $TE_DIR/$(basename ${INPUT_GEN/.fna/})/
  fi

  echo $'\n'"Running earlgrey on genomes at $(date)."

  UNZ_GFFFASTA FASTA
  
  earlGrey \
  -g $INPUT_GEN \
  -s $BASENAME_GENOME \
  -o $TE_DIR/$(basename ${INPUT_GEN/.fna/}) \
  $EG_PARAM

  cp $TE_DIR/$(basename ${INPUT_GEN/.fna/})/$(basename ${INPUT_GEN/.fna/})_EarlGrey/$(basename ${INPUT_GEN/.fna/})_summaryFiles/$(basename ${INPUT_GEN/.fna/}).familyLevelCount.txt \
  $TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.txt
  cp $TE_DIR/$(basename ${INPUT_GEN/.fna/})/$(basename ${INPUT_GEN/.fna/})_EarlGrey/$(basename ${INPUT_GEN/.fna/})_summaryFiles/$(basename ${INPUT_GEN/.fna/}).filteredRepeats.gff \
  $TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.gff

  echo $'\n'"earlgrey on genomes finished at $(date)."
else
  echo "Results already exist."
fi

if [ -f "$TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.txt" ] || [ -s "$TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.txt" ] || [ -f "$TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.gff" ] || [ -s "$TE_DIR/$(basename ${INPUT_GEN/.fna/})/EG.gff" ]
then
  for dirs in $(ls -d $TE_DIR/$(basename ${INPUT_GEN/.fna/})/$(basename ${INPUT_GEN/.fna/})_EarlGrey/*/ | grep -v "summaryFiles" | xargs -n1 basename)
  do
    tar czvf \
    $TE_DIR/$(basename ${INPUT_GEN/.fna/})/$(basename ${INPUT_GEN/.fna/})_EarlGrey/${dirs}.tar.gz \
    $TE_DIR/$(basename ${INPUT_GEN/.fna/})/$(basename ${INPUT_GEN/.fna/})_EarlGrey/$dirs/
    rm -r $TE_DIR/$(basename ${INPUT_GEN/.fna/})/$(basename ${INPUT_GEN/.fna/})_EarlGrey/$dirs
  done
fi
}
#### COMMANDS
TE_ANNOT
TPM_CLEAN
