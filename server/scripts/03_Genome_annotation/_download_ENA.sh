#!/bin/bash

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
ANNOT_DIR=$5

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
TEMP=$WORKDIR/tmp
TRANCRIPTOMEFILE_NCBI=$WORKDIR/transcriptomefile.tsv
TRANCRIPTOMEFILE_ENA=$WORKDIR/transcriptome_listENA.tsv
TRANCRIPTOMEFILE_RDS=$WORKDIR/00_DATA/datasets_RDS_download/transcriptome_list.txt
SCRIPTS=$HOME/scripts/03_Genome_annotation
#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1
do_stack=$2

. $BIN/MODULES_LOAD.sh $to_load $do_stack
}
#### Starting ------------------------------------------------------------------------------------
# downloading RNA seq
ENA_DOWNLOAD(){
sp_name=$(echo $SPECIES | cut -d "_" -f 1,2)

awk -v sp_name="$sp_name" 'BEGIN{FS=OFS="\t"} $1 ~ sp_name{print $2}' \
$TRANCRIPTOMEFILE_ENA \
> $ANNOT_DIR/transcriptomes/${BASENAME_GENOME}_ena.txt

cd $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/

for ena_acc in $(cat $ANNOT_DIR/transcriptomes/${BASENAME_GENOME}_ena.txt)
do
  if [ -z "$(ls $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_*$(basename ${ena_acc/.gz/})*)" ]
  then
    wget $ena_acc
	mv $(basename $ena_acc) ${BASENAME_GENOME}_$(basename $ena_acc)
  fi
done
}
#
ENA_DOWNLOAD