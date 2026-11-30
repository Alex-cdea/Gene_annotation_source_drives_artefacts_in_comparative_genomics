#!/bin/bash

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
ANNOT_DIR=$5

TRANCRIPTOMEFILE=$6
RESERVE=$7

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
TEMP=$WORKDIR/tmp
SCRIPTS=$HOME/scripts/03_Genome_annotation
#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1
do_stack=$2

. $BIN/MODULES_LOAD.sh $to_load $do_stack
}
#### Starting ------------------------------------------------------------------------------------
# downloading RNA seq
NCBI_DOWNLOAD(){

sp_name=$(echo $SPECIES | cut -d "_" -f 1,2 | sed "s/_/ /g")

if [ "$RESERVE" == "no" ]
then
  awk -v sp_name="$sp_name" 'BEGIN{FS=OFS="\t"} {if($1 ~ sp_name && $2 == "FOR_ANNOT"){print $3}}' \
  $TRANCRIPTOMEFILE \
  > $ANNOT_DIR/transcriptomes/${BASENAME_GENOME}_SraAccList.txt
else
  awk -v sp_name="$sp_name" 'BEGIN{FS=OFS="\t"} {if($1 ~ sp_name && $2 == "RESERVE"){print $3}}' \
  $TRANCRIPTOMEFILE \
  > $ANNOT_DIR/transcriptomes/${BASENAME_GENOME}_SraAccList.txt
fi

if [ ! -s "$ANNOT_DIR/transcriptomes/${BASENAME_GENOME}_SraAccList.txt" ]
then
  echo "No transcriptome available"
  exit
fi

cd $ANNOT_DIR/transcriptomes/

MODULES_LOAD SRA-TOOLS

prefetch --option-file $ANNOT_DIR/transcriptomes/${BASENAME_GENOME}_SraAccList.txt

for SRAACC in $(cat $ANNOT_DIR/transcriptomes/${BASENAME_GENOME}_SraAccList.txt)
do
  if [ ! -f "$ANNOT_DIR/transcriptomes/$SRAACC/${SRAACC}.sra" ]
  then
    prefetch ${SRAACC}
  fi
done

for SRAACC in $(cat $ANNOT_DIR/transcriptomes/${BASENAME_GENOME}_SraAccList.txt)
do
#  echo $SRAACC
  if [ -z "$(find $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/ -maxdepth 1 -iname "${BASENAME_GENOME}_*$SRAACC*")" ]
  then
    for SRAFILE in $(find $ANNOT_DIR/transcriptomes/${SRAACC} -name "*.sra" )
    do
#	  echo $SRAFILE
      fasterq-dump --split-files $SRAFILE
    done
  fi
done

for SRAACC in $(cat $ANNOT_DIR/transcriptomes/${BASENAME_GENOME}_SraAccList.txt)
do
  for FQSRAFILE in $(ls $ANNOT_DIR/transcriptomes/ | grep "$SRAACC" | grep ".fastq" | xargs -n1 basename)
  do
  #if [ "$(ls $ANNOT_DIR/transcriptomes/ | grep "$SRAACC" | grep ".fastq" | xargs -n1 basename | wc -l)" -eq 1 ]
  #then
    #mv $ANNOT_DIR/transcriptomes/$FQSRAFILE $ANNOT_DIR/transcriptomes/$(echo ${FQSRAFILE} | sed "s/_.*\./\./")
	#FQSRAFILE=$(echo ${FQSRAFILE} | sed "s/_.*\./\./")
  #fi
    if [ ! -f "$ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_${FQSRAFILE}.gz" ]
    then
      mv $ANNOT_DIR/transcriptomes/$FQSRAFILE \
      $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$FQSRAFILE
      gzip -9 $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$FQSRAFILE
    fi
  done
  if [ ! -z "$(find $ANNOT_DIR/transcriptomes/ -maxdepth 1 -iname "${SRAACC}*")" ]
  then
    echo
    rm -r $ANNOT_DIR/transcriptomes/${SRAACC}*
  fi
done
}
#
NCBI_DOWNLOAD