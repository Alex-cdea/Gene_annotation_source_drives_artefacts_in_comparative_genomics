#!/bin/bash

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
ANNOT_DIR=$5

TRANCRIPTOMEFILE=$6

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
RNA_DL_RDS(){
if [ ! -z "$(echo $BASENAME_GENOME | grep "rd0")" ]
then
  MODULES_LOAD SSHPASS
  transcript_list=$(grep $BASENAME_GENOME $TRANCRIPTOMEFILE | cut -f 3)
  for RNA_files in $transcript_list
  do
    if [ ! -f "$ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz/})" ]
    then
      sshpass -f $HOME/config_files/sortmerna.cfg scp ucbtace@rdp-ssh.arc.ucl.ac.uk:$RNA_files \
      $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz})
      #gunzip $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz/})
      if [ ! -z "$(basename ${RNA_files} | grep "_R1_" )" ]
      then
        mv $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz}) \
        $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/_1.fastq.gz})
      elif [ ! -z "$(basename ${RNA_files} | grep "_R2_" )" ]
      then
        mv $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz}) \
        $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/_2.fastq.gz})
      fi
    fi
  done
fi
}
RNA_RDS_RENAME(){
if [ ! -z "$(echo $BASENAME_GENOME | grep "rd0")" ]
then
  transcript_list=$(grep $BASENAME_GENOME $TRANCRIPTOMEFILE | cut -f 3)
  for RNA_files in $transcript_list
  do
    if [ ! -f "$ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz/})" ]
    then
      cp $WORKDIR/00_DATA/datasets_RDS_download/transcriptomes/$(basename $RNA_files) \
      $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz})
      #gunzip $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz/})
      if [ ! -z "$(basename ${RNA_files} | grep "_R1_" )" ]
      then
        mv $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz}) \
        $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/_1.fastq.gz} | sed "s/_R1_/_/")
      elif [ ! -z "$(basename ${RNA_files} | grep "_R2_" )" ]
      then
        mv $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/.fastq.gz}) \
        $ANNOT_DIR/transcriptomes/raw_data/${BASENAME_GENOME}/${BASENAME_GENOME}_$(basename ${RNA_files/.fq.gz/_2.fastq.gz} | sed "s/_R2_/_/")
      fi
    fi
  done
fi
}
#
#RNA_DL_RDS
RNA_RDS_RENAME