#!/bin/bash

#echo "Starting on $(hostname)"$'\n'

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

SCRIPTS=$HOME/scripts/03_Genome_annotation

METHOD="rnaprot_minus_order" #"rnaprot_order" #"rnaprot_minus_order"

case $METHOD in
  "prot_order")
  . $SCRIPTS/_2_Genome_annotation_PROTfam.sh $SPECIES $GENOME $GFF $THREADS $JOB_NAME
  ;;
  "prot_minus_order")
  . $SCRIPTS/_3_Genome_annotation_PROTclass.sh $SPECIES $GENOME $GFF $THREADS $JOB_NAME
  ;;
  "rnaprot_order")
  . $SCRIPTS/_4_Genome_annotation_withRNA_PROTfam.sh $SPECIES $GENOME $GFF $THREADS $JOB_NAME
  ;;
  "rnaprot_minus_order")
  . $SCRIPTS/_5_Genome_annotation_withRNA_PROTclass.sh $SPECIES $GENOME $GFF $THREADS $JOB_NAME
  ;;
esac