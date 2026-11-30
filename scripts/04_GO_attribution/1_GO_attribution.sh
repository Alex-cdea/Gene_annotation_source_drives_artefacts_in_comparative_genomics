#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=04_GO_annotation
prefix="_rahia" #"_NEW"

GENOME_BASENAME=$(basename ${GENOME/.fna.gz/})
TE_DIR="1_HiTE"
NEW_ANNOT=yes #yes
NEW_ANNOT_DIR="protein_hymenoptera" #"RNAprot_insecta" #"RNAprot_insecta"  #"protein_hymenoptera" #"with_RNA_insecta" #"with_RNA_hymenoptera" #"protein_insecta_unbiased"

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
GO_DIR=$WORKDIR/$STEP$prefix/
TEMP=$WORKDIR/tmp/$STEP
#GENOMEFILE_SOURCE=$WORKDIR/00_DATA$prefix/genomelist.tsv.source
#GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
SCRIPTS=$HOME/scripts/04_GO_attribution

PROTEIN_DIR=$WORKDIR/02_TE_annotation$prefix/$TE_DIR/long_iso_filtered

if [ "$NEW_ANNOT" == "yes" ]
then
GO_DIR=$WORKDIR/$STEP$prefix/$NEW_ANNOT_DIR/
PROTEIN_DIR=$WORKDIR/03_Annotation$prefix/$NEW_ANNOT_DIR/long_iso/merged/
fi

for dirs in $GO_DIR/GO $TEMP/
do
  if [ ! -d "$dirs" ]
  then
	mkdir -p $dirs
  fi
done

if [ -z "$THREADS" ]
then
THREADS=1
fi

#### Options -------------------------------------------------------------------------------------

DB=$WORKDIR/databases/eggnog_5.0/
EGGNOG_MAPPER_PARAM=$(echo "--cpu $THREADS --temp_dir $TEMP") # --target_taxa 50557 #insecta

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
# GO attribution
GO_ATTRIBUTION(){

if [ -f "$PROTEIN_DIR/${GENOME_BASENAME}.faa" ]
then

  MODULES_LOAD EGGNOG_MAPPER

  if [ ! -d "$GO_DIR/${GENOME_BASENAME}" ]
  then
    mkdir -p $GO_DIR/${GENOME_BASENAME}
  fi

  if [ ! -f "$GO_DIR/${GENOME_BASENAME}/${GENOME_BASENAME}.emapper.annotations" ]
  then
    echo "Adding GO terms to proteomes at $(date)."

    emapper.py -m diamond --data_dir $DB \
    -i $PROTEIN_DIR/${GENOME_BASENAME}.faa \
    -o $GO_DIR/${GENOME_BASENAME}/${GENOME_BASENAME} \
    $EGGNOG_MAPPER_PARAM

    cp $GO_DIR/${GENOME_BASENAME}/${GENOME_BASENAME}.emapper.annotations \
    $GO_DIR/GO/${GENOME_BASENAME}.emapper.annotations

    echo "GO attribution finished at $(date)."
  fi
fi
}
### running
GO_ATTRIBUTION
