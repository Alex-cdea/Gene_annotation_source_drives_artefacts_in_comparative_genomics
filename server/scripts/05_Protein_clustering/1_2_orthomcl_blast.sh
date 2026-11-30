#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

SEQ_NUM=$1
SEQ_PATH=$2
SEQ_OUT=$3
THREADS=$4
JOB_NAME=$5

STEP=05_Protein_clustering
prefix="_NEW"

NEW_ANNOT=yes
PROGRAM=orthomcl
TE_DIR="1_HiTE"
ANNOT_DIR="RNAprot_insecta" #"with_RNA_insecta" #protein_hymenoptera  protein_insecta_unbiased  with_RNA_hymenoptera  with_RNA_insecta

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
CLUST_DIR=$WORKDIR/$STEP$prefix/
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/05_Protein_clustering

if [ "$NEW_ANNOT" == "yes" ]
then
PROTEIN_DIR=$WORKDIR/03_Annotation$prefix/$ANNOT_DIR/long_iso/
CLUST_DIR=$WORKDIR/$STEP$prefix/$ANNOT_DIR
elif [ "$NEW_ANNOT" == "no" ]
then
PROTEIN_DIR=$WORKDIR/02_TE_annotation$prefix/$TE_DIR/long_iso_filtered/
fi

PASSED=${PROTEIN_DIR}/passed/busco_passed.txt

for dirs in $CLUST_DIR/$PROGRAM $TEMP/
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

REDO="no" # yes no

SEQ_RANGE=$(seq 1 0.5 6)
ORTHOMCL_CONFIG_FILE=$HOME/config_files/orthomcl.config.template

TAX=$WORKDIR/FAM_taxonomy_full.tsv

HOST_NAME=$(grep "dbConnectString=" $ORTHOMCL_CONFIG_FILE | cut -d ":" -f4)
USER_NAME=$(grep "dbLogin=" $ORTHOMCL_CONFIG_FILE | cut -d "=" -f2)
DB_NAME=$(grep "dbConnectString=" $ORTHOMCL_CONFIG_FILE | cut -d ":" -f3)
PASSWORD_MYSQL=$(grep "dbPassword=" $ORTHOMCL_CONFIG_FILE | cut -d "=" -f2)

ORTHOMCL_PARAM=$(echo "--cpu $THREADS --temp_dir $TEMP")
BLAST_PARAM_ORTHOMCL=$(echo "-outfmt 6 -num_threads $THREADS")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# blast
CLUSTERING_ORTHOMCL_BLAST(){

MODULES_LOAD SEQKIT

seqkit grep \
-f <(grep "${SEQ_NUM}|" $CLUST_DIR/$PROGRAM/filterfasta/goodProteins.fasta | sed "s/>//") \
$CLUST_DIR/$PROGRAM/filterfasta/goodProteins.fasta \
> $CLUST_DIR/$PROGRAM/filterfasta/goodProteins_${SEQ_NUM}.fasta

MODULES_LOAD NCBI-BLAST

echo "Starting blastp all-vs-all at $(date)"
blastp -query $CLUST_DIR/$PROGRAM/filterfasta/goodProteins_${SEQ_NUM}.fasta \
-db $CLUST_DIR/$PROGRAM/blastdb/goodProteins \
$BLAST_PARAM_ORTHOMCL \
-out $SEQ_OUT

echo "Blast finished at $(date)."

}
### running
CLUSTERING_ORTHOMCL_BLAST