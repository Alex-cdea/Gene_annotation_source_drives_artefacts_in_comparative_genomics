#!/bin/bash

### Setting variables and directories ----------------------------------------------------------

BUSCOgroup=$1
BUSCOgroupseqpath=$2
BUSCOgroupseq=$3
#echo "$BUSCOgroup $BUSCOgroupseqpath $BUSCOgroupseq"


THREADS=$4
JOB_NAME=$5

STEP=01_QC
prefix="_NEW"

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
QC_DIR=$WORKDIR/$STEP$prefix
PROTEINS=$QC_DIR/longuest_isoforms
GFF_STATS=$QC_DIR/gff_stats
BUSCO_G=$QC_DIR/busco_genome
BUSCO_P=$QC_DIR/busco_proteome
QUAST=$QC_DIR/quast
BLAST_OUT=$QC_DIR/blast_out
INDEX_OUT=$QC_DIR/genome_index
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/01_Quality_control

for DIRS in $QC_DIR/busco_tree/mafft/ $QC_DIR/busco_tree/trimal/ $QC_DIR/busco_tree/iqtree/ $QC_DIR/busco_tree/species_phylogeny/concat_file/
do

if [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done

#### Options -------------------------------------------------------------------------------------

MAXITERATION=100

MAFFT_PARAM=$(echo "--genafpair --maxiterate $MAXITERATION --thread $THREADS --leavegappyregion --retree 2")
TRIMAL_PARAM=$(echo "-automated1") # -gt 0.6
IQTREE_S_PARAM=$(echo "-T $THREADS -m JTT+I+G4")
IQTREE_PARAM=$(echo "-T $THREADS --alrt 1000 -B 1000 -m MFP --merit BIC")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# MAFFT
MAFFT_ALIGN(){
INPUT_M=$1

MODULES_LOAD MAFFT
NAME="MAFFT"

if [ ! -f "$QC_DIR/busco_tree/mafft/${INPUT_M}" ] || [ ! -s "$QC_DIR/busco_tree/mafft/${INPUT_M}" ]
then

echo $'\n'"Running mafft after clustering at $(date)."

mafft \
$MAFFT_PARAM \
$QC_DIR/busco_tree/$INPUT_M \
> $QC_DIR/busco_tree/mafft/${INPUT_M}

echo $'\n'"Mafft finished at $(date)."
fi
}
# trimming --------------------------------------------------------------------------------
TRIMMING_ALIGN(){
INPUT_T=$1

if [ -f "$QC_DIR/busco_tree/mafft/${INPUT_T}" ] && [ -s "$QC_DIR/busco_tree/mafft/${INPUT_T}" ]
then
if [ ! -f "$QC_DIR/busco_tree/trimal/${INPUT_T}" ] || [ ! -s "$QC_DIR/busco_tree/trimal/${INPUT_T}"]
then
MODULES_LOAD TRIMAL

echo "starting trimal alignments at $(date)"
trimal -in $QC_DIR/busco_tree/mafft/${INPUT_T} \
-out $QC_DIR/busco_tree/trimal/${INPUT_T} \
$TRIMAL_PARAM

fi
fi
}
# iqtree 
IQTREE_TREE(){
INPUT_I=$1

if [ -f "$QC_DIR/busco_tree/trimal/${INPUT_I}" ] && [ -s "$QC_DIR/busco_tree/trimal/${INPUT_I}" ]
then
if [ ! -f "$QC_DIR/busco_tree/iqtree/${INPUT_I}.treefile" ] || [ ! -s "$QC_DIR/busco_tree/iqtree/${INPUT_I}.treefile" ]
then
MODULES_LOAD IQTREE
NAME="IQTREE"

echo $'\n'"Running iqtree at $(date)."

iqtree2 -redo -s $QC_DIR/busco_tree/trimal/${INPUT_I} \
--prefix $QC_DIR/busco_tree/iqtree/${INPUT_I} \
$IQTREE_S_PARAM

echo $'\n'"iqtree finished at $(date)."
fi
fi
}


#### COMMANDS
#PARA(){
#INP=$1
#MAFFT_ALIGN $INP
#TRIMMING_ALIGN $INP
#IQTREE_TREE $INP
#}

#for fasta in $(ls -l $QC_DIR/busco_tree/*.fa | sed "s/ \+/\t/g" | awk 'BEGIN{FS=OFS="\t"} {if($5 < 500000){print $9}}' | xargs -n1 basename)
#do
#  while [[ $(jobs -p | wc -l) -ge $THREADS ]]; do
#	sleep 1
#  done
#  PARA $fasta #&
#done
#PID=$!
#wait $PID
#CONCAT_ALIGN
#TREE_GEN_CO_ASTRAL
#TREE_GEN_ML_IQTREE


MAFFT_ALIGN $BUSCOgroupseq
TRIMMING_ALIGN $BUSCOgroupseq
IQTREE_TREE $BUSCOgroupseq