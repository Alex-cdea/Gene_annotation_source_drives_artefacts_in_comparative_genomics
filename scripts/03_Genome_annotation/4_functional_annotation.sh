#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

echo "Starting on $(hostname)"$'\n'

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=03_Annotation
prefix="_NEW"

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

#CLADE=insecta
INPUT_ANNOT="RNAprot_insecta"
TE_SOFT="HiTE" #HiTE or RM

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
QC_DIR=$WORKDIR/01_QC$prefix
ANNOT_DIR=$WORKDIR/$STEP$prefix/$INPUT_ANNOT/  #$WORKDIR/$STEP$prefix/with_RNA_${CLADE}/ #$WORKDIR/$STEP$prefix/RNAprot_${CLADE}/
TE_AN_DIR=$WORKDIR/02_TE_annotation$prefix
TEMP=$WORKDIR/tmp
SCRIPTS=$HOME/scripts/03_Genome_annotation


for DIRS in $ANNOT_DIR/long_iso/func/gff
do
  if [ ! -d "$DIRS" ]
  then
    mkdir -p $DIRS
  fi
done

if [ "$TE_SOFT" == "HiTE" ]
then
  TE_DIR=$TE_AN_DIR/1_HiTE/
elif [ "$TE_SOFT" == "RM" ]
then
  TE_DIR=$TE_AN_DIR/2_RM/
fi

#### Options -------------------------------------------------------------------------------------

METHOD="braker3"

SWISS_PROT=$WORKDIR/databases/SWISSprot_UniProt/swissprot_reviewed_AND_insect_virus.fasta
OUT=$ANNOT_DIR/$BASENAME_GENOME/${METHOD}_out

INTERPROSCAN=interproscan.sh

INTERPROSCAN_PARAM=$(echo "--goterms -ms 300 -T $TEMP")
BLAST_PARAM=$(echo "-outfmt 6 -evalue 1e-5 -num_threads $THREADS -max_hsps 5")
AGAT_PARAM=$(echo "--be 1e-5")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1
do_stack=$2

. $BIN/MODULES_LOAD.sh $to_load $do_stack
}
#### Starting ------------------------------------------------------------------------------------
# CLEANUP
TPM_CLEAN(){
rm $TEMP/$(basename ${GENOME/.fna.gz/})*
rm $TEMP/scripts/sbatch_${JOB_NAME}*.${BASENAME_GENOME}.*.sh
}
# Unzipping
UNZ_GFFFASTA(){
GFF_FASTA=$1

. $BIN/UNZ_GFFFASTA.sh ${GENOME} ${GFF} ${GFF_FASTA}
}
# exctract protein sequences
PROT_EXTRACT(){
MODULES_LOAD AGAT

UNZ_GFFFASTA

if [ ! -f "$ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa" ] || [ ! -s "$ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa" ]
  then

    echo $'\n'"Extracting longest isoform at $(date)."

    UNZ_GFFFASTA FASTA

#    agat_sp_keep_longest_isoform.pl \
#    --gff $OUT/final_annot.gff \
#    -o $ANNOT_DIR/long_iso/gff/${BASENAME_GENOME}.long_iso.gff

    agat_sp_extract_sequences.pl \
    --gff $ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.long_iso.gff \
    -f $INPUT_GEN -p \
    -o $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa

    #MODULES_LOAD SEQKIT
    #seqkit fx2tab $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa | \
    #awk 'BEGIN{FS=OFS="\t"} {$3 = gsub("","",$2)}1' | awk 'BEGIN{FS="\t"} {if ($3 < 100000) {print $1}}' | sed "s/ .*//" \
    #> $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt
    #seqkit grep -f $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt \
    #$ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa \
    #> $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.filtr
    #mv $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.filtr \
    #$ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa
    #rm $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt

    MODULES_LOAD SEQKIT

    seqkit seq -M 100000 $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa \
    > $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa.mod
    mv $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa.mod \
    $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa

fi
}
# functional annotation interproscan
FUNCT_ANNOT(){

if [ ! -f "$ANNOT_DIR/long_iso/interpro/${BASENAME_GENOME}.faa" ]
then
  sed "s/\*//g" $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa \
  > $ANNOT_DIR/long_iso/interpro/${BASENAME_GENOME}.faa
fi

echo $'\n'"Functional annotation at $(date)."

MODULES_LOAD INTERPROSCAN

if [ ! -d "$OUT/interproscan/1_interproscan/" ]
then
  mkdir -p $OUT/interproscan/1_interproscan/
  mkdir -p $OUT/interproscan/2_interproscan/
fi

if [ ! -f "$(readlink -f $OUT)/interproscan/2_interproscan/${BASENAME_GENOME}.faa.gff3" ]
then
  $INTERPROSCAN \
  -appl Pfam -t p -f GFF3 -f TSV \
  -i $(readlink -f $ANNOT_DIR/long_iso/interpro)/${BASENAME_GENOME}.faa \
  -b $(readlink -f $OUT)/interproscan/1_interproscan/ \
  $INTERPROSCAN_PARAM

  $INTERPROSCAN \
  -t p -f GFF3 -f TSV \
  -i $(readlink -f $ANNOT_DIR/long_iso/interpro)/${BASENAME_GENOME}.faa \
  -b $(readlink -f $OUT)/interproscan/2_interproscan/ \
  $INTERPROSCAN_PARAM
fi

echo "Genome annotation finished at $(date)."

}
# blast swissprot annotation
BLAST_SWISSP(){

echo "Starting blast for functional annotation at $(date)."

if [ ! -f "$OUT/blast/${BASENAME_GENOME}.tbl" ] || [ ! -s "$OUT/blast/${BASENAME_GENOME}.tbl" ]
then
  MODULES_LOAD NCBI-BLAST

  if [ ! -d "$OUT/blast/" ]
  then
    mkdir -p $OUT/blast/
  fi

  if [ "$(ls $(dirname $SWISS_PROT)/swissprot* | wc -l)" -eq 0 ]
	then
      makeblastdb -in $SWISS_PROT \
	  -parse_seqids -blastdb_version 5 \
	  -title "swissprot" -dbtype prot \
      -out $(dirname $SWISS_PROT)/swissprot
  fi

  blastp -query $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa \
  -db $(dirname $SWISS_PROT)/swissprot \
  $BLAST_PARAM \
  -out $OUT/blast/${BASENAME_GENOME}.tbl

  echo "Blast finished at $(date)."

else
  echo "$OUT/blast/${BASENAME_GENOME}.tbl already exists."
fi
}
# combine annotations
COMB_ANNOT(){

echo "Merging functional annotations at $(date)."

if [ ! -f "${SWISS_PROT}.agat" ]
then
  sed "/>/s/>.*|\(.*|\)/>\1/;/>/s/|[_a-zA-Z0-9]\+ / /" \
  $SWISS_PROT \
  > ${SWISS_PROT}.agat
fi

MODULES_LOAD AGAT

agat_sp_manage_functional_annotation.pl -f $ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.long_iso.gff \
-i $(readlink -f $OUT)/interproscan/2_interproscan/${BASENAME_GENOME}.faa.tsv \
-b $OUT/blast/${BASENAME_GENOME}.tbl \
-db ${SWISS_PROT}.agat \
$AGAT_PARAM \
-o $(readlink -f $OUT)/interproscan/2_interproscan/merged/

cp $(readlink -f $OUT)/interproscan/2_interproscan/merged/${BASENAME_GENOME}.long_iso.gff \
$ANNOT_DIR/long_iso/func/gff/${BASENAME_GENOME}.gff

rm -r $(readlink -f $OUT)/interproscan/2_interproscan/merged/

}
#### Running commands
if [ -f "$ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.long_iso.gff" ] && [ -s "$ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.long_iso.gff" ]
then
  PROT_EXTRACT
  FUNCT_ANNOT
  BLAST_SWISSP
  COMB_ANNOT
else
  echo "ERROR: $OUT/final_annot.gff doesn't exist"
fi
#TPM_CLEAN
