#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=03_Annotation
prefix=""

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

#CLADE=insecta
TE_SOFT="HiTE" #HiTE or RM

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
QC_DIR=$WORKDIR/01_QC$prefix

for OUTPUTS in protein_hymenoptera protein_insecta_unbiased with_RNA_hymenoptera with_RNA_insecta
do
ANNOT_DIR=$WORKDIR/$STEP$prefix/$OUTPUTS/ 
TE_AN_DIR=$WORKDIR/02_TE_annotation$prefix
TEMP=$WORKDIR/tmp/$STEP/
SCRIPTS=$HOME/scripts/03_Genome_annotation


for DIRS in $TEMP $ANNOT_DIR/long_iso/gff $ANNOT_DIR/long_iso/passed $ANNOT_DIR/busco_proteome $ANNOT_DIR/gff_stats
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

DB=$WORKDIR/databases
DB_NAME=hymenoptera
DB_V=odb10

FILTER_THRESHOLD=( 7 5 5 ) # missing fragmented duplicated

BUSCO_PARAM_P=$(echo "-m prot -c $THREADS -f -e 1e-05 -l $DB_NAME --datasets_version $DB_V --download_path $DB/busco --offline")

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
# BUSCO on new proteins
BUSCO_P(){
METHOD="braker3"

OUT=$ANNOT_DIR/$BASENAME_GENOME/${METHOD}_out

MODULES_LOAD AGAT

UNZ_GFFFASTA

if [ -f "$OUT/final_annot.gff" ] && [ -s "$OUT/final_annot.gff" ]
then

  if [ ! -f "$ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa" ] || [ ! -s "$ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa" ]
  then

    echo $'\n'"Extracting longest isoform at $(date)."
    UNZ_GFFFASTA FASTA

    agat_sp_keep_longest_isoform.pl \
    --gff $OUT/final_annot.gff \
    -o $ANNOT_DIR/long_iso/gff/${BASENAME_GENOME}.long_iso.gff

    agat_sp_extract_sequences.pl \
    --gff $ANNOT_DIR/long_iso/gff/${BASENAME_GENOME}.long_iso.gff \
    -f $INPUT_GEN -p \
    -o $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa

    MODULES_LOAD SEQKIT
    seqkit fx2tab $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa | \
    awk 'BEGIN{FS=OFS="\t"} {$3 = gsub("","",$2)}1' | awk 'BEGIN{FS="\t"} {if ($3 < 100000) {print $1}}' | sed "s/ .*//" \
    > $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt
    seqkit grep -f $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt \
    $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa \
    > $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.filtr
    mv $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.filtr \
    $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa
    rm $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt

  fi

  MODULES_LOAD SEQKIT

  seqkit seq -M 100000 $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa \
  > $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.mod
  mv $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.mod \
  $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa

  MODULES_LOAD BUSCO


  if [ ! -f "$ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt" ]
  then
    echo $'\n'"Running BUSCO on proteomes at $(date)."

    busco -i $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa \
    -o ${BASENAME_GENOME} \
    --out_path $ANNOT_DIR/busco_proteome/ \
    $BUSCO_PARAM_P

    for files in $(ls -d $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/*/ | xargs -n1 basename)
    do
      tar czvf \
      $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/${files}.tar.gz \
      $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/${files}/
      rm -r $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/${files}/
    done
  fi


  MISSING_BUSCO=$(grep "C:" $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*M://;s/%.*//")
  DUPLICATED_BUSCO=$(grep "C:" $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*D://;s/%.*//")
  FRAGMENTED_BUSCO=$(grep "C:" $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*F://;s/%.*//")

  if (( $(bc <<<"$MISSING_BUSCO < ${FILTER_THRESHOLD[0]} && $FRAGMENTED_BUSCO < ${FILTER_THRESHOLD[1]} && $DUPLICATED_BUSCO < ${FILTER_THRESHOLD[2]}") ))
  then
    echo ${BASENAME_GENOME} \
    >> $ANNOT_DIR/long_iso/passed/busco_passed.txt
  fi

else
  echo "ERROR: $OUT/final_annot.gff doesn't exist"
fi

}
# AGAT statistics
GFF_STATS(){
METHOD="braker3"

OUT=$ANNOT_DIR/$BASENAME_GENOME/${METHOD}_out

MODULES_LOAD AGAT
NAME="AGAT_STATS"

UNZ_GFFFASTA

if [ -f "$OUT/final_annot.gff" ] && [ -s "$OUT/final_annot.gff" ]
then

  if [ ! -f "$ANNOT_DIR/gff_stats/${BASENAME_GENOME}.txt" ] || [ ! -s "$ANNOT_DIR/gff_stats/${BASENAME_GENOME}.txt" ]
  then

    echo $'\n'"Extracting GFF stats at $(date)."

    agat_sp_statistics.pl \
    --gff $OUT/final_annot.gff \
    -o $ANNOT_DIR/gff_stats/${BASENAME_GENOME}.txt
    echo $'\n'"GFF stats obtained at $(date)."
  else
    echo "Output already exists."
  fi

else
  echo "ERROR: $OUT/final_annot.gff doesn't exist"
fi
}
#### Running commands
GFF_STATS
BUSCO_P

done