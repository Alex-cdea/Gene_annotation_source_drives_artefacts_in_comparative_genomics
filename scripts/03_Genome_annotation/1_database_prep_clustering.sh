#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=03_Annotation

prefix="_NEW"

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/

QC_DIR=$WORKDIR/01_QC$prefix
ANNOT_DIR=$WORKDIR/$STEP$prefix
TEMP=$WORKDIR/tmp/$STEP
GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
SCRIPTS=$HOME/scripts/03_Genome_annotation

if [ ! -d "$ANNOT_DIR" ]
then
        mkdir -p $ANNOT_DIR
fi

if [ ! -f "$GENOMEFILE" ]
then
        echo "Error: $GENOMEFILE is not a file"
        exit
fi

if [ -z "$THREADS" ]
then
THREADS=1
fi


#### Options -------------------------------------------------------------------------------------

DB=$WORKDIR/databases
TAXA="Hymenoptera"

PROT_DB=$DB/hymenoptera_genomes/Hymenoptera_protein.faa
RNA_DB=$DB/hymenoptera_genomes/Hymenoptera_rna.fna

export BLASTDB=$NT_DB:$NR_DB

#THREADS=5
CDHIT_PARAM=$(echo "-c 0.9 -n 5 -T $THREADS -M 50000")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# list RNAseq data
RNA_DATA(){
echo "listing RNAseq archives at $(date)."

MODULES_LOAD ENTREZ-DIRECT

if [ ! -f "$ANNOT_DIR/transcriptomefile_${TAXA}.csv" ]
then
  esearch -db SRA \
  -query "${TAXA}[Organism] AND biomol rna[Properties]" | \
  efetch -format runinfo \
  > $ANNOT_DIR/transcriptomefile_${TAXA}.csv
fi

cut -f70 $GENOMEFILE | \
awk 'BEGIN{FS=OFS="\t"} split($1,a," ") {print a[1] " " a[2], a[1]}' | \
sort | uniq \
> $ANNOT_DIR/list_genome_sp.txt


: > $ANNOT_DIR/missing_species_RNA.txt
for species in $(sed "s/ /_/g" $ANNOT_DIR/list_genome_sp.txt | cut -f1 | cut -d "_" -f1,2 | sort | uniq )
do
  sp=$(echo "$species" | sed "s/_/ /g" )
  awk -v SP="$sp" 'BEGIN{FS=OFS=","} {if($29 ~ SP) {print $0}}' \
  $ANNOT_DIR/transcriptomefile_${TAXA}.csv | \
  grep -v "METATRANSCRIPTOMIC\|VIRAL RNA" | tr ',' '\t' | \
  sort -k16,16 -k7,7nr | head -10 | awk -v SP="$sp" 'BEGIN{FS=OFS="\t"} NR <= 3 {print SP, "FOR_ANNOT", $0; next} {print SP, "RESERVE", $0}' \
  > $ANNOT_DIR/transcriptomefile_${TAXA}_${species}.tsv
  if [ ! -s "$ANNOT_DIR/transcriptomefile_${TAXA}_${species}.tsv" ]
  then
    genus=$(echo "$species" | cut -d "_" -f1)
    awk -v SP="$genus" 'BEGIN{FS=OFS=","} {if($29 ~ SP) {print $0}}' \
    $ANNOT_DIR/transcriptomefile_${TAXA}.csv | \
    grep -v "METATRANSCRIPTOMIC\|VIRAL RNA" | tr ',' '\t' | \
	sort -k16,16 -k7,7nr | head -10 | awk -v SP="$sp" 'BEGIN{FS=OFS="\t"} NR <= 3 {print SP, "FOR_ANNOT", $0; next} {print SP, "RESERVE", $0}' \
    > $ANNOT_DIR/transcriptomefile_${TAXA}_${species}.tsv
	if [ ! -s "$ANNOT_DIR/transcriptomefile_${TAXA}_${species}.tsv" ]
	then
	  echo "$species" >> $ANNOT_DIR/missing_species_RNA.txt
	  continue
	fi
  fi
done


cat $ANNOT_DIR/transcriptomefile_${TAXA}_*.tsv \
> $ANNOT_DIR/transcriptomefile_forannot.tsv
rm $ANNOT_DIR/transcriptomefile_${TAXA}_*.tsv

echo "listing RNAseq archives finished at $(date)."

}
# CDHIT on databases
CD_HIT_CLUSTERING(){

MODULES_LOAD CDHIT

if [ ! -f "${PROT_DB}.clustered.faa" ] || [ ! -f "${RNA_DB}.clustered.fna" ]
then

  echo "Running CD-HIT at $(date)."

  if [ ! -f "${PROT_DB}.clustered.faa" ]
  then
    cd-hit -i $PROT_DB \
    -o ${PROT_DB}.clustered.faa \
    $CDHIT_PARAM
  fi

  if [ ! -f "${RNA_DB}.clustered.fna" ]
  then
    cd-hit-est -i $RNA_DB \
    -o ${RNA_DB}.clustered.fna \
    $CDHIT_PARAM
  fi

  echo "CD-HIT finished at $(date)."
fi
}

#### Running commands
RNA_DATA
#CD_HIT_CLUSTERING

