#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=02_TE_annotation
prefix=""

GENOME_BASENAME=$(basename ${GENOME/.fna.gz/})

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
TE_DIR=$WORKDIR/$STEP$prefix
TEMP=$WORKDIR/tmp/$STEP
#GENOMEFILE_SOURCE=$WORKDIR/00_DATA$prefix/genomelist.tsv.source
GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
SCRIPTS=$HOME/scripts/02_TE_annotation/
PROTEIN_DIR=$WORKDIR/01_QC$prefix/longuest_isoforms/

for dirs in $TE_DIR/ $TEMP/
do
  if [ ! -d "$dirs" ]
  then
	mkdir -p $dirs
  fi
done

#if [ ! -f "$GENOMEFILE_SOURCE" ]
#then
#	echo "Error: $GENOMEFILE_SOURCE is not a file"
#	exit
#fi

if [ -z "$THREADS" ]
then
THREADS=1
fi

#### Options -------------------------------------------------------------------------------------

#OUT_TBL="HiTE.tbl"
#OUT_GFF="HiTE.gff"


BEDTOOLS_PARAM=$(echo "-v -f 0.85 -r -s")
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
# TE filtration
TE_FILTRATION(){
for DIR_OUT in 1_HiTE 2_RM
do

if [ "$DIR_OUT" == "1_HiTE" ]
then
OUT_TBL="HiTE.tbl"
OUT_GFF="HiTE.gff"
elif [ "$DIR_OUT" == "2_RM" ]
then
OUT_TBL="RM.tbl"
OUT_GFF="RM.gff"
fi

if [ ! -d "$TE_DIR/$DIR_OUT/long_iso_filtered/gff/seq_to_remove" ]
then
	mkdir -p $TE_DIR/$DIR_OUT/long_iso_filtered/gff/seq_to_remove
fi

if [ -f "$TE_DIR/$DIR_OUT/$GENOME_BASENAME/$OUT_GFF" ]
then

  echo "Removing TE sequences form proteomes at $(date)."
  UNZ_GFFFASTA

  if [ ! -f "$TE_DIR/$DIR_OUT/long_iso_filtered/$(basename ${INPUT_GEN/.fna/.faa})" ]
  then

  MODULES_LOAD BEDTOOLS

  GFF_LONGISO=$PROTEIN_DIR/gff/${GENOME_BASENAME}.long_iso.gff
  PROTEIN_LONG_ISO=$PROTEIN_DIR/${GENOME_BASENAME}.faa

# removing simple repeats
  grep -v "A-rich\|C-rich\|G-rich\|T-rich\|tRNA\|rRNA\|)n" \
  $TE_DIR/$DIR_OUT/$GENOME_BASENAME/$OUT_GFF \
  > $TE_DIR/$DIR_OUT/$GENOME_BASENAME/${OUT_GFF/.gff/.TE.gff}

# removing TE from gff
  bedtools intersect -a $GFF_LONGISO \
  -b $TE_DIR/$DIR_OUT/$GENOME_BASENAME/${OUT_GFF/.gff/.TE.gff} \
  $BEDTOOLS_PARAM \
  > $TE_DIR/$DIR_OUT/long_iso_filtered/gff/$(basename ${GFF_LONGISO/.gff/.minusTEs.gff})

# grep gene and transcript ID
  grep $'\t'"gene"$'\t'"\|"$'\t'"transcript"$'\t'"\|"$'\t'"mRNA"$'\t' \
  $TE_DIR/$DIR_OUT/long_iso_filtered/gff/$(basename ${GFF_LONGISO/.gff/.minusTEs.gff}) \
  > $TE_DIR/$DIR_OUT/long_iso_filtered/gff/$(basename ${GFF_LONGISO/.gff/.gene.minusTEs.gff})

# Extracting IDs
  sed "s/.*\tID=//;s/;.*//" \
  $TE_DIR/$DIR_OUT/long_iso_filtered/gff/$(basename ${GFF_LONGISO/.gff/.gene.minusTEs.gff}) \
  > $TE_DIR/$DIR_OUT/long_iso_filtered/gff/seq_to_remove/$(basename ${GFF_LONGISO/.gff/.gene.minusTEs.list})

  MODULES_LOAD SEQKIT
# grepping non TE sequences
  seqkit grep -j $THREADS -f \
  $TE_DIR/$DIR_OUT/long_iso_filtered/gff/seq_to_remove/$(basename ${GFF_LONGISO/.gff/.gene.minusTEs.list}) \
  $PROTEIN_LONG_ISO \
  > $TE_DIR/$DIR_OUT/long_iso_filtered/gff/seq_to_remove/$(basename ${INPUT_GEN/.fna/.faa.TE_filtr})

# removing protein rich in ATCG
  for protein_seq in $(grep ">" $PROTEIN_LONG_ISO | sed "s/ .*//;s/>//")
  do 
    seq_size=$(seqkit grep -p $protein_seq $PROTEIN_LONG_ISO | grep -v ">" | wc -c)
    ATCG_size=$(seqkit grep -p $protein_seq $PROTEIN_LONG_ISO | grep -v ">" | grep -o "A\|T\|C\|G" | wc -c)
    if [ "$ATCG_size" -gt "$(expr $seq_size - 10 )" ]
    then
      echo $protein_seq
    fi
  done \
  > $TE_DIR/$DIR_OUT/long_iso_filtered/gff/seq_to_remove/$(basename ${INPUT_GEN/.fna/.ATCG.list})

  seqkit grep -j $THREADS -v -f \
  $TE_DIR/$DIR_OUT/long_iso_filtered/gff/seq_to_remove/$(basename ${INPUT_GEN/.fna/.ATCG.list}) \
  $TE_DIR/$DIR_OUT/long_iso_filtered/gff/seq_to_remove/$(basename ${INPUT_GEN/.fna/.faa.TE_filtr}) \
  > $TE_DIR/$DIR_OUT/long_iso_filtered/$(basename ${INPUT_GEN/.fna/.faa})

  fi
echo "Removing TE sequences form proteomes finished at $(date)."
fi

done
}

### running
TE_FILTRATION