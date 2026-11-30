#!/usr/bin/env bash

#set -euo pipefail
#trap 's=$?; echo >&2 "$0: Error on line "$LINENO": $BASH_COMMAND"; $s' ERR

### Setting variables and directories ------------------------------------------------------------

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=01_QC
prefix="_NEW"

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
QC_DIR=$WORKDIR/$STEP$prefix
PROTEINS=$QC_DIR/longuest_isoforms
GFF_STATS=$QC_DIR/gff_stats
BUSCO_G=$QC_DIR/busco_genome
BUSCO_P=$QC_DIR/busco_proteome
QUAST=$QC_DIR/quast
BLAST_OUT=$QC_DIR/blast_out
MINIMAP_OUT=$QC_DIR/minimap_out
INDEX_OUT=$QC_DIR/genome_index
TEMP=$WORKDIR/tmp/$STEP
FAM_LIST=$WORKDIR/FAM_taxonomy_full.tsv
SCRIPTS=$HOME/scripts/01_Quality_control

for DIRS in $MINIMAP_OUT/ $TEMP/
do

if [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done

#### Options -------------------------------------------------------------------------------------

DB=$WORKDIR/databases
DB_NAME=hymenoptera
DB_V=odb10

CHUNCK_SIZE=1000

SIZE_CUTOFF=300000

MINIMAP_PARAM=$(echo "-PD -k19 -w19 -m200 -t$THREADS")
BUSCO_PARAM_G=$(echo "-m geno -c $THREADS -f -e 1e-03 --metaeuk -l $DB_NAME --datasets_version $DB_V --download_path $DB/busco")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1
do_stack=$2

. $BIN/MODULES_LOAD.sh $to_load $do_stack
}
#### Starting ------------------------------------------------------------------------------------
# CLEANUP
TPM_CLEAN(){
rm -r $TEMP/
}
# Unzipping
UNZ_GFFFASTA(){
GFF_FASTA=$1

. $BIN/UNZ_GFFFASTA.sh ${GENOME} ${GFF} ${GFF_FASTA}
}

# Contamination
#blastn
DUP_MINIMAP(){
NAME="MINIMAP"

UNZ_GFFFASTA

echo $'\n'"Checking duplicated contigs at $(date)."

if [ ! -d "$MINIMAP_OUT/$BASENAME_GENOME" ]
then
  mkdir -p $MINIMAP_OUT/$BASENAME_GENOME
fi

if [ ! -f "$MINIMAP_OUT/$BASENAME_GENOME/minimap.paf" ]
then

  UNZ_GFFFASTA FASTA

  MODULES_LOAD SEQKIT

  seqkit sliding -g -s $CHUNCK_SIZE -W $CHUNCK_SIZE \
  $INPUT_GEN -o $MINIMAP_OUT/$BASENAME_GENOME/chunks.fa

  MODULES_LOAD MINIMAP

  minimap2 \
  $MINIMAP_PARAM \
  $INPUT_GEN \
  $INPUT_GEN \
  > $MINIMAP_OUT/$BASENAME_GENOME/minimap.paf
  #$MINIMAP_OUT/$BASENAME_GENOME/chunks.fa \
  
  MODULES_LOAD R

  Rscript --no-save $SCRIPTS/_dotplots.r \
  $MINIMAP_OUT/$BASENAME_GENOME/minimap.paf
fi

echo $'\n'"Duplication check finished at $(date)."
}
# remove dup
REV_DUP(){
NAME="removedup"

UNZ_GFFFASTA

echo $'\n'"Removing duplicates at $(date)."

if [ ! -f "$MINIMAP_OUT/$BASENAME_GENOME/$(basename $INPUT_GEN)" ]
then

  UNZ_GFFFASTA FASTA

  awk 'BEGIN{FS=OFS="\t"} {if($3 > $4){print $1,$2,$4,$3,$5,$6,$7,$8,$9,$10,$11,$12} else{print $0}}' \
  $MINIMAP_OUT/$BASENAME_GENOME/minimap.paf | \
  awk 'BEGIN{FS=OFS="\t"} {if($8 > $9){print $1,$2,$4,$3,$5,$6,$7,$9,$8,$10,$11,$12} else{print $0}}' | \
  awk 'BEGIN{FS=OFS="\t"} {if($3 != $8 && $4 != $9){print $1,$3,$4,$6,$8,$9,$12}}' | \
  awk 'BEGIN{FS=OFS="\t"} {if($1 != $4 || ($2 > $6 || $3 < $5 )){print $0}}' | \
  awk 'BEGIN{FS=OFS="\t"} {$8 = $3-$2; $9=$6-$5}1' | \
  awk 'NR % 2 == 0' | \
  awk -v sizecutoff="$SIZE_CUTOFF" 'BEGIN{FS=OFS="\t"} {if($8 > sizecutoff && $9 > sizecutoff ){print $0}}' \
  > $MINIMAP_OUT/$BASENAME_GENOME/dup_seq.txt

  MODULES_LOAD BEDTOOLS

  bedtools maskfasta \
  -fi $INPUT_GEN \
  -bed <(cut -f 4-6 $MINIMAP_OUT/$BASENAME_GENOME/dup_seq.txt) \
  -fo $MINIMAP_OUT/$BASENAME_GENOME/$(basename $INPUT_GEN)
fi

echo "Duplicates removed at $(date)."
}
# busco
BUSCO_COMP(){
NAME="BUSCO"

UNZ_GFFFASTA

echo $'\n'"Checking completeness at $(date)."

if [ ! -f " $MINIMAP_OUT/$BASENAME_GENOME/busco/run_${DB_NAME}_${DB_V}/short_summary.txt" ]
then

  echo $'\n'"Running BUSCO on genomes at $(date)."

  MODULES_LOAD BUSCO

  busco -i  $MINIMAP_OUT/$BASENAME_GENOME/$(basename $INPUT_GEN) \
  -o busco \
  --out_path   $MINIMAP_OUT/$BASENAME_GENOME/ \
  $BUSCO_PARAM_G

  for files in $(ls -d $MINIMAP_OUT/$BASENAME_GENOME/busco/run_${DB_NAME}_${DB_V}/*/ | xargs -n1 basename)
  do
      echo ""
      tar czvf \
      $MINIMAP_OUT/$BASENAME_GENOME/busco/run_${DB_NAME}_${DB_V}/${files}.tar.gz \
      $MINIMAP_OUT/$BASENAME_GENOME/busco/run_${DB_NAME}_${DB_V}/${files}/
      rm -r $MINIMAP_OUT/$BASENAME_GENOME/busco/run_${DB_NAME}_${DB_V}/${files}/
  done
  echo $'\n'"BUSCO on genomes finished at $(date)."
else
  echo "Busco results exist for $(basename ${INPUT_GEN/.fna/})."
fi
}
#### COMMANDS
DUP_MINIMAP
REV_DUP
BUSCO_COMP
TPM_CLEAN