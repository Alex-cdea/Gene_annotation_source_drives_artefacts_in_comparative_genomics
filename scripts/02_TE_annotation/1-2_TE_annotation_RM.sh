#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=02_TE_annotation
prefix="_NEW"

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
TE_DIR=$WORKDIR/$STEP$prefix/2_RM
TEMP=$WORKDIR/tmp/$STEP
GENOMEFILE_SOURCE=$WORKDIR/00_DATA$prefix/genomelist.tsv.source
GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
SCRIPTS=$HOME/scripts/02_TE_annotation/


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


#### Options -------------------------------------------------------------------------------------
ENV_PATH=$HOME/DATA/envs/conda
HITE_VERSION=HiTE_3.1.2
HITE_MAIN=$ENV_PATH/$HITE_VERSION/HiTE/main.py
DB_PATH=$WORKDIR/databases/
TE_LIB=$DB_PATH/dfam/dfam38_repeatmasker.metazoa.curated.fa

PASSED=$WORKDIR/01_QC$prefix/busco_passed/busco_genome_passed.csv

#THREADS=5
M_BDB_OPTIONS=$(echo "-engine ncbi")
RM_OPTIONS=$(echo "-engine ncbi -threads $THREADS")
BLASTP_OPTIONS1=$(echo "-outfmt 6 -max_target_seqs 25 -culling_limit 2 -num_threads $THREADS -evalue 1e-5")
BLASTP_OPTIONS2=$(echo "-outfmt 6 -max_target_seqs 25 -culling_limit 2 -num_threads $THREADS -evalue 1e-10")
RMasker_OPTIONS=$(echo "-e ncbi -pa $THREADS -xsmall -s -nolow -no_is -gccalc -cutoff 200")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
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
# RMODELER
RMODELER_EXEC(){
MODULES_LOAD REPEATMODELER
DB_NAME=$BASENAME_GENOME

if [ ! -d "$TE_DIR/$BASENAME_GENOME" ]
then
  mkdir -p $TE_DIR/$BASENAME_GENOME
fi

cd $TE_DIR/$BASENAME_GENOME

UNZ_GFFFASTA

if [ -z "$(grep $(basename $GENOME) $PASSED)" ]
then
echo "WARNING: $(basename $INPUT_GEN) didn't pass thresholds."
#exit
fi

if [ ! -f "$TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}_consensi.fa.classified" ] || [ ! -s "$TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}_consensi.fa.classified" ]
then

  echo $'\n'"Generating database for RM at $(date)"$'\n'

  UNZ_GFFFASTA FASTA
  
  BuildDatabase $RM_BDB_OPTIONS -name $DB_NAME $INPUT_GEN

  echo $'\n'"Launching RM at $(date)"$'\n'

  RepeatModeler -database $DB_NAME $RM_OPTIONS

  cp $TE_DIR/$BASENAME_GENOME/*/consensi.fa.classified \
  $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}_consensi.fa.classified

  echo $'\n'"RM finished at $(date)"
else
  echo "Results already exist."
fi
}
# RMASKER
RMASKER_EXEC(){
MODULES_LOAD REPEATMODELER
DB_NAME=$BASENAME_GENOME

cd $TE_DIR/$BASENAME_GENOME

UNZ_GFFFASTA

if [ -z "$(grep $(basename $GENOME) $PASSED)" ]
then
echo "WARNING: $(basename $INPUT_GEN) didn't pass thresholds."
#exit
fi

echo $'\n'"Combining Repeat lib"

cat $TE_LIB \
 $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}_consensi.fa.classified \
> $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}.repeatlib.fa

UNZ_GFFFASTA FASTA

echo $'\n'"Launching RepeatMasker at $(date)"$'\n'

RepeatMasker \
$RMasker_OPTIONS \
-lib $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}.repeatlib.fa \
-dir $TE_DIR/$BASENAME_GENOME \
$INPUT_GEN

echo $'\n'"TE annot summary"

perl -0777 -ne '$ARGV=~s/_-.+//;m/total.+?(\d+).+bases.+?(\d+)/s;print "$ARGV\t$1\t",($2/$1*100),"\n"' \
$TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}.fna.tbl \
> $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}.stats

sort -n -k15,15 \
<(sed "1,3d" $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}.fna.out | sed "s/^ \+//;s/ \+/\t/g;s/\tC\t/\t-\t/") | \
awk 'BEGIN{FS=OFS="\t"} { A[$15]++ ; $17=A[$15] } 1' \
> $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}_sorted.fna.out

cat <(echo "##gff") \
<(awk 'BEGIN{FS=OFS="\t"} {print $5, "RepeatMasker", "Repeats", $6 , $7, $1, $9, "." ,"ID=Repeat_"$15"_"$17";Parent=Repeat_"$15";Repeat_class/familly="$11";Repeat_ match="$10";Percentage_divergence="$2";Percentage_deleted="$3";Percentage_inserted="$4}' \
$TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}_sorted.fna.out) \
> $TE_DIR/$BASENAME_GENOME/RM.gff

awk -F"\t" '!_[$15]++' \
$TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}_sorted.fna.out | \
cut -f11 | sort | uniq -c | sed "s/^ \+//;s/ /\t/" \
> $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}_sorted.fna.stats

mv  $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}.fna.tbl \
$TE_DIR/$BASENAME_GENOME/RM.tbl

for files in $(ls -d $TE_DIR/$BASENAME_GENOME/*/ | xargs -n1 basename)
do
  tar czvf \
  $TE_DIR/$BASENAME_GENOME/${files}.tar.gz \
  $TE_DIR/$BASENAME_GENOME/${files}/
  rm -r $TE_DIR/$BASENAME_GENOME/${files}/
done

echo $'\n'"RepeatMasker finished at $(date)"

rm $TE_DIR/$BASENAME_GENOME/${BASENAME_GENOME}.repeatlib.fa
}
#### COMMANDS
RMODELER_EXEC
RMASKER_EXEC
TPM_CLEAN
