#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=03_Annotation
prefix="_NEW"

ANNOT_METHOD="RNAprot_insecta"

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
ANNOT_DIR=$WORKDIR/$STEP$prefix/$ANNOT_METHOD/
PROTEINS=$ANNOT_DIR/long_iso/merged/
GFF_STATS=$ANNOT_DIR/gff_stats
BUSCO_P=$ANNOT_DIR/busco_proteome
TEMP=$WORKDIR/tmp
FAM_LIST=$WORKDIR/FAM_taxonomy_full.tsv
SCRIPTS=$HOME/scripts/

for DIRS in $GFF_STATS $BUSCO_P
do
  if [ ! -d "$DIRS" ]
  then
    mkdir -p $DIRS
  fi
done

if [ -z "$THREADS" ]
then
THREADS=1
fi

#### Options -------------------------------------------------------------------------------------

BUSCO_P_OUT=$BUSCO_P/busco_proteome_summary.tsv
AGATSTAT_OUT=$GFF_STATS/agatstats_summary.tsv

DB_NAME=hymenoptera
DB_V=odb10

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# Agat stat summary
SUM_AGATSTAT(){
MODULES_LOAD R

echo $'\n'"Summarising agat stats at $(date)."

for pattern in $(grep "^-" $GFF_STATS/stat_files/*.txt | sed "s/-//g;s/.*://" | sort | uniq | grep .)
do
  for file in $(ls $GFF_STATS/stat_files/*txt | xargs -n1 basename)
  do
  GENB_SP=${file/.txt/}
    if [ ! -z "$(awk '/- '"$pattern"' -/{flag=1;next}/^-/{flag=0}flag' $GFF_STATS/stat_files/$file | grep "isoforms")" ]
    then
      awk '/- '"$pattern"' -/{flag=1;next}/isoforms/{flag=0}flag' $GFF_STATS/stat_files/$file |\
      grep . | sed "s/  \+/\t/g;s/^/${pattern}\t/" | awk -v GENB_SP="$GENB_SP" \
      'BEGIN{FS=OFS="\t"} {$4 = GENB_SP}1'

      awk '/'"$pattern.*"'isoforms/{flag=1;next}/^-/{flag=0}flag' $GFF_STATS/stat_files/$file |\
      grep . | sed "s/  \+/\t/g;s/^/${pattern} minusIsoforms\t/" | awk -v GENB_SP="$GENB_SP" \
      'BEGIN{FS=OFS="\t"} {$4 = GENB_SP}1'
    else
      awk '/- '"$pattern"' -/{flag=1;next}/^-/{flag=0}flag' $GFF_STATS/stat_files/$file |\
      grep . | sed "s/  \+/\t/g;s/^/${pattern}\t/"| awk -v GENB_SP="$GENB_SP" \
      'BEGIN{FS=OFS="\t"} {$4 = GENB_SP}1'
    fi
  done
done > $AGATSTAT_OUT

cat << EOF | R --vanilla
tab = read.delim("$AGATSTAT_OUT",header=F,sep="\t")
colnames(tab) = c("model_type","stat_type","stat_val","GB_sp")
head(tab)
tab_main_stats = tab[which(tab$model_type=="region"),]
head(tab_main_stats)
EOF

}
# busco proteome summary
SUM_BUSCO_P(){
echo $'\n'"Summarising busco results on proteomes at $(date)."

for((i=1;i<=$(ls -d $BUSCO_P/*/ | xargs -n1 basename | wc -l);i++))
do
  FILE=$(ls -d $BUSCO_P/*/ | xargs -n1 basename | sed -n "$i"p)
  
  TOT_BUSCO=$(grep "Total BUSCO" $BUSCO_P/$FILE/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/^\t//;s/\t.*//")
  
  awk '/** Results: **/{flag=1;next}/Dependencies and versions:/{flag=0}flag' \
  $BUSCO_P/$FILE/run_${DB_NAME}_${DB_V}/short_summary.txt | \
  grep . | sed "s/^\t//" | grep -v "C:" | cut -f 1,2 | \
  grep -v "(C)\|Total BUSCO" | \
  awk -v sp="$FILE" -v tot_busco="$TOT_BUSCO" 'BEGIN{FS=OFS="\t"} {$3 = tot_busco; $4 = sp}1'
  
  #TOT_BUSCO=$(grep "#" $BUSCO_P/$FILE/run_${DB_NAME}_${DB_V}/full_table.tsv | grep "number of BUSCOs:" | sed "s/.*number of BUSCOs: //;s/).*//")
  #grep -v "#" $BUSCO_P/$FILE/run_${DB_NAME}_${DB_V}/full_table.tsv | \
  #cut -f 2| sort | uniq -c | sed "s/^ \+//;s/ /\t/" | \
  #awk -v sp="$FILE" -v tot_busco="$TOT_BUSCO" 'BEGIN{FS=OFS="\t"} {$3 = tot_busco; $4 = sp}1'
  #$BUSCO_P/$FILE/short_summary.specific.*.txt
done > $BUSCO_P/busco_proteome_summary.tsv

MODULES_LOAD R

Rscript --no-save $SCRIPTS/_busco.plot.r \
$BUSCO_P/busco_proteome_summary.tsv

for sp in $(ls -d $BUSCO_P/*/ | sed "s/.*[0-9]_//;s/.*[0-9][a-z]_//;s+/++g")
do
grep $sp $FAM_LIST | cut -f 3 | sort | uniq
done | \
sort | uniq -c | sed "s/^ \+//;s/ /\t/" \
> $BUSCO_P/FAM_buscoP.list

echo "" \
>> $BUSCO_P/FAM_buscoP.list

for sp in $(ls -d $BUSCO_P/*/ | sed "s/.*[0-9]_//;s/.*[0-9][a-z]_//;s+/++g")
do
grep $sp $FAM_LIST | cut -f 4 | sort | uniq
done | \
sort | uniq -c | sed "s/^ \+//;s/ /\t/" \
>> $BUSCO_P/FAM_buscoP.list

}
# overlap
OVERLAP_SUM(){
echo $'\n'"Counting overlapping genes $(date)."
MODULES_LOAD BEDTOOLS

if [ ! -d "$PROTEINS/gff/overlaps/" ]
then
mkdir -p $PROTEINS/gff/overlaps/
fi

for gff_file in $(ls $PROTEINS/gff/*.gff | xargs -n1 basename)
do
. $BIN/overlap_count.sh $PROTEINS/gff/$gff_file $PROTEINS/gff/overlaps/
sed -i "s/.long_iso.gff//" $PROTEINS/gff/overlaps/${gff_file}.overlap_summary.tsv
done

cat $PROTEINS/gff/overlaps/*.overlap_summary.tsv \
> $ANNOT_DIR/overlap_summary.tsv
}
# mono exon summary
MONO_EXON(){
echo $'\n'"Counting monoexonic genes $(date)."

. $BIN/monoexon_report.sh $PROTEINS/gff/ $ANNOT_DIR

}
# Generate plot
PLOT_GEN(){
echo $'\n'"Generating plot at $(date)."
MODULES_LOAD R

Rscript --vanilla $SCRIPTS/01_Quality_control/_quality_contol.plot.r $AGATSTAT_OUT $QUAST_OUT $BUSCO_G_OUT $BUSCO_P_OUT $INDEXING_OUT $QC_DIR $FAM_LIST

}
# overlap monoexon location
OV_MONO(){
echo $'\n'"Comparing monoexonic genes and overlap locations $(date)."

if [ ! -d "$PROTEINS/gff/reldist/" ]
then
mkdir -p $PROTEINS/gff/reldist/
fi

MODULES_LOAD BEDTOOLS

for files in $(ls $PROTEINS/gff/*.long_iso.gff | xargs -n1 basename)
do
sp=${files/.long_iso.gff/}
  bedtools reldist \
  -a $PROTEINS/gff/monoexon/${files}.monoexon.gff \
  -b $PROTEINS/gff/overlaps/${files}.overlap.gff \
  > $PROTEINS/gff/reldist/${sp}.reldist.bed
  awk -v species="$sp" 'BEGIN{FS=OFS="\t"} {print species, $0}' \
  $PROTEINS/gff/reldist/${sp}.reldist.bed \
  > $PROTEINS/gff/reldist/${sp}.reldist.bed.mod
  mv $PROTEINS/gff/reldist/${sp}.reldist.bed.mod \
  $PROTEINS/gff/reldist/${sp}.reldist.bed
done

paste <(echo "Species") \
<(echo "reldist") \
<(echo "count") \
<(echo "total") \
<(echo "fraction") \
> $ANNOT_DIR/Summary.reldist.txt
cat $PROTEINS/gff/reldist/*.reldist.bed | \
grep -v "reldist" \
>> $ANNOT_DIR/Summary.reldist.txt

}
#### Launching commands
SUM_AGATSTAT
SUM_BUSCO_P
OVERLAP_SUM
MONO_EXON
#OV_MONO
PLOT_GEN

