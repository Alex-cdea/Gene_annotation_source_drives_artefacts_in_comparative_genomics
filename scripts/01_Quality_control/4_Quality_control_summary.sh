#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=01_QC
prefix=""

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
QC_DIR=$WORKDIR/$STEP$prefix
PROTEINS=$QC_DIR/longuest_isoforms
GFF_STATS=$QC_DIR/gff_stats
BUSCO_G=$QC_DIR/busco_genome
BUSCO_P=$QC_DIR/busco_proteome
QUAST=$QC_DIR/quast
INDEX_OUT=$QC_DIR/genome_index
BLAST_OUT=$QC_DIR/blast_out
TEMP=$WORKDIR/tmp/$STEP
GENOMEFILE_SOURCE=$WORKDIR/00_DATA$prefix/genomelist.tsv.source
GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
FAM_LIST=$WORKDIR/FAM_taxonomy_full.tsv
SCRIPTS=$HOME/scripts/

if [ -z "$THREADS" ]
then
THREADS=1
fi


if [ ! -d "$QC_DIR/busco_tree/" ]
then
  mkdir -p $QC_DIR/busco_tree/
fi

#### Options -------------------------------------------------------------------------------------

BUSCO_G_OUT=$BUSCO_G/busco_genome_summary.tsv
BUSCO_P_OUT=$BUSCO_P/busco_proteome_summary.tsv
AGATSTAT_OUT=$GFF_STATS/agatstats_summary.tsv
QUAST_OUT=$QUAST/quast_summary.tsv
INDEXING_OUT=$INDEX_OUT/index_summary.tsv
FCS_OUT=$BLAST_OUT/contamination_summary.tsv
MAX_SIZE=1500000 # max size allowed for fasta files used to build the tree, in B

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
# quast summary
SUM_QUAST(){
echo $'\n'"Summarising quast results at $(date)."

for((i=1;i<=$(ls -d $QUAST/*/ | xargs -n1 basename | wc -l);i++))
do
  FILE=$(ls -d $QUAST/*/ | xargs -n1 basename | sed -n "$i"p)

  if [ "$i" == "1" ]
  then
    cat $QUAST/$FILE/transposed_report.tsv > $QUAST/quast_summary.tsv
  else
    sed -n "2p" $QUAST/$FILE/transposed_report.tsv >> $QUAST_OUT
  fi
done

for sp in $(ls -d $QUAST/*/ | sed "s/.*[0-9]_//;s/.*[0-9][a-z]_//;s+/++g")
do
grep $sp $FAM_LIST | cut -f 3 | sort | uniq
done | \
sort | uniq -c | sed "s/^ \+//;s/ /\t/" \
> $QUAST/FAM_quast.list

echo "" \
>> $QUAST/FAM_quast.list

for sp in $(ls -d $QUAST/*/ | sed "s/.*[0-9]_//;s/.*[0-9][a-z]_//;s+/++g")
do
grep $sp $FAM_LIST | cut -f 4 | sort | uniq
done | \
sort | uniq -c | sed "s/^ \+//;s/ /\t/" \
>> $QUAST/FAM_quast.list

}
# contamination summary
SUM_FCS(){
echo $'\n'"Summarising contamination results on genomes at $(date)."

cat $BLAST_OUT/*/output_summary.tsv \
> $FCS_OUT

}
# busco genome summary
SUM_BUSCO_G(){
echo $'\n'"Summarising busco results on genomes at $(date)."

for((i=1;i<=$(ls -d $BUSCO_G/*/ | xargs -n1 basename | wc -l);i++))
do
  FILE=$(ls -d $BUSCO_G/*/ | xargs -n1 basename | sed -n "$i"p)
  #TOT_BUSCO=$(grep "#" $BUSCO_G/$FILE/run_${DB_NAME}_${DB_V}/full_table.tsv | grep "number of BUSCOs:" | sed "s/.*number of BUSCOs: //;s/).*//")
  
  TOT_BUSCO=$(grep "Total BUSCO" $BUSCO_G/$FILE/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/^\t//;s/\t.*//")
  
  awk '/** Results: **/{flag=1;next}/Assembly Statistics:/{flag=0}flag' \
  $BUSCO_G/$FILE/run_${DB_NAME}_${DB_V}/short_summary.txt | \
  grep . | sed "s/^\t//" | grep -v "C:" | cut -f 1,2 | \
  grep -v "(C)\|Total BUSCO" | \
  awk -v sp="$FILE" -v tot_busco="$TOT_BUSCO" 'BEGIN{FS=OFS="\t"} {$3 = tot_busco; $4 = sp}1'
  
  #grep -v "#" $BUSCO_G/$FILE/run_${DB_NAME}_${DB_V}/full_table.tsv | \
  #cut -f 2| sort | uniq -c | sed "s/^ \+//;s/ /\t/" | \
  #awk -v sp="$FILE" -v tot_busco="$TOT_BUSCO" 'BEGIN{FS=OFS="\t"} {$3 = tot_busco; $4 = sp}1'
  #$BUSCO_G/$FILE/run_${DB_NAME}_${DB_V}/short_summary.txt
done > $BUSCO_G/busco_genome_summary.tsv

for sp in $(ls -d $BUSCO_G/*/ | sed "s/.*[0-9]_//;s/.*[0-9][a-z]_//;s+/++g")
do
grep $sp $FAM_LIST | cut -f 3 | sort | uniq
done | \
sort | uniq -c | sed "s/^ \+//;s/ /\t/" \
> $BUSCO_G/FAM_buscoG.list

echo "" \
>> $BUSCO_G/FAM_buscoG.list

for sp in $(ls -d $BUSCO_G/*/ | sed "s/.*[0-9]_//;s/.*[0-9][a-z]_//;s+/++g")
do
grep $sp $FAM_LIST | cut -f 4 | sort | uniq
done | \
sort | uniq -c | sed "s/^ \+//;s/ /\t/" \
>> $BUSCO_G/FAM_buscoG.list

}
# generate file for busco tree
GEN_BUSCO_TREE(){
BUILD_BUSCO_FILES(){
buscos1=$1
grep "@${buscos1}[_|]" \
<(cat $BUSCO_G/*/complete_single_buscos.fa) | \
sed "s/>//" \
> $QC_DIR/busco_tree/${buscos1}.txt
seqkit grep -f $QC_DIR/busco_tree/${buscos1}.txt \
<(cat $BUSCO_G/*/complete_single_buscos.fa) | \
sed "s/@.*//" \
> $QC_DIR/busco_tree/${buscos1}.fa
rm $QC_DIR/busco_tree/${buscos1}.txt
}


BUILD_LIST(){
fasta1=$1
base_fasta=$(echo $fasta1 | sed "s/\.fa//")
path_fasta="$QC_DIR/busco_tree"
paste <(echo $base_fasta) <(echo $path_fasta/$fasta1) <(echo $fasta1) | \
sed "s/\t/,/g" \
> $QC_DIR/busco_tree/list_BUSCOg.csv.$fasta1
}


MODULES_LOAD SEQKIT

echo "Gathering busco sequences for species tree at $(date)"

for buscos in $(cat $BUSCO_G/*/complete_single_buscos.fa | grep ">" | sed "s/.*@//;s/|.*//;s/_.*//" | sort | uniq )
do
  while [[ $(jobs -p | wc -l) -ge $THREADS ]]; do
    sleep 1
  done
  BUILD_BUSCO_FILES $buscos &
done

PID=$!

wait $PID


for fasta in $(ls -l $QC_DIR/busco_tree/*.fa | sed "s/ \+/\t/g" | awk -v max="$MAX_SIZE" 'BEGIN{FS=OFS="\t"} {if($5 < max){print $9}}' | xargs -n1 basename)
do
  while [[ $(jobs -p | wc -l) -ge $THREADS ]]; do
    sleep 1
  done
  BUILD_LIST $fasta &
done 

PID=$!

wait $PID

cat $QC_DIR/busco_tree/list_BUSCOg.csv.* \
> $QC_DIR/busco_tree/list_BUSCOg.csv

rm $QC_DIR/busco_tree/list_BUSCOg.csv.*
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
# index summary
INDEX_SUM(){
echo $'\n'"Summarising indexes at $(date)."

for files in $(ls $INDEX_OUT/indexes/ | xargs -n1 basename)
do
SP_GB=${files/.fna.fai/}
awk -v sp_gb="$SP_GB" 'BEGIN{FS=OFS="\t"} {$6 = sp_gb}1' \
$INDEX_OUT/indexes/$files
done > $INDEX_OUT/index_summary.tsv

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
> $QC_DIR/overlap_summary.tsv
}
# mono exon summary
MONO_EXON(){
echo $'\n'"Counting monoexonic genes $(date)."

. $BIN/monoexon_report.sh $PROTEINS/gff/ $QC_DIR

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
> $QC_DIR/Summary.reldist.txt
cat $PROTEINS/gff/reldist/*.reldist.bed | \
grep -v "reldist" \
>> $QC_DIR/Summary.reldist.txt

}
#### Launching commands
SUM_AGATSTAT
SUM_QUAST
SUM_FCS
SUM_BUSCO_G
GEN_BUSCO_TREE
SUM_BUSCO_P
INDEX_SUM
OVERLAP_SUM
MONO_EXON
##OV_MONO
PLOT_GEN
