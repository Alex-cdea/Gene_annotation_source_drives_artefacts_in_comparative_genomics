#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=02_TE_annotation
prefix="_NEW"

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
TE_DIR=$WORKDIR/$STEP$prefix
TEMP=$WORKDIR/tmp/$STEP
#GENOMEFILE_SOURCE=$WORKDIR/00_DATA$prefix/genomelist.tsv.source
GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
FAM_LIST=$WORKDIR/FAM_taxonomy_full.tsv
SCRIPTS=$HOME/scripts/02_TE_annotation/
PROTEIN_DIR=$WORKDIR/01_QC$prefix/longuest_isoforms/
#QUAST_SUM=$WORKDIR/01_QC/quast/quast_summary.tsv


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

TE_CLASS=$WORKDIR/TE_class_list.txt
#OUT_TBL="HiTE.tbl"
#OUT_GFF="HiTE.gff"

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# TE summary file
for DIR_OUT in 1_HiTE #1_HiTE 2_RM 3_EG
do

  if [ "$DIR_OUT" == "1_HiTE" ]
  then
    OUT_TBL="HiTE.tbl"
    OUT_GFF="HiTE.gff"
  elif [ "$DIR_OUT" == "2_RM" ]
  then
    OUT_TBL="RM.tbl"
    OUT_GFF="RM.gff"
  elif [ "$DIR_OUT" == "3_EG" ]
  then
    OUT_TBL="EG.tbl"
    OUT_GFF="EG.gff"
  fi

  echo "Generating summary file at $(date)."

  if [ "$DIR_OUT" == "3_EG" ]
  then
    for out_te in $(ls -d $TE_DIR/$DIR_OUT/*/ | grep -v "long_iso_filtered\|masked" | xargs -n1 basename)
    do

      if [ ! -f "$TE_DIR/$DIR_OUT/$out_te/$OUT_TBL" ] || [ ! -s "$TE_DIR/$DIR_OUT/$out_te/$OUT_TBL" ]
      then

        SP=$out_te
        total_length=$(grep $out_te $WORKDIR/01_QC/quast/quast_summary.tsv | cut -f 8 | head -1 )

        for((i=1;i<=$(wc -l $TE_CLASS | cut -d " " -f 1);i++))
        do
          type=$(sed -n "$i"p $TE_CLASS | cut -f 1 )
          pattern=$(sed -n "$i"p $TE_CLASS | cut -f 2 | sed 's/ /\\|/g')
          coverage=$(grep $pattern $TE_DIR/$DIR_OUT/$out_te/${OUT_TBL/.tbl/.txt} | sed "s+^+$type\t+" | sed "s+.*P-element.*DNA/P[Ii].*++" | grep . | cut -f3 | awk '{sum += $1} END {print sum}' )
          count=$(grep $pattern $TE_DIR/$DIR_OUT/$out_te/${OUT_TBL/.tbl/.txt} | sed "s+^+$type\t+" | sed "s+.*P-element.*DNA/P[Ii].*++" | grep . | cut -f4 | awk '{sum += $1} END {print sum}')
          paste <(echo $type) <(echo $count) <(echo $coverage)
        done | \
        awk -F"\t" -v OFS="\t" '{ for(N=1; N<=NF; N++) if($N== "") $N="0" } 1' \
        > $TE_DIR/$DIR_OUT/$out_te/${OUT_TBL}

        awk -v tot="$total_length" -v assembly="$SP" \
        'BEGIN{FS=OFS="\t"} {$4 = $3*100/tot " %" ; $5 = assembly}1' \
        $TE_DIR/$DIR_OUT/$out_te/${OUT_TBL} \
        > $TE_DIR/$DIR_OUT/$out_te/${OUT_TBL}.tsv

      fi
    done

  else
    for out_te in $(ls -d $TE_DIR/$DIR_OUT/*/ | grep -v "long_iso_filtered\|masked" | xargs -n1 basename)
    do
      if [ -f "$TE_DIR/$DIR_OUT/$out_te/$OUT_TBL" ]
      then
        SP=$out_te
        total_length=$(grep "^total length:" $TE_DIR/$DIR_OUT/$out_te/$OUT_TBL | sed "s/ bp.*//;s/.* //" )
        per_TE=$(grep "^bases masked:" $TE_DIR/$DIR_OUT/$out_te/$OUT_TBL | sed "s/.*( //;s/).*//" )
        cov_TE=$(grep "^bases masked:" $TE_DIR/$DIR_OUT/$out_te/$OUT_TBL | sed "s/ bp.*//;s/.* //" )
        NB_elements=$(grep -v "#" $TE_DIR/$DIR_OUT/$out_te/${OUT_TBL/.tbl/.gff} | wc -l)

        sed -i "s/Harbinger/Harbinger  /" $TE_DIR/$DIR_OUT/$out_te/$OUT_TBL
        awk '/-----/{flag=1;next}/=====/{flag=0}flag' $TE_DIR/$DIR_OUT/$out_te/$OUT_TBL | \
        grep -v "P-element, Transib)" | \
        sed "s/Other (Mirage,/Other (Mirage, P-element, Transib)/" | \
        grep . | \
        sed "s/^ \+//;s/  \+/\t/g" | \
        sed "s/Total interspersed repeats:/Total interspersed repeats:\t/" | \
        awk -v SP="$SP" 'BEGIN{FS=OFS="\t"} {$5=SP}1' | \
        sed "s/ bp//" \
        > $TE_DIR/$DIR_OUT/$out_te/${OUT_TBL}.tsv

#paste <(echo "Total:") <(echo $NB_elements) <(echo $cov_TE) <(echo $per_TE) <(echo $SP)
        echo | awk -v NB_elements="$NB_elements" -v cov_TE="$cov_TE" -v per_TE="$per_TE" -v SP="$SP" \
        'BEGIN{FS=OFS="\t"} {print "Total:" , NB_elements , cov_TE , per_TE , SP}' \
        >> $TE_DIR/$DIR_OUT/$out_te/${OUT_TBL}.tsv

      fi

    done

  fi

  cat $TE_DIR/$DIR_OUT/*/${OUT_TBL}.tsv \
  > $TE_DIR/$DIR_OUT/TE_annot.tsv

  sed -i "s/://;s/(//;s/)//" $TE_DIR/$DIR_OUT/TE_annot.tsv

  for sp in $(ls -d $TE_DIR/$DIR_OUT/*/ | grep -v "long_iso_filtered\|masked" | sed "s/\(.*\)_/\1|/;s/.*_//;s/|/_/")
  do
    grep $sp $FAM_LIST
  done | \
  cut -f 2 | sort | uniq -c | sed "s/^ \+//;s/ /\t/" \
  > $TE_DIR/$DIR_OUT/FAM_TE.list

  echo "" \
  >> $TE_DIR/$DIR_OUT/FAM_TE.list

  for sp in $(ls -d $TE_DIR/$DIR_OUT/*/ | grep -v "long_iso_filtered\|masked" | sed "s/\(.*\)_/\1|/;s/.*_//;s/|/_/")
  do
    grep $sp $FAM_LIST
  done | \
  cut -f 3 | sort | uniq -c | sed "s/^ \+//;s/ /\t/" \
  >> $TE_DIR/$DIR_OUT/FAM_TE.list

  MODULES_LOAD R

  Rscript --no-save \
  $SCRIPTS/_TE_summary.r \
  $TE_DIR/$DIR_OUT/TE_annot.tsv \
  $TE_DIR/$DIR_OUT/TE_summary.png \
  $FAM_LIST
  #$QUAST_SUM

  echo "Sorting GFFs"

  for out_te in $(ls -d $TE_DIR/$DIR_OUT/*/ | grep -v "long_iso_filtered\|masked" | xargs -n1 basename)
  do
    SP=$out_te

    sort -k1,1 -k4,4n -k5,5n \
    $TE_DIR/$DIR_OUT/$out_te/${OUT_GFF} \
    > $TE_DIR/$DIR_OUT/$out_te/${OUT_GFF}.sorted
  done

done

echo "Comparing gffs"

MODULES_LOAD BEDTOOLS

for sp in $(ls -d $TE_DIR/2_RM/*/ | grep -v "long_iso_filtered\|masked" | xargs -n1 basename)
do
  bedtools jaccard -s \
  -a $TE_DIR/2_RM/$sp/RM.gff.sorted \
  -b $TE_DIR/1_HiTE/$sp/HiTE.gff.sorted | \
  awk -v species="$sp" 'BEGIN{FS=OFS="\t"} {print species , "1e-9", $0}'
  bedtools jaccard -s -f 0.1 -r \
  -a $TE_DIR/2_RM/$sp/RM.gff.sorted \
  -b $TE_DIR/1_HiTE/$sp/HiTE.gff.sorted | \
  awk -v species="$sp" 'BEGIN{FS=OFS="\t"} {print species , "0.1", $0}'
  bedtools jaccard -s -f 0.5 -r \
  -a $TE_DIR/2_RM/$sp/RM.gff.sorted \
  -b $TE_DIR/1_HiTE/$sp/HiTE.gff.sorted | \
  awk -v species="$sp" 'BEGIN{FS=OFS="\t"} {print species , "0.5", $0}'
done | \
grep -v "jaccard" \
> $TE_DIR/coverage_comp_RM_HiTE.txt

sed -i '1s/^/Assembly\tThreshold\tIntersection\tUnion\tJaccard\tN_intersections\n/' \
$TE_DIR/coverage_comp_RM_HiTE.txt

for sp in $(ls -d $TE_DIR/2_RM/*/ | grep -v "long_iso_filtered\|masked" | xargs -n1 basename)
do
  bedtools intersect -s -wa -wb \
  -a $TE_DIR/2_RM/$sp/RM.gff.sorted \
  -b $TE_DIR/1_HiTE/$sp/HiTE.gff.sorted \
  > $TE_DIR/2_RM/$sp/intersect.bed
  awk -v species="$sp" 'BEGIN{FS=OFS="\t"} {print species, $0}' \
  $TE_DIR/2_RM/$sp/intersect.bed \
  > $TE_DIR/2_RM/$sp/intersect.bed.mod
  mv $TE_DIR/2_RM/$sp/intersect.bed.mod \
  $TE_DIR/2_RM/$sp/intersect.bed

  bedtools closest -s -k 3 -t all \
  -a $TE_DIR/2_RM/$sp/RM.gff.sorted \
  -b $TE_DIR/1_HiTE/$sp/HiTE.gff.sorted \
  > $TE_DIR/2_RM/$sp/closest.bed
  awk -v species="$sp" 'BEGIN{FS=OFS="\t"} {print species, $0}' \
  $TE_DIR/2_RM/$sp/closest.bed \
  > $TE_DIR/2_RM/$sp/closest.bed.mod
  mv $TE_DIR/2_RM/$sp/closest.bed.mod \
  $TE_DIR/2_RM/$sp/closest.bed

  bedtools reldist \
  -a $TE_DIR/2_RM/$sp/RM.gff.sorted \
  -b $TE_DIR/1_HiTE/$sp/HiTE.gff.sorted \
  > $TE_DIR/2_RM/$sp/reldist.bed
  awk -v species="$sp" 'BEGIN{FS=OFS="\t"} {print species, $0}' \
  $TE_DIR/2_RM/$sp/reldist.bed \
  > $TE_DIR/2_RM/$sp/reldist.bed.mod
  mv $TE_DIR/2_RM/$sp/reldist.bed.mod \
  $TE_DIR/2_RM/$sp/reldist.bed

done