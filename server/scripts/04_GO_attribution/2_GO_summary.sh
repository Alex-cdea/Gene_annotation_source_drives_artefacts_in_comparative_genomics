#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=04_GO_annotation
prefix="_NEW"

NEW_ANNOT=yes

NEW_ANNOT_DIR="RNAprot_insecta" #"with_RNA_insecta" #"with_RNA_hymenoptera" #"protein_insecta_unbiased" #"protein_hymenoptera"

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
GO_DIR=$WORKDIR/$STEP$prefix/
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/04_GO_attribution
FAM_LIST=$WORKDIR/FAM_taxonomy_full.tsv

if [ "$NEW_ANNOT" == "yes" ]
then
GO_DIR=$WORKDIR/$STEP$prefix/$NEW_ANNOT_DIR/
fi

for dirs in $GO_DIR/GO $TEMP/
do
  if [ ! -d "$dirs" ]
  then
	mkdir -p $dirs
  fi
done

if [ -z "$THREADS" ]
then
THREADS=1
fi

#### Options -------------------------------------------------------------------------------------

DB_GO=$WORKDIR/databases/gene_ontology/go.obo
TOP_GO=100

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# GO extraction
GO_EXTRACT(){

echo "Extracting GOs at $(date)."

for GO_FILES in $(ls $GO_DIR/GO/*.annotations | xargs -n1 basename)
do
  ASSEMBLY_NAME=${GO_FILES/.emapper.annotations/}
  grep -v "#" $GO_DIR/GO/${GO_FILES} | cut -f 1,8,9,10,21 | \
  awk -v assembly_name="$ASSEMBLY_NAME" 'BEGIN{FS=OFS="\t"} {$6 = assembly_name}1' \
  > $GO_DIR/GO/${GO_FILES}.fun
done

cat $GO_DIR/GO/*.fun \
> $GO_DIR/function_summary.fun

for GO_FILES in $(ls $GO_DIR/GO/*.annotations | xargs -n1 basename)
do
  ASSEMBLY_NAME=${GO_FILES/.emapper.annotations/}
  grep -v "#" $GO_DIR/GO/${GO_FILES} | cut -f 1,10 | \
  awk -v assembly_name="$ASSEMBLY_NAME" 'BEGIN{FS=OFS="\t"} {$3 = assembly_name}1 {if ($2 !~ "-") {print $0}}' \
  > $GO_DIR/GO/${GO_FILES}.go
done

cat $GO_DIR/GO/*.go \
> $GO_DIR/GO_summary.go

for GO_FILES in $(ls $GO_DIR/GO/*.annotations | xargs -n1 basename)
do
  ASSEMBLY_NAME=${GO_FILES/.emapper.annotations/}
  grep -v "#" $GO_DIR/GO/${GO_FILES} | cut -f 1,9 | \
  awk -v assembly_name="$ASSEMBLY_NAME" 'BEGIN{FS=OFS="\t"} {$3 = assembly_name}1 {if ($2 !~ "-") {print $0}}' \
  > $GO_DIR/GO/${GO_FILES}.fun_name
done

cat $GO_DIR/GO/*.fun_name \
> $GO_DIR/function_name_summary.tsv

if [ ! -f "${DB_GO}.tsv" ]
then

echo "Creating database at $(date)."

cat  $DB_GO | \
tr '\n' '\t' | sed -r 's/\[(Term|Type)/\n\[\1/g' | \
grep "\[Term" \
> ${DB_GO}.txt

cat ${DB_GO}.txt | \
sed "s/^\[Term\]\t//" | tr '\t' '\n' | \
cut -d " " -f 1 | sort | uniq | \
grep . \
> ${DB_GO}.names

#for((lines=1;lines<=$(cat ${DB_GO}.txt | wc -l);lines++))
#do
  #cat <(
  #for fields in $(cat ${DB_GO}.names)
  #do
    #paste <(echo $fields) \
    #<(sed -n "$lines"p ${DB_GO}.txt | grep $fields | sed "s/.*$fields //;s/\t.*//")
  #done ) \
  #<(echo "end:"$'\t'"THIS_IS_THE_END") | \
  #cut -f 1 --complement | \
  #tr '\n' '\t' | sed "s/THIS_IS_THE_END/\n/g"
#done \
#> ${DB_GO}.tsv

paste <(sed "s/.*\tid://;s/\t.*//" ${DB_GO}.txt) \
<(sed "s/.*\tname://;s/\t.*//" ${DB_GO}.txt) \
<(sed "s/.*\tnamespace://;s/\t.*//" ${DB_GO}.txt) | \
sed "s/^ \+//;s/[()]//g;s/\"//g;s/\[//g;s/\]//g" | \
grep "^GO:" \
> ${DB_GO}.tsv

fi

echo "Calculating GO's frequency per species a $(date)"

MODULES_LOAD R

Rscript --no-save $SCRIPTS/_GO_summary.r \
$GO_DIR/GO_summary.go \
${DB_GO}.tsv \
$FAM_LIST \
$GO_DIR

Rscript --no-save $SCRIPTS/_GO_differential.r \
$GO_DIR/go_freq_perAssemly.tsv \
$GO_DIR

#sed "1"d $GO_DIR/go_freq_perAssemly.tsv | \
#sort -k2,2 -k3,3rn \
#> $GO_DIR/go_freq_perAssemly.sorted.tsv

#for namespace in $(cut -f 5 $GO_DIR/go_freq_perAssemly.tsv | sort | uniq)
#do
#  for sp in $(cut -f 2 $GO_DIR/go_freq_perAssemly.tsv | uniq)
#  do
#    grep $namespace $GO_DIR/go_freq_perAssemly.tsv | \
#    grep -m $TOP_GO $sp
#  done \
#  > $GO_DIR/${namespace}_top_${TOP_GO}_go_freq_perAssemly.tsv
#done

}
### running
GO_EXTRACT