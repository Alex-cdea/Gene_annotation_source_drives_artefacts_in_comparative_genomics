#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=05_Protein_clustering
prefix="_NEW"

NEW_ANNOT=yes
PROGRAM=orthofinder

#for projects in protein_hymenoptera protein_insecta_unbiased  with_RNA_hymenoptera  with_RNA_insecta
#do
ANNOT_DIR="RNAprot_insecta" #$projects #protein_hymenoptera  protein_insecta_unbiased  with_RNA_hymenoptera  with_RNA_insecta

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
CLUST_DIR=$WORKDIR/$STEP$prefix/
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/05_Protein_clustering
GO_DIR=$WORKDIR/04_GO_annotation$prefix/

if [ "$NEW_ANNOT" == "yes" ]
then
CLUST_DIR=$WORKDIR/$STEP$prefix/$ANNOT_DIR
GO_DIR=$WORKDIR/04_GO_annotation$prefix/$ANNOT_DIR
fi

if [ -z "$THREADS" ]
then
THREADS=1
fi

#### Options -------------------------------------------------------------------------------------

RES=$(ls -d $CLUST_DIR/$PROGRAM/out/Results_*/ | xargs -n1 basename)

ORTHOGROUPS=$CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.txt

GO_SUM=$GO_DIR/GO_summary.go

FUN_SUM=$GO_DIR/function_summary.fun

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# Adding GOs to orthogroups
ADD_GO(){

echo "Associating GOs to orthogroups at $(date)."

for OG in $(cat $ORTHOGROUPS | cut -d " " -f 1 | sed "s/://")
do
  for seq in $(grep $OG $ORTHOGROUPS | awk '{for (i=2; i<NF; i++) printf $i " "; print $NF}')
  do
    paste <(echo $OG) <(echo $seq)
  done
done \
> $CLUST_DIR/$PROGRAM/out/Orthogroups_perseq.tsv


#awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$4]=$2;next} $2 in a {$3= a[$2]}1' \
#<(awk 'BEGIN{FS=OFS="\t"} {gsub(":","_",$1)} {$4 = $3 "@" $1}1' $GO_SUM) \
#<(sed "s/$/\t/" $CLUST_DIR/$PROGRAM/out/Orthogroups_perseq.tsv) \
#> $CLUST_DIR/$PROGRAM/out/Orthogroups_perseq_GO.tsv

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$7]=$2 FS $3 FS $4 FS $5;next} $2 in a {$3= a[$2]}1' \
<(awk 'BEGIN{FS=OFS="\t"} {gsub(":","_",$1)} {$7 = $6 "@" $1}1' $FUN_SUM) \
<(sed "s/$/\t\t\t\t/" $CLUST_DIR/$PROGRAM/out/Orthogroups_perseq.tsv) | \
cut -f 1-6 \
> $CLUST_DIR/$PROGRAM/out/Orthogroups_perseq_fun.tsv

sed -i "s/\t-\t/\t\t/g;s/\t-$/\t/" $CLUST_DIR/$PROGRAM/out/Orthogroups_perseq_fun.tsv

cut -f 1,2,5 $CLUST_DIR/$PROGRAM/out/Orthogroups_perseq_fun.tsv \
> $CLUST_DIR/$PROGRAM/out/Orthogroups_perseq_GO.tsv



MODULES_LOAD R

Rscript --no-save $SCRIPTS/_collapse_GOs.r \
$CLUST_DIR/$PROGRAM/out/Orthogroups_perseq_fun.tsv \
$CLUST_DIR/$PROGRAM/out/Orthogroups_fun.tsv \
function

Rscript --no-save $SCRIPTS/_collapse_GOs.r \
$CLUST_DIR/$PROGRAM/out/Orthogroups_perseq_GO.tsv \
$CLUST_DIR/$PROGRAM/out/Orthogroups_GO.tsv \
no

awk 'BEGIN{FS=OFS="\t"} {n_split=split($1,go_array,","); for(i=0;i++ <=n_split;) {print $2, go_array[i]}}' \
$CLUST_DIR/$PROGRAM/out/Orthogroups_GO.tsv | \
sed "s/:GO/\tGO/" \
> $CLUST_DIR/$PROGRAM/out/Orthogroups_GOlist.tsv

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2 FS $3; next} $3 in a {$4 = a[$3]}1' \
$WORKDIR/databases/gene_ontology/go.obo.tsv \
$CLUST_DIR/$PROGRAM/out/Orthogroups_GOlist.tsv \
> $CLUST_DIR/$PROGRAM/out/Orthogroups_GOlist_withnames.tsv


col_num=$(awk -F'\t' '{print NF; exit}' $CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.tsv)

cat $CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.tsv | \
tr "\r" "\t" \
> $CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.mod.tsv


sed -i "s/\t$//" \
$CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.mod.tsv

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$5]=$2 FS $3; next} $1 in a {$(NF+1) = a[$1]}1' \
$CLUST_DIR/$PROGRAM/out/Orthogroups_fun.tsv \
$CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.mod.tsv | \
awk -v col_num="$col_num" 'BEGIN{FS=OFS="\t"} {if(NF==(col_num)){$(NF+1)="\t"}}1' \
> $CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.fun.tsv

rm $CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.mod.tsv

}
### running command
ADD_GO

#done