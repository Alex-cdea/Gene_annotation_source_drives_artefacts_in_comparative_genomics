#!/bin/bash

### Setting variables and directories ----------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=07_expansions
prefix="_NEW"

#for new_annot in yes no
#do
NEW_ANNOT="yes"
PROGRAM=orthofinder
#for annot_dir in "RNAprot_insecta" #"with_RNA_hymenoptera" "with_RNA_insecta" "protein_insecta_unbiased" "protein_hymenoptera" 
#do
ANNOT_DIR="RNAprot_insecta" #"protein_insecta_unbiased" #"protein_hymenoptera" # "protein_insecta_unbiased"
WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
EXPANSION_DIR=$WORKDIR/$STEP$prefix
TEMP=$WORKDIR/tmp
SCRIPTS=$HOME/scripts/07_Expansion_analyses
TAXONOMY=$WORKDIR/FAM_taxonomy_full.tsv
#COUNT_TABLE=$WORKDIR/05_Protein_clustering$prefix/orthofinder/out/Orthogroups.GeneCount.tsv
COUNT_TABLE=$EXPANSION_DIR/cafe/contingency_table_cafe.txt
PHYLO_TREE=$EXPANSION_DIR/cafe/init_ultrametric_tree.treefile

if [ "$NEW_ANNOT" == "yes" ]
then
EXPANSION_DIR=$WORKDIR/$STEP$prefix/$ANNOT_DIR
#COUNT_TABLE=$WORKDIR/05_Protein_clustering$prefix/$ANNOT_DIR/orthofinder/out/Orthogroups.GeneCount.tsv
COUNT_TABLE=$EXPANSION_DIR/cafe/contingency_table_cafe.txt
fi

#for DIRS in $EXPANSION_DIR/cafe/$CAFE_OUT/
#do
#if  [ ! -d "$DIRS" ]
#then
#	mkdir -p $DIRS
#fi
#done


#### Options -------------------------------------------------------------------------------------

TREE_TYPE="dated" # dated iqtree astral

OPTIONS(){

CAFE_OUT_FILE=$EXPANSION_DIR/cafe/$CAFE_OUT/${TYPE}_report.cafe
CAFE_TREE=$EXPANSION_DIR/cafe/$CAFE_OUT/${TYPE}_asr.tre
CAFE_CLADE_RESULTS=$EXPANSION_DIR/cafe/$CAFE_OUT/${TYPE}_clade_results.txt
CAFE_FAM=$EXPANSION_DIR/cafe/$CAFE_OUT/${TYPE}_family_results.txt
GENE_COUNT_FILE=$EXPANSION_DIR/cafe/$CAFE_OUT/${TYPE}_count.tab
EXP_FILE=$EXPANSION_DIR/cafe/$CAFE_OUT/${TYPE}_change.tab
TREE_FILE=$EXPANSION_DIR/cafe/ultrametric_tree.treefile
CAFE_PROBA=$EXPANSION_DIR/cafe/$CAFE_OUT/${TYPE}_branch_probabilities.tab

TAXON="HYMENOPTERA"
}
#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1
to_stack=$2

. $BIN/MODULES_LOAD.sh $to_load $to_stack
}
#### Starting ------------------------------------------------------------------------------------
# parsing cafe results
# generating intermediate files
INTERMEDIATE_FILES(){

echo "Generating intermediate files at $(date)."$'\n'

MODULES_LOAD R

sed "s/=/= [\&R]/;s/</\[\&Node=\"/g;s/>/\",/g;s/,_/,Significant=\"No\",_/g;s/,\*_/,Significant=\"Yes\",_/g;s/,_/,Genes=/g;s/:/\]:/g;/TREE /s/;/\];/" \
$CAFE_TREE \
> ${CAFE_TREE/.tre/_new.tre}

#for((i=1;i<=$(wc -l $CLADE_LIST | cut -d " " -f1);i++))
#do
#  to_replace=$(cut -f2 $CLADE_LIST | sed -n "$i"p)
#  new_name=$(cut -f1 $CLADE_LIST | sed -n "$i"p)
#  sed -i "s/$to_replace/$new_name/" \
#  ${CAFE_TREE/.tre/_new.tre}
#done

if [ "$TREE_TYPE" == "iqtree" ]
then
  cat <(echo "#nexus"$'\n'"BEGIN TREEs;") \
  <(sed "1s/^/TREE TAXONOMY = \[\&R\] /" $TREE_FILE ) \
  <(echo "END;") | \
  sed 's/)\([0-9]\)/)\[\&SH-aLRT=\1/g' | \
  sed "s+/+,Bootstrap=+g;s+|;+);+" | \
  sed 's/\([0-9]\):/\1\]:/g' \
  > $EXPANSION_DIR/cafe/$CAFE_OUT/$(basename ${TREE_FILE/.treefile/_intermediate.treefile})
elif [ "$TREE_TYPE" == "dated" ]
then
  cat <(echo "#nexus"$'\n'"BEGIN TREEs;") \
  <(sed "1s/^/TREE TAXONOMY = \[\&R\] /" $TREE_FILE ) \
  <(echo "END;") | \
  sed 's/)\([0-9]\)/)\[\&Age=\1/g' | \
  sed 's/\(Age=[0-9\.]\+\)\([:;]\)/\1\]\2/g' \
  > $EXPANSION_DIR/cafe/$CAFE_OUT/$(basename ${TREE_FILE/.treefile/_intermediate.treefile})
elif [ "$TREE_TYPE" == "astral" ]
then
  cat <(echo "#nexus"$'\n'"BEGIN TREEs;") \
  <(sed "1s/^/TREE TAXONOMY = \[\&R\] /" $TREE_FILE ) \
  <(echo "END;") | \
  sed 's/)\([0-9]\)/)\[\&Support=\1/g' | \
  sed 's/\(Support=[0-9\.]\+\)\([:;]\)/\1\]\2/g' \
  > $EXPANSION_DIR/cafe/$CAFE_OUT/$(basename ${TREE_FILE/.treefile/_intermediate.treefile})
fi

max=$(wc -l <(grep -m1 "TREE " $CAFE_TREE | sed -e 's/:/\n/g' | grep -oP "(?<=<).*(?=>)") | cut -d " " -f1)
for((i=1;i<=${max}; i++))
do
  node=$(grep -m1 "TREE " $CAFE_TREE | sed -e 's/:/\n/g' | grep -oP "(?<=<).*(?=>)" | sed -n "$i"p)
  if [ "$i" -lt "$max" ]
  then
    sed -i "s/:/Node=${node}\]:/$i" \
    $EXPANSION_DIR/cafe/$CAFE_OUT/$(basename ${TREE_FILE/.treefile/_intermediate.treefile})
  elif [ "$i" == "$max" ]
  then
    sed -i "/TREE TAXONOMY/s/;/\[\&Node=${node}\];/;s/\]Node/,Node/g;s/\([a-zA-Z0-9]\)Node/\1\[\&Node/g;s/)Node/)\[\&Node/g;s/\]\[\&/,/g" \
    $EXPANSION_DIR/cafe/$CAFE_OUT/$(basename ${TREE_FILE/.treefile/_intermediate.treefile})
  fi
done

sed "s/.*<//;s/>//" $CAFE_CLADE_RESULTS \
> ${CAFE_CLADE_RESULTS}.intermediate

MODULES_LOAD PYTHON3

python $SCRIPTS/_family_gained.py \
  $EXPANSION_DIR/cafe/$CAFE_OUT/$(basename ${TREE_FILE/.treefile/_intermediate.treefile}) \
  ${CAFE_CLADE_RESULTS} \
  $COUNT_TABLE \
  ${CAFE_CLADE_RESULTS}.gainloss \
  $EXPANSION_DIR/cafe/$CAFE_OUT/${TYPE}_gainloss.tab


for((i=1;i<=$(wc -l <(grep -m1 "TREE " $CAFE_TREE | sed -e 's/:/\n/g' | grep -oP "(?<=<).*(?=>)") | cut -d " " -f1);i++))
do
  max=$(wc -l <(grep -m1 "TREE " $CAFE_TREE | sed -e 's/:/\n/g' | grep -oP "(?<=<).*(?=>)") | cut -d " " -f1)
  node=$(grep -m1 "TREE " $CAFE_TREE | sed -e 's/:/\n/g' | grep -oP "(?<=<).*(?=>)" | sed -n "$i"p)
  increase=$(grep "<${node}>" $CAFE_CLADE_RESULTS | cut -f2)
  decrease=$(grep "<${node}>" $CAFE_CLADE_RESULTS | cut -f3)
  #gain=$(grep "<${node}>" ${CAFE_CLADE_RESULTS}.gainloss | cut -f4)
  #loss=$(grep "<${node}>" ${CAFE_CLADE_RESULTS}.gainloss | cut -f5)
  echo $node $increase $decrease
  if [ ! -z "$(echo $increase)" ] || [ ! -z "$(echo $decrease)" ]
  then
    sed -i "s+Node=${node}\]+Node=${node},Increase=\{0,${increase}\},Decrease=\{-${decrease},0\}\,Increase/Decrease=-${increase}/${decrease}\]+" \
    $EXPANSION_DIR/cafe/$CAFE_OUT/$(basename ${TREE_FILE/.treefile/_intermediate.treefile})
  fi
done

#for((i=1;i<=$(wc -l $CLADE_LIST | cut -d " " -f1);i++))
#do
#  to_replace=$(cut -f2 $CLADE_LIST | sed -n "$i"p)
#  new_name=$(cut -f1 $CLADE_LIST | sed -n "$i"p)
#  sed -i "s/$to_replace/$new_name/" \
#  ${TREE_FILE/.treefile/_intermediate.treefile}
#done


paste <(grep "Output format" $CAFE_OUT_FILE | sed "s/.*: //;s/[()]//g" | tr ' |,' '\n' | grep . | sed "s/^/</;s/$/>/") \
<(grep "Average Expansion:" $CAFE_OUT_FILE | sed "s/.*:\t//;s/[()]//g" | tr '\t|,' '\n' | grep .) \
> $(dirname $CAFE_OUT_FILE)/Node_expension.txt

awk 'BEGIN {FS=OFS="\t"}

NR == 1 {
    # Store column headers from first row
    for (i = 1; i <= NF; i++) {
        headers[i] = $i
    }
    max_cols = NF
    next
}

{
    # Process data rows (skip header row)
    for (i = 1; i <= NF; i++) {
        # Check if field is numeric and <. 0.05
        if ($i ~ /^-?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/ && $i < 0.05) {
            count[i]++
        }
    }
}

END {
    # Output results with column names
    for (i = 1; i <= max_cols; i++) {
        printf "%s\t%d\n", headers[i], (count[i] ? count[i] : 0)
    }
}' \
$CAFE_PROBA \
> $(dirname $CAFE_OUT_FILE)/Node_proba.txt

MODULES_LOAD R

cat << EOF | R --vanilla
tab_gene_N = read.delim("$GENE_COUNT_FILE",header=T,sep="\t")
#tab_expension = read.delim("$EXP_FILE",header=T,sep="\t")

head(str(tab_gene_N))
tab_gene_N_t = rowSums(as.data.frame(t(tab_gene_N[,-1])))

N_gene = cbind(colnames(tab_gene_N[,-1]),tab_gene_N_t)

#head(str(tab_expension))
#tab_expension_t = rowSums(data.frame(t(tab_expension[,-1])))

#max_expension = max(tab_expension_t)
#min_expension = min(tab_expension_t)

#expension = cbind(colnames(tab_expension[,-1]),(1-(-1))*((tab_expension_t-(-abs(max(tab_expension_t))))/(abs(max(tab_expension_t))-(-abs(max(tab_expension_t)))))-1)
#expension = cbind(colnames(tab_expension[,-1]),1-((tab_expension_t-min_expension)/(max_expension-min_expension)))

write.table(N_gene,paste(dirname("$GENE_COUNT_FILE"),"Node_gene_count.txt",sep="/"),col.names=F,row.names=F,quote=F,sep="\t")
#write.table(expension,paste(dirname("$EXP_FILE"),"Node_expension.txt",sep="/"),col.names=F,row.names=F,quote=F,sep="\t")
EOF

#sed -i "s/\.\([0-9]\+\.\)/<\1/;s/\.\t/>\t/1" $(dirname $CAFE_OUT_FILE)/Node_expension.txt
sed -i "s/\.\([0-9]\+\.\)/<\1/;s/\.\t/>\t/1" $(dirname $GENE_COUNT_FILE)/Node_gene_count.txt

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$2]=$1;next} $1 in a {$1=a[$1] $1}1' \
<(sed "s/</\t</" $(dirname $GENE_COUNT_FILE)/Node_gene_count.txt) \
$(dirname $CAFE_OUT_FILE)/Node_expension.txt \
> $(dirname $CAFE_OUT_FILE)/Node_expension.txt.mod

mv $(dirname $CAFE_OUT_FILE)/Node_expension.txt.mod \
$(dirname $CAFE_OUT_FILE)/Node_expension.txt

for((i=1;i<=$(wc -l <(grep -m1 "TREE " $CAFE_TREE | sed -e 's/:/\n/g' | grep -oP "(?<=<).*(?=>)") | cut -d " " -f1);i++))
do
  node=$(grep -m1 "TREE " $CAFE_TREE | sed -e 's/:/\n/g' | grep -oP "(?<=<).*(?=>)" | sed -n "$i"p)
  expension_rate=$(grep "<${node}>" $(dirname $CAFE_OUT_FILE)/Node_expension.txt | cut -f2)
  nb_genes=$(grep "<${node}>" $(dirname $GENE_COUNT_FILE)/Node_gene_count.txt | cut -f2)
  nb_sign_test=$(grep "<${node}>" $(dirname $CAFE_OUT_FILE)/Node_proba.txt | cut -f2)
  
  if [ -z "${expension_rate}" ]
  then
    expension_rate="0"
  fi

  sed -i -E "s/Node=${node}(,|])/Node=${node},Gene_number=${nb_genes},Expension_rate=${expension_rate},Signif_tests=${nb_sign_test}\1/" \
  $EXPANSION_DIR/cafe/$CAFE_OUT/$(basename ${TREE_FILE/.treefile/_intermediate.treefile})
done

}
### expended/contracted fam per node
EXP_PER_NODE(){

echo "Generating expanded/contracted files per node at $(date)."$'\n'

intermediate_file=$EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/intermediate_file

if [ ! -d "$EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction" ]
then
  mkdir $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction
fi

nb_col=$(expr $(awk -F'\t' '{print NF;exit}' $EXP_FILE) - 1 )
for((i=1; i<=$nb_col; i++))
do
  col_numb=$(expr $i + 1 )
  paste <(cut -f1 $EXP_FILE) <(cut -f$col_numb $EXP_FILE) > $intermediate_file
  node=$(sed -n "1p" $EXP_FILE | cut -f$col_numb | sed "s/<//;s/>//")
  awk 'BEGIN{FS=OFS="\t"} {if ($2 > 0) print $0}' $intermediate_file | \
  cut -f1 | sed "1d" \
  > ${intermediate_file}_expension
  awk 'BEGIN{FS=OFS="\t"} {if ($2 < 0) print $0}' $intermediate_file | \
  cut -f1 | sed "1d" \
  > ${intermediate_file}_contraction
  cat <(sed -n "1p" $COUNT_TABLE) \
  <(grep -f ${intermediate_file}_expension $COUNT_TABLE) \
  > $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${node}_expension.txt
  cat <(sed -n "1p" $COUNT_TABLE) \
  <(grep -f ${intermediate_file}_contraction $COUNT_TABLE) \
  > $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${node}_contraction.txt
  rm ${intermediate_file}
  rm ${intermediate_file}_expension
  rm ${intermediate_file}_contraction
done

for files in $(ls $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction | xargs -n1 basename)
do
  cat \
  <(paste <(sed -n "1p" $COUNT_TABLE) <(echo "Significant") <(echo "p-value")) \
  <(awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$3 FS $2 ;next} $2 in a {print $0,a[$2]}' \
  $CAFE_FAM $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/$files) \
  > $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${files}_new
  mv $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${files}_new \
  $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${files}
done


for files in $(ls $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction | grep -v "new" | xargs -n1 basename)
do
  for((i=1;i<=$(expr $(wc -l $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/$files | cut -d " " -f1) - 1);i++))
  do
    fam=$(sed "1d" $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/$files | cut -f2 | sed -n "${i}p")
    node=$(echo $files | sed "s/\(.*[0-9]\)_.*/\1/" | sed "s/\([0-9]\+\)/<\1>/")
    if [ ! -z "$(grep $fam $CAFE_TREE | grep "${node}\*" )" ]
    then
      sign="yes"
    else
      sign="no"
    fi
    paste <(sed "1d" $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/$files | sed -n "${i}p") <(echo $sign)
  done \
  > $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${files}_new
  cat <( paste <(sed -n "1p" $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/$files) <(echo "Significant in node")) \
  $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${files}_new \
  > $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${files}_new_new
  mv $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${files}_new_new $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${files}
  rm $EXPANSION_DIR/cafe/$CAFE_OUT/expension-contraction/${files}_new
done

echo "files ready at $(date)."
}
#### parsing complete tree
TREE_GEN(){

echo "Generating complete tree at $(date)."$'\n'

#cat <(echo "#nexus"$'\n'"BEGIN TREEs;") \
#<(sed "1s/^/TREE $TAXON = \[\&R\] /" $PHYLO_TREE ) \
#<(echo "END;") | \
#sed "s+);+|;+;s+/+,Bootstrap=+g;s+|;+);+" | \
#sed 's/\(=[0-9]\+\):/\1\]:/g' | \
#sed 's+)\([0-9]\)+)\[\&SH-aLRT=\1+g' \
#> $EXPANSION_DIR/cafe/$CAFE_OUT/phylogenetic_tree.treefile


#for((i=1;i<=$(wc -l $CLADE_LIST | cut -d " " -f1);i++))
#do
#  to_replace=$(cut -f2 $CLADE_LIST | sed -n "$i"p)
#  new_name=$(cut -f1 $CLADE_LIST | sed -n "$i"p)
#  sed -i "s/$to_replace/$new_name/" \
#  $EXPANSION_DIR/cafe/$CAFE_OUT/phylogenetic_tree.treefile
#done

MODULES_LOAD R

Rscript $SCRIPTS/_tree_cafe_figures.r \
$EXPANSION_DIR/cafe/$CAFE_OUT/$(basename ${TREE_FILE/.treefile/_intermediate.treefile}) \
$CAFE_TREE

echo "tree ready at $(date)."
}
#### commands
LAUNCH(){
  if [ "$(echo $CAFE_OUT | grep "K_" | wc -l)"  -eq 1 ]
  then
    TYPE="Gamma"
  else
    TYPE="Base"
  fi
  OPTIONS
  INTERMEDIATE_FILES
  EXP_PER_NODE
  TREE_GEN
}


grep -r "Final Likelihood (-lnL):" $EXPANSION_DIR/cafe/ | \
sed "s/ //g;s/:/\t/g" | awk '{if($3 > max) {max=$3; maxline=$0}} END {print maxline}' \
> $EXPANSION_DIR/cafe/max_lnl.txt

CAFE_OUT=$(cut -f 1 $EXPANSION_DIR/cafe/max_lnl.txt | sed "s+/results/.*+/results/+;s+.*/cafe/++")
LAUNCH
#done
#done