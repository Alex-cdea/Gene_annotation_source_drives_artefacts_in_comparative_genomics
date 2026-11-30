#!/bin/bash

### Setting variables and directories ----------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=01_QC
prefix="_ALL"

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
QC_DIR=$WORKDIR/$STEP$prefix
PROTEINS=$QC_DIR/longuest_isoforms
GFF_STATS=$QC_DIR/gff_stats
BUSCO_G=$QC_DIR/busco_genome
BUSCO_P=$QC_DIR/busco_proteome
QUAST=$QC_DIR/quast
BLAST_OUT=$QC_DIR/blast_out
INDEX_OUT=$QC_DIR/genome_index
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/01_Quality_control
FAM_LIST=$WORKDIR/FAM_taxonomy_full.tsv

for DIRS in $QC_DIR/busco_tree/mafft/ $QC_DIR/busco_tree/trimal/ $QC_DIR/busco_tree/iqtree/ $QC_DIR/busco_tree/species_phylogeny/concat_file/
do

if [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done

#### Options -------------------------------------------------------------------------------------

PART_MODE="group" # type of partition used, either "gene" for 1 partition = 1 gene or "group" for 5 groups of genes clustered according to evolutionary rates (1 partition = 1 group)

NB_ASSEMBLIES=$(cat $QC_DIR/busco_tree/iqtree/*.treefile | sed "s/[();,:]/\n/g" |  grep . | grep -v "^[0-9]" | sort | uniq | wc -l )
NB_SEQ=$(ls $QC_DIR/busco_tree/iqtree/*.treefile | wc -l) #50000 #$(expr $(ls $QC_DIR/busco_tree/iqtree/*.treefile | wc -l) \* 15 )
if [ "$PART_MODE" == "group" ]
then
NBALIGN=200 #$(expr $NB_SEQ / $NB_ASSEMBLIES + 1) #300 # nb of alignments to keep for tree generation
elif [ "$PART_MODE" == "gene" ]
then
NBALIGN=$(expr $NB_SEQ / $NB_ASSEMBLIES + 1)
fi
MAFFT_PARAM=$(echo "--genafpair --maxiterate 1000 --thread $THREADS --leavegappyregion --retree 2")
TRIMAL_PARAM=$(echo "-gt 0.6")
ASTRAL_PARAM=$(echo "--branch-annotate 2 -C -T $THREADS")
IQTREE_S_PARAM=$(echo "-T $THREADS -m JTT+I+G4")
IQTREE_PARAM=$(echo "-T $THREADS --alrt 1000 -B 1000 -m MFP --merit BIC")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# evol rate
GET_EVOL_RATE(){

echo "Summarising evolution rates per sequence at $(date)."

for files in $(ls $QC_DIR/busco_tree/iqtree/*.iqtree | xargs -n1 basename )
do
paste <(echo $files | sed "s/\.fa.*//") <(grep "Gamma shape alpha:" $QC_DIR/busco_tree/iqtree/$files | sed "s/.* //")
done | \
sort -k2,2n \
> $QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt

MODULES_LOAD R

cat << EOF | R --no-save
tab = read.delim("$QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt", header=F,sep="\t")
group = kmeans(tab[,2], 5, iter.max = 1000,
nstart = 1)
tab\$cluster = group\$cluster
write.table(tab,"$QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt.mod", sep="\t",
col.names=F,row.names=F,quote=F)
EOF

mv $QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt.mod \
$QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt

for files in $(ls $QC_DIR/busco_tree/iqtree/*.treefile | xargs -n1 basename )
do
  nb_sp=$(cat $QC_DIR/busco_tree/iqtree/$files | sed "s/[();,:]/\n/g" |  grep . | grep -v "^[0-9]" | wc -l)
  echo "${files/.fa.treefile/}"$'\t'"$nb_sp"
done | \
sort -k2,2nr \
> $QC_DIR/busco_tree/species_phylogeny/concat_file/nb_sp.txt

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2;next} $1 in a {$4=a[$1]}1' \
$QC_DIR/busco_tree/species_phylogeny/concat_file/nb_sp.txt \
$QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt \
> $QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt.mod

mv $QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt.mod \
$QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt

rm $QC_DIR/busco_tree/species_phylogeny/concat_file/nb_sp.txt

for group in $(cut -f 3 $QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt | sort | uniq)
do
  sort -k4,4nr $QC_DIR/busco_tree/species_phylogeny/concat_file/evol_rates.txt | \
  awk -v g="$group" -v dir="$QC_DIR/busco_tree/species_phylogeny/concat_file/temp/" 'BEGIN{FS=OFS="\t"} {if($3 == g) {print dir $1 ".fa"}}' | \
  grep . -m $(expr $NBALIGN / 5) \
  > $QC_DIR/busco_tree/species_phylogeny/concat_file/group_${group}.txt
done

echo "Summary finished at $(date)."
}
# concatenation ---------------------------------------------------------------------------
CONCAT_ALIGN(){
MODULES_LOAD GOALIGN

if [ "$PART_MODE" == "gene" ]
then

for files in $(ls $QC_DIR/busco_tree/trimal/*.fa | xargs -n1 basename)
do
  if [ ! -f "$QC_DIR/busco_tree/species_phylogeny/concat_file/$files" ] && [ "$(grep ">" $QC_DIR/busco_tree/trimal/$files | sort | uniq | wc -l)" -gt "$(expr $NB_ASSEMBLIES - $(expr $NB_ASSEMBLIES \* 10 / 100) )" ]
  then
    ln -s $QC_DIR/busco_tree/trimal/$files \
    $QC_DIR/busco_tree/species_phylogeny/concat_file/$files
  fi
done

for files in $(ls $QC_DIR/busco_tree/species_phylogeny/concat_file/*.fa | xargs -n1 basename)
do
  if [ ! -f "$QC_DIR/busco_tree/iqtree/${files}.treefile" ]
  then
   rm $QC_DIR/busco_tree/species_phylogeny/concat_file/$files
 fi
done

ls $QC_DIR/busco_tree/species_phylogeny/concat_file/*.fa | \
sort -R | head -$NBALIGN | xargs -n1 basename \
> $QC_DIR/busco_tree/species_phylogeny/concat_file/keep

for files in $(ls $QC_DIR/busco_tree/species_phylogeny/concat_file/*.fa | xargs -n1 basename)
do
  if [ ! -z "$(grep "$files" $QC_DIR/busco_tree/species_phylogeny/concat_file/keep)" ]
  then
    sed "/>/! s/[BJOUZ]/-/g" $QC_DIR/busco_tree/species_phylogeny/concat_file/$files \
    > $QC_DIR/busco_tree/species_phylogeny/concat_file/$files.mod
    mv $QC_DIR/busco_tree/species_phylogeny/concat_file/$files.mod \
    $QC_DIR/busco_tree/species_phylogeny/concat_file/$files
  else
    rm $QC_DIR/busco_tree/species_phylogeny/concat_file/$files
  fi
done

echo "starting goalign at $(date)"
goalign concat -i $QC_DIR/busco_tree/species_phylogeny/concat_file/*.fa \
-o $QC_DIR/busco_tree/species_phylogeny/concat_file/allseqs.fas

grep ">" $QC_DIR/busco_tree/species_phylogeny/concat_file/allseqs.fas | \
sed "s/>//;s/ .*//" \
> $QC_DIR/busco_tree/species_phylogeny/concat_file/headers_allseqs.fas.txt

rm $QC_DIR/busco_tree/species_phylogeny/concat_file/keep

elif [ "$PART_MODE" == "group" ]
then

if [ ! -d "$QC_DIR/busco_tree/species_phylogeny/concat_file/temp/" ]
then
  mkdir -p $QC_DIR/busco_tree/species_phylogeny/concat_file/temp/
fi

for files in $(ls $QC_DIR/busco_tree/trimal/*.fa | xargs -n1 basename)
do
  cp $QC_DIR/busco_tree/trimal/$files \
  $QC_DIR/busco_tree/species_phylogeny/concat_file/temp/$files
  sed -i "/>/! s/[BJOUZ]/-/g" \
  $QC_DIR/busco_tree/species_phylogeny/concat_file/temp/$files
done

for files in $(ls $QC_DIR/busco_tree/species_phylogeny/concat_file/group_*.txt | xargs -n1 basename)
do
  goalign concat -i $(cat $QC_DIR/busco_tree/species_phylogeny/concat_file/$files) \
  -o $QC_DIR/busco_tree/species_phylogeny/concat_file/allseqs_${files/.txt/}.part
done

rm -r $QC_DIR/busco_tree/species_phylogeny/concat_file/temp/

goalign concat -i $QC_DIR/busco_tree/species_phylogeny/concat_file/allseqs_*.part \
-o $QC_DIR/busco_tree/species_phylogeny/concat_file/allseqs_group.fas

grep ">" $QC_DIR/busco_tree/species_phylogeny/concat_file/allseqs_group.fas | \
sed "s/>//;s/ .*//" \
> $QC_DIR/busco_tree/species_phylogeny/concat_file/headers_allseqs.fas.txt

fi
}
# tree astral ---------------------------------------------------------------------------------
TREE_GEN_CO_ASTRAL(){
MODULES_LOAD ASTRAL

echo "starting iqtree on astral at $(date)"

for files in $(ls $QC_DIR/busco_tree/iqtree/*.treefile | xargs -n1 basename) #$(ls $QC_DIR/busco_tree/species_phylogeny/concat_file/*.fa | xargs -n1 basename)
do 
  cat $QC_DIR/busco_tree/iqtree/${files}
done \
> $QC_DIR/busco_tree/species_phylogeny/tree_for_astral.tre

astral $ASTRAL_PARAM \
-i $QC_DIR/busco_tree/species_phylogeny/tree_for_astral.tre \
-o $QC_DIR/busco_tree/species_phylogeny/astral_tree.tre

sed "s/[0-9]\.[0-9][0-9][0-9]\+//g;s/[0-9]://g;s/://g" $QC_DIR/busco_tree/species_phylogeny/astral_tree.tre \
> $QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint



awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$3]=$0; next} $2 in a{$3=a[$2]}1' \
$FAM_LIST \
<(sed "s/[();:,]/\n/g" \
$QC_DIR/busco_tree/species_phylogeny/astral_tree.tre | \
grep "[a-zA-Z]" | sed "s/^rd/_rd/" | \
awk 'BEGIN{FS=OFS="\t"} split($1,a,"_") {$2=a[3]}1' | \
sed "s/_rd/rd/") \
> $QC_DIR/busco_tree/species_phylogeny/tree_sp_list.txt


}
# trees iqtree -----------------------------------------------------------------------------

# on concatenated sequences
TREE_GEN_ML_IQTREE(){
building_partition(){
TYPE=$1

if [ "$TYPE" == "gene" ]
then
  EXTENSION=".fa" # .fa or .part
  CONCAT_FILE="allseqs.fas"
  OUTPUT_F="partition.nexus"
  ADD=""
elif [ "$TYPE" == "group" ]
then
  EXTENSION=".part" # .fa or .part
  CONCAT_FILE="allseqs_group.fas"
  OUTPUT_F="partition_group.nexus"
  ADD="_group"
fi

MODULES_LOAD SEQKIT

echo "building nexus partition file at $(date)"

if [ ! -d " $QC_DIR/busco_tree/species_phylogeny/concat_file/index/" ]
then
mkdir -p $QC_DIR/busco_tree/species_phylogeny/concat_file/index/
fi

for seq_file in $(ls $QC_DIR/busco_tree/species_phylogeny/concat_file/*$EXTENSION | xargs -n1 basename)
do
seqkit faidx $QC_DIR/busco_tree/species_phylogeny/concat_file/$seq_file
mv $QC_DIR/busco_tree/species_phylogeny/concat_file/${seq_file}.fai \
$QC_DIR/busco_tree/species_phylogeny/concat_file/index/
done

for index_file in $(ls $QC_DIR/busco_tree/species_phylogeny/concat_file/index/*${EXTENSION}.fai | xargs -n1 basename)
do
paste <(echo ${index_file/${EXTENSION}.fai/}) \
<(sed -n "1p" $QC_DIR/busco_tree/species_phylogeny/concat_file/index/$index_file | cut -f2)
done \
> $QC_DIR/busco_tree/species_phylogeny/concat_file/list_fasta_length${ADD}.tab

MODULES_LOAD R

# adding cumulative positions
cat << EOF | R --vanilla
tab = read.delim2("$QC_DIR/busco_tree/species_phylogeny/concat_file/list_fasta_length${ADD}.tab",header=F,sep="\t")
options(scipen=999)
for(i in 1:nrow(tab)){
if(i == 1){
tab[i,3] = 1
tab[i,4] = tab[i,2]
}else if(i > 1){
tab[i,3] = tab[(i-1),4] + 1
tab[i,4] = tab[i,3] + tab[i,2] - 1
}
}
write.table(tab,"$QC_DIR/busco_tree/species_phylogeny/concat_file/list_fasta_length${ADD}.tab.mod",quote=F,col.names=F,row.names=F,sep="\t")
EOF

MODULES_LOAD SEQKIT

nb_char_concat=$(seqkit grep -p $(grep ">" $QC_DIR/busco_tree/species_phylogeny/concat_file/$CONCAT_FILE | sed -n "1p" | sed "s/>//") $QC_DIR/busco_tree/species_phylogeny/concat_file/$CONCAT_FILE | grep -v ">" | tr "\n" "," | sed "s/,//g" | wc -c)
align_length=$(tail -1 $QC_DIR/busco_tree/species_phylogeny/concat_file/list_fasta_length${ADD}.tab.mod | cut -f4)

if [ "$nb_char_concat" != "$align_length" ]
then
  echo "problem in list_fasta_length${ADD}.tab: lengths of concatenated alignment don't match"
  exit
fi

mv $QC_DIR/busco_tree/species_phylogeny/concat_file/list_fasta_length${ADD}.tab.mod $QC_DIR/busco_tree/species_phylogeny/concat_file/list_fasta_length${ADD}.tab

cat <(echo "#nexus"$'\n'"begin sets;") \
<(cut -f1,3,4 $QC_DIR/busco_tree/species_phylogeny/concat_file/list_fasta_length${ADD}.tab | sed "s/\t/ = /;s/\t/ - /;s/^/  charset /;s/$/;/") \
<(echo "end;") \
> $QC_DIR/busco_tree/species_phylogeny/concat_file/$OUTPUT_F
}

filter_tree(){
echo "Filtering unused branches at $(date)."

MODULES_LOAD R

cp $QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint \
$QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint.unfiltr

cat << EOF | R --vanilla
pkg_to_install = c("ape","phytools")
pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
if(is.element(pkg_to_install[i], pkg) == FALSE){
install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org")
}
}
for(i in 1:length(pkg_to_install)){
library(noquote(pkg_to_install[i]),character.only = TRUE)
}
INPUTTREE="$QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint"
INPUTSEQ="$QC_DIR/busco_tree/species_phylogeny/concat_file/headers_allseqs.fas.txt"
tree<-read.tree(INPUTTREE)
tree
keep<-read.delim(INPUTSEQ,header=F,sep="\t")
new_tree=keep.tip(tree,keep[,1])
new_tree
write.tree(new_tree, "$QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint.filtr")
EOF

CONSTRAINT_TREE=$QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint.filtr
}

nope(){
if [ "$PART_MODE" == "gene" ]
then
  if [ ! -f "$QC_DIR/busco_tree/species_phylogeny/concat_file/partition.nexus" ] || [ ! -s "$QC_DIR/busco_tree/species_phylogeny/concat_file/partition.nexus" ]
  then
    building_partition gene
  fi
elif [ "$PART_MODE" == "group" ]
then
  if [ ! -f "$QC_DIR/busco_tree/species_phylogeny/concat_file/partition_group.nexus" ] || [ ! -s "$QC_DIR/busco_tree/species_phylogeny/concat_file/partition_group.nexus" ]
  then
    building_partition group
  fi
fi


CONSTRAINT_TREE=$QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint

NB_T_TREE=$(sed "s/[(),;:]/\n/g" $CONSTRAINT_TREE | grep -v "=" | grep "[a-zA-Z]" | wc -l)
T_IN_ALIGN=$(grep -f $QC_DIR/busco_tree/species_phylogeny/concat_file/headers_allseqs.fas.txt <(sed "s/[(),;:]/\n/g" $CONSTRAINT_TREE | grep -v "=" | grep "[a-zA-Z]") | wc -l)

if [ "$T_IN_ALIGN" -ne "$NB_T_TREE" ]
then
  filter_tree
fi
}

MODULES_LOAD IQTREE

echo "starting iqtree at $(date)"

if [ "$PART_MODE" == "gene" ]
then
  IN_MATRIX="allseqs.fas"
  IN_PART="partition.nexus"
#  CONSTRAINT_TREE=$QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint.filtr
  OUT_PREFIX="supermatrix_partition"
elif [ "$PART_MODE" == "group" ]
then
  IN_MATRIX="allseqs_group.fas"
  IN_PART="partition_group.nexus"
#  CONSTRAINT_TREE=$QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint.unfiltr
  OUT_PREFIX="supermatrix_partition_group_new"
fi

CONSTRAINT_TREE=$QC_DIR/busco_tree/species_phylogeny/astral_tree.constraint.filtr

iqtree2 \
-s $QC_DIR/busco_tree/species_phylogeny/concat_file/$IN_MATRIX \
--prefix $QC_DIR/busco_tree/species_phylogeny/$OUT_PREFIX \
-p $QC_DIR/busco_tree/species_phylogeny/concat_file/$IN_PART \
-g $CONSTRAINT_TREE \
$IQTREE_PARAM

#iqtree2 \
#-s $QC_DIR/busco_tree/species_phylogeny/concat_file/$IN_MATRIX \
#--prefix $QC_DIR/busco_tree/species_phylogeny/${OUT_PREFIX}_no_constraint \
#-p $QC_DIR/busco_tree/species_phylogeny/concat_file/$IN_PART \
#$IQTREE_PARAM


echo "iqtree finished at $(date)"

}

#### COMMANDS

#GET_EVOL_RATE
#CONCAT_ALIGN
#if [ ! -f "$QC_DIR/busco_tree/species_phylogeny/astral_tree.tre" ] || [ ! -s "$QC_DIR/busco_tree/species_phylogeny/astral_tree.tre" ]
#then
  #TREE_GEN_CO_ASTRAL
#fi
TREE_GEN_ML_IQTREE