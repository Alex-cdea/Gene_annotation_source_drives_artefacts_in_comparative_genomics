#!/bin/bash

### Setting variables and directories ----------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=07_selection_detection
prefix="_NEW"

NEW_ANNOT=yes
PROGRAM=orthofinder

RE_DIR=1_HiTE
ANNOT_DIR="RNAprot_insecta" #"with_RNA_hymenoptera" #"protein_insecta_unbiased" #"protein_hymenoptera" # "with_RNA_insecta"
WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
SELDET_DIR=$WORKDIR/$STEP$prefix/
ORTHO_DIR=$WORKDIR/05_Protein_clustering$prefix/
TEMP=$WORKDIR/tmp/$STEP/
SCRIPTS=$HOME/scripts/08_selection_detection
SPECIES_TREE=$WORKDIR/07_expansions$prefix/cafe/ultrametric_tree.treefile

if [ "$NEW_ANNOT" == "yes" ]
then
  SELDET_DIR=$WORKDIR/$STEP$prefix/$ANNOT_DIR/
  ORTHO_DIR=$WORKDIR/05_Protein_clustering$prefix/$ANNOT_DIR/
  GFF_LONG_ISO=$WORKDIR/03_Annotation$prefix/$ANNOT_DIR/long_iso/merged/gff
  SPECIES_TREE=$WORKDIR/07_expansions$prefix/$ANNOT_DIR/cafe/ultrametric_tree.treefile
  GFF_EXT=".long_iso.gff"
elif [ "$NEW_ANNOT" == "no" ]
then
  GFF_LONG_ISO=$WORKDIR/02_TE_annotation$prefix/$RE_DIR/long_iso_filtered/gff
  GFF_EXT=".long_iso.minusTEs.gff"
fi


if [ "$PROGRAM" == "orthofinder" ]
then
  ORTHOGROUPS=$ORTHO_DIR/orthofinder/out/Orthogroups.GeneCount.tsv #( $ORTHO_DIR/orthofinder/out/multi_copy/ $ORTHO_DIR/orthofinder/out/single_copy/ )
elif [ "$PROGRAM" = "orthomcl" ]
then
  ORTHOGROUPS=
fi


for DIRS in $SELDET_DIR/mafft $SELDET_DIR/guidance $SELDET_DIR/prank $SELDET_DIR/agat_out/cds $SELDET_DIR/agat_out/prot $SELDET_DIR/paml $SELDET_DIR/iqtree $TEMP
do
if  [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done
#### Options -------------------------------------------------------------------------------------

CNT_FILE=$HOME/config_files/codeml.cnt

maxseq=1000 #$( awk 'END{print NF - 2}' $ORTHOGROUPS) #300 # max number of sequences to be aligned
minrep=30 # minimum percentage of species represented in gene families

ALIGN_SOFT=guidance
GUIDANCE_PARAM=$(echo "--seqType codon --program GUIDANCE2 --msaProgram PRANK --proc_num $THREADS")
MAFFT_PARAM=$(echo "--genafpair --maxiterate 1000 --thread $THREADS --clustalout --leavegappyregion --retree 2")
PRANK_PARAM=$(echo "-f=fasta -protein -iterate=15 +F")
PAL2NAL_PARAM=$(echo "-codontable 1 -output paml  -nogap")
IQTREE_PARAM=$(echo "-T $THREADS --seqtype AA -m LG+I+G")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# preparation for selection detection
SEL_DET_PREP(){

echo $'\n'"Building files for selection detection at $(date)."

awk 'NR>1 {for(i=2; i<=NF; i++) {if($i!=0) $i =1}}1 NF{--NF};1' \
$ORTHOGROUPS | \
awk -v minrep="$minrep" 'NR>1 {maxnf = NF-1} {b=(maxnf*minrep)/100} { for(i=1; i<=NF;i++) j+=$i; a= j; j=0 } {if(a>=b){print $1}}' | \
sed "1"d \
> $SELDET_DIR/orthogroups_table.tsv

grep -f <(cut -f1 $SELDET_DIR/orthogroups_table.tsv) \
$ORTHOGROUPS | \
awk -v maxseq="$maxseq" '{if($NF <= maxseq) {print $1}}' | \
tr '\r\n' '\n' | grep . \
> $SELDET_DIR/orthogroups_table.tsv.mod

mv $SELDET_DIR/orthogroups_table.tsv.mod \
$SELDET_DIR/orthogroups_table.tsv


: > $SELDET_DIR/multi_orthogroups.csv
for orthogroups in $(cat $SELDET_DIR/orthogroups_table.tsv)
do
  ortho_path=$(realpath $(find $(dirname $ORTHOGROUPS)/multi_copy/complete/ $(dirname $ORTHOGROUPS)/single_copy/complete/ -maxdepth 1 -name "${orthogroups}*" | head -1)) # remove /complete/ once finished
  echo $ortho_path
  if [ ! -z "$(echo $ortho_path)" ]
  then
    paste <(echo ${orthogroups}) <(echo $ortho_path) <(echo $SELDET_DIR/paml/${orthogroups}.codeml) | \
    sed "s/\t/,/g" >> $SELDET_DIR/multi_orthogroups.csv
  else
    echo "$orthogroups didn't pass"
  fi
done

sort -k1,1r $SELDET_DIR/multi_orthogroups.csv \
> $SELDET_DIR/multi_orthogroups.csv.mod

mv $SELDET_DIR/multi_orthogroups.csv.mod \
$SELDET_DIR/multi_orthogroups.csv

rm $SELDET_DIR/orthogroups_table.tsv
#for orthodirs in ${ORTHOGROUPS[@]}
#do
#  for multi_copy in $(ls $orthodirs | grep ".fa" | xargs -n1 basename)
#  do
#    paste <(echo ${multi_copy/.fa/}) <(echo $orthodirs/$multi_copy) <(echo $SELDET_DIR/paml/${multi_copy/.fa/.codeml}) | \
#    sed "s/\t/,/g"
#  done
#done > $SELDET_DIR/multi_orthogroups.csv

echo $'\n'"finished at $(date)."

}
# retrieve CDS
CDS_EXTRACTION(){
SPin=$1
SPECIESin=$2
GENOMEin=$3
GFFin=$4
GFFINin=$5

if [ ! -f "$SELDET_DIR/agat_out/${SPin}.nucl.fa" ] || [ ! -s "$SELDET_DIR/agat_out/${SPin}.nucl.fa" ]
then
  #echo "in files $SPECIESin $GENOMEin $GFFin $GFFINin"
  . $SCRIPTS/_cds_extraction.sh $SPECIESin $GENOMEin $GFFin $GFFINin $SELDET_DIR/agat_out/

  sed -i "/[@]/n;s/>/>${SPin}@/" \
  $SELDET_DIR/agat_out/${SPin}.nucl.fa

  sed -i "/[@]/n;s/>/>${SPin}@/" \
  $SELDET_DIR/agat_out/${SPin}.prot.faa

  if [ ! -f "$SELDET_DIR/agat_out/${SPin}.nucl.fa" ] || [ ! -s "$SELDET_DIR/agat_out/${SPin}.nucl.fa" ]
  then
    rm $SELDET_DIR/agat_out/${SPin}*
    . $SCRIPTS/_cds_extraction.sh $SPECIESin $GENOMEin $GFFin $GFFINin $SELDET_DIR/agat_out/

    sed -i "/[@]/n;s/>/>${SPin}@/" \
    $SELDET_DIR/agat_out/${SPin}.nucl.fa

    sed -i "/[@]/n;s/>/>${SPin}@/" \
    $SELDET_DIR/agat_out/${SPin}.prot.faa
  fi
else
  echo "There is nothing to do..."
fi
}
CDS_EXTRACT(){

MODULES_LOAD AGAT

echo $'\n'"Extractind CDS at $(date)."

cat $SPECIES_TREE | \
sed "s/[(),;:]/\n/g" | grep "^[a-zA-Z]" | \
sed "s/GAGA\.00/GAGA-00/" | sort \
> $SELDET_DIR/agat_out/species_in_tree.txt

for sp in $(head -1 $ORTHOGROUPS | awk 'BEGIN{FS="\t";OFS="\n"} {for(i=2; i<=NF-1;i++){print $i}}') #$(cat $(dirname ${ORTHOGROUPS})/multi_copy/complete/*.fa $(dirname ${ORTHOGROUPS})/single_copy/complete/*.fa | grep ">" | grep -f $SELDET_DIR/agat_out/species_in_tree.txt | sed "s/@.*//;s/>//" | sort | uniq ) #remove /complete/ once finished
do
  SPECIES=$(grep $sp $WORKDIR/00_DATA${prefix}/genomelist.chromosome.final.csv | cut -d "," -f1)
  GENOME=$(grep $sp $WORKDIR/00_DATA${prefix}/genomelist.chromosome.final.csv | cut -d "," -f2)
  GFF=$(grep $sp $WORKDIR/00_DATA${prefix}/genomelist.chromosome.final.csv | cut -d "," -f3)
  GFFIN=$GFF_LONG_ISO/${sp}${GFF_EXT}
  sleep 10
  while [[ $(jobs -p | wc -l) -ge $THREADS ]]; do
	sleep 1
  done
  CDS_EXTRACTION $sp $SPECIES $GENOME $GFF $GFFIN &
done

#if [ -f "$SELDET_DIR/agat_out/CDSs.fa" ]
#then
#  rm $SELDET_DIR/agat_out/CDSs.fa
#fi

#cat $SELDET_DIR/agat_out/*.fa \
#> $SELDET_DIR/agat_out/CDSs.fa

echo $'\n'"Step finished at $(date)."
}
#### COMMANDS
SEL_DET_PREP
CDS_EXTRACT