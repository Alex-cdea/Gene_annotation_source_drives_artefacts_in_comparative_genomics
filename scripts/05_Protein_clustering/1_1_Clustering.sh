#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=05_Protein_clustering_bis
prefix="_NEW"

NEW_ANNOT=yes
PROGRAM=orthofinder
#orthofinder orthomcl
TE_DIR="1_HiTE"
ANNOT_DIR="RNAprot_insecta" #"with_RNA_insecta" #protein_hymenoptera  protein_insecta_unbiased  with_RNA_hymenoptera  with_RNA_insecta

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
CLUST_DIR=$WORKDIR/$STEP$prefix/
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/05_Protein_clustering
PHYLO_TREE=$WORKDIR/01_QC$prefix/busco_tree/species_phylogeny/ultrametric_tree.treefile

if [ "$NEW_ANNOT" == "yes" ]
then
PROTEIN_DIR=$WORKDIR/03_Annotation$prefix/$ANNOT_DIR/long_iso/merged/
CLUST_DIR=$WORKDIR/$STEP$prefix/$ANNOT_DIR/
elif [ "$NEW_ANNOT" == "no" ]
then
PROTEIN_DIR=$WORKDIR/02_TE_annotation$prefix/$TE_DIR/long_iso_filtered/
fi

#PASSED=${PROTEIN_DIR}/passed/busco_passed.txt
PASSED=$(echo ${PROTEIN_DIR} | sed "s+merged/++")/passed/busco_passed.txt

for dirs in $CLUST_DIR/$PROGRAM $TEMP/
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

REDO="no" # yes no

SEQ_RANGE=$(seq 1 0.5 6)
ORTHOMCL_CONFIG_FILE=$HOME/config_files/orthomcl.config.template

TAX=$WORKDIR/FAM_taxonomy_full.tsv

HOST_NAME=$(grep "dbConnectString=" $ORTHOMCL_CONFIG_FILE | cut -d ":" -f4)
USER_NAME=$(grep "dbLogin=" $ORTHOMCL_CONFIG_FILE | cut -d "=" -f2)
DB_NAME=$(grep "dbConnectString=" $ORTHOMCL_CONFIG_FILE | cut -d ":" -f3)
PASSWORD_MYSQL=$(grep "dbPassword=" $ORTHOMCL_CONFIG_FILE | cut -d "=" -f2)

ORTHOMCL_PARAM=$(echo "--cpu $THREADS --temp_dir $TEMP")
BLAST_PARAM_ORTHOMCL=$(echo "-outfmt 6 -num_threads $THREADS")

ORTHOFINDER_PARAM=$(echo "-t $THREADS -a $THREADS -M msa -T fasttree -S diamond -1 -s ${PHYLO_TREE}.ortho -I 2.5")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# renaming sequences
RENAME_SEQ(){
echo "Renaming sequences at $(date)."

if [ ! -d "$PROTEIN_DIR/renamed/" ]
then
mkdir -p $PROTEIN_DIR/renamed/
fi

for files in $(ls $PROTEIN_DIR/*.faa | xargs -n1 basename)
do
GENOME_NAME=${files/.faa/}
sed "s+>${GENOME_NAME}@+>+;s+>+>${GENOME_NAME}@+" \
$PROTEIN_DIR/$files \
> $PROTEIN_DIR/renamed/$files
done

PROTEIN_DIR=$PROTEIN_DIR/renamed/
}
## tree prep
TREE_PREP(){
echo "Generating tree for orthofinder at $(date)."

cp ${PHYLO_TREE} \
${PHYLO_TREE}.ortho

sed -i "s/'//g" ${PHYLO_TREE}.ortho

ls $PROTEIN_DIR/ | grep ".faa" | xargs -n1 basename | \
sed "s/\.faa//" \
> $(dirname ${PHYLO_TREE})/sp_list.ortho.txt

MODULES_LOAD R

cat << EOF | R --no-save
#### packages ####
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
#### loading tree ####
tree <- read.tree("${PHYLO_TREE}.ortho")
list <- read.delim("$(dirname ${PHYLO_TREE})/sp_list.ortho.txt",header=F)
tree = keep.tip(tree, unlist(list))
write.tree(tree,file="${PHYLO_TREE}.ortho")
EOF

}
# Orthofinder
CLUSTERING_ORTHOFINDER(){
echo "Starting orthofinder at $(date)."

MODULES_LOAD ORTHOFINDER

if [ ! -d "$CLUST_DIR/$PROGRAM" ]
then
  mkdir -p $CLUST_DIR/$PROGRAM/
fi

cd $CLUST_DIR/$PROGRAM/

if [ -d "$CLUST_DIR/$PROGRAM/out" ]
then
  echo "Warning: output already exists..."
  if [ "$REDO" == "yes" ]
  then
    echo "Removing output."
    rm -r $CLUST_DIR/$PROGRAM/out
  fi
fi

if [ "$(ls $CLUST_DIR/$PROGRAM/out/*/Orthogroups/Orthogroups.GeneCount.tsv | wc -l)" -eq "0" ] || [ ! -f "$CLUST_DIR/$PROGRAM/out/*/Orthogroups/Orthogroups.GeneCount.tsv" ]
then
  orthofinder -og \
  $ORTHOFINDER_PARAM \
  -f $PROTEIN_DIR/ \
  -o $CLUST_DIR/$PROGRAM/out
fi

#orthofinder \
#$ORTHOFINDER_PARAM \
#-b $CLUST_DIR/$PROGRAM/out/Results_Mar09

echo "Orthofinder finished at $(date)."

OUT_OF=$(basename $(ls -lth $CLUST_DIR/$PROGRAM/out/ | grep "Results_" | sed -n "1"p | sed "s/.* //" ))
. $SCRIPTS/_sequence_extraction.sh $CLUST_DIR/$PROGRAM/out/$OUT_OF/Orthogroups/ $PASSED
cp $CLUST_DIR/$PROGRAM/out/$OUT_OF/Orthogroups/Orthogroups.GeneCount.tsv \
$CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.tsv

MODULES_LOAD R

echo "summarizing results at $(date)"

Rscript --no-save \
$SCRIPTS/_clustering_summary.r \
$CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.tsv \
$TAX

Rscript --no-save $SCRIPTS/_orthology_proportions.r \
$CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.tsv \
$CLUST_DIR/$PROGRAM/out/$OUT_OF/Orthogroups/Orthogroups_UnassignedGenes.tsv \
$CLUST_DIR/$PROGRAM/out/Orthology.per_assembly.tsv

}
# orthomcl
CLUSTERING_ORTHOMCL(){
echo "Starting orthoMCL at $(date)."

MODULES_LOAD ORTHOMCL

for directories in long_iso adjustfasta filterfasta blastdb blast_out parsed_results clustered_prot
do
  if [ ! -d "$CLUST_DIR/$PROGRAM/$directories" ]
  then
    mkdir -p $CLUST_DIR/$PROGRAM/$directories
  fi
done

cd $CLUST_DIR/$PROGRAM/


for prot_files in $(ls $PROTEIN_DIR/*.faa | xargs -n1 basename)
do
  echo "$(basename ${prot_files/.faa/})"
done \
> $CLUST_DIR/$PROGRAM/list_assemblies.txt

awk 'BEGIN{FS=OFS="\t"} {$2 = "seq_" NR}1' \
$CLUST_DIR/$PROGRAM/list_assemblies.txt \
> $CLUST_DIR/$PROGRAM/list_assemblies.txt.mod

mv $CLUST_DIR/$PROGRAM/list_assemblies.txt.mod \
$CLUST_DIR/$PROGRAM/list_assemblies.txt

for prot_files in $(ls $PROTEIN_DIR/*.faa | xargs -n1 basename)
do
  if [ ! -f "$CLUST_DIR/$PROGRAM/long_iso/$prot_files" ]
  then
    sed "s/|/_/g;s/:/-/g" $PROTEIN_DIR/$prot_files > $CLUST_DIR/$PROGRAM/long_iso/$prot_files
    taxoncode=$(grep $(basename ${prot_files/.faa/}) $CLUST_DIR/$PROGRAM/list_assemblies.txt | cut -f2)
    cd $CLUST_DIR/$PROGRAM/adjustfasta
    orthomclAdjustFasta $taxoncode $CLUST_DIR/$PROGRAM/long_iso/$prot_files 2
  fi
done

cd $CLUST_DIR/$PROGRAM/filterfasta

orthomclFilterFasta $CLUST_DIR/$PROGRAM/adjustfasta 10 20


for sequences in $(ls $CLUST_DIR/$PROGRAM/adjustfasta/*.fasta | xargs -n1 basename)
do
  echo "${sequences/.fasta/},$CLUST_DIR/$PROGRAM/adjustfasta/$sequences,$CLUST_DIR/$PROGRAM/blast_out/goodProteins_${sequences/.fasta/}.out"
done \
> $CLUST_DIR/$PROGRAM/blast_jobs.csv

MODULES_LOAD NCBI-BLAST

# mk blast db
echo "Preparing blast db at $(date)"
makeblastdb -in $CLUST_DIR/$PROGRAM/filterfasta/goodProteins.fasta \
-parse_seqids -blastdb_version 5 -title "goodProteins" \
-dbtype prot -out $CLUST_DIR/$PROGRAM/blastdb/goodProteins

}
NOPE(){
MODULES_LOAD NCBI-BLAST

# blastp
echo "Preparing blast db at $(date)"
makeblastdb -in $CLUST_DIR/$PROGRAM/filterfasta/goodProteins.fasta \
-parse_seqids -blastdb_version 5 -title "goodProteins" \
-dbtype prot -out $CLUST_DIR/$PROGRAM/blastdb/goodProteins

echo "Starting blastp all-vs-all at $(date)"
blastp -query $CLUST_DIR/$PROGRAM/filterfasta/goodProteins.fasta \
-db $CLUST_DIR/$PROGRAM/blastdb/goodProteins \
$BLAST_PARAM_ORTHOMCL \
-out $CLUST_DIR/$PROGRAM/blast_out/goodProteins.out


MODULES_LOAD ORTHOMCL

# formating blast output

awk -F'\t' 'NR>0{sub(":","|",$2)}1' OFS='\t' \
$CLUST_DIR/$PROGRAM/blast_out/goodProteins.out \
> $CLUST_DIR/$PROGRAM/blast_out/new_goodProteins.out

# parsing output for mysql
echo "Parsing for mysql at $(date)"
cd $CLUST_DIR/$PROGRAM/parsed_results
orthomclBlastParser \
$CLUST_DIR/$PROGRAM/blast_out/new_goodProteins.out \
$CLUST_DIR/$PROGRAM/adjustfasta/ \
>> $CLUST_DIR/$PROGRAM/similarSequences.txt


mysql_tables=( BestHit BestInterTaxonScore BestQueryTaxonScore BetterHit CoOrthNotOrtholog CoOrtholog CoOrthologAvgScore CoOrthologCandidate CoOrthologTaxon CoOrthologTemp InParalog InParalog2Way InParalogAvgScore InParalogOrtholog InParalogTaxonAvg InParalogTemp InplgOrthTaxonAvg InplgOrthoInplg InterTaxonMatch Ortholog Ortholog2Way OrthologAvgScore OrthologTaxon OrthologTemp OrthologUniqueId SimilarSequences UniqSimSeqsQueryId )

for tables in ${mysql_tables[@]}
do
echo "DROP TABLE IF EXISTS ${tables};" | mysql --host=$HOST_NAME --user=$USER_NAME --password=$PASSWORD_MYSQL $DB_NAME
done

echo "mysql --host=$HOST_NAME --user=$USER_NAME --password=$PASSWORD_MYSQL $DB_NAME"
if [ -z "$(mysqlshow --host=$HOST_NAME --user=$USER_NAME --password=$PASSWORD_MYSQL $DB_NAME | grep "SimilarSequences")" ]
then

orthomclInstallSchema \
$ORTHOMCL_CONFIG_FILE \
$CLUST_DIR/$PROGRAM/orthomcl_install_schema.log
fi

# loading parsed results
orthomclLoadBlast \
$ORTHOMCL_CONFIG_FILE \
$CLUST_DIR/$PROGRAM/similarSequences.txt

# call pairs
orthomclPairs \
$ORTHOMCL_CONFIG_FILE \
pairs.log \
cleanup=no

# get results
orthomclDumpPairsFiles \
$ORTHOMCL_CONFIG_FILE

# clustering
cd $OrthoMCL_DIR/clustered_prot
for i in $SEQ_RANGE
do
mcl $CLUST_DIR/$PROGRAM/parsed_results/mclInput \
--abc -I ${i} -o $CLUST_DIR/$PROGRAM/clustered_prot/groups_${i}.txt
orthomclMclToGroups OG${i}_ 1000 \
< $CLUST_DIR/$PROGRAM/clustered_prot/groups_${i}.txt \
> $CLUST_DIR/$PROGRAM/clustered_prot/named_groups_${i}.txt
done

# formatting results
for i in $SEQ_RANGE
do
$BIN/CopyNumberGen.sh \
named_groups_${i}.txt \
> $CLUST_DIR/$PROGRAM/clustered_prot/named_groups_${i}_freq.txt
$BIN/ExtractSCOs.sh \
named_groups_${i}_freq.txt \
> $CLUST_DIR/$PROGRAM/clustered_prot/scos_list_${i}.txt # single copies
done

echo "Number of single copy orthologs predicted:"
for files in $(ls $CLUST_DIR/$PROGRAM/clustered_prot/ | grep "scos_list_" | xargs -n1 basename)
do
wc -l $CLUST_DIR/$PROGRAM/clustered_prot/$files
done

# extract sequences
echo "extracting sequences"
cd $CLUST_DIR/$PROGRAM

$BIN/ExtractSeq.sh \
-o orthogroups \
$OrthoMCL_DIR/clustered_prot/named_groups_${MAX_VAL}.txt \
$OrthoMCL_DIR/filterfasta/goodProteins.fasta

echo "OrthoMCL finished at $(date)."
}
### running
RENAME_SEQ
TREE_PREP
if [ "$PROGRAM" == "orthofinder" ]
then
CLUSTERING_ORTHOFINDER
elif [ "$PROGRAM" == "orthomcl" ]
then
CLUSTERING_ORTHOMCL
fi
