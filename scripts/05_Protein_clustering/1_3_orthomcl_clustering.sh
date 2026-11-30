#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=05_Protein_clustering
prefix="_NEW"

NEW_ANNOT=yes
PROGRAM=orthomcl
TE_DIR="1_HiTE"
ANNOT_DIR="RNAprot_insecta" #"with_RNA_insecta" #protein_hymenoptera  protein_insecta_unbiased  with_RNA_hymenoptera  with_RNA_insecta

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
CLUST_DIR=$WORKDIR/$STEP$prefix/
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/05_Protein_clustering

if [ "$NEW_ANNOT" == "yes" ]
then
PROTEIN_DIR=$WORKDIR/03_Annotation$prefix/$ANNOT_DIR/long_iso/
CLUST_DIR=$WORKDIR/$STEP$prefix/$ANNOT_DIR
elif [ "$NEW_ANNOT" == "no" ]
then
PROTEIN_DIR=$WORKDIR/02_TE_annotation$prefix/$TE_DIR/long_iso_filtered/
fi

PASSED=${PROTEIN_DIR}/passed/busco_passed.txt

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

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# orthomcl
CLUSTERING_ORTHOMCL(){
echo "Starting orthoMCL at $(date)."

cat $CLUST_DIR/$PROGRAM/blast_out/goodProteins_*.out \
> $CLUST_DIR/$PROGRAM/blast_out/goodProteins.out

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
CLUSTERING_ORTHOMCL
