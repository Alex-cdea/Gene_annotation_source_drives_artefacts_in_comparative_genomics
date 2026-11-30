#!/usr/bin/env bash

#set -euo pipefail
#trap 's=$?; echo >&2 "$0: Error on line "$LINENO": $BASH_COMMAND"; $s' ERR

### Setting variables and directories ------------------------------------------------------------

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=01_QC
prefix=""

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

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
FAM_LIST=$WORKDIR/FAM_taxonomy_full.tsv
SCRIPTS=$HOME/scripts/01_Quality_control

for DIRS in $BLAST_OUT/ $TEMP/
do

if [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done

#### Options -------------------------------------------------------------------------------------

DB=$(readlink -f $WORKDIR/databases)

NCBI_DB=$DB/ncbi_db_07-01-25/
NT_DB=$NCBI_DB/NT
NR_DB=$NCBI_DB/NR
NCBI_TAX=$NCBI_DB/TAX/
SQL_TABLE=$NCBI_DB/TAX/
AC2TAX=$NCBI_DB/TAX/nucl_gb.accession2taxid.txt
TAX_NAMES=$NCBI_DB/TAX/names.txt
TAX_NODES=$NCBI_DB/TAX/nodes.txt

export BLASTDB=$NT_DB:$NR_DB

FCS_DB=$DB/ncbi_fcs_db_25_02_25/

TAXID=7399 #hymenoptera
TAXNAME="Hymenoptera"

CUT_OFF=1000
NB_HITS=5

FCS_PARAM=$(echo "--gx-db $FCS_DB --tax-id $TAXID --save-hits TRUE --generate-logfile TRUE")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1
do_stack=$2

. $BIN/MODULES_LOAD.sh $to_load $do_stack
}
#### Starting ------------------------------------------------------------------------------------
# CLEANUP
TPM_CLEAN(){
rm -r $TEMP/
}
# Unzipping
UNZ_GFFFASTA(){
GFF_FASTA=$1

. $BIN/UNZ_GFFFASTA.sh ${GENOME} ${GFF} ${GFF_FASTA}
}

# Contamination
#blastn
CONTAM_BLASTN(){
NAME="BLAST_N"

UNZ_GFFFASTA


if [ ! -d "$BLAST_OUT/$BASENAME_GENOME" ]
then
  mkdir -p $BLAST_OUT/$BASENAME_GENOME
fi

if [ ! -f "$BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.taxonomy.rpt" ] || [ ! -s "$BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.taxonomy.rpt" ]
then

  echo $'\n'"Checking contamination by fcs ncbi at $(date)."

  MODULES_LOAD SINGULARITY
  MODULES_LOAD FCS stack


  FCS=$CONDA_PREFIX/bin/fcs.py

  python3 $FCS \
  screen genome \
  --fasta $GENOME \
  --out-dir $BLAST_OUT/$BASENAME_GENOME \
  $FCS_PARAM

fi

if [ ! -f "$BLAST_OUT/$BASENAME_GENOME/output_taxonomy.txt" ] || [ ! -s "$BLAST_OUT/$BASENAME_GENOME/output_taxonomy.txt" ] 
then

  echo $'\n'"Generating contamination table at $(date)."
  MODULES_LOAD ENTREZ-DIRECT

  for taxid in $(grep -v "#" $BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.taxonomy.rpt | cut -f 7 | sort | uniq | grep .)
  do
    paste <(echo "$taxid") <(efetch -db taxonomy -id $taxid -format xml | \
    xtract -pattern Taxon -block "*/Taxon" \
	-if Rank -equals order -or Rank -equals family -or Rank -equals genus \
    -element ScientificName)
  done \
  > $BLAST_OUT/$BASENAME_GENOME/output_taxonomy.txt

fi

awk -v taxname="$TAXNAME" 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$0; next} $7 in a {split(a[$7],b,"\t"); if(a[$7] ~ taxname){$33 = "anml:" taxname ":" b[3] ":" b[4]}}1' \
$BLAST_OUT/$BASENAME_GENOME/output_taxonomy.txt \
$BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.taxonomy.rpt \
> $BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.taxonomy.rpt.mod

awk  -v assembly="$BASENAME_GENOME" 'BEGIN{FS=OFS="\t"}  1{ tot_len += $2 } ; {a[$32 FS $33] += $2} END{for (i in a) print i, a[i]/tot_len*100, assembly}' \
$BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.taxonomy.rpt.mod | \
grep -v $'\t\t'"\|result" \
> $BLAST_OUT/$BASENAME_GENOME/output_summary.tsv

#MODULES_LOAD R

#Rscript --no-save $SCRIPTS/_taxonomy_attribution.r \
#$BLAST_OUT/out/$(basename ${INPUT_GEN}.nt_sorted_uniq${NB_HITS}.out) \
#$BLAST_OUT/out/$(basename ${INPUT_GEN}.nt.tax.tbl.out) \
#$SQL_TABLE \
#$NCBI_TAX

#cut -f 1,2,3,4,5,6,7,8,18,19 \
#$BLAST_OUT/out/$(basename ${INPUT_GEN}.nt.tax.tbl.out) \
#> $BLAST_OUT/out/$(basename ${INPUT_GEN}.nt.tax.tbl)

#Rscript --no-save $SCRIPTS/_taxonomy_assessment.r \
#$BLAST_OUT/out/$(basename ${INPUT_GEN}.nt.tax.tbl) \
#$(basename ${INPUT_GEN/.fna/}) \
#nucleic \
#$BLAST_OUT/out/$(basename ${INPUT_GEN}.tax.tbl.final)

echo $'\n'"Contamination check finished at $(date)."
}
## assign txonomy
AS_TAX(){
MODULES_LOAD PYTHON3

echo "retrieving taxonomy info at $(date)"

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2;next} $1 in a {$2=a[$1]}1' \
<(zcat $BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.hits.tsv.gz | grep -v "#" | cut -f 4 | sed "s/\..*//" | sort | uniq) \
$AC2TAX \
> $BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.acc

python scripts/bin/retrieve_tax.py \
$TAX_NAMES \
$TAX_NODES \
-f $BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.acc \
> $BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.tax


gzip -9 $BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.tax
rm $BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.acc

}
#### COMMANDS
CONTAM_BLASTN
if [ -f "$BLAST_OUT/$BASENAME_GENOME/$(basename ${INPUT_GEN}).${TAXID}.hits.tsv.gz" ]
then
  AS_TAX
fi
TPM_CLEAN