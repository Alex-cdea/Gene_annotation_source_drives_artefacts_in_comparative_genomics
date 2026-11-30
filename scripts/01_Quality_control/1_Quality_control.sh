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
#GENOMEFILE_SOURCE=$WORKDIR/00_DATA$prefix/genomelist.tsv.source
#GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
FAM_LIST=$WORKDIR/FAM_taxonomy_full.tsv
SCRIPTS=$HOME/scripts/01_Quality_control

for DIRS in $PROTEINS/gff $BUSCO_G $BUSCO_P $QUAST $GFF_STATS/stat_files $INDEX_OUT/indexes $QC_DIR/busco_passed $TEMP/
do

if [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done

#### Options -------------------------------------------------------------------------------------

DB=$(readlink -f $WORKDIR/databases)
DB_NAME=hymenoptera
DB_V=odb10

if [ ! -d "$DB/busco" ]
then
  mkdir -p $DB/busco
fi

NCBI_DB=$DB/ncbi_db_18-11-24/
NT_DB=$NCBI_DB/NT
NR_DB=$NCBI_DB/NR
NCBI_TAX=$NCBI_DB/TAX/
SQL_TABLE=$NCBI_DB/TAX/

export BLASTDB=$NT_DB:$NR_DB

CUT_OFF=1000
NB_HITS=5

FILTER_THRESHOLD=( 7 5 5 ) # missing fragmented duplicated / threshold for busco proteome

#THREADS=5
BUSCO_PARAM_P=$(echo "-m prot -c $THREADS -f -e 1e-05 -l $DB_NAME --datasets_version $DB_V --download_path $DB/busco --offline")
# --offline
BUSCO_PARAM_G=$(echo "-m geno -c $THREADS -f -e 1e-05 --metaeuk -l $DB_NAME --datasets_version $DB_V --download_path $DB/busco --offline")
# --offline
QUAST_PARAM=$(echo "-t $THREADS -e --large")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# CLEANUP
TPM_CLEAN(){
rm -r $TEMP/*${BASENAME_GENOME}*
}
# Unzipping
UNZ_GFFFASTA(){
GFF_FASTA=$1

. $BIN/UNZ_GFFFASTA.sh ${GENOME} ${GFF} ${GFF_FASTA}
}
# BUSCO on genomes
BUSCO_ON_G(){
MODULES_LOAD BUSCO
NAME="BUSCO_G"

UNZ_GFFFASTA

if [ ! -f "$BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/short_summary.txt" ]
then

  echo $'\n'"Running BUSCO on genomes at $(date)."

  UNZ_GFFFASTA FASTA
  if [ -d "$BUSCO_G/$(basename ${INPUT_GEN/.fna/})/" ]
  then
    rm -r $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/
  fi
  #singularity exec \
  #--bind $(readlink -f $WORKDIR) \
  #$HOME/envs/container/busco_5.7.1.sif \
  busco -i $(readlink -f $INPUT_GEN) \
  -o $(basename ${INPUT_GEN/.fna/}) \
  --out_path $(readlink -f $BUSCO_G/) \
  $BUSCO_PARAM_G

  for files in $(ls -d $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/*/ | xargs -n1 basename)
  do
    echo ""
    tar czvf \
    $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/${files}.tar.gz \
    $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/${files}/
    rm -r $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/${files}/
  done
  echo $'\n'"BUSCO on genomes finished at $(date)."
else
  echo "Busco results exist for $(basename ${INPUT_GEN/.fna/})."
fi

MISSING_BUSCO=$(grep "C:" $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*M://;s/%.*//")
DUPLICATED_BUSCO=$(grep "C:" $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*D://;s/%.*//")
FRAGMENTED_BUSCO=$(grep "C:" $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*F://;s/%.*//")

if (( $(bc <<<"$MISSING_BUSCO < ${FILTER_THRESHOLD[0]} && $FRAGMENTED_BUSCO < ${FILTER_THRESHOLD[1]} && $DUPLICATED_BUSCO < ${FILTER_THRESHOLD[2]}") ))
then
  paste \
  <(echo $SPECIES) \
  <(echo $GENOME) \
  <(echo $GFF) | \
  sed "s/\t/,/g" \
  >> $QC_DIR/busco_passed/busco_genome_passed.csv
fi

}
# busco seq for tree
BUSCO_SEQ_TREE(){

echo "Generating fasta for phylogeny at $(date)"

UNZ_GFFFASTA

#awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$1;next} $4 in a {print $0}' \
#<(awk 'BEGIN{FS=OFS="\t"} {if($2== "Complete"){print $1}}' \
#$BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/full_table.tsv | \
#sort | uniq -c | grep " 1 "| sed "s/.* //") \
#<(awk 'BEGIN{FS=OFS="\t"} {if($2== "Complete" && $6 == "+"){print $3, $4, $5, $1}else if($2== "Complete" && $6 == "-"){print $3, $5, $4, $1}}' \
#$BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/full_table.tsv) \
#> $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/complete_single_buscos.bed
#awk -v genome_name="$(basename ${INPUT_GEN/.fna/})" 'BEGIN{FS=OFS="\t"} {$4= genome_name "@" $4}1' 

#if [ -f "$BUSCO_G/$(basename ${INPUT_GEN/.fna/})/complete_single_buscos.bed" ] && [ -s "$BUSCO_G/$(basename ${INPUT_GEN/.fna/})/complete_single_buscos.bed" ]
#then
#  MODULES_LOAD BEDTOOLS

#  bedtools getfasta \
#  -fi $(readlink -f $INPUT_GEN) \
#  -bed $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/complete_single_buscos.bed \
#  -name \
#  -fo $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/complete_single_buscos.fa

#  sed -i "s+>+>$(basename ${INPUT_GEN/.fna/})@+" \
#  $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/complete_single_buscos.fa

#else
cd $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/

echo "untarring"

tar xzf $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/run_${DB_NAME}_${DB_V}/busco_sequences.tar.gz

echo "concatenation of fasta files"

cat $(find ./ -iname "single_copy_busco_sequences")/*.faa \
> $BUSCO_G/$(basename ${INPUT_GEN/.fna/})/complete_single_buscos.fa

echo "modifying headers"

sed -i "s+>+>$(basename ${INPUT_GEN/.fna/})@+" \
$BUSCO_G/$(basename ${INPUT_GEN/.fna/})/complete_single_buscos.fa

echo "now removing directory"
rm -r lustre1/
#fi
}
# QUAST on genomes
QUAST_ON_G(){
MODULES_LOAD QUAST
NAME="QUAST_G"

echo $NAME

UNZ_GFFFASTA

if [ ! -f "$QUAST/$(basename ${INPUT_GEN/.fna/})/transposed_report.tsv" ] || [ ! -s "$QUAST/$(basename ${INPUT_GEN/.fna/})/transposed_report.tsv" ]
then

  echo $'\n'"Running QUAST on genomes at $(date)."

  UNZ_GFFFASTA FASTA

  quast.py \
  $INPUT_GEN \
  -o $QUAST/$(basename ${INPUT_GEN/.fna/}) \
  $QUAST_PARAM
#  -g $INPUT_GFF \

  echo $'\n'"QUAST on genomes finished at $(date)."

else
  echo "Output already exists."
fi

}
# AGAT statistics
GFF_STATS(){
MODULES_LOAD AGAT
NAME="AGAT_STATS"

echo $NAME

UNZ_GFFFASTA

if [ ! -f "$GFF_STATS/stat_files/$(basename ${INPUT_GFF/.gff/.txt})" ] || [ ! -s "$GFF_STATS/stat_files/$(basename ${INPUT_GFF/.gff/.txt})" ]
then

  echo $'\n'"Extracting GFF stats at $(date)."

  UNZ_GFFFASTA GFF

  agat_sp_statistics.pl \
  --gff $INPUT_GFF \
  -o $GFF_STATS/stat_files/$(basename ${INPUT_GFF/.gff/.txt})

  echo $'\n'"GFF stats obtained at $(date)."
else
  echo "Output already exists."
fi
}
# Building indexes
INDEX_GEN(){
MODULES_LOAD SAMTOOLS
NAME="SAMTOOLS_INDEX"

echo $NAME

UNZ_GFFFASTA

if [ ! -f "$INDEX_OUT/indexes/$(basename ${INPUT_GEN}.fai)" ] || [ ! -s "$INDEX_OUT/indexes/$(basename ${INPUT_GEN}.fai)" ]
then
  echo $'\n'"Generating index at $(date)."

  UNZ_GFFFASTA FASTA

  cd $TEMP/

  samtools faidx $INPUT_GEN
  mv ${INPUT_GEN}.fai $INDEX_OUT/indexes/$(basename ${INPUT_GEN}.fai)

  echo $'\n'"Indexing finished at $(date)."
fi
}
# Long isoform extraction
LONG_ISO_EXTRACT(){
MODULES_LOAD AGAT
NAME="AGAT_LIP"

echo $NAME
UNZ_GFFFASTA

if [ ! -f "$PROTEINS/$(basename ${INPUT_GFF/.gff/.faa})" ] || [ ! -s "$PROTEINS/$(basename ${INPUT_GFF/.gff/.faa})" ]
then

  echo $'\n'"Extracting longuest isoforms at $(date)."

  UNZ_GFFFASTA BOTH

  grep -v "#" $INPUT_GFF | cut -f 1 \
  > ${INPUT_GFF/.gff/.gff.tmp}
  grep ">" $INPUT_GEN | sed "s/ .*//;s/\t.*//;s/>//" \
  > ${INPUT_GEN/.fna/.fna.tmp}

  N_GFF_FNA=$(awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$1;next} $1 in a {print $1}' ${INPUT_GFF/.gff/.gff.tmp} ${INPUT_GEN/.fna/.fna.tmp} | wc -l)
  N_GFF=$(grep -v "#" $INPUT_GFF | cut -f 1 | sort | uniq | wc -l)

  if [ "$N_GFF_FNA" -lt "$N_GFF" ]
  then
    sed "s/.*chromosome: />/" $INPUT_GEN \
    > ${INPUT_GEN/.fna/.cor.fna}
    INPUT_GEN=${INPUT_GEN/.fna/.cor.fna}
  fi

  agat_sp_keep_longest_isoform.pl \
  --gff $INPUT_GFF \
  -o $PROTEINS/gff/$(basename ${INPUT_GFF/.gff/.long_iso.gff})
  agat_sp_extract_sequences.pl \
  --gff $PROTEINS/gff/$(basename ${INPUT_GFF/.gff/.long_iso.gff}) \
  -f $INPUT_GEN -p \
  -o $PROTEINS/$(basename ${INPUT_GFF/.gff/.faa})

  if [ ! -s "$PROTEINS/$(basename ${INPUT_GFF/.gff/.faa})" ]
  then
	awk 'BEGIN{FS==" ";i=1} />/{print $1, i++}' $INPUT_GEN | sed "s/>//;s/ /\t/" \
	> ${INPUT_GEN/.fna/.fna.tmp}
	awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$2]=$1;next} $1 in a {$1 = a[$1]}1' \
	${INPUT_GEN/.fna/.fna.tmp} \
	$INPUT_GFF \
	> ${INPUT_GFF/.gff/.cor.gff}
	INPUT_GFF=${INPUT_GFF/.gff/.cor.gff}

    agat_sp_keep_longest_isoform.pl \
    --gff $INPUT_GFF \
    -o $PROTEINS/gff/$(basename ${INPUT_GFF/.cor.gff/.long_iso.gff})
    agat_sp_extract_sequences.pl \
    --gff $PROTEINS/gff/$(basename ${INPUT_GFF/.cor.gff/.long_iso.gff}) \
    -f $INPUT_GEN -p \
    -o $PROTEINS/$(basename ${INPUT_GFF/.cor.gff/.faa})
  fi

  rm $TEMP/$(basename ${GENOME/.fna.gz/})*.tmp
  rm $TEMP/$(basename ${GENOME/.fna.gz/})*.cor.*
  rm $TEMP/$(basename ${GENOME/.fna.gz/})*.index

  NB_T=$(grep ">" -A 1 $PROTEINS/$(basename ${GENOME/.fna.gz/.faa}) | grep -v ">\|^--" | cut -c 1 | grep . | wc -l)
  NB_M=$(grep ">" -A 1 $PROTEINS/$(basename ${GENOME/.fna.gz/.faa}) | grep -v ">\|^--" | cut -c 1 | grep . | grep "M" | wc -l)
  GB_NAME=$(basename ${GENOME/.fna.gz/})

  if [ "$NB_M" -gt "$(expr $NB_T / 2)" ] && [ "$NB_T" -gt 100 ] 
  then
    PASS_CODE="PASSED"
  else
    PASS_CODE="ERROR"
  fi

  if [ ! -f "$PROTEINS/summary_proteinsMet.tsv" ]
  then
    touch $PROTEINS/summary_proteinsMet.tsv
  fi

  if [ -z "$(grep $GB_NAME $PROTEINS/summary_proteinsMet.tsv)" ]
  then
    awk -v GB_NAME="$GB_NAME" -v NB_M="$NB_M" -v NB_T="$NB_T" -v PASS_CODE="$PASS_CODE" \
    'BEGIN{OFS="\t"; print GB_NAME, NB_M, NB_T, PASS_CODE}' \
    >> $PROTEINS/summary_proteinsMet.tsv
  else
    sed -i "s+${GB_NAME}.*+${GB_NAME}\t${NB_M}\t${NB_T}\t${PASS_CODE}+"
  fi

#for prot_files in $(ls DATA/$STEP$prefix/longuest_isoforms/ | grep ".faa" |xargs -n1 basename)
#do
#NB_T=$(grep ">" -A 1 DATA/$STEP$prefix/longuest_isoforms/$prot_files | grep -v ">\|^--" | cut -c 1 | grep . | wc -l)
#NB_M=$(grep ">" -A 1 DATA/$STEP$prefix/longuest_isoforms/$prot_files | grep -v ">\|^--" | cut -c 1 | grep . | grep "M" | wc -l)
#if [ "$NB_M" -gt "$(expr $NB_T / 2)" ] && [ "$NB_T" -gt 100 ]
#then
#PASS_CODE="PASSED"
#else
#PASS_CODE="ERROR"
#fi
#paste <(echo ${prot_files/.faa/}) <(echo $NB_M) <(echo $NB_T) <(echo $PASS_CODE)
#done > DATA/$STEP$prefix/longuest_isoforms/summary_proteinsMet.tsv

  echo $'\n'"Extracting finished at $(date)."
fi
}
# BUSCO on proteomes
BUSCO_ON_P(){
MODULES_LOAD BUSCO
NAME="BUSCO_P"

echo $NAME

UNZ_GFFFASTA
PROT_FILE=$PROTEINS/$(basename ${INPUT_GEN/.fna/.faa})
GB_NAME=$(basename ${PROT_FILE/.faa/})

PROTEIN_PASS_FILE=$PROTEINS/summary_proteinsMet.tsv
if [ ! -f "$PROTEIN_PASS_FILE" ]
then
  echo "ERROR: there is a problem with $PROTEIN_PASS_FILE ..."
  exit
fi
PASS_CODE=$(grep $GB_NAME $PROTEIN_PASS_FILE | cut -f 4)

if [ "$PASS_CODE" == "PASSED" ]
then

if [ ! -f "$BUSCO_P/$(basename ${PROT_FILE/.faa/})/run_${DB_NAME}_${DB_V}/short_summary.txt" ]
then

  echo $'\n'"Running BUSCO on proteomes at $(date)."

  busco -i $PROT_FILE \
  -o $(basename ${PROT_FILE/.faa/}) \
  --out_path $BUSCO_P/ \
  $BUSCO_PARAM_P

  for files in $(ls -d $BUSCO_P/$(basename ${PROT_FILE/.faa/})/run_${DB_NAME}_${DB_V}/*/ | xargs -n1 basename)
  do
  tar czvf \
  $BUSCO_P/$(basename ${PROT_FILE/.faa/})/run_${DB_NAME}_${DB_V}/${files}.tar.gz \
  $BUSCO_P/$(basename ${PROT_FILE/.faa/})/run_${DB_NAME}_${DB_V}/${files}/
  rm -r $BUSCO_P/$(basename ${PROT_FILE/.faa/})/run_${DB_NAME}_${DB_V}/${files}/
  done
  echo $'\n'"BUSCO on proteomes finished at $(date)."
else
  echo "Busco results exist for $(basename ${PROT_FILE/.faa/})."
fi
else
  echo "WARNING: a problem was found with $PROT_FILE , busco on proteomes skiped for $(basename ${PROT_FILE/.faa/})."
fi

MISSING_BUSCO=$(grep "C:" $BUSCO_P/$(basename ${PROT_FILE/.faa/})/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*M://;s/%.*//")
DUPLICATED_BUSCO=$(grep "C:" $BUSCO_P/$(basename ${PROT_FILE/.faa/})/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*D://;s/%.*//")
FRAGMENTED_BUSCO=$(grep "C:" $BUSCO_P/$(basename ${PROT_FILE/.faa/})/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*F://;s/%.*//")

if (( $(bc <<<"$MISSING_BUSCO < ${FILTER_THRESHOLD[0]} && $FRAGMENTED_BUSCO < ${FILTER_THRESHOLD[1]} && $DUPLICATED_BUSCO < ${FILTER_THRESHOLD[2]}") ))
then
  paste \
  <(echo $SPECIES) \
  <(echo $GENOME) \
  <(echo $GFF) | \
  sed "s/\t/,/g" \
  >> $QC_DIR/busco_passed/busco_proteome_passed.csv
fi

}
#### COMMANDS
echo "Starting QC for $SPECIES $(basename $GENOME) $(basename $GFF) at $(date)."
INDEX_GEN
QUAST_ON_G
BUSCO_ON_G

if [ -f "$BUSCO_G/$(basename ${GENOME/.fna.gz/})/run_${DB_NAME}_${DB_V}/short_summary.txt" ]
then
  BUSCO_SEQ_TREE
fi

if [ -f "$GFF" ]
then
  GFF_STATS
  LONG_ISO_EXTRACT
  BUSCO_ON_P
fi

TPM_CLEAN
