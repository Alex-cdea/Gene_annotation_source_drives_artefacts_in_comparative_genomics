#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=03_Annotation
prefix="_NEW" ##

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

CLADE=hymenoptera
TE_SOFT="HiTE" #HiTE or RM

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
QC_DIR=$WORKDIR/01_QC
ANNOT_DIR=$WORKDIR/$STEP$prefix/protein_${CLADE}/
TE_AN_DIR=$WORKDIR/02_TE_annotation$prefix
TEMP=$WORKDIR/tmp
GENOMEFILE_SOURCE=$WORKDIR/00_DATA$prefix/genomelist.tsv.source
GENOMEFILE=$WORKDIR/00_DATA$prefix/genomelist.tsv
SCRIPTS=$HOME/scripts/03_Genome_annotation

for DIRS in $ANNOT_DIR/long_iso/gff $ANNOT_DIR/long_iso/interpro $ANNOT_DIR/long_iso/passed $ANNOT_DIR/busco_proteome $ANNOT_DIR/gff_stats
do
if [ ! -d "$DIRS" ]
then
        mkdir -p $DIRS
fi
done

if [ "$TE_SOFT" == "HiTE" ]
then
  TE_DIR=$TE_AN_DIR/1_HiTE/
elif [ "$TE_SOFT" == "RM" ]
then
  TE_DIR=$TE_AN_DIR/2_RM/
fi

#if [ ! -f "$GENOMEFILE_SOURCE" ]
#then
#        echo "Error: $GENOMEFILE_SOURCE is not a file"
#        exit
#fi


#### Options -------------------------------------------------------------------------------------

DB=$WORKDIR/databases
DB_NAME=hymenoptera ##
DB_V=odb10

AUGUSTUS_CONFIG_DIR_INIT=$WORKDIR/envs/conda/braker3_3.0.8/config
AUGUSTUS_SPECIES=$AUGUSTUS_CONFIG_DIR/species/

PROT_DB=$DB/hymenoptera_genomes/Hymenoptera_protein_COMPLETE.faa ##
RNA_DB=$DB/hymenoptera_genomes/Hymenoptera_rna.fna

export BLASTDB=$NT_DB:$NR_DB

#THREADS=5
INTERPROSCAN=interproscan.sh

FILTER_THRESHOLD=( 7 5 5 ) # missing fragmented duplicated

PROTHINT_PARAM=$(echo "--threads $THREADS --cleanup --evalue 1e-02 --nonCanonicalSpliceSites --maxProteinsPerSeed 200")
BRAKER_PARAM=$(echo "--threads $THREADS --gff3")
INTERPROSCAN_PARAM=$(echo "--goterms -ms 300 -T $TEMP")
BUSCO_PARAM_P=$(echo "-m prot -c $THREADS -f -e 1e-05 -l $DB_NAME --datasets_version $DB_V --download_path $DB/busco --offline")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# CLEANUP
TPM_CLEAN(){
rm $TEMP/$(basename ${GENOME/.fna.gz/})*
#rm $TEMP/log/${JOB_NAME}*.${BASENAME_GENOME}.*.log
rm $TEMP/scripts/${JOB_NAME}*.${BASENAME_GENOME}.*.sh
}
# Unzipping
UNZ_GFFFASTA(){
GFF_FASTA=$1

. $BIN/UNZ_GFFFASTA.sh ${GENOME} ${GFF} ${GFF_FASTA}
}

# Genome Annotation
# BRAKER
GENOME_ANNOT_BRAKER(){

UNZ_GFFFASTA

if [ ! -d "$ANNOT_DIR/augustus_config" ]
then
  mkdir -p $ANNOT_DIR/augustus_config
  cp -r $AUGUSTUS_CONFIG_DIR_INIT/* $ANNOT_DIR/augustus_config/
fi

OUT=$ANNOT_DIR/$BASENAME_GENOME/braker3_out

if [ ! -d "$OUT" ]
then
  mkdir -p $OUT
fi

cd $OUT

if [ ! -f "$OUT/final_annot.gff" ] || [ ! -s "$OUT/final_annot.gff" ]
then
  MODULES_LOAD BRAKER
  AUGUSTUS_CONFIG=$ANNOT_DIR/augustus_config/
  AUGUSTUS_SPECIES=$AUGUSTUS_CONFIG/species/
  export AUGUSTUS_CONFIG_PATH=$AUGUSTUS_CONFIG

  echo "Starting genome annotation using BRAKER at $(date)."
  #rm -r $AUGUSTUS_SPECIES/${SPECIES}*
  rm -r $AUGUSTUS_SPECIES/${BASENAME_GENOME}*

  if [ ! -f "$OUT/prothint_augustus.gff" ] || [ ! -s "$OUT/prothint_augustus.gff" ]
  then

    if [ ! -f "$PROT_DB" ] 
    then
      echo "$PROT_DB does not exist"
      exit
    fi
 
    if [ ! -f "$TE_DIR/masked/$(basename $INPUT_GEN)" ]
    then
      echo "$TE_DIR/masked/$(basename $INPUT_GEN) does not exist"
      exit
    fi

#    singularity exec --bind $(readlink -f $WORKDIR) \
#    $WORKDIR/envs/containers/braker3.sif \
    prothint.py $(readlink -f $TE_DIR)/masked/$(basename $INPUT_GEN) \
    $(readlink -f $PROT_DB) \
    $PROTHINT_PARAM
#$(readlink -f $PROT_DB).clustered.faa
  fi

  if [ ! -f "$OUT/braker/Augustus/augustus.hints.gtf" ] || [ ! -f "$OUT/braker/hintsfile.gff" ]
  then

    if [ ! -f "$OUT/prothint_augustus.gff" ]
    then
      echo "$OUT/prothint_augustus.gff does not exist"
      exit
    fi
#    if [ -d "$AUGUSTUS_SPECIES/${SPECIES}" ]
#	then
#	  rm -r $AUGUSTUS_SPECIES/${SPECIES}
#	fi

#    singularity exec --bind $(readlink -f $WORKDIR) \
#    $WORKDIR/envs/containers/braker3.sif \
#    braker.pl --species=$SPECIES \
    braker.pl --species=${BASENAME_GENOME} \
    --genome=$(readlink -f $TE_DIR)/masked/$(basename $INPUT_GEN) \
    --hints=$(readlink -f $OUT)/prothint_augustus.gff \
    $BRAKER_PARAM
  fi

  if [ ! -f "$OUT/final_annot.gff" ] || [ ! -s "$OUT/final_annot.gff" ]
  then

    if [ ! -f "$OUT/braker/braker.gtf" ]
    then
      echo "$OUT/braker/braker.gtf does not exist"
      exit
    fi

#singularity exec --bind $(readlink -f $WORKDIR) \
#$WORKDIR/envs/containers/braker3.sif \
#tsebra.py -g $(readlink -f $OUT)/braker/braker.gtf \
#-c $HOME/config_files/tsebra.cfg \
#-e $(readlink -f $OUT)/braker/hintsfile.gff \
#-o $(readlink -f $OUT)/final_annot.gtf \
#--score_tab $(readlink -f $OUT)/tsebra_scores.tbl


	cp $OUT/braker/Augustus/augustus.hints.gff3 \
	$OUT/augustus.hints.gff3

    cp $OUT/braker/braker.gtf \
    $OUT/braker.gtf

	MODULES_LOAD AGAT

    agat_convert_sp_gxf2gxf.pl \
    -g $OUT/braker.gtf \
    -o $OUT/braker.gff

    if [ ! -f "$WORKDIR/01_QC$prefix/minimap_out/${BASENAME_GENOME}/dup_seq.txt" ] || [ ! -s "$WORKDIR/01_QC$prefix/minimap_out/${BASENAME_GENOME}/dup_seq.txt" ]
	then
      cp $OUT/braker.gff \
      $OUT/final_annot.gff
	else
	  MODULES_LOAD BEDTOOLS

	  grep $'\t'"gene"$'\t' \
	  $OUT/braker.gff \
	  > $OUT/braker.gene.gff

	  bedtools intersect \
	  -wa -f 0.9 \
	  -a $OUT/braker.gene.gff \
	  -b <(cut -f 4-6 $WORKDIR/01_QC$prefix/minimap_out/${BASENAME_GENOME}/dup_seq.txt) | \
	  cut -f 9 | sed "s/;.*//;s/ID=//" \
	  > $OUT/braker.gene_duplicate.txt

	  MODULES_LOAD AGAT

	  agat_sp_filter_feature_from_kill_list.pl \
	  --gff $OUT/braker.gff \
	  --kill_list $OUT/braker.gene_duplicate.txt \
	  -o $OUT/final_annot.gff
	fi

    for dirs in $(ls -d $OUT/*/ | grep -v "interproscan" | xargs -n1 basename)
	do
	  tar czvf $OUT/${dirs}.tar.gz \
	  $OUT/${dirs}
	  rm -r $OUT/${dirs}
	done
  fi
  echo "Genome annotation finished at $(date)."
fi
}
# MAKER
GENOME_ANNOT_MAKER(){
MODULES_LOAD MAKER

UNZ_GFFFASTA

if [ ! -d "$ANNOT_DIR/$BASENAME_GENOME" ]
then
  mkdir -p $ANNOT_DIR/$BASENAME_GENOME
fi

cd $ANNOT_DIR/$BASENAME_GENOME

echo "Starting genome annotation using MAKER at $(date)."










echo "Genome annotation finished at $(date)."

}
# GALBA
GENOME_ANNOT_GALBA(){
UNZ_GFFFASTA

OUT=$ANNOT_DIR/$BASENAME_GENOME/galba_out

if [ ! -d "$OUT" ]
then
  mkdir -p $OUT
fi

cd $OUT

if [ ! -f "$OUT/final_annot.gff" ] || [ ! -s "$OUT/final_annot.gff" ]
then

  echo "Starting genome annotation using GALBA at $(date)."

  if [ ! -f "$(readlink -f $OUT)/prothint_augustus.gff" ] || [ ! -s "$(readlink -f $OUT)/prothint_augustus.gff" ]
  then
    singularity exec --bind $(readlink -f $WORKDIR) \
    $WORKDIR/envs/containers/braker3.sif \
    prothint.py $(readlink -f $TE_DIR)/masked/$(basename $INPUT_GEN) \
    $(readlink -f $PROT_DB).clustered.faa \
    $PROTHINT_PARAM
  fi

  singularity exec --bind $(readlink -f $WORKDIR) \
  $WORKDIR/envs/containers/galba.sif \
  galba.pl \
  --genome=$(readlink -f $TE_DIR)/masked/$(basename $INPUT_GEN) \
  --species=$SPECIES \
  --hints=$(readlink -f $OUT)/prothint_augustus.gff

  singularity exec --bind $(readlink -f $WORKDIR) \
  $WORKDIR/envs/containers/braker3.sif \
  tsebra.py -g $(readlink -f $OUT)/galba.gtf \
  -c $HOME/config_files/tsebra.cfg \
  -e $(readlink -f $OUT)/hintsfile.gff \
  -o $(readlink -f $OUT)/final_annot.gff \
  --score_tab $(readlink -f $OUT)/tsebra_scores.tbl

  echo "Genome annotation finished at $(date)."
fi
}
# functional annotation
FUNCT_ANNOT(){
METHOD=$1

if [ "$METHOD" != "braker3" ] && [ "$METHOD" != "galba" ] &&[ "$METHOD" != "maker" ]
then
  echo "$METHOD is not valid. Setting Method to braker3."
  METHOD="braker3"
fi

OUT=$ANNOT_DIR/$BASENAME_GENOME/${METHOD}_out

UNZ_GFFFASTA

if [ -f "$OUT/final_annot.gff" ] && [ -s "$OUT/final_annot.gff" ]
then

  if [ ! -f "$ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa" ] || [ ! -s "$ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa" ]
  then

    echo $'\n'"Extracting longest isoform at $(date)."

    UNZ_GFFFASTA FASTA

    MODULES_LOAD AGAT
    agat_sp_keep_longest_isoform.pl \
    --gff $OUT/final_annot.gff \
    -o $ANNOT_DIR/long_iso/gff/${BASENAME_GENOME}.long_iso.gff

    agat_sp_extract_sequences.pl \
    --gff $ANNOT_DIR/long_iso/gff/${BASENAME_GENOME}.long_iso.gff \
    -f $INPUT_GEN -p \
    -o $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa

    MODULES_LOAD SEQKIT
    seqkit fx2tab $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa | \
    awk 'BEGIN{FS=OFS="\t"} {$3 = gsub("","",$2)}1' | awk 'BEGIN{FS="\t"} {if ($3 < 100000) {print $1}}' | sed "s/ .*//" \
    > $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt
    seqkit grep -f $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt \
    $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa \
    > $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.filtr
    mv $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.filtr \
    $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa
    rm $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt

  fi

  if [ ! -f "$ANNOT_DIR/long_iso/interpro/${BASENAME_GENOME}.faa" ]
  then
    sed "s/\*//g" $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa \
    > $ANNOT_DIR/long_iso/interpro/${BASENAME_GENOME}.faa
  fi

  echo $'\n'"Functional annotation at $(date)."

  if [ ! -d "$OUT/interproscan/1_interproscan/" ]
  then
    mkdir -p $OUT/interproscan/1_interproscan/
    mkdir -p $OUT/interproscan/2_interproscan/
  fi

  MODULES_LOAD INTERPROSCAN

#singularity exec --bind $(readlink -f $WORKDIR) \
#$WORKDIR/envs/containers/interproscan.sif \
  $INTERPROSCAN \
  -appl Pfam -t p -f GFF3 -f TSV \
  -i $(readlink -f $ANNOT_DIR/long_iso/interpro)/${BASENAME_GENOME}.faa \
  -b $(readlink -f $OUT)/interproscan/1_interproscan/ \
  $INTERPROSCAN_PARAM

#singularity exec --bind $(readlink -f $WORKDIR) \
#$WORKDIR/envs/containers/interproscan.sif \
  $INTERPROSCAN \
  -t p -f GFF3 -f TSV \
  -i $(readlink -f $ANNOT_DIR/long_iso/interpro)/${BASENAME_GENOME}.faa \
  -b $(readlink -f $OUT)/interproscan/2_interproscan/ \
  $INTERPROSCAN_PARAM

  echo "Genome annotation finished at $(date)."

else
  echo "ERROR: $OUT/final_annot.gff doesn't exist"
fi
}
# BUSCO on new proteins
BUSCO_P(){
METHOD=$1

if [ "$METHOD" != "braker3" ] && [ "$METHOD" != "galba" ] &&[ "$METHOD" != "maker" ]
then
echo "$METHOD is not valid. Setting Method to braker3."
METHOD="braker3"
fi

OUT=$ANNOT_DIR/$BASENAME_GENOME/${METHOD}_out

UNZ_GFFFASTA

if [ -f "$OUT/final_annot.gff" ] && [ -s "$OUT/final_annot.gff" ]
then

  if [ ! -f "$ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa" ] || [ ! -s "$ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa" ]
  then

    echo $'\n'"Extracting longest isoform at $(date)."
    UNZ_GFFFASTA FASTA

    MODULES_LOAD AGAT
    agat_sp_keep_longest_isoform.pl \
    --gff $OUT/final_annot.gff \
    -o $ANNOT_DIR/long_iso/gff/${BASENAME_GENOME}.long_iso.gff

    agat_sp_extract_sequences.pl \
    --gff $ANNOT_DIR/long_iso/gff/${BASENAME_GENOME}.long_iso.gff \
    -f $INPUT_GEN -p \
    -o $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa

    MODULES_LOAD SEQKIT
    seqkit fx2tab $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa | \
    awk 'BEGIN{FS=OFS="\t"} {$3 = gsub("","",$2)}1' | awk 'BEGIN{FS="\t"} {if ($3 < 100000) {print $1}}' | sed "s/ .*//" \
    > $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt
    seqkit grep -f $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt \
    $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa \
    > $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.filtr
    mv $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.filtr \
    $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa
    rm $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa.txt

  fi

  MODULES_LOAD BUSCO


  if [ ! -f "$ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt" ]
  then
    echo $'\n'"Running BUSCO on proteomes at $(date)."

    busco -i $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa \
    -o ${BASENAME_GENOME} \
    --out_path $ANNOT_DIR/busco_proteome/ \
    $BUSCO_PARAM_P

    for files in $(ls -d $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/*/ | xargs -n1 basename)
    do
      tar czvf \
      $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/${files}.tar.gz \
      $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/${files}/
      rm -r $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/${files}/
    done
  fi

  MISSING_BUSCO=$(grep "C:" $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*M://;s/%.*//")
  DUPLICATED_BUSCO=$(grep "C:" $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*D://;s/%.*//")
  FRAGMENTED_BUSCO=$(grep "C:" $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}/run_${DB_NAME}_${DB_V}/short_summary.txt | sed "s/.*F://;s/%.*//")

  if (( $(bc <<<"$MISSING_BUSCO < ${FILTER_THRESHOLD[0]} && $FRAGMENTED_BUSCO < ${FILTER_THRESHOLD[1]} && $DUPLICATED_BUSCO < ${FILTER_THRESHOLD[2]}") ))
  then
    echo ${BASENAME_GENOME} \
    >> $ANNOT_DIR/long_iso/passed/busco_passed.txt
  fi

else
  echo "ERROR: $OUT/final_annot.gff doesn't exist"
fi

nope(){
MODULES_LOAD 3

agat_sp_keep_longest_isoform.pl \
--gff $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/braker.gff3 \
-o $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/braker.long_iso.gff

agat_sp_extract_sequences.pl \
--gff $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/braker.long_iso.gff \
-f $INPUT_GEN -p \
-o $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/braker.long_iso.aa

MODULES_LOAD 4

busco -i $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/braker.long_iso.aa \
-o ${BASENAME_GENOME}_braker \
--out_path $ANNOT_DIR/busco_proteome/ \
$BUSCO_PARAM_P

for files in $(ls -d $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}_braker/run_${DB_NAME}_${DB_V}/*/ | xargs -n1 basename)
do
  tar czvf \
  $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}_braker/run_${DB_NAME}_${DB_V}/${files}.tar.gz \
  $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}_braker/run_${DB_NAME}_${DB_V}/${files}/
  rm -r $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}_braker/run_${DB_NAME}_${DB_V}/${files}/
done

MODULES_LOAD 3

agat_sp_keep_longest_isoform.pl \
--gff $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/Augustus/augustus.hints.gff3 \
-o $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/Augustus/augustus.hints.long_iso.gff

agat_sp_extract_sequences.pl \
--gff $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/Augustus/augustus.hints.long_iso.gff \
-f $INPUT_GEN -p \
-o $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/Augustus/augustus.hints.long_iso.aa

MODULES_LOAD 4

busco -i $ANNOT_DIR/$BASENAME_GENOME/braker3_out/braker/Augustus/augustus.hints.long_iso.aa \
-o ${BASENAME_GENOME}_augustus \
--out_path $ANNOT_DIR/busco_proteome/ \
$BUSCO_PARAM_P

for files in $(ls -d $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}_augustus/run_${DB_NAME}_${DB_V}/*/ | xargs -n1 basename)
do
  tar czvf \
  $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}_augustus/run_${DB_NAME}_${DB_V}/${files}.tar.gz \
  $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}_augustus/run_${DB_NAME}_${DB_V}/${files}/
  rm -r $ANNOT_DIR/busco_proteome/${BASENAME_GENOME}_augustus/run_${DB_NAME}_${DB_V}/${files}/
done

}
}
# AGAT statistics
GFF_STATS(){
METHOD=$1

if [ "$METHOD" != "braker3" ] && [ "$METHOD" != "galba" ] &&[ "$METHOD" != "maker" ]
then
  echo "$METHOD is not valid. Setting Method to braker3."
  METHOD="braker3"
fi

OUT=$ANNOT_DIR/$BASENAME_GENOME/${METHOD}_out

MODULES_LOAD AGAT
NAME="AGAT_STATS"

UNZ_GFFFASTA


if [ -f "$OUT/final_annot.gff" ] && [ -s "$OUT/final_annot.gff" ]
then

  if [ ! -f "$ANNOT_DIR/gff_stats/${BASENAME_GENOME}.txt" ] || [ ! -s "$ANNOT_DIR/gff_stats/${BASENAME_GENOME}.txt" ]
  then

    echo $'\n'"Extracting GFF stats at $(date)."

    agat_sp_statistics.pl \
    --gff $OUT/final_annot.gff \
    -o $ANNOT_DIR/gff_stats/${BASENAME_GENOME}.txt
    echo $'\n'"GFF stats obtained at $(date)."
  else
    echo "Output already exists."
  fi

else
  echo "ERROR: $OUT/final_annot.gff doesn't exist"
fi
}
#### Running commands
GENOME_ANNOT_BRAKER
#GENOME_ANNOT_MAKER
#GENOME_ANNOT_GALBA
#FUNCT_ANNOT braker3
GFF_STATS braker3
BUSCO_P braker3
TPM_CLEAN
