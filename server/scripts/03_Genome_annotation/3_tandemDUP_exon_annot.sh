#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

SPECIES=$1
GENOME=$2
GFF=$3
THREADS=$4
JOB_NAME=$5

STEP=03_Annotation
prefix="_NEW"

BASENAME_GENOME=$(basename ${GENOME/.fna.gz/})

INPUT_ANNOT="RNAprot_insecta" #"with_RNA_hymenoptera" protein_hymenoptera  protein_insecta_unbiased  with_RNA_hymenoptera  with_RNA_insecta
DB_TYPE="pfam"

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
ANNOT_DIR=$WORKDIR/$STEP$prefix/$INPUT_ANNOT
TEMP=$WORKDIR/tmp
SCRIPTS=$HOME/scripts/03_Genome_annotation


for DIRS in $ANNOT_DIR/bitacora $ANNOT_DIR/happy_abcenth
do
if [ ! -d "$DIRS" ]
then
        mkdir -p $DIRS
fi
done

#### Options -------------------------------------------------------------------------------------

DB=$WORKDIR/databases
DB_NAME=hymenoptera
DB_V=odb10

SWISS_DB=$DB/SWISSprot_UniProt/uniprotkb_arthropoda_AND_reviewed_2025_01_28.fasta
PFAM_DB=$DB/pfam_37.2/Pfam-A.hmm
PFAM_DB_DAT=$DB/pfam_37.2/Pfam-A.hmm.dat
PFAM_FASTA=$DB/pfam_37.2/Pfam-A.fasta

DB_OR=$DB/hymenoptera_genomes/ant_ORs/

REF_GENOME=$DB/hymenoptera_genomes/ant_ORs/reference.fna #Neodiprion_lecontei_ORs.fna #reference_minusNv.fna #reference.fna
REF_ANNOT=$DB/hymenoptera_genomes/ant_ORs/reference.gff3 #Neodiprion_lecontei_ORs.gff #reference_minusNv.gff3 #reference.gff3

#SCRIPTDIR=$WORKDIR/envs/conda//bitacora_1.4.2/share/bitacora/Scripts/
#GEMOMAP=$WORKDIR/envs/conda//bitacora_1.4.2/share/gemoma-1.9-0/GeMoMa-1.9.jar

UPSTREAM=90 # nb of upstream nucleotide to look for ATG

HACUTOFF=0.6 # 0.3 0.45 0.6 

BITACORA_PARAM=$(echo "-t $THREADS -c T -a gemoma")
HAPPY_ABCENTH_PARAM=$(echo "--threads $THREADS --cutoff $HACUTOFF --search_mode exons --annotator ABCENTH")
BEDTOOLS_PARAM=$(echo "-s -A -F 0.80 -f 0.80")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1
do_stack=$2

. $BIN/MODULES_LOAD.sh $to_load $do_stack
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
### bitacora
BITACORA_DB(){
if [ "$DB_TYPE" == "pfam" ]
then

echo "Preparing pfam database for Bitacora at $(date)."

if [ ! -d "$DB/pfam_37.2/database_bitacora/" ]
then
	mkdir -p $DB/pfam_37.2/database_bitacora/
fi

#if [ ! -f "$DB/pfam_37.2/database_bitacora/$(basename $SWISS_DB)_db.fasta" ]
#then#
#	cp $SWISS_DB $DB/pfam_37.2/database_bitacora/$(basename $SWISS_DB)_db.fasta
#fi

cat $PFAM_DB_DAT | \
tr '\n' '\t' | sed "s/\t\(# STOCKHOLM\)/\n\1/g" | \
grep "#=GF TP \+Family" | sed "s/.*#=GF ID \+//;s/[ |\t].*//" \
> $DB/pfam_37.2/database_bitacora/pfam_IDfam_names.txt

MODULES_LOAD BITACORA

for ID_NAME in $(cat $DB/pfam_37.2/database_bitacora/pfam_IDfam_names.txt)
do
  if [ ! -f "$DB/pfam_37.2/database_bitacora/${ID_NAME}_db.hmm" ] || [ ! -s "$DB/pfam_37.2/database_bitacora/${ID_NAME}_db.hmm" ]
  then
	hmmfetch $PFAM_DB $ID_NAME \
	> $DB/pfam_37.2/database_bitacora/${ID_NAME}_db.hmm
	if [ ! -s "$DB/pfam_37.2/database_bitacora/${ID_NAME}_db.hmm" ]
	then
	  rm $DB/pfam_37.2/database_bitacora/${ID_NAME}_db.hmm
	fi
  fi
done

rm $DB/pfam_37.2/database_bitacora/pfam_IDfam_names.txt

MODULES_LOAD SEQKIT

for FAMS in $(ls $DB/pfam_37.2/database_bitacora/*_db.hmm | xargs -n1 basename)
do
  if [ ! -f "$DB/pfam_37.2/database_bitacora/${FAMS/_db.hmm/}_db.fasta" ] || [ ! -s "$DB/pfam_37.2/database_bitacora/${FAMS/_db.hmm/}_db.fasta" ]
  then
    pattern=${FAMS/_db.hmm/}
	seqkit grep -f \
	<(grep ";${pattern};" $PFAM_FASTA | sed "s/ .*//;s/>//") \
	$PFAM_FASTA \
	> $DB/pfam_37.2/database_bitacora/${FAMS/_db.hmm/}_db.fasta
	if [ ! -s "$DB/pfam_37.2/database_bitacora/${FAMS/_db.hmm/}_db.fasta" ]
	then
	  rm $DB/pfam_37.2/database_bitacora/${FAMS/_db.hmm/}_db.fasta
	  rm $DB/pfam_37.2/database_bitacora/${FAMS}
	fi
  fi
done

if [ ! -f "$DB/pfam_37.2/database_bitacora/antORs_db.hmm" ] || [ ! -s "$DB/pfam_37.2/database_bitacora/antORs_db.hmm" ]
then
cat $DB_OR/*.fasta \
> $DB/pfam_37.2/database_bitacora/antORs_db.fasta

MODULES_LOAD MAFFT

mafft \
--globalpair --maxiterate 1000 --thread $THREADS --retree 2 \
$DB/pfam_37.2/database_bitacora/antORs_db.fasta \
> $DB/pfam_37.2/database_bitacora/ant_ORs.fasta

MODULES_LOAD BITACORA

esl-reformat stockholm \
$DB/pfam_37.2/database_bitacora/ant_ORs.fasta \
> $DB/pfam_37.2/database_bitacora/ant_ORs.sto

hmmbuild $DB/pfam_37.2/database_bitacora/antORs_db.hmm \
$DB/pfam_37.2/database_bitacora/ant_ORs.sto

rm $DB/pfam_37.2/database_bitacora/ant_ORs.sto
rm $DB/pfam_37.2/database_bitacora/ant_ORs.fasta
fi


elif [ "$DB_TYPE" == "orthologous" ]
then
#grep -v -f <( cut -f1 DATA/05_Protein_clustering/orthofinder/out/Results_Feb12/Orthogroups/Orthogroups.GeneCount.singlecopy.tsv | sed "1"d) \
#DATA/05_Protein_clustering/orthofinder/out/Results_Feb12/Orthogroups/Orthogroups.GeneCount.tsv | awk 'BEGIN{FS=OFS="\t"} {if($77<100)next}1' \
#> DATA/05_Protein_clustering/orthofinder/out/Orthogroups.GeneCount.morethan100genes.bitacora.tsv

if [ ! -d "$ANNOT_DIR/bitacora/database_bitacora" ]
then
	mkdir -p $ANNOT_DIR/bitacora/database_bitacora
fi

echo "Preparing orthologs database for Bitacora at $(date)."

#if [ ! -f "$ANNOT_DIR/bitacora/database_bitacora/$(basename $SWISS_DB)_db.fasta" ]
#then
#	cp $SWISS_DB $ANNOT_DIR/bitacora/database_bitacora/$(basename $SWISS_DB)_db.fasta
#fi

cut -f1 $WORKDIR/05_Protein_clustering$prefix/orthofinder/out/Orthogroups.GeneCount.morethan100genes.bitacora.tsv \
sed "1"d \
> $ANNOT_DIR/bitacora/database_bitacora/orthogroups.txt

MODULES_LOAD MAFFT

for ortho in $(cat $ANNOT_DIR/bitacora/database_bitacora/orthogroups.txt)
do
  cp $WORKDIR/05_Protein_clustering$prefix/orthofinder/out/Results_*/Orthogroup_Sequences/${ortho}.fa \
  $ANNOT_DIR/bitacora/database_bitacora/
  
done

fi
}
##
BITACORA_ANNOT(){

if [ ! -f "$ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff" ]
then

  NB_FAM=$(cat $PFAM_DB_DAT | \
  tr '\n' '\t' | sed "s/\t\(# STOCKHOLM\)/\n\1/g" | \
  grep "#=GF TP \+Family" | sed "s/.*#=GF ID \+//;s/[ |\t].*//" | wc -l)

  if [ "$(ls $DB/pfam_37.2/database_bitacora/*.hmm | wc -l)" -lt "$(expr $NB_FAM - 500)" ]
  then
    BITACORA_DB
  fi

  if [ ! -d "$ANNOT_DIR/bitacora/$BASENAME_GENOME" ]
  then
    mkdir -p $ANNOT_DIR/bitacora/$BASENAME_GENOME
  fi

  if [ "$DB_TYPE" == "pfam" ]
  then
    DB_BITACORA=$DB/pfam_37.2/database_bitacora/
  elif [ "$DB_TYPE" == "orthologous" ]
  then
    DB_BITACORA=$ANNOT_DIR/bitacora/database_bitacora
  fi

  MODULES_LOAD BITACORA

  echo "Starting BITACORA at $(date)."

  cd $ANNOT_DIR/bitacora/$BASENAME_GENOME

  UNZ_GFFFASTA FASTA

#runBITACORA_command_line.sh -m full \
#-sp $SCRIPTDIR -gp $GEMOMAP \
#-n $SPECIES \
#-g $INPUT_GEN \
#-f $ANNOT_DIR/$BASENAME_GENOME/braker3_out/final_annot.gff \
#-p $ANNOT_DIR/long_iso/${BASENAME_GENOME}.faa \
#-q $DB_BITACORA \
#$BITACORA_PARAM

  runBITACORA_command_line.sh -m genome \
  -sp $SCRIPTDIR -gp $GEMOMAP \
  -n $SPECIES \
  -g $INPUT_GEN \
  -q $DB_BITACORA \
  $BITACORA_PARAM

#rm -r $TEMP/database_bitacora/
  cat $ANNOT_DIR/bitacora/${BASENAME_GENOME}/*/*_trimmed.gff3 \
  > $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff
  
  cat $ANNOT_DIR/bitacora/${BASENAME_GENOME}/*/*_proteins_trimmed.fasta \
  > $ANNOT_DIR/bitacora/${BASENAME_GENOME}.prot.fa
  
  tar czf \
  $ANNOT_DIR/bitacora/${BASENAME_GENOME}.tar.gz \
  $ANNOT_DIR/bitacora/$BASENAME_GENOME

  rm -r $ANNOT_DIR/bitacora/$BASENAME_GENOME
  
  MODULES_LOAD BEDTOOLS
  
  bedtools cluster -s -d 0 \
  -i <(grep $'\t'"gene"$'\t' $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff) | \
  awk 'BEGIN{FS=OFS="\t"} !seen[$10]++' | \
  cut -f9 | sed "s/ID=//;s/[;,].*//;s/\(.*\)$/\1[\\\.;,]\\\|\1$/" \
  > $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff.clust
  
  grep -f $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff.clust \
  $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff \
  > $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff.mod
  
  mv $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff.mod \
  $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff
  
  rm $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff.clust

  echo "Family annotation by Bitacora finished at $(date)."
fi
}
### happy abcenth
HAPPY-ABCENTH_ANNOT(){

if [ ! -f "$ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff" ] || [ ! -s "$ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff" ]
then
  UNZ_GFFFASTA FASTA

  if [ ! -d "$ANNOT_DIR/happy_abcenth/$BASENAME_GENOME" ]
  then
    mkdir -p $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME
  fi

  if [ ! -z "$(ls $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/)" ]
  then
    rm -r $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/*
  fi

#if [ ! -f "$REF_GENOME" ]
#then
#gunzip -c \
#$WORKDIR/00_DATA/genome_datasets/$(basename ${REF_GENOME}.gz) \
#> $REF_GENOME
#fi

  if [ ! -f "$TEMP/$(basename ${REF_GENOME})" ]
  then

    sed "/>/s/ .*//" \
    $REF_GENOME \
    > $TEMP/$(basename ${REF_GENOME})

  fi

#MODULES_LOAD AGAT
#agat_convert_sp_gff2gtf.pl \
#--gff $REF_ANNOT \
#-o $TEMP/$(basename ${REF_ANNOT/.gff3/.gtf})

#awk 'BEGIN{FS=OFS="\t"} {$2 = "augustus"}1' \
#$TEMP/$(basename ${REF_ANNOT/.gff3/.gtf}) \
#> $TEMP/$(basename ${REF_ANNOT/.gff3/.gtf.mod})

#mv $TEMP/$(basename ${REF_ANNOT/.gff3/.gtf.mod}) \
#$TEMP/$(basename ${REF_ANNOT/.gff3/.gtf})

  if [ ! -f "$TEMP/$(basename ${REF_ANNOT})" ]
  then

    cat <(echo "##gff-version 3") \
    <(grep -v "#" $REF_ANNOT | \
    awk 'BEGIN{FS=OFS="\t"} {$2= "source"}1' | \
    sed "/\tgene\t/s/;transcript.*//;s/;Target.*//" | \
    sed "/\tmRNA\t/s/;transcript.*//;s/;Target.*//" | \
    awk 'BEGIN{FS=OFS="\t"} {split($9,a,";") ; split(a[1],b,"=")} {if($3 ~ "CDS" ){$9= "ID=" b[2] "-CDS" i++ ";Parent=" b[2] }}1') | \
    sed "s/;$//" \
    > $TEMP/$(basename ${REF_ANNOT}).mod1

    MODULES_LOAD AGAT

    agat_convert_sp_gxf2gxf.pl \
    -g $TEMP/$(basename ${REF_ANNOT}).mod1 \
    -o $TEMP/$(basename ${REF_ANNOT}).mod2

    agat_sp_filter_incomplete_gene_coding_models.pl \
    --gff $TEMP/$(basename ${REF_ANNOT}).mod2 \
    --fasta $TEMP/$(basename ${REF_GENOME}) \
    -o $TEMP/$(basename ${REF_ANNOT}).mod3

    grep -v $'\t'"exon"$'\t' \
    $TEMP/$(basename ${REF_ANNOT}).mod3 \
    > $TEMP/$(basename ${REF_ANNOT})

    rm $TEMP/$(basename ${REF_ANNOT})*mod*
  fi

  MODULES_LOAD HAPPY-ABCENTH

  cd $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME

  HAPpy --genome $INPUT_GEN \
  --ref_genome $TEMP/$(basename ${REF_GENOME}) \
  --annotations $TEMP/$(basename ${REF_ANNOT}) \
  $HAPPY_ABCENTH_PARAM

  MODULES_LOAD AGAT

  agat_convert_sp_gxf2gxf.pl \
  -g $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH.gtf \
  -o $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff
fi

if [ ! -f "$ANNOT_DIR/happy_abcenth/${BASENAME_GENOME}.gff" ]
then
  echo "filtering output at $(date)."

#awk 'BEGIN{FS=OFS="\t"} {split($9,gene_name,";")} {if($3~"gene") {if($7~"+"){print $1, $4-1, $4+2, gene_name[1],"0", "+"}else{print $1, $5-2, $5+1, gene_name[1],"0", "-"}}}' \
#$ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff \
#> $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_codon.bed

#awk -v UPsize="$UPSTREAM" 'BEGIN{FS=OFS="\t"} {split($9,gene_name,";")} {if($3~"gene") {if($7~"+"){print $1, $4-1, $4+UPsize-1, gene_name[1],"0", "+"}else{print $1, $5-UPsize+1, $5+1, gene_name[1],"0", "-"}}}' \
#$ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff \
#> $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_upstream.bed

#MODULES_LOAD BEDTOOLS

#bedtools getfasta \
#-fi $TEMP/$(basename ${REF_GENOME}) \
#-bed $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_codon.bed \
#-name -s \
#> $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_codon.fa

#bedtools getfasta \
#-fi $TEMP/$(basename ${REF_GENOME}) \
#-bed $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_upstream.bed \
#-name -s \
#> $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_upstream.fa

#MODULES_LOAD PYTHON

#python $BIN/translate_fasta.py \
#$ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_upstream.fa \
#$ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_upstream_translated.fa

#cat $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_upstream_translated.fa | \
#tr "\n" "|" | \
#sed "s/|>/\n>/g" | \
#awk 'BEGIN{FS="|"} {if($2 ~ "M" && $2 !~ "*"){print $0}}' | \
#sed "s/>ID=//;s/::.*//" \
#> $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/keep.txt

#grep -v -f $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/keep.txt \
#<(cat $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start_codon.fa | \
#tr "\n" "|" | \
#sed "s/|>/\n>/g" | \
#awk 'BEGIN{FS="|"} {if($2 ~ "ATG"){print $0}}' | \
#sed "s/>ID=//;s/::.*//") \
#>> $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/keep.txt

#rm $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/start*

  grep $'\t'"gene"$'\t' $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff | \
  cut -f 9 | sed "s/;.*//;s/ID=//" | awk 'BEGIN{FS=OFS="-"} {if($2 !~ "P")print $0}' \
  > $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/keep.txt

  MODULES_LOAD AGAT

  agat_sp_filter_feature_from_keep_list.pl \
  --gff $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff \
  --keep_list $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/keep.txt \
  --output $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.gff

  agat_sp_extract_sequences.pl \
  -g $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.gff \
  -f $INPUT_GEN \
  -t cds \
  -o $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.nucl.fa

  agat_sp_extract_sequences.pl \
  -g $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.gff \
  -f $INPUT_GEN \
  -t cds -p \
  -o $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.prot.fa

  cp $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.gff \
  $ANNOT_DIR/happy_abcenth/${BASENAME_GENOME}.gff

  cp $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.nucl.fa \
  $ANNOT_DIR/happy_abcenth/${BASENAME_GENOME}.nucl.fa

  cp $ANNOT_DIR/happy_abcenth/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.prot.fa \
  $ANNOT_DIR/happy_abcenth/${BASENAME_GENOME}.prot.fa

  tar czf \
  $ANNOT_DIR/happy_abcenth/${BASENAME_GENOME}.tar.gz \
  $ANNOT_DIR/happy_abcenth/${BASENAME_GENOME}

  rm -r $ANNOT_DIR/happy_abcenth/${BASENAME_GENOME}.tar.gz

fi

for pattern in BTBPOZ Chloride_channel CSP GR IR kainate NA NMDA NompC OBP opsin ORCO pickpocket piezo TRP
do
if [ ! -f "$ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff" ] || [ ! -s "$ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff" ]
then
  UNZ_GFFFASTA FASTA

  if [ ! -d "$ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME" ]
  then
    mkdir -p $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME
  fi

  if [ ! -z "$(ls $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/)" ]
  then
    rm -r $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/*
  fi


  if [ ! -f "$TEMP/$(basename ${REF_GENOME})" ]
  then

    sed "/>/s/ .*//" \
    $REF_GENOME \
    > $TEMP/$(basename ${REF_GENOME})

  fi

  if [ ! -f "$TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3)" ]
  then

    cat <(echo "##gff-version 3") \
    <(grep -v "#" ${REF_ANNOT/.gff3/}_${pattern}.gff3 | \
    awk 'BEGIN{FS=OFS="\t"} {$2= "source"}1' | \
	awk 'BEGIN{FS=OFS="\t"} NR>1 && gsub(/\./,"_",$9){print $0}' | \
    sed "/\tgene\t/s/;transcript.*//;s/;Target.*//" | \
    sed "/\tmRNA\t/s/;transcript.*//;s/;Target.*//" | \
    awk 'BEGIN{FS=OFS="\t"} {split($9,a,";") ; split(a[2],b,"=")} {if($3 ~ "CDS" ){$9= "ID=" b[2] "-CDS" i++ ";Parent=" b[2] }}1') | \
    sed "s/;$//" \
    > $TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3).mod1
	
	sed -e '/\tgene\t/s/;.*//' \
    -e '/\tmRNA\t/s/\(Parent=[^;]*\);.*/\1/' \
    -e '/\ttranscript\t/s/\(Parent=[^;]*\);.*/\1/' \
	$TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3).mod1 \
	> $TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3).mod2

    MODULES_LOAD AGAT

    agat_sp_filter_incomplete_gene_coding_models.pl \
    --gff $TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3).mod2 \
    --fasta $TEMP/$(basename ${REF_GENOME}) \
    -o $TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3).mod3

    grep -v $'\t'"exon\|five_prime_UTR\|three_prime_UTR"$'\t' \
    $TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3).mod3 \
    > $TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3)

    rm $TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3)*mod*
  fi

  MODULES_LOAD HAPPY-ABCENTH

  cd $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME

  HAPpy --genome $INPUT_GEN \
  --ref_genome $TEMP/$(basename ${REF_GENOME}) \
  --annotations $TEMP/$(basename ${REF_ANNOT/.gff3/}_${pattern}.gff3) \
  $HAPPY_ABCENTH_PARAM

  MODULES_LOAD AGAT

  agat_convert_sp_gxf2gxf.pl \
  -g $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH.gtf \
  -o $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff
fi

if [ ! -f "$ANNOT_DIR/happy_abcenth/$pattern/${BASENAME_GENOME}.gff" ]
then
  echo "filtering output at $(date)."
  grep $'\t'"gene"$'\t' $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff | \
  cut -f 9 | sed "s/;.*//;s/ID=//" | awk 'BEGIN{FS=OFS="-"} {if($2 !~ "P")print $0}' \
  > $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/keep.txt

  MODULES_LOAD AGAT

  agat_sp_filter_feature_from_keep_list.pl \
  --gff $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH.gff \
  --keep_list $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/keep.txt \
  --output $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.gff

  agat_sp_extract_sequences.pl \
  -g $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.gff \
  -f $INPUT_GEN \
  -t cds \
  -o $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.nucl.fa

  agat_sp_extract_sequences.pl \
  -g $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.gff \
  -f $INPUT_GEN \
  -t cds -p \
  -o $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.prot.fa

  cp $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.gff \
  $ANNOT_DIR/happy_abcenth/$pattern/${BASENAME_GENOME}.gff

  cp $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.nucl.fa \
  $ANNOT_DIR/happy_abcenth/$pattern/${BASENAME_GENOME}.nucl.fa

  cp $ANNOT_DIR/happy_abcenth/$pattern/$BASENAME_GENOME/HAPpy_results/ABCENTH_filtered.prot.fa \
  $ANNOT_DIR/happy_abcenth/$pattern/${BASENAME_GENOME}.prot.fa

  tar czf \
  $ANNOT_DIR/happy_abcenth/$pattern/${BASENAME_GENOME}.tar.gz \
  $ANNOT_DIR/happy_abcenth/$pattern/${BASENAME_GENOME}

  rm -r $ANNOT_DIR/happy_abcenth/$pattern/${BASENAME_GENOME}.tar.gz

fi
done
}
## merging annotations
MERGE_ANNOT(){

echo "Merging annotations at $(date)."

if [ ! -d "$ANNOT_DIR/long_iso/merged/gff/" ]
then
  mkdir -p $ANNOT_DIR/long_iso/merged/gff/
fi

MODULES_LOAD BEDTOOLS

bedtools subtract \
$BEDTOOLS_PARAM \
-a $ANNOT_DIR/long_iso/gff/${BASENAME_GENOME}.long_iso.gff \
-b $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff \
> $ANNOT_DIR/long_iso/merged/gff/BC_${BASENAME_GENOME}.gff


bedtools subtract \
$BEDTOOLS_PARAM \
-a $ANNOT_DIR/long_iso/merged/gff/BC_${BASENAME_GENOME}.gff \
-b $ANNOT_DIR/happy_abcenth/${BASENAME_GENOME}.gff \
> $ANNOT_DIR/long_iso/merged/gff/HA_${BASENAME_GENOME}.gff

MODULES_LOAD AGAT

agat_sp_merge_annotations.pl \
--gff $ANNOT_DIR/long_iso/merged/gff/HA_${BASENAME_GENOME}.gff \
--gff $ANNOT_DIR/bitacora/${BASENAME_GENOME}.gff \
--gff $ANNOT_DIR/happy_abcenth/${BASENAME_GENOME}.gff \
--out $ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.gff

agat_sp_fix_overlaping_genes.pl \
-f $ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.gff \
-o $ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.gff.fix

mv $ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.gff.fix \
$ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.gff

agat_sp_keep_longest_isoform.pl \
-gff $ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.gff \
-o $ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.long_iso.gff

rm $ANNOT_DIR/long_iso/merged/gff/HA_${BASENAME_GENOME}.gff
rm $ANNOT_DIR/long_iso/merged/gff/BC_${BASENAME_GENOME}.gff

UNZ_GFFFASTA FASTA

agat_sp_extract_sequences.pl \
-g $ANNOT_DIR/long_iso/merged/gff/${BASENAME_GENOME}.long_iso.gff \
-f $INPUT_GEN \
-t cds -p \
-o $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa


MODULES_LOAD SEQKIT

seqkit seq -M 100000 $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa \
> $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa.mod
mv $ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa.mod \
$ANNOT_DIR/long_iso/merged/${BASENAME_GENOME}.faa

}
### commands
HAPPY-ABCENTH_ANNOT
#BITACORA_ANNOT
#if [ -f "$ANNOT_DIR/long_iso/gff/${BASENAME_GENOME}.long_iso.gff" ]
#then
#  MERGE_ANNOT
#fi