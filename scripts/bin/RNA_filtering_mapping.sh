#!/bin/bash

########### Do not modify the following
#-------------------------------------------------------------------------------------------------------------

####################################################
# Error handler
####################################################
EH() {
# exit when any command fails
#set -e
# keep track of the last executed command
#trap 'last_command=$current_command; current_command=$BASH_COMMAND' DEBUG
# echo an error message before exiting
#trap 'echo "\"${last_command}\" command filed with exit code $?."' EXIT
echo ""
}
####################################################
# HELP
####################################################
HELP() {
  echo ""
  echo "Hello, this program will execute 2 pipelines for RNA-seq data cleaning and mapping."
  echo ""
  echo "First, you have to choose between pipeline 1 (trimming and filtering of the raw data) and pipeline 2 (RNAseq mapping on ref genome)."
  echo "Each pipeline is divided into steps:"
  echo "Pipeline 1: step 1 (trimmomatic), step 2 (rRNA filtration), step 3 (quality control check) and all (steps1,2 and 3)."
  echo "Pipeline 2: step 0 (pre processing), step 1 (mapping), step 2 (bam sorting), step 3 (count table creation) and all (steps1,2 and3)."
  echo ""
  echo "syntax = 01_RNA_filtering.sh -c config/file/path -p 1 -s all"
  echo "    -c      Path to your config file."
  echo "    -p      Pipeline to execute (1 or 2)."
  echo "    -s      Step in the pipeline to execute (values will be 1,2,3 or all for -p 1 ; 0,1,2,3 or all for -p 2)."
  echo "    -h      Will display this help."
  echo "The syntax above will perform pipeline 1 (trimming and filtering) with all its steps."
  echo ""
  echo "If you have any problems, you can contact me at this address alexandra.cdea@gmail.com"
  echo ""
}

####################################################
# Option handler
####################################################
while getopts ":hc:p:s:" option; do
   case $option in
      h) # display Help
         HELP
         exit;;
      c) # path
         CONFIG=${OPTARG};;
      p) # pipeline 
         PIPE=${OPTARG};;
      s) # step
         STEP=${OPTARG};;
     \?) # Invalid option
         echo "Error: Invalid option"
         echo "Use the syntax: 01_RNA_filtering.sh -c config/file/path -p 1 -s all"
         echo "use -h option to print the help page"
         exit 2;;
   esac
done
####################################################

if [ ! -f "$CONFIG" ]
then
echo "Can't access $CONFIG config file! Please, verify your path."
HELP
echo "Now exiting..."
exit 1
fi

if [ -z "$PIPE" ] || [ -z "$STEP" ]
then
HELP
exit 2
fi

## working directory

WORK_DIR=$(grep "WORK_DIR:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")  # working dir path

## Defaults

TEMP_DIR=$WORK_DIR/temp
RAW_DATA_extension=.fastq.gz
RAW_DATA_forward_extension=_1.fastq.gz
RAW_DATA_reverse_extension=_2.fastq.gz
LOG_FILE=$WORK_DIR/log
GENOME_EXTENSION=.fna
N_THREADS=4
PAIRED_END=yes
TRIM_ADAPTORS_PE=TruSeq3-PE.fa
TRIM_ADAPTORS_SE=TruSeq3-SE.fa
RNA_FILTR=sortmerna

##
TRIM_ADAPTORS_PATH=$(grep "TRIM_ADAPTORS_PATH:" $CONFIG | grep -oP "(?<=: ).*(?=#)" | sed "s/^ *//;s/ *$//") # path to the trimmomatic adaptor directory
##

## Defaults
TRIMMOMATIC_OPTIONS=$(echo "-threads $N_THREADS -phred33 ILLUMINACLIP:$TRIM_ADAPTORS_PATH/${TRIM_ADAPTORS_PE}:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36")
SORTMERNA_OPTIONS=$(echo "--fastx --out2 --paired_in --threads $N_THREADS")
HISAT_OPTIONS=$(echo "--phred33 --rna-strandness RF --dta -t")

#WORK_MANAGMENT="no" 
#WORK_MANAGEMENT_NAME="none"
#JOB_OPTIONS="none"

## Directories

TEMP_DIR=$(grep "TEMP_DIR:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # path to temporary directory
RAW_DATA_DIR=$(grep "RAW_DATA_DIR:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # raw reads path
RAW_DATA_extension=$(grep "RAW_DATA_extension:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # extension / file type of your raw data
RAW_DATA_forward_extension=$(grep "RAW_DATA_forward_extension:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # forward file extension of your RNA-seq files
RAW_DATA_reverse_extension=$(grep "RAW_DATA_reverse_extension:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # reverse file extension of your RNA-seq files
rRNA_DB=$(grep "rRNA_DB:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # path to your rRNA database
LOG_FILE=$(grep "LOG_FILE:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # path to your log directory

GENOME_FILE=$(grep "GENOME_FILE:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # Path to your genome file (used in pipeline2)
GFF_FILE=$(grep "GFF_FILE:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")
R_SCRIPT=$(grep "SCRIPT_PATH:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")
GENOME_EXTENSION=$(grep "GENOME_EXTENSION:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # Extension of you genome file
TO_MERGE=( $(grep "TO_MERGE:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") ) # If you want to merge some files (put the commun extension of files to merge, ex: P1_S1_fwd.fq P1_S2_fwd.fq, P1 would be precised if you want to merge by P1 samples)

RNA_FILTR=$(grep "RNA_FILTR:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")
TRIMMOMATIC_PATH=$(grep "TRIMMOMATIC_PATH:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")

#WORK_MANAGMENT=$(grep "WORK_MANAGMENT:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")
#WORK_MANAGEMENT_NAME=$(grep "WORK_MANAGEMENT_NAME:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")

## options

N_THREADS=$(grep "N_THREADS:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # number of threads you want to use
PAIRED_END=$(grep "PAIRED_END:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # Are the raw reads paired-end? yes/no
TRIM_ADAPTORS_PE=$(grep "TRIM_ADAPTORS_PE:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") # Adaptor file you want to use. PE for paired-end, SE for single-end
TRIM_ADAPTORS_SE=$(grep "TRIM_ADAPTORS_SE:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")
TRIMMOMATIC_OPTIONS=$(echo $(grep "TRIMMOMATIC_OPTIONS:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") | sed "s+\$N_THREADS+$N_THREADS+1;s+\$TRIM_ADAPTORS_PATH+$TRIM_ADAPTORS_PATH+;s/${TRIM_ADAPTORS_SE}/${TRIM_ADAPTORS_SE}/;s+\${TRIM_ADAPTORS_PE}+${TRIM_ADAPTORS_PE}+" ) # trimmomatic options, do not precise PE/SE, -trimolog and -summary options
SORTMERNA_OPTIONS=$(echo $(grep "SORTMERNA_OPTIONS:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") | sed "s/\$N_THREADS/$N_THREADS/") # sortmerna options, do not precise --ref, --reads, --workdir
# --out-zip, --aligner and --other options
HISAT_OPTIONS=$(echo $(grep "HISAT_OPTIONS:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")) # hisat options, do not precise -1, -2, -S,and --novel-splicesite-outfile options
#JOB_OPTIONS=$(echo $(grep "JOB_OPTIONS:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//") | sed "s+\$N_THREADS+$N_THREADS+1" )

MODULES=($(grep "MODULES:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//"))
MODULES_STEP4=($(grep "MODULES_STEP4:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//"))
R_ENV=$(grep "R_ENV:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")
ENV_ACTIVATION=$(grep "ENV_ACTIVATION:" $CONFIG | grep -oP "(?<=:).*(?=#)" | sed "s/^ *//;s/ *$//")

echo "Starting transcriptome alignment pipeline at $(date)"
echo

if [ -z "$WORK_DIR" ] || [ -z "$RAW_DATA_DIR" ] || [ -z "$rRNA_DB" ] || [ -z "$TRIM_ADAPTORS_PATH" ] || [ -z "$TRIMMOMATIC_PATH" ]
then 
echo "Error: something is wrong with your config file! Please, use a config file with the right format."
echo "You must precise at least the working directory path, the raw data directory path, the rRNA database path, the genome path and the path to the adapter sequences."
echo
echo "Mandatory fields:"
echo "WORK_DIR"
echo "RAW_DATA_DIR"
echo "rRNA_DB"
echo "TRIM_ADAPTORS_PATH"
echo "TRIMMOMATIC_PATH"
echo
echo "Exiting..."
exit 1
fi

if [ -z "$GFF_FILE" ] || [ -z "$GENOME_FILE" ]
then
echo "WARNING: either the genome file or the gff file is missing. You must provide a genome file and a gff file if you want also to perform the pipeline 2."
echo
echo "Mandatory fields for pipeline 2:"
echo "GENOME_FILE"
echo "GFF_FILE"
echo
echo "Pursuing..."
fi

echo "Options: -c $CONFIG -p $PIPE -s $STEP"
echo "Working directory: $WORK_DIR"
echo "Raw data directory: $RAW_DATA_DIR"
echo "rRNA database path: $rRNA_DB"
echo "Genome path: $GENOME_FILE"
echo "Adaptor path: $TRIM_ADAPTORS_PATH"
echo "Temprary directory: $TEMP_DIR"
echo "Raw data exetnsion: \"$RAW_DATA_extension\" | forward: \"$RAW_DATA_forward_extension\" | reverse: \"$RAW_DATA_reverse_extension\""
echo "Log file pat: $LOG_FILE"
echo "Genome extension: \"$GENOME_EXTENSION\""
echo "Number of threads: $N_THREADS"
#echo "Are the raw data paired-end files? $PAIRED_END"
echo "Adaptors to concider: $TRIM_ADAPTORS_PE $TRIM_ADAPTORS_SE"
echo "Path to trimmomatic: $TRIMMOMATIC_PATH"
echo "Trimmomatic options: $TRIMMOMATIC_OPTIONS"
echo "Sortme RNA options: $SORTMERNA_OPTIONS"

echo "Hisat options: $HISAT_OPTIONS"
echo "Merging: $TO_MERGE"
echo "job submission management: $WORK_MANAGEMENT_NAME"
echo "job options: $JOB_OPTIONS"
#if [ "$R_ENV" == "yes" ]
#then
#echo "environment for R: $ENV_ACTIVATION"
#fi
echo

#softs=( sortmerna hisat2 fastqc multiqc samtools Rscript )
#for soft_check in ${softs[@]}
#do
#  if [ ! -x "$(command -v $soft_check)" ]
#  then
#    echo "Warning: $soft_check is not in your PATH."
#  if
#done

if [ ! -f "$TRIMMOMATIC_PATH" ]
then
  echo "Warning: $TRIMMOMATIC_PATH is not a file or does not exist."
fi

#-------------------------------------------------------------------------------------------------------------
####################################################
## Pipeline 1
####################################################

START1() {
if [ ! -d "$WORK_DIR/01_trimmed_filtered_data" ]; then
  echo "Creating output direrctory 01_trimmed_filtered_data ."
  mkdir -p $WORK_DIR/01_trimmed_filtered_data
fi

OUT_DIR=$WORK_DIR/01_trimmed_filtered_data

#for modules in ${MODULES[@]} 
#do
#echo "Loading: $modules"
#module load $modules 
#done

}

## trimmomatic on raw reads
STEP1() {
#source activate RNA-seq_tools

echo "Starting Trimmomatic."

START1

if [ ! -d "$OUT_DIR/01_trimmomatic" ]; then
  echo "Creating 01_trimmed_data directory in $OUT_DIR"
  mkdir -p $OUT_DIR/01_trimmomatic
fi

TRIM_OUT_DIR=$OUT_DIR/01_trimmomatic

if [ ! -f "$TRIMMOMATIC_PATH" ]
then
echo "Error: $TRIMMOMATIC_PATH is not a file or does not exist."
echo "Exiting..."
exit 1
fi

OLD_TRIMMMOMATIC(){
if [ "$PAIRED_END" == "yes" ] || [ "$PAIRED_END" == "YES" ] || [ "$PAIRED_END" == "y" ] || [ "$PAIRED_END" == "Y" ] || [ "$PAIRED_END" == "Yes" ] ; then
  for fastq_files in $(ls $RAW_DATA_DIR/*${RAW_DATA_forward_extension} | xargs -n1 basename); do  
    echo "Filtering on ${fastq_files} and ${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} at $(date)."
    java -jar $TRIMMOMATIC_PATH PE -trimlog $TRIM_OUT_DIR/${fastq_files/$RAW_DATA_forward_extension/}.log \
    -summary $TRIM_OUT_DIR/${fastq_files/$RAW_DATA_forward_extension/}.stats.txt \
    $RAW_DATA_DIR/${fastq_files} \
    $RAW_DATA_DIR/${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    $TRIM_OUT_DIR/paired.${fastq_files} \
    $TRIM_OUT_DIR/unpaired.${fastq_files} \
    $TRIM_OUT_DIR/paired.${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    $TRIM_OUT_DIR/unpaired.${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    $TRIMMOMATIC_OPTIONS
    echo "Filtering finished for ${fastq_files} and ${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension}."
  done
elif [ "$PAIRED_END" == "no" ] || [ "$PAIRED_END" == "NO" ] || [ "$PAIRED_END" == "n" ] || [ "$PAIRED_END" == "N" ] || [ "$PAIRED_END" == "No" ] ; then
  for fastq_files in $(ls $RAW_DATA_DIR/*${RAW_DATA_extension} | xargs -n1 basename); do
    echo "Filtering on ${fastq_files} at $(date)."
    java -jar $TRIMMOMATIC_PATH SE -trimlog $TRIM_OUT_DIR/${fastq_files/$RAW_DATA_extension/}.log \
    -summary $TRIM_OUT_DIR/${fastq_files/$RAW_DATA_extension/}.stats.txt \
    $RAW_DATA_DIR/${fastq_files} \
    $TRIM_OUT_DIR/trimmed.${fastq_files} \
    $TRIMMOMATIC_OPTIONS
    echo "Filtering finished for ${fastq_files}."
  done
else
  echo "PAIRED_END option: $PAIRED_END is not valid. Precise \"yes\" or \"no\""
fi
}

for fastq_files in $(ls $RAW_DATA_DIR/*${RAW_DATA_extension} | xargs -n1 basename)
do
  if [ ! -z "$(echo $fastq_files | grep "${RAW_DATA_forward_extension}$")" ]
  then
    echo "Filtering on ${fastq_files} and ${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} at $(date)."
    java -jar $TRIMMOMATIC_PATH PE -trimlog $TRIM_OUT_DIR/${fastq_files/$RAW_DATA_forward_extension/}.log \
    -summary $TRIM_OUT_DIR/${fastq_files/$RAW_DATA_forward_extension/}.stats.txt \
    $RAW_DATA_DIR/${fastq_files} \
    $RAW_DATA_DIR/${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    $TRIM_OUT_DIR/paired.${fastq_files} \
    $TRIM_OUT_DIR/unpaired.${fastq_files} \
    $TRIM_OUT_DIR/paired.${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    $TRIM_OUT_DIR/unpaired.${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    $TRIMMOMATIC_OPTIONS
    echo "Filtering finished for ${fastq_files} and ${fastq_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension}."
  elif [ ! -z "$(echo $fastq_files | grep "${RAW_DATA_reverse_extension}$")" ]
  then
    echo "reverse read file"
  else
    echo "Filtering on ${fastq_files} at $(date)."
    java -jar $TRIMMOMATIC_PATH SE -trimlog $TRIM_OUT_DIR/${fastq_files/$RAW_DATA_extension/}.log \
    -summary $TRIM_OUT_DIR/${fastq_files/$RAW_DATA_extension/}.stats.txt \
    $RAW_DATA_DIR/${fastq_files} \
    $TRIM_OUT_DIR/trimmed.${fastq_files} \
    ${TRIMMOMATIC_OPTIONS/$TRIM_ADAPTORS_PE/$TRIM_ADAPTORS_SE}
    echo "Filtering finished for ${fastq_files}."
  fi
done

echo "Trimmomatic finished at $(date)."
#conda deactivate
}

## rRNA filtration
STEP2() {
#source activate RNA-seq_tools

echo "Starting rRNA filtration with sortmerna."

START1

if [ ! -d "$OUT_DIR/02_rRNA_filtering" ] ; then
  echo "Creating 02_rRNA_filtering directory."
  mkdir -p $OUT_DIR/02_rRNA_filtering
fi

rRNA_OUT_DIR=$OUT_DIR/02_rRNA_filtering

if [ "$RNA_FILTR" == "sortmerna" ]; then

if [ ! -x "$(command -v sortmerna)" ]
then
echo "Error: sortmerna is not in your PATH."
echo "Exiting..."
exit 126
fi

OLD_SORTME(){
if [ "$PAIRED_END" == "yes" ] || [ "$PAIRED_END" == "YES" ] || [ "$PAIRED_END" == "y" ] || [ "$PAIRED_END" == "Y" ] || [ "$PAIRED_END" == "Yes" ] ; then
  for trimmed_files in $(ls $OUT_DIR/01_trimmomatic/paired.*${RAW_DATA_forward_extension} | xargs -n1 basename); do 
    if [ ! -d $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++") ]
    then
    mkdir -p $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++")
    fi
    echo "rRNA filtering on $trimmed_files and ${trimmed_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} "\
    "at $(date)."
    sortmerna --ref $rRNA_DB \
    --reads $OUT_DIR/01_trimmomatic/${trimmed_files} \
    --reads $OUT_DIR/01_trimmomatic/${trimmed_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    --workdir $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++") \
    --aligned $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | \
    sed "s+paired\.++")/out/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++") \
    --other $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | \
    sed "s+paired\.++")/out/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++") \
    --zip-out 1 \
    $SORTMERNA_OPTIONS
  done
elif [ "$PAIRED_END" == "no" ] || [ "$PAIRED_END" == "NO" ] || [ "$PAIRED_END" == "n" ] || [ "$PAIRED_END" == "N" ] || [ "$PAIRED_END" == "No" ] ; then
  for trimmed_files in $(ls $OUT_DIR/01_trimmomatic/trimmed.*${RAW_DATA_extension} | xargs -n1 basename); do
    if [ ! -d $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++") ]
    then
    mkdir -p $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")
    fi  
    echo "rRNA filtering on $trimmed_files at $(date)."
    sortmerna --ref $rRNA_DB \
    --reads $OUT_DIR/01_trimmomatic/$trimmed_files \
    --workdir $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++") \
    --aligned $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_extension/} | \
    sed "s+trimmed\.++")/out/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++") \
    --other $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_extension/} | \
    sed "s+trimmed\.++")/out/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++") \
    --zip-out 1 \
    $SORTMERNA_OPTIONS
  done
else
  echo "PAIRED_END option: $PAIRED_END is not valid. Precise \"yes\" or \"no\""
  exit 2
fi
}

for trimmed_files in $(ls $OUT_DIR/01_trimmomatic/*${RAW_DATA_extension} | grep -v "unpaired" | xargs -n1 basename); do
  if [ ! -z "$(echo $trimmed_files | grep "paired" | grep "${RAW_DATA_forward_extension}$")" ]
  then
    if [ ! -d $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_forward_extension/} ]
    then
      mkdir -p $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_forward_extension/}
    fi
    echo "rRNA filtering on $trimmed_files and ${trimmed_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} "\
    "at $(date)."
    #echo "$rRNA_DB $OUT_DIR/01_trimmomatic/${trimmed_files} $OUT_DIR/01_trimmomatic/${trimmed_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} ${SORTMERNA_OPTIONS}"
    sortmerna --ref $rRNA_DB \
    --reads $OUT_DIR/01_trimmomatic/${trimmed_files} \
    --reads $OUT_DIR/01_trimmomatic/${trimmed_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    --workdir $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_forward_extension/} \
    --aligned $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_forward_extension/}/out/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++") \
    --other $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_forward_extension/}/out/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++") \
    --zip-out 1 \
    ${SORTMERNA_OPTIONS}
  elif [ ! -z "$(echo $trimmed_files | grep "paired" | grep "${RAW_DATA_reverse_extension}$")" ]
  then
    echo "reverse read file"
  else
    if [ ! -d $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_extension/} ]
    then
      mkdir -p $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_extension/}
    fi
    echo "rRNA filtering on $trimmed_files at $(date)."
    sortmerna --ref $rRNA_DB \
    --reads $OUT_DIR/01_trimmomatic/$trimmed_files \
    --workdir $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_extension/} \
    --aligned $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_extension/}/out/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++") \
    --other $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_extension/}/out/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++") \
    --zip-out 1 \
    ${SORTMERNA_OPTIONS/ --out2/}
  fi
done

elif [ "$RNA_FILTR" == "hisat" ]; then

if [ ! -x "$(command -v hisat2)" ]
then
echo "Error: hisat2 is not in your PATH."
echo "Exiting..."
exit 126
fi

if [ ! -d "$rRNA_OUT_DIR/hisat-index" ]
then
  mkdir -p $rRNA_OUT_DIR/hisat-index
fi

cd $rRNA_OUT_DIR/hisat-index/
if [ -z "$(ls $rRNA_OUT_DIR/hisat-index/HISATINDEX*)" ]
  then
  hisat2-build -p $N_THREADS $rRNA_DB $rRNA_OUT_DIR/hisat-index/HISATINDEX
  if [ -z "$(ls $rRNA_OUT_DIR/hisat-index/HISATINDEX*)" ]
  then
    for file in $(ls $rRNA_OUT_DIR/hisat-index/ | xargs -n1 basename)
    do
      mv $file ${file/\#/HISATINDEX}
    done
  fi
fi

OLD_HISAT(){
if [ "$PAIRED_END" == "yes" ] || [ "$PAIRED_END" == "YES" ] || [ "$PAIRED_END" == "y" ] || [ "$PAIRED_END" == "Y" ] || [ "$PAIRED_END" == "Yes" ] ; then
  for trimmed_files in $(ls $OUT_DIR/01_trimmomatic/paired.*${RAW_DATA_forward_extension} | xargs -n1 basename); do
    if [ ! -d $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++") ]
      then
      mkdir -p $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++")/out
    fi
    OUT_DIR_HISAT=$rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+paired\.++")/out
    echo "rRNA filtering on $trimmed_files and ${trimmed_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} "\
    "at $(date)."
    hisat2 -x $rRNA_OUT_DIR/hisat-index/HISATINDEX \
    -1 $OUT_DIR/01_trimmomatic/${trimmed_files} \
    -2 $OUT_DIR/01_trimmomatic/${trimmed_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    -S $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.sam \
    --phred33 --rna-strandness RF
    bam convert --in \
    $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.sam \
    --out $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.bam
    samtools stats $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.stats.txt
    samtools view -b -f 4 \
    $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.bam
    samtools fastq -@ 8 \
    $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.bam \
    -1 $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")_fwd.fq.gz \
    -2 $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")_rev.fq.gz
    if [ -f "$OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")_fwd.fq.gz" ] && [ -f "$OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")_rev.fq.gz" ]
    then
      rm $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.sam
      rm $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.bam
      rm $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_forward_extension/} | sed "s+trimmed\.++")-Hisat.bam
    fi
  done
elif [ "$PAIRED_END" == "no" ] || [ "$PAIRED_END" == "NO" ] || [ "$PAIRED_END" == "n" ] || [ "$PAIRED_END" == "N" ] || [ "$PAIRED_END" == "No" ] ; then
  for trimmed_files in $(ls $OUT_DIR/01_trimmomatic/trimmed.*${RAW_DATA_extension} | xargs -n1 basename); do
    if [ ! -d $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++") ]
      then
      mkdir $rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")
    fi
    OUT_DIR_HISAT=$rRNA_OUT_DIR/$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+paired\.++")/out 
    echo "rRNA filtering on $trimmed_files at $(date)."
    hisat2 -x $rRNA_OUT_DIR/hisat-index/HISATINDEX \
    -U $OUT_DIR/01_trimmomatic/${trimmed_files} \
    -S $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.sam \
    --phred33
    bam convert --in \
    $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.sam \
    --out $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.bam
    samtools stats $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.stats.txt
    samtools view -b -f 4 \
    $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.bam
    samtools bam2fq $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++").fq 
    gzip -9 $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++").fq
    if [ -f "$OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++").fq.gz" ]
    then
      rm $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.sam
      rm $OUT_DIR_HISAT/rRNA_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.bam
      rm $OUT_DIR_HISAT/rRNA_filtered_reads_$(echo ${trimmed_files/$RAW_DATA_extension/} | sed "s+trimmed\.++")-Hisat.bam
    fi
  done
else
  echo "PAIRED_END option: $PAIRED_END is not valid. Precise \"yes\" or \"no\""
  exit 2
fi
}

for trimmed_files in $(ls $OUT_DIR/01_trimmomatic/*${RAW_DATA_extension} | grep -v "unpaired" | xargs -n1 basename); do
  if [ ! -z "$(echo $trimmed_files | grep "paired" | grep "${RAW_DATA_forward_extension}$")" ]
  then
    if [ ! -d $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_forward_extension/} ]
    then
      mkdir -p $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_forward_extension/}/out
    fi
    OUT_DIR_HISAT=$rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_forward_extension/}/out
    echo "rRNA filtering on $trimmed_files and ${trimmed_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} "\
    "at $(date)."
    hisat2 -x $rRNA_OUT_DIR/hisat-index/HISATINDEX \
    -1 $OUT_DIR/01_trimmomatic/${trimmed_files} \
    -2 $OUT_DIR/01_trimmomatic/${trimmed_files/$RAW_DATA_forward_extension/$RAW_DATA_reverse_extension} \
    -S $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.sam \
    --phred33 --rna-strandness RF
    bam convert --in \
    $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.sam \
    --out $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.bam
    samtools stats $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.stats.txt
    samtools view -b -f 4 \
    $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.bam
    samtools fastq -@ 8 \
    $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.bam \
    -1 $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_forward_extension/}_fwd.fq.gz \
    -2 $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_forward_extension/}_rev.fq.gz
    if [ -f "$OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_forward_extension/}_fwd.fq.gz" ] && [ -f "$OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_forward_extension/}_rev.fq.gz" ]
    then
      rm $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.sam
      rm $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.bam
      rm $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_forward_extension/}-Hisat.bam
    fi
  elif [ ! -z "$(echo $trimmed_files | grep "paired" | grep "${RAW_DATA_reverse_extension}$")" ]
  then
    echo "reverse read file"
  else
    if [ ! -d $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_extension/} ]
    then
      mkdir $rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_extension/}/out
    fi
    OUT_DIR_HISAT=$rRNA_OUT_DIR/${trimmed_files/$RAW_DATA_extension/}/out
    echo "rRNA filtering on $trimmed_files at $(date)."
    hisat2 -x $rRNA_OUT_DIR/hisat-index/HISATINDEX \
    -U $OUT_DIR/01_trimmomatic/${trimmed_files} \
    -S $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.sam \
    --phred33
    bam convert --in \
    $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.sam \
    --out $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.bam
    samtools stats $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.stats.txt
    samtools view -b -f 4 \
    $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.bam
    samtools bam2fq $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.bam \
    > $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_extension/}.fq
    gzip -9 $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_extension/}.fq
    if [ -f "$OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_extension/}.fq.gz" ]
    then
      rm $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.sam
      rm $OUT_DIR_HISAT/rRNA_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.bam
      rm $OUT_DIR_HISAT/rRNA_filtered_reads_${trimmed_files/$RAW_DATA_extension/}-Hisat.bam
    fi
  fi
done

  
else
  echo "rRNA filtering method is not appropriate. Use sortmerna or hisat."
  exit 2
fi

echo "rRNA filtration ended at $(date)."
#conda deactivate
}

## Quality control
STEP3() {
echo "Starting MultiQC."

START1

if [ ! -d "$OUT_DIR/03_quality_control" ] ; then
  echo "Creating 03_quality_control directory."
  mkdir -p $OUT_DIR/03_quality_control
fi

multiQC_OUT_DIR=$OUT_DIR/03_quality_control

rRNA_OUT_DIR=$OUT_DIR/02_rRNA_filtering

if [ ! -x "$(command -v fastqc)" ] 
then
echo "Error: fastqc is not in your PATH."
echo "Exiting..."
exit 126
fi

if [ ! -x "$(command -v multiqc)" ]
then
echo "Error: multiqc is not in your PATH."
echo "Exiting..."
exit 126
fi

for dir in $(ls $rRNA_OUT_DIR/ | grep -v "hisat-index" | xargs -n1 basename)
do
  mkdir -p $multiQC_OUT_DIR/$dir/fastQC_report/
  fastqc -t $N_THREADS -o $multiQC_OUT_DIR/$dir/fastQC_report $rRNA_OUT_DIR/$dir/out/rRNA_filtered_reads*fq.gz
done
multiqc $multiQC_OUT_DIR/*/fastQC_report/ --force --outdir $multiQC_OUT_DIR

echo "MultiQC finished at $(date)."
}

#-------------------------------------------------------------------------------------------------------------
####################################################
## Pipeline 2
####################################################

START2() {
if [ ! -d "$WORK_DIR/02_mapping_assembly" ]; then
  echo "Creating output direrctory 02_mapping_assembly ."
  mkdir -p $WORK_DIR/02_mapping_assembly
fi

OUT_DIR=$WORK_DIR/02_mapping_assembly

#if [ "$STEP" != 3 ]
#then
#for modules in ${MODULES[@]} 
#do
#echo "Loading: $modules"
#module load $modules 
#done 
#elif [ "$STEP" == 3 ]
#then
#for modules in ${MODULES_STEP4[@]} 
#do
#echo "Loading: $modules"
#module load $modules 
#done
#if [ "$R_ENV" == "yes" ]
#then
#$ENV_ACTIVATION
#fi
#fi

}

## pre processing
STEPPP() {

START2

echo "Starting pre processing at $(date)."

if [ ! -z "$TO_MERGE" ]; then
  echo "Merging fq files."
  for populations in ${TO_MERGE[*]}; do
    if [ ! -d "$WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/merged_$(echo $populations | sed "s+_$++;s+\.$++")/out" ]; then
      FWD_reads=$(echo $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/*${populations}*/out/rRNA_filtered_reads*fwd*)
      REV_reads=$(echo $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/*${populations}*/out/rRNA_filtered_reads*rev*)
      mkdir -p $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/merged_$(echo $populations | sed "s+_$++;s+\.$++;s+^/++;s+^\.++")
      mkdir -p $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/merged_$(echo $populations | sed "s+_$++;s+\.$++;s+^/++;s+^\.++")/out
      zcat $FWD_reads \
      > $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/merged_$(echo $populations | \
      sed "s+_$++;s+\.$++;s+^/++;s+^\.++")/out/rRNA_filtered_reads_$(echo $populations | \
      sed "s+_$++;s+\.$++;s+^/++;s+^\.++")_fwd.fq.gz
      zcat $REV_reads \
      > $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/merged_$(echo $populations | \
      sed "s+_$++;s+\.$++;s+^/++;s+^\.++")/out/rRNA_filtered_reads_$(echo $populations | \
      sed "s+_$++;s+\.$++;s+^/++;s+^\.++")_rev.fq.gz
    fi
  done

#  for dir in $(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/ | grep "merged" | xargs -n1 basename); do
  #  for files in $(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$dir/out/*.fq.gz | xargs -n1 basename); do
   #   if [ -f $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$dir/out/$files ]; then
    #    echo "Compressing $files"
     #   gzip --best $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$dir/out/$files
      #  gzip --test $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$dir/out/${files/.fq/.fq.gz}
      #fi
    #done
 # done
else
  echo "Nothing to merge. Skipping pre process step..."
  echo "Run 01_RNA_filtering_mapping.sh -p 2 -s 1"
fi

echo "Starting 2nd round of trimmomatic at $(date)."

if [ ! -d "$OUT_DIR/00_trimmomatic" ]; then
  echo "Creating 00_trimmed_data directory in $OUT_DIR"
  mkdir -p $OUT_DIR/00_trimmomatic
fi

TRIM_OUT_DIR=$OUT_DIR/00_trimmomatic

if [ ! -f "$TRIMMOMATIC_PATH" ]
then
echo "Error: $TRIMMOMATIC_PATH is not a file or does not exist."
echo "Exiting..."
exit 1
fi

OLD_TRIMMOMATIC(){
if [ "$PAIRED_END" == "yes" ] || [ "$PAIRED_END" == "YES" ] || [ "$PAIRED_END" == "y" ] || [ "$PAIRED_END" == "Y" ] || [ "$PAIRED_END" == "Yes" ] ; then
  for fastq_files in $(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/ | grep -v "hisat-index" | xargs -n1 basename); do
    FD_read=$(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/ | grep "${fastq_files/merged_/}_fwd.fq.gz")
    RE_read=$(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/ | grep "${fastq_files/merged_/}_rev.fq.gz" )
    echo "Filtering on ${FD_read} and ${RE_read} at $(date)."
    java -jar $TRIMMOMATIC_PATH PE -trimlog $TRIM_OUT_DIR/${fastq_files}.log \
    -summary $TRIM_OUT_DIR/${fastq_files}.stats.txt \
    $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/$FD_read \
    $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/$RE_read \
    $TRIM_OUT_DIR/paired.${FD_read} \
    $TRIM_OUT_DIR/unpaired.${FD_read} \
    $TRIM_OUT_DIR/paired.${RE_read} \
    $TRIM_OUT_DIR/unpaired.${RE_read} \
    $TRIMMOMATIC_OPTIONS
    echo "Filtering finished for ${FD_read} and ${RE_read}."
  done
elif [ "$PAIRED_END" == "no" ] || [ "$PAIRED_END" == "NO" ] || [ "$PAIRED_END" == "n" ] || [ "$PAIRED_END" == "N" ] || [ "$PAIRED_END" == "No" ] ; then
  for fastq_files in $(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/ | grep -v "hisat-index" | xargs -n1 basename); do
    UP_read=$(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/ | grep "${fastq_files/merged_/}.fq.gz" )
    echo "Filtering on ${UP_read} at $(date)."
    java -jar $TRIMMOMATIC_PATH SE -trimlog $TRIM_OUT_DIR/${fastq_files}.log \
    -summary $TRIM_OUT_DIR/${fastq_files}.stats.txt \
    $RAW_DATA_DIR/${UP_read} \
    $TRIM_OUT_DIR/trimmed.${UP_read} \
    $TRIMMOMATIC_OPTIONS
    echo "Filtering finished for ${UP_read}."
  done
else
  echo "PAIRED_END option: $PAIRED_END is not valid. Precise \"yes\" or \"no\""
  exit 2
fi
}

for fastq_files in $(ls -d $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/*/ | grep -v "hisat-index" | xargs -n1 basename); do
  if [ ! -z "$(echo $fastq_files | grep "paired")" ]
  then
    FD_read=$(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/ | grep "rRNA_filtered" | grep "$(echo ${fastq_files/paired./} | sed "s/merged_//" )_fwd.fq.gz")
    RE_read=$(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/ | grep "rRNA_filtered" | grep "$(echo ${fastq_files/paired./} | sed "s/merged_//" )_rev.fq.gz" )
    echo "Filtering on ${FD_read} and ${RE_read} at $(date)."
    java -jar $TRIMMOMATIC_PATH PE -trimlog $TRIM_OUT_DIR/${fastq_files}.log \
    -summary $TRIM_OUT_DIR/${fastq_files}.stats.txt \
    $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/$FD_read \
    $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/$RE_read \
    $TRIM_OUT_DIR/paired.${FD_read} \
    $TRIM_OUT_DIR/unpaired.${FD_read} \
    $TRIM_OUT_DIR/paired.${RE_read} \
    $TRIM_OUT_DIR/unpaired.${RE_read} \
    $TRIMMOMATIC_OPTIONS
    echo "Filtering finished for ${FD_read} and ${RE_read}."
  else
    UP_read=$(ls $WORK_DIR/01_trimmed_filtered_data/02_rRNA_filtering/$fastq_files/out/ | grep "rRNA_filtered" | grep "$(echo ${fastq_files/trimmed./} | sed "s/merged_//" ).fq.gz" )
    echo "Filtering on ${UP_read} at $(date)."
    java -jar $TRIMMOMATIC_PATH SE -trimlog $TRIM_OUT_DIR/${fastq_files}.log \
    -summary $TRIM_OUT_DIR/${fastq_files}.stats.txt \
    $RAW_DATA_DIR/${UP_read} \
    $TRIM_OUT_DIR/trimmed.${UP_read} \
    ${TRIMMOMATIC_OPTIONS/$TRIM_ADAPTORS_PE/$TRIM_ADAPTORS_SE}
    echo "Filtering finished for ${UP_read}."
  fi
done

echo "Pre processing finished at $(date)."
}

## Hisat : mapping RNA reads on genome
STEP21() {
echo "Starting Hisat2."

START2

if [ ! -d "$OUT_DIR/01_hisat_mapping" ] ; then
  echo "Creating 01_hisat_mapping."
  mkdir -p $OUT_DIR/01_hisat_mapping
fi

HISAT_OUT_DIR=$OUT_DIR/01_hisat_mapping

# sam outdir
if [ ! -d "$OUT_DIR/02_bam_files" ] ; then
  echo "Creating 02_bam_files."
  mkdir -p $OUT_DIR/02_bam_files
fi

SAMTOOLS_OUT_DIR=$OUT_DIR/02_bam_files

if [ ! -x "$(command -v hisat2)" ]
then
echo "Error: hisat2 is not in your PATH."
echo "Exiting..."
exit 126
fi

if [ ! -x "$(command -v samtools)" ]
then
echo "Error: samtools is not in your PATH."
echo "Exiting..."
exit 126
fi

echo "Building index for Hisat."

if [ ! -d "$HISAT_OUT_DIR/index" ] ; then
  echo "Creating index directory."
  mkdir -p $HISAT_OUT_DIR/index
fi

if [ -z "$(ls $HISAT_OUT_DIR/index/ | grep $(basename ${GENOME_FILE/$GENOME_EXTENSION/}))" ]
then
  echo "Building index..."
  hisat2-build -p 7 $GENOME_FILE $HISAT_OUT_DIR/index/$(basename ${GENOME_FILE/$GENOME_EXTENSION/})
fi
INDEX_PATH=$HISAT_OUT_DIR/index/$(basename ${GENOME_FILE/$GENOME_EXTENSION/})

echo "Index built at $(date)."

OLD_HISAT(){
if [ "$PAIRED_END" == "yes" ] || [ "$PAIRED_END" == "YES" ] || [ "$PAIRED_END" == "y" ] || [ "$PAIRED_END" == "Y" ] || [ "$PAIRED_END" == "Yes" ] ; then
for rRNA_filtered_dir in $(ls $OUT_DIR/00_trimmomatic/paired.*_fwd.fq.gz | xargs -n1 basename); do
  echo "Starting Hisat mapping of ${rRNA_filtered_dir} on $(basename ${GENOME_FILE/$GENOME_EXTENSION/}) genome."
  hisat2 -x $INDEX_PATH \
  -1 $OUT_DIR/00_trimmomatic/${rRNA_filtered_dir} \
  -2 $OUT_DIR/00_trimmomatic/${rRNA_filtered_dir/_fwd.fq.gz/_rev.fq.gz} \
  -S $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed "s/_fwd.fq.gz//")-Hisat.sam \
  --novel-splicesite-outfile $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed "s/_fwd.fq.gz//")-Hisat.junctions \
  $HISAT_OPTIONS
## SAM to BAM 
  echo "Converting $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed 's/_fwd.fq.gz//')-Hisat.sam into bam at $(date)."
  #samtools index -@ $N_THREADS $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed "s/_fwd.fq.gz//")-Hisat.sam
  samtools view -S -bo $SAMTOOLS_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed "s/_fwd.fq.gz//")-Hisat.bam \
  $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed "s/_fwd.fq.gz//")-Hisat.sam
  if [ -f "$SAMTOOLS_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed 's/_fwd.fq.gz//')-Hisat.bam" ] && [ $(stat -c %s "$SAMTOOLS_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed 's/_fwd.fq.gz//')-Hisat.bam") -gt 100000 ]
  then
    rm $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed "s/_fwd.fq.gz//")-Hisat.sam
  fi
done
elif [ "$PAIRED_END" == "no" ] || [ "$PAIRED_END" == "NO" ] || [ "$PAIRED_END" == "n" ] || [ "$PAIRED_END" == "N" ] || [ "$PAIRED_END" == "No" ] ; then
for rRNA_filtered_dir in $(ls $OUT_DIR/00_trimmomatic/*.fq.gz | grep -v "_fwd.fq.gz\|_rev.fq.gz" | xargs -n1 basename); do
  echo "Starting Hisat mapping of $(rRNA_filtered_dir) on $(basename ${GENOME_FILE/$GENOME_EXTENSION/}) genome."
  hisat2 -x $INDEX_PATH \
  -U $OUT_DIR/00_trimmomatic/${rRNA_filtered_dir} \ 
  -S $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} |sed "s/.fq.gz//")-Hisat.sam \
  --novel-splicesite-outfile $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} |sed "s/.fq.gz//")-Hisat.junctions \
  $HISAT_OPTIONS
## SAM to BAM
  echo "Converting $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} |sed 's/.fq.gz//')-Hisat.sam into bam at $(date)."
  #samtools index -@ $N_THREADS $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed "s/.fq.gz//")-Hisat.sam
  samtools view -S -bo $SAMTOOLS_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} |sed "s/.fq.gz//")-Hisat.bam \
  $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} |sed "s/.fq.gz//")-Hisat.sam 
  if [ -f "$SAMTOOLS_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} |sed 's/.fq.gz//')-Hisat.bam" ] && [ $(stat -c %s "$SAMTOOLS_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} |sed 's/.fq.gz//')-Hisat.bam") -gt 100000 ]
  then
    rm $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} |sed "s/.fq.gz//")-Hisat.sam
  fi
done
else
  echo "PAIRED_END option: $PAIRED_END is not valid. Precise \"yes\" or \"no\""
  exit 2
fi 
}


for rRNA_filtered_dir in $(ls $OUT_DIR/00_trimmomatic/*.fq.gz | grep -v "unpaired" | xargs -n1 basename); do
  if [ ! -z "$(echo $rRNA_filtered_dir | grep "paired" | grep "_fwd.fq.gz$")" ]
  then
    echo "Starting Hisat mapping of ${rRNA_filtered_dir} on $(basename ${GENOME_FILE/$GENOME_EXTENSION/}) genome."
    hisat2 -x $INDEX_PATH \
    -1 $OUT_DIR/00_trimmomatic/${rRNA_filtered_dir} \
    -2 $OUT_DIR/00_trimmomatic/${rRNA_filtered_dir/_fwd.fq.gz/_rev.fq.gz} \
    -S $HISAT_OUT_DIR/${rRNA_filtered_dir/_fwd.fq.gz/}-Hisat.sam \
    --novel-splicesite-outfile $HISAT_OUT_DIR/${rRNA_filtered_dir/_fwd.fq.gz/}-Hisat.junctions \
    $HISAT_OPTIONS
## SAM to BAM
    echo "Converting $HISAT_OUT_DIR/${rRNA_filtered_dir/_fwd.fq.gz/}-Hisat.sam into bam at $(date)."
  #samtools index -@ $N_THREADS $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed "s/_fwd.fq.gz//")-Hisat.sam
    samtools view -S -bo $SAMTOOLS_OUT_DIR/${rRNA_filtered_dir/_fwd.fq.gz/}-Hisat.bam \
    $HISAT_OUT_DIR/${rRNA_filtered_dir/_fwd.fq.gz/}-Hisat.sam
    if [ -f "$SAMTOOLS_OUT_DIR/${rRNA_filtered_dir/_fwd.fq.gz/}-Hisat.bam" ] && [ $(stat -c %s "$SAMTOOLS_OUT_DIR/${rRNA_filtered_dir/_fwd.fq.gz/}-Hisat.bam") -gt 100000 ]
    then
      rm $HISAT_OUT_DIR/${rRNA_filtered_dir/_fwd.fq.gz/}-Hisat.sam
    fi
  elif [ ! -z "$(echo $rRNA_filtered_dir | grep "paired" | grep "_rev.fq.gz$")" ]
  then
    echo "reverse read file"
  else
    echo "Starting Hisat mapping of $(rRNA_filtered_dir) on $(basename ${GENOME_FILE/$GENOME_EXTENSION/}) genome."
    hisat2 -x $INDEX_PATH \
    -U $OUT_DIR/00_trimmomatic/${rRNA_filtered_dir} \
    -S $HISAT_OUT_DIR/${rRNA_filtered_dir/.fq.gz/}-Hisat.sam \
    --novel-splicesite-outfile $HISAT_OUT_DIR/${rRNA_filtered_dir/.fq.gz/}-Hisat.junctions \
    $HISAT_OPTIONS
## SAM to BAM
    echo "Converting $HISAT_OUT_DIR/${rRNA_filtered_dir/.fq.gz/}-Hisat.sam into bam at $(date)."
  #samtools index -@ $N_THREADS $HISAT_OUT_DIR/$(echo ${rRNA_filtered_dir/paired./} | sed "s/.fq.gz//")-Hisat.sam
    samtools view -S -bo $SAMTOOLS_OUT_DIR/${rRNA_filtered_dir/.fq.gz/}-Hisat.bam \
    $HISAT_OUT_DIR/${rRNA_filtered_dir/.fq.gz/}-Hisat.sam
    if [ -f "$SAMTOOLS_OUT_DIR/${rRNA_filtered_dir/.fq.gz/}-Hisat.bam" ] && [ $(stat -c %s "$SAMTOOLS_OUT_DIR/${rRNA_filtered_dir/.fq.gz/}-Hisat.bam") -gt 100000 ]
    then
      rm $HISAT_OUT_DIR/${rRNA_filtered_dir/.fq.gz/}-Hisat.sam
    fi
  fi
done

echo "Hisat finished at $(date)."
}

## BAM sorting

STEP22() {
echo "Starting bam sorting."

START2

if [ ! -d "$OUT_DIR/03_sorted_bam_files" ] ; then
  echo "Creating 03_sorted_bam_files."
  mkdir -p $OUT_DIR/03_sorted_bam_files
fi

SAMTOOLS_IN_DIR=$OUT_DIR/02_bam_files
SAMTOOLS_OUT_DIR=$OUT_DIR/03_sorted_bam_files

if [ ! -x "$(command -v samtools)" ]
then
echo "Error: samtools is not in your PATH."
echo "Exiting..."
exit 126
fi


for bam_files in $(ls $SAMTOOLS_IN_DIR/*.bam | xargs -n1 basename); do
  echo "Sorting $bam_files at $(date)."
  samtools sort -T $TEMP_DIR \
  -o $SAMTOOLS_OUT_DIR/${bam_files/.bam/_sorted.bam} \
  $SAMTOOLS_IN_DIR/$bam_files
  samtools index $SAMTOOLS_OUT_DIR/${bam_files/.bam/_sorted.bam}
  #if [ -f "$SAMTOOLS_OUT_DIR/${bam_files/.bam/_sorted.bam}" ] && [ $(stat -c %s "$SAMTOOLS_OUT_DIR/${bam_files/.bam/_sorted.bam}") -gt 100000 ]
  #then
   # rm $SAMTOOLS_IN_DIR/$bam_files
  #fi
done
echo "Bam sorting finished at $(date)."
}


## count conversion

STEP23() {
echo "Starting bam to count conversion."

START2

if [ ! -d "$OUT_DIR/04_count_files" ] ; then
  echo "Creating 04_count_files."
  mkdir -p $OUT_DIR/04_count_files
fi

COUNT_IN_DIR=$OUT_DIR/03_sorted_bam_files
COUNT_OUT_DIR=$OUT_DIR/04_count_files

if [ ! -x "$(command -v Rscript)" ]
then
echo "Error: Rscript is not in your PATH."
echo "Exiting..."
exit 126
fi


cd $TEMP_DIR

#for bam_files in $(ls $COUNT_IN_DIR/*_sorted.bam | xargs -n1 basename); do
 # echo "Converting $bam_files into count table."
  #Rscript --vanilla $COUNT_IN_DIR/$bam_files $GFF_FILE
  Rscript --vanilla $R_SCRIPT $COUNT_IN_DIR/ $GFF_FILE $COUNT_OUT_DIR $N_THREADS 
#done

echo "Count conversion finished at $(date)."
}

#-------------------------------------------------------------------------------------------------------------

if [ "$PIPE" == 1 ] && [ "$STEP" == 1 ]; then
  {
  EH
  STEP1
  }
# >& $LOG_FILE/01_trimmomatic.log
elif [ "$PIPE" == 1 ] && [ "$STEP" == 2 ]; then
  {
  EH
  STEP2 
  }
# >& $LOG_FILE/02_rRNA_filtration.log
elif [ "$PIPE" == 1 ] && [ "$STEP" == 3 ]; then
  {
  EH
  STEP3 
  }
# >& $LOG_FILE/03_MultiQC.log
elif [ "$PIPE" == 1 ] && [ "$STEP" == "all" ]; then
  {
  EH
  STEP1
  STEP2
  STEP3
  }
# >& $LOG_FILE/all_pipeline-1.log
elif [ "$PIPE" == 2 ] && [ "$STEP" == 0 ]; then
  {
  EH
  STEPPP
  }
# >& $LOG_FILE/pre_process_pipeline-2.log
elif [ "$PIPE" == 2 ] && [ "$STEP" == 1 ]; then
  {
  EH
  STEP21
  }
# >& $LOG_FILE/02-1_hisat.log
elif [ "$PIPE" == 2 ] && [ "$STEP" == 2 ]; then
  {
  EH
  STEP22 
  }
# >& $LOG_FILE/02-2_bam_sorting.log
elif [ "$PIPE" == 2 ] && [ "$STEP" == 3 ]; then
  {
  EH
  STEP23 
  }
# >& $LOG_FILE/02-3_bam_to_tab.log
elif [ "$PIPE" == 2 ] && [ "$STEP" == "all" ]; then
  {
  EH
  STEPPP
  STEP21
  STEP22
  STEP23
  } 
# >& $LOG_FILE/all_pipeline-2.log
else
  HELP
fi
