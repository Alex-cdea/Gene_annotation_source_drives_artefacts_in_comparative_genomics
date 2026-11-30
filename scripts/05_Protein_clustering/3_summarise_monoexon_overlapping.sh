#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=05_Protein_clustering
prefix="_NEW"

NEW_ANNOT=yes
PROGRAM=orthofinder

#for projects in protein_hymenoptera protein_insecta_unbiased  with_RNA_hymenoptera  with_RNA_insecta
#do
ANNOT_DIR="RNAprot_insecta" #$projects #protein_hymenoptera  protein_insecta_unbiased  with_RNA_hymenoptera  with_RNA_insecta

WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
CLUST_DIR=$WORKDIR/$STEP$prefix/
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/05_Protein_clustering
GO_DIR=$WORKDIR/04_GO_annotation$prefix/
GFF_DIR=$WORKDIR/02_TE_annotation$prefix/1_HiTE/long_iso_filtered/gff/

if [ "$NEW_ANNOT" == "yes" ]
then
CLUST_DIR=$WORKDIR/$STEP$prefix/$ANNOT_DIR
GO_DIR=$WORKDIR/04_GO_annotation$prefix/$ANNOT_DIR
GFF_DIR=$WORKDIR/03_Annotation$prefix/$ANNOT_DIR/long_iso/merged/gff/

fi

if [ -z "$THREADS" ]
then
THREADS=1
fi

#### Options -------------------------------------------------------------------------------------

RES=$(ls -d $CLUST_DIR/$PROGRAM/out/Results_*/ | xargs -n1 basename)

ORTHOGROUPS=$CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.txt

GO_SUM=$GO_DIR/GO_summary.go

FUN_SUM=$GO_DIR/function_summary.fun

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# Monoexons
MONOEXON(){

echo "Summarising monoexons per orthogroup at $(date)."

for assembly in $(ls $GFF_DIR/monoexon/*.gff | xargs -n1 basename)
do
  assembly_name=$(echo $assembly | sed "s/\.long_iso.*//")
  grep $'\t'"mRNA"$'\t' $GFF_DIR/monoexon/$assembly | \
  cut -f 9 | sed "s/;.*//;s/ID=/${assembly_name}@/;s/:/_/g"
done \
> $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/monoexon_list.txt

for orthogroup in $(cut -f 1 $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | sed "1"d)
do
  paste <(echo $orthogroup) \
  <(grep "$orthogroup" $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut --complement -f1 | sed "s/ /\t/g" | tr ',' '\n' | tr '\t' '\n' | grep . | wc -l) \
  <(grep -w -f <(grep "$orthogroup" $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut --complement -f1 | sed "s/ /\t/g" | tr ',' '\n' | tr '\t' '\n' | grep .) \
  $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/monoexon_list.txt | wc -l)
done \
> $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/monoexon_per_orthogroup.txt

for orthogroup in $(cut -f 1 $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | sed "1"d)
do
  for((i=2;i<=$(head -1 $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut --complement -f1 | awk '{print NF}'); i++))
  do
    paste <(echo $orthogroup) \
    <(head -1 $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut -f$i) \
    <(grep "$orthogroup" $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut -f $i | sed "s/ /\t/g" | tr ',' '\n' | tr '\t' '\n' | grep . | wc -l) \
    <(grep -w -f <(grep "$orthogroup" $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut -f $i | sed "s/ /\t/g" | tr ',' '\n' | tr '\t' '\n' | grep .) \
    $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/monoexon_list.txt | wc -l)
  done
done \
> $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/monoexon_per_orthoAssemb.txt

echo "Summary generated at $(date)."

}
# Overlaps
OVERLAP(){

echo "Summarising overlaps per orthogroup at $(date)."

for assembly in $(ls $GFF_DIR/overlaps/*.gff | xargs -n1 basename)
do
  assembly_name=$(echo $assembly | sed "s/\.long_iso.*//")
  grep -f <(grep $'\t'"gene"$'\t' $GFF_DIR/overlaps/$assembly | \
  cut -f 9 | sed "s/;.*//;s/ID=//") \
  $GFF_DIR/${assembly_name}*.gff | grep $'\t'"mRNA"$'\t' | \
  cut -f 9 | sed "s/;.*//;s/ID=/${assembly_name}@/;s/:/_/g"
done \
> $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/overlap_list.txt

for orthogroup in $(cut -f 1 $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | sed "1"d)
do
  paste <(echo $orthogroup) \
  <(grep "$orthogroup" $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut --complement -f1 | sed "s/ /\t/g" | tr ',' '\n' | tr '\t' '\n' | grep . | wc -l) \
  <(grep -w -f <(grep "$orthogroup" $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut --complement -f1 | sed "s/ /\t/g" | tr ',' '\n' | tr '\t' '\n' | grep .) \
  $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/overlap_list.txt | wc -l)
done \
> $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/overlap_per_orthogroup.txt

for orthogroup in $(cut -f 1 $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | sed "1"d)
do
  for((i=2;i<=$(head -1 $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut --complement -f1 | awk '{print NF}'); i++))
  do
    paste <(echo $orthogroup) \
    <(head -1 $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut -f$i) \
    <(grep "$orthogroup" $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut -f $i | sed "s/ /\t/g" | tr ',' '\n' | tr '\t' '\n' | grep . | wc -l) \
    <(grep -w -f <(grep "$orthogroup" $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv | cut -f $i | sed "s/ /\t/g" | tr ',' '\n' | tr '\t' '\n' | grep .) \
    $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/overlap_list.txt | wc -l)
  done
done \
> $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/overlap_per_orthoAssemb.txt


echo "Summary generated at $(date)."
}
# Monoexons and Overlaps
MONO_OVER(){
echo "Summarising monoexons and overlaps per orthogroup at $(date)."

for assembly in $(ls $GFF_DIR/monoexon/*.gff | xargs -n1 basename)
do
  assembly_name=$(echo $assembly | sed "s/\.long_iso.*//")
  grep $'\t'"mRNA"$'\t' $GFF_DIR/monoexon/$assembly | \
  cut -f 9 | sed "s/;.*//;s/ID=/${assembly_name}@/;s/:/_/g"
done \
> $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/monoexon_list.txt


for assembly in $(ls $GFF_DIR/overlaps/*.gff | xargs -n1 basename)
do
  assembly_name=$(echo $assembly | sed "s/\.long_iso.*//")
  grep -f <(grep $'\t'"gene"$'\t' $GFF_DIR/overlaps/$assembly | \
  cut -f 9 | sed "s/;.*//;s/ID=//") \
  $GFF_DIR/${assembly_name}*.gff | grep $'\t'"mRNA"$'\t' | \
  cut -f 9 | sed "s/;.*//;s/ID=/${assembly_name}@/;s/:/_/g"
done \
> $CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/overlap_list.txt

awk -v mono_file="$CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/monoexon_list.txt" \
-v overlap_file="$CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/overlap_list.txt" \
-v output_file="$CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/mono_overlap_summary.txt" \
'BEGIN {
    FS = "\t"
    OFS = "\t"
    
    if (!mono_file || !overlap_file) {
        print "Error: must specify mono_file and overlap_file variables" > "/dev/stderr"
        exit 1
    }
    
    # Read mono gene list into hash
    while ((getline line < mono_file) > 0) {
        gsub(/\r$/, "", line)  # Remove Windows line endings
        if (line != "") mono_genes[line] = 1
    }
    close(mono_file)
    
    # Read overlap gene list into hash
    while ((getline line < overlap_file) > 0) {
        gsub(/\r$/, "", line)  # Remove Windows line endings
        if (line != "") overlap_genes[line] = 1
    }
    close(overlap_file)
    
    # Print header to main output
    if (output_file) {
        print "orthogroup", "assembly", "total_size", "monoexon_size", "overlap_size" > output_file
    } else {
        print "orthogroup", "assembly", "total_size", "monoexon_size", "overlap_size"
    }
}

# Skip header line and store assembly names
NR == 1 {
    for (i = 2; i <= NF; i++) {
        assemblies[i-1] = $i
        n_assemblies = i-1
    }
    next
}

# Process each orthogroup row
{
    orthogroup = $1
    
    # Process each assembly column
    for (col = 2; col <= NF; col++) {
        assembly = assemblies[col-1]
        genes_str = $col
        
        # Initialize counters
        total_count = 0
        mono_count = 0
        overlap_count = 0
        
        # Split genes and count overlaps
        if (genes_str != "" && genes_str != "NA") {
            n = split(genes_str, genes_array, ", ")
            total_count = n
            
            for (i = 1; i <= n; i++) {
                gene = genes_array[i]
                if (gene in mono_genes) mono_count++
                if (gene in overlap_genes) overlap_count++
            }
        }
        
        # Output to main file
        output_line = orthogroup OFS assembly OFS total_count OFS mono_count OFS overlap_count
        if (output_file) {
            print output_line > output_file
        } else {
            print output_line
        }
        
        # Accumulate for summary
        summary_total[orthogroup] += total_count
        summary_mono[orthogroup] += mono_count
        summary_overlap[orthogroup] += overlap_count
    }
}

END {
    # Write summary file
    summary_file = output_file ? (output_file ".sum.txt") : "/dev/stdout"
    print "orthogroups", "total_size", "monoexon_size", "overlap_size" > summary_file
    
    for (orthogroup in summary_total) {
        print orthogroup, summary_total[orthogroup], summary_mono[orthogroup], summary_overlap[orthogroup] > summary_file
    }
    
    if (output_file) {
        close(output_file)
        close(summary_file)
    }
}' \
$CLUST_DIR/$PROGRAM/out/$RES/Orthogroups/Orthogroups.tsv

echo "Summary generated at $(date)."
}

### running command
#MONOEXON
#OVERLAP
MONO_OVER