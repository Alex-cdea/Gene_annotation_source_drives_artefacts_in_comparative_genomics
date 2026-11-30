#!/bin/bash

### Setting variables and directories ----------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=07_selection_detection
prefix="_NEW"

NEW_ANNOT=yes
PROGRAM=orthofinder

RE_DIR=1_HiTE
ANNOT_DIR="RNAprot_insecta" #"with_RNA_insecta" #"with_RNA_hymenoptera" #"protein_insecta_unbiased" #"protein_hymenoptera" # "protein_insecta_unbiased"
WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
SELDET_DIR=$WORKDIR/$STEP$prefix/
ORTHO_DIR=$WORKDIR/05_Protein_clustering$prefix/
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/08_selection_detection
SPECIES_TREE=$WORKDIR/07_expansions$prefix/cafe/ultrametric_tree.treefile


if [ "$NEW_ANNOT" == "yes" ]
then
SELDET_DIR=$WORKDIR/$STEP$prefix/$ANNOT_DIR
ORTHO_DIR=$WORKDIR/05_Protein_clustering$prefix/$ANNOT_DIR
SPECIES_TREE=$WORKDIR/07_expansions$prefix/$ANNOT_DIR/cafe/ultrametric_tree.treefile

GFF_LONG_ISO=$WORKDIR/03_Annotation$prefix/$ANNOT_DIR/long_iso/merged/gff
GFF_EXT=".long_iso.gff"
elif [ "$NEW_ANNOT" == "no" ]
then
GFF_LONG_ISO=$WORKDIR/02_TE_annotation$prefix/$RE_DIR/long_iso_filtered/gff
GFF_EXT=".long_iso.minusTEs.gff"
fi

if [ "$PROGRAM" == "orthofinder" ]
then
ORTHOGROUPS=$ORTHO_DIR/orthofinder/out/multi_copy/
elif [ "$PROGRAM" = "orthomcl" ]
then
ORTHOGROUPS=
fi

for DIRS in $SELDET_DIR/mafft $SELDET_DIR/prank $SELDET_DIR/guidance $SELDET_DIR/paml $SELDET_DIR/iqtree
do
if  [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done

#### Options -------------------------------------------------------------------------------------

CNT_FILE=$HOME/config_files/codeml.cnt
MEM=10G
PARTITION=preempt7d
SCHEDULER=SLURM

ALIGN_SOFT=guidance
GUIDANCE_PARAM=$(echo "--seqType codon --program GUIDANCE2 --msaProgram PRANK --proc_num $THREADS")
MAFFT_PARAM=$(echo "--genafpair --maxiterate 1000 --thread $THREADS --clustalout --leavegappyregion --retree 2")
PRANK_PARAM=$(echo "-f=fasta -protein -iterate=15 +F")
PAL2NAL_PARAM=$(echo "-codontable 1 -output paml  -nogap")
IQTREE_PARAM=$(echo "-T $THREADS --seqtype AA -m JTT")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# statistics
GODON_STAT(){
#MODULES_LOAD PYTHON3

echo $'\n'"Computing godon stats at $(date)."


# Merge all subfamilies into one file for fdr correction
echo "sf,branch,lnull,lalt" > $SELDET_DIR/paml/godonBS.all.csv
for file in $(ls $SELDET_DIR/paml/godon/godonBS.*.out.csv | grep -v ".all." ); do
    if [ "$(grep "/" $file | wc -l)" -lt 1 ]
	then
	  tail -n +2 $file >> $SELDET_DIR/paml/godonBS.all.csv # Copy $file content from the second line (without header)
	else
	  continue
	fi
	if [ $? -ne 0 ]; then 
		echo "ERROR: Could not add $file to godonBS.all.csv" >&2 
		continue
	fi
done

MODULES_LOAD R

Rscript --no-save $SCRIPTS/branchSite.lrt.fdr.r \
$SELDET_DIR/paml/godonBS.all.csv \
$SELDET_DIR/paml/godonBS.all.fdr.csv

if [ $? -ne 0 ]; then 
	echo "ERROR: Problem running R" >&2
	exit 1
fi

}
# tree reconciliation prep
INPUT_GENERAX(){
orthogroup_in=$1

echo "${orthogroup_in}"

if [ ! -d "$SELDET_DIR/paml/sp_tree/${orthogroup_in}" ]
then
  mkdir -p $SELDET_DIR/paml/sp_tree/${orthogroup_in}
fi

cp $SELDET_DIR/paml/${orthogroup_in}.ph $SELDET_DIR/paml/sp_tree/${orthogroup_in}/
cp $SELDET_DIR/paml/${orthogroup_in}.paml $SELDET_DIR/paml/sp_tree/${orthogroup_in}/
cp $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup_in}.txt $SELDET_DIR/paml/sp_tree/${orthogroup_in}/

#MODULES_LOAD SEQKIT

#seqkit grep -f \
#<(sed "s/[();,:]/\n/g" $SELDET_DIR/paml/${orthogroup_in}.ph | grep "seq" ) \
#$SELDET_DIR/paml/${orthogroup_in}.paml \
#> $SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.paml


sed -i "s/_//g" $SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.ph
sed -i "s/_//g" $SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.paml
sed -i "s/_//g" $SELDET_DIR/paml/sp_tree/${orthogroup_in}/seq_id_list_${orthogroup_in}.txt


awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]= $1 ;next} $2 in a {print $0}' \
<(sed "s/[();:,]/\n/g" $SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.ph | \
grep "seq" | sed "s/^/>/") \
$SELDET_DIR/paml/sp_tree/${orthogroup_in}/seq_id_list_${orthogroup_in}.txt \
> $SELDET_DIR/paml/sp_tree/${orthogroup_in}/seq_id_list_${orthogroup_in}.txt.mod

mv $SELDET_DIR/paml/sp_tree/${orthogroup_in}/seq_id_list_${orthogroup_in}.txt.mod \
$SELDET_DIR/paml/sp_tree/${orthogroup_in}/seq_id_list_${orthogroup_in}.txt

MODULES_LOAD PYTHON3

grep_pattern="${orthogroup_in},"
echo "sf,branch,lnull,lalt,deltal2,pval,qval" > $SELDET_DIR/paml/godon/godonBS.${orthogroup_in}.fdr.csv
grep "^$grep_pattern" $SELDET_DIR/paml/godonBS.all.fdr.csv >> $SELDET_DIR/paml/godon/godonBS.${orthogroup_in}.fdr.csv

python $SCRIPTS/godon_correction.py \
	$SELDET_DIR/paml/godon/godonBS.${orthogroup_in}.fdr.csv \
	$SELDET_DIR/paml/godon/godonBS.${orthogroup_in}.out \
	$SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.ph \
	$SELDET_DIR/paml/sp_tree/${orthogroup_in}/godonBS.${orthogroup_in}.fdr.tree

if [ $? -ne 0 ]; then 
	echo "ERROR getting tree for ${orthogroup_in}" >&2 
	exit 1
fi

mv $SELDET_DIR/paml/sp_tree/${orthogroup_in}/godonBS.${orthogroup_in}.fdr.tree \
$SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.ph

MODULES_LOAD GENERAX

if [ -f "$SELDET_DIR/paml/sp_tree/${orthogroup_in}/mapping.${orthogroup_in}.link" ]
then
  rm $SELDET_DIR/paml/sp_tree/${orthogroup_in}/mapping.${orthogroup_in}.link
fi

if [ -f "$SELDET_DIR/paml/sp_tree/${orthogroup_in}/generax.${orthogroup_in}.fasta" ]
then
  rm $SELDET_DIR/paml/sp_tree/${orthogroup_in}/generax.${orthogroup_in}.fasta
fi




python $SCRIPTS/generax.py -f mapping -it $SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.ph \
-names $SELDET_DIR/paml/sp_tree/${orthogroup_in}/seq_id_list_${orthogroup_in}.txt \
-map $SELDET_DIR/paml/sp_tree/${orthogroup_in}/mapping.${orthogroup_in}.link
python $SCRIPTS/generax.py -f msalabel -imsa $SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.paml \
-omsa $SELDET_DIR/paml/sp_tree/${orthogroup_in}/generax.${orthogroup_in}.fasta \
-map $SELDET_DIR/paml/sp_tree/${orthogroup_in}/mapping.${orthogroup_in}.link

for files in $(ls $SELDET_DIR/paml/sp_tree/${orthogroup_in}/ | xargs -n1 basename)
do
  sed -i "s/GAGA-0026/GAGA.0026/g" $SELDET_DIR/paml/sp_tree/${orthogroup_in}/$files
done

}
####
SP_TREE_RECONCIL_PREP(){
echo $'\n'"Reconciliating tree with species tree at $(date)."

for orthogroup in $(sed "1"d $SELDET_DIR/paml/godonBS.all.fdr.csv | cut -d "," -f1 | sort | uniq) #$(ls $SELDET_DIR/guidance/*.clu | sed "s/\.clu$//" | xargs -n1 basename)
do
  while [[ $(jobs -p | wc -l) -ge $THREADS ]]; do
        sleep 1
  done
  INPUT_GENERAX ${orthogroup} &
done

sleep 20
}
# tree reconciliation
CSV_GENERAX(){
orthogroup_in=$1

echo "${orthogroup_in}"

echo "[FAMILIES]" > $SELDET_DIR/paml/sp_tree/families_${orthogroup_in}.txt
echo "- family_${orthogroup_in}" >> $SELDET_DIR/paml/sp_tree/families_${orthogroup_in}.txt
echo "- family_${orthogroup_in}" >> $SELDET_DIR/paml/sp_tree/families_orthogroup_in.txt
echo "starting_gene_tree = $SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.ph" >> $SELDET_DIR/paml/sp_tree/families_${orthogroup_in}.txt
echo "starting_gene_tree = $SELDET_DIR/paml/sp_tree/${orthogroup_in}/${orthogroup_in}.ph" >> $SELDET_DIR/paml/sp_tree/families_orthogroup_in.txt
echo "alignment = $SELDET_DIR/paml/sp_tree/${orthogroup_in}/generax.${orthogroup_in}.fasta" >> $SELDET_DIR/paml/sp_tree/families_${orthogroup_in}.txt
echo "alignment = $SELDET_DIR/paml/sp_tree/${orthogroup_in}/generax.${orthogroup_in}.fasta" >> $SELDET_DIR/paml/sp_tree/families_orthogroup_in.txt
echo "mapping = $SELDET_DIR/paml/sp_tree/${orthogroup_in}/mapping.${orthogroup_in}.link" >> $SELDET_DIR/paml/sp_tree/families_${orthogroup_in}.txt
echo "mapping = $SELDET_DIR/paml/sp_tree/${orthogroup_in}/mapping.${orthogroup_in}.link" >> $SELDET_DIR/paml/sp_tree/families_orthogroup_in.txt
echo "subst_model = LG+I" >> $SELDET_DIR/paml/sp_tree/families_${orthogroup_in}.txt
echo "subst_model = LG+I" >> $SELDET_DIR/paml/sp_tree/families_orthogroup_in.txt


if [ ! -d "$SELDET_DIR/paml/reconcil/${orthogroup_in}" ]
then
  mkdir -p $SELDET_DIR/paml/reconcil/${orthogroup_in}
fi

cd $SELDET_DIR/paml/reconcil/${orthogroup_in}

MODULES_LOAD GENERAX

mpiexec -np 1 generax -f $SELDET_DIR/paml/sp_tree/families_${orthogroup_in}.txt \
-s $SELDET_DIR/paml/sp_tree/species.treefile -r UndatedDL --unrooted-gene-tree --reconcile \
>&2
#  && cp GeneRax/reconciliations/*.xml $SELDET_DIR/paml/sp_tree/${orthogroup_in}/

if [ $? -ne 0 ]; then 
	echo "ERROR generax for ${orthogroup_in}" >&2 
	exit 1
fi

#mpiexec -np $THREADS generax -f $SELDET_DIR/paml/sp_tree/families_orthogroup_in.txt \
#-s $SELDET_DIR/paml/sp_tree/species.treefile -r UndatedDL --unrooted-gene-tree --reconcile \
#&& cp GeneRax/reconciliations/*.xml $SELDET_DIR/paml/reconcil/
#--prune-species-tree

MODULES_LOAD PYTHON3

echo $'\n'"Summarizing generax at $(date)."

python3 $SCRIPTS/mapping_table.py \
  -s $SELDET_DIR/paml/sp_tree/species.treefile \
  -X $SELDET_DIR/paml/reconcil/${orthogroup_in}/GeneRax/reconciliations/family_${orthogroup_in}_reconciliated.xml \
  -t $SELDET_DIR/paml/reconcil/${orthogroup_in}/GeneRax/reconciliations/family_${orthogroup_in}_reconciliated.nhx \
  -g $SELDET_DIR/paml/godonBS.all.fdr.csv \
  -o $SELDET_DIR/paml/generax_sum/ \
  -c $orthogroup_in
}
####
SP_TREE_RECONCIL(){
#orthogroup="OG0005105"

echo $'\n'"starting generax at $(date)."

if [ ! -f "$SELDET_DIR/paml/sp_tree/species.treefile" ]
then
  sed "s/_//g" $SPECIES_TREE > $SELDET_DIR/paml/sp_tree/species.treefile
fi

#ls $SELDET_DIR/agat_out/*.nucl.fa | \
#xargs -n1 basename | \
#sed "s/\.nucl\.fa//;s/_//g" | sort \
#> $SELDET_DIR/paml/sp_tree/species_in_align.txt

#cat $SELDET_DIR/paml/sp_tree/species.treefile | \
#sed "s/[(),;:]/\n/g" | grep "GC" | \
#sort \
#> $SELDET_DIR/paml/sp_tree/species_in_tree.txt

#awk 'NR==FNR{a[$1];next}! ($1 in a) {print $1}' \
#$SELDET_DIR/paml/sp_tree/species_in_tree.txt \
#$SELDET_DIR/paml/sp_tree/species_in_align.txt \
#> $SELDET_DIR/paml/sp_tree/species_not_in_tree.txt

#awk 'NR==FNR{a[$1];next}! ($1 in a) {print $1}' \
#$SELDET_DIR/paml/sp_tree/species_in_align.txt \
#$SELDET_DIR/paml/sp_tree/species_in_tree.txt \
#> $SELDET_DIR/paml/sp_tree/species_not_in_align.txt


if [ ! -d "$SELDET_DIR/paml/generax_sum/" ]
then
  mkdir -p $SELDET_DIR/paml/generax_sum/
fi

echo "[FAMILIES]" > $SELDET_DIR/paml/sp_tree/families_orthogroup.txt

# Create family file

ls $SELDET_DIR/paml/sp_tree/ | grep -v "\." | xargs -n1 basename | \
awk 'BEGIN{FS=OFS="\t";i=1} {if(NR>1 && (NR-1)%10==0) i++} {$2=i}1' \
> $SELDET_DIR/jobs

for jobs in $(cut -f2 $SELDET_DIR/jobs | sort | uniq)
do
echo "${SELDET_DIR},${jobs},${SCRIPTS}"
done \
> $SELDET_DIR/jobs.mod

$HOME/scripts/parallel_launcher.sh -l $SCHEDULER -s $SCRIPTS/_generax_para.sh \
-g $SELDET_DIR/jobs.mod -n GENERAX -t $THREADS -m $MEM -p $PARTITION

CHECK_JOBS(){
if [ "$SCHEDULER" == "SLURM" ]
then
  export NB_JOBS=$(squeue -u $USER -n GENERAX | wc -l)
elif [ "$SCHEDULER" == "SGE" ]
then
  export NB_JOBS=$(qstat -u $USER -j GENERAX | wc -l)
fi
}

CHECK_JOBS

while [ "$NB_JOBS" -gt 1 ]
do
  CHECK_JOBS
  sleep 1
done

#for orthogroup in $(ls $SELDET_DIR/paml/sp_tree/ | grep -v "\." | xargs -n1 basename)
#do
#  if [ ! -f "$SELDET_DIR/paml/generax_sum/${orthogroup}.mapping_table.branch_length.csv" ]
#  then
#    continue
#  fi
#  while [[ $(jobs -p | wc -l) -ge $THREADS ]]; do
#    sleep 1
#  done
#  CSV_GENERAX ${orthogroup} &
#done

sleep 60

for files in $(ls $SELDET_DIR/paml/generax_sum/*.mapping_table.branch_length.csv | xargs -n1 basename)
do
  if [ "$files" == "$(ls $SELDET_DIR/paml/generax_sum/*.mapping_table.branch_length.csv | xargs -n1 basename | head -1)" ]
  then
    cat $SELDET_DIR/paml/generax_sum/$files
  else
    cat $SELDET_DIR/paml/generax_sum/$files | \
    sed "1"d
  fi
done \
> $SELDET_DIR/paml/mapping_table.branch_length.csv

MODULES_LOAD R

Rscript --no-save $SCRIPTS/godon_species_tree.r \
$SELDET_DIR/paml/sp_tree/species.treefile \
$SELDET_DIR/paml/mapping_table.branch_length.csv

echo $'\n'"generax finished at $(date)."
}
# hypergeometric test
HG_TEST(){
MODULES_LOAD PYTHON3

echo $'\n'"Hypergeometry test at $(date)."

stat_file=$SELDET_DIR/paml/mapping_table.branch_length.csv

grep -v "NA$" $SELDET_DIR/paml/mapping_table.branch_length.csv \
> $SELDET_DIR/paml/mapping_table.branch_length.csv.mod

mv $SELDET_DIR/paml/mapping_table.branch_length.csv.mod \
$SELDET_DIR/paml/mapping_table.branch_length.csv

for gene_fam in $(cut -d "," -f1 $stat_file | sed "1"d | sort | uniq)
do
python $SCRIPTS/hypergeometric_test.py \
-file $stat_file \
-clade $gene_fam \
-branch $(cut -d "," -f 5 $stat_file | sed "1"d | sort | uniq | tr '\n' ',' | sed "s/,$//" ) | \
sed "1,2"d
done \
> $SELDET_DIR/hypergeom_res.csv

python $SCRIPTS/hypergeometric_test.py \
-file $stat_file \
-clade "all" \
-branch $(cut -d "," -f 5 $stat_file | sed "1"d | sort | uniq | tr '\n' ',' | sed "s/,$//" ) | \
sed "1,2"d \
> $SELDET_DIR/hypergeom_res_all.csv

sed "s/,/\t/g" $SELDET_DIR/hypergeom_res.csv \
> $SELDET_DIR/hypergeom_res.tsv

sed "s/,/\t/g" $SELDET_DIR/hypergeom_res_all.csv \
> $SELDET_DIR/hypergeom_res_all.tsv

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$5]=$12 FS $13 FS $14 ; next} $2 in a {$8 = a[$2]}1' \
$SELDET_DIR/paml/mapping_table.with_nodes.tsv \
$SELDET_DIR/hypergeom_res.tsv \
> $SELDET_DIR/hypergeom_res_withnodes.tsv

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$5]=$12 FS $13 FS $14 ; next} $2 in a {$8 = a[$2]}1' \
$SELDET_DIR/paml/mapping_table.with_nodes.tsv \
$SELDET_DIR/hypergeom_res_all.tsv \
> $SELDET_DIR/hypergeom_res_all_withnodes.tsv

echo $'\n'"Hypergeometry test finished at $(date)."
}
#### COMMANDS
GODON_STAT
SP_TREE_RECONCIL_PREP
SP_TREE_RECONCIL
HG_TEST