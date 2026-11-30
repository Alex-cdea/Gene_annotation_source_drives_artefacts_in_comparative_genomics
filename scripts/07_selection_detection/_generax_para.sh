#!/bin/bash

### Setting variables and directories ----------------------------------------------------------

jobs=$2
DIR=$1
SCRIPT_DIR=$3
THREADS=$4
JOB_NAME=$5

BIN=$HOME/scripts/bin/

echo "$jobs"$'\n'

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
# tree reconciliation
CSV_GENERAX(){
orthogroup_in=$1
SELDET_DIR=$2
SCRIPTS=$3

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

if [ ! -f "$SELDET_DIR/paml/reconcil/${orthogroup_in}/GeneRax/reconciliations/family_${orthogroup_in}_reconciliated.xml" ]
then 
	echo "ERROR generax for ${orthogroup_in}" >&2 
	continue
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
### running
awk -v jobs="$jobs" '{if($2 == jobs){print $1}}' $DIR/jobs >&2

for orthogroup in $(awk -v jobs="$jobs" '{if($2 == jobs){print $1}}' $DIR/jobs)
do
  if [ -f "$DIR/paml/generax_sum/${orthogroup}.mapping_table.branch_length.csv" ]
  then
    continue
  fi
  while [[ $(jobs -p | wc -l) -ge $THREADS ]]; do
    sleep 1
  done
  CSV_GENERAX $orthogroup $DIR $SCRIPT_DIR &
done