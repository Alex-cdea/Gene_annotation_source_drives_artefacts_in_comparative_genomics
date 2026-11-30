#!/bin/bash

### Setting variables and directories ----------------------------------------------------------

THREADS=$1
JOB_NAME=$2

STEP=06_expansions
prefix="_NEW"

NEW_ANNOT=yes
PROGRAM=orthofinder

ANNOT_DIR="RNAprot_insecta" #"with_RNA_insecta" #"with_RNA_hymenoptera" #"protein_insecta_unbiased" #"protein_hymenoptera" # "protein_insecta_unbiased"
WORKDIR=$HOME/DATA
BIN=$HOME/scripts/bin/
EXPANSION_DIR=$WORKDIR/$STEP$prefix
TEMP=$WORKDIR/tmp/$STEP
SCRIPTS=$HOME/scripts/07_Expansion_analyses
TAXONOMY=$WORKDIR/FAM_taxonomy_full.tsv

CLUST_DIR=$WORKDIR/05_Protein_clustering$prefix
PHYLO_DIR=$WORKDIR/01_QC$prefix/busco_tree/ ## ultrametric tree is concat of ILN model for 300 dataset

if [ "$NEW_ANNOT" == "yes" ]
then
EXPANSION_DIR=$WORKDIR/$STEP$prefix/$ANNOT_DIR
CLUST_DIR=$WORKDIR/05_Protein_clustering$prefix/$ANNOT_DIR
#PHYLO_DIR=$WORKDIR/06_Phylogeny$prefix/$ANNOT_DIR
fi

for DIRS in $EXPANSION_DIR/cafe
do
if  [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done

if [ "$PROGRAM" == "orthofinder" ]
then
CONT_TAB=$CLUST_DIR/$PROGRAM/out/Orthogroups.GeneCount.tsv.for_CAFE
elif [ "$PROGRAM" == "orthomcl" ]
then
CONT_TAB=
fi

#### Options -------------------------------------------------------------------------------------

SIZE_DATA=$(awk 'END{print NF -2}' $CONT_TAB)

MAX_SIZE=$(expr $SIZE_DATA \* 3 )
MIN_CLADE_SIZE=70
MAX_DIFF_SIZE=50
#MAX_BRANCH_LENGTH=1
ROOT_AGE="236.8" #in MY
K_VAL=$(seq 2 1 6)
CAFE_PARAM=$(echo "-c $THREADS -I 500000")

n=1
#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
CONT_TAB_GEN(){
MODULES_LOAD R

Rscript --vanilla $SCRIPTS/_for_cafe.r \
$CONT_TAB

mv $(dirname $CONT_TAB)/contingency_table_cafe.txt $EXPANSION_DIR/cafe/


}
# running cafe --------------------------------------------------------------------------------
#sub commands
CAFE_MAIN(){
CONT_IN=$1
ERROR_ON=$2
LAMBDA_ON=$3
K_VAL_ON=$4
LAMBDA_CLADE_ON=$5
LAW_ROOT=$6
TABLE_TYPE=$7

if [ "$TABLE_TYPE" == "large" ]
then
  out_string=$(echo "-o large_results")
elif [ "$TABLE_TYPE" == "small" ]
then
  out_string=$(echo "-o small_results")
else
  out_string=$(echo "")
fi

if [ "$ERROR_ON" == "error_on" ]
then
  err_arg=$(echo "")
else
  err_arg=$(echo "error_model.txt")
fi

if [ "$LAMBDA_ON" == "lambda_on" ]
then
  lambda_string=$(echo "-l ${lambda}")
  lber="with_L"
elif [ "$LAMBDA_ON" == "lambda_on_m" ]
then
  lambda_string=$(echo "-m ${lambda}")
  lber="with_L"
else
  lambda_string=$(echo "")
  lber="no_L"
fi

if [ "$K_VAL_ON" == "k_val_on" ]
then
  k_string=$(echo "-k ${k_values}")
  ker="_${k_values}"
else
  k_string=$(echo "")
  ker=""
fi

if [ "$LAMBDA_CLADE_ON" == "lambda_clade_on" ]
then
  lambda_clade_string=$(echo "-y $EXPANSION_DIR/cafe/ultrametric_separate_lambda.treefile")
else
  lambda_clade_string=$(echo "")
fi

if [ "$LAW_ROOT" == "poisson" ]
then
  poisson_string=$(echo "-p")
else
  poisson_string=$(echo "")
fi

STAMP=$(date "+%H-%M_%d-%m-%Y" | sed "s/$/_$n/")
MODULES_LOAD CAFE

#if [ "$K_VAL_ON" == "k_val_off" ]
#then
echo "cafe5 -i $CONT_IN \
        -t $EXPANSION_DIR/cafe/ultrametric_tree.treefile \
		$lambda_clade_string $lambda_string $k_string -e$err_arg $out_string \
        $CAFE_PARAM \
		2> $EXPANSION_DIR/cafe/cafe_${type}${POISSON}_${k_values}.${STAMP}.err \
		1> $EXPANSION_DIR/cafe/cafe_${type}${POISSON}_${k_values}.${STAMP}.out"
cafe5 -i $CONT_IN \
        -t $EXPANSION_DIR/cafe/ultrametric_tree.treefile \
		$lambda_clade_string $lambda_string $k_string -e$err_arg $out_string \
        $CAFE_PARAM $poisson_string \
		2> $EXPANSION_DIR/cafe/cafe_${type}${POISSON}_${k_values}.${STAMP}.err \
		1> $EXPANSION_DIR/cafe/cafe_${type}${POISSON}_${k_values}.${STAMP}.out
#elif [ "$K_VAL_ON" == "k_val_on" ]
#then
#echo "cafe5 -i $CONT_IN \
#        -t $EXPANSION_DIR/cafe/ultrametric_tree.treefile \
#		$lambda_clade_string $lambda_string $k_string -e$err_arg $out_string \
#        $CAFE_PARAM \
#		2> $EXPANSION_DIR/cafe/cafe_${type}_${k_values}.${STAMP}.err \
#		1> $EXPANSION_DIR/cafe/cafe_${type}_${k_values}.${STAMP}.out"
#cafe5 -i $CONT_IN \
#        -t $EXPANSION_DIR/cafe/ultrametric_tree.treefile \
#		$lambda_clade_string $lambda_string $k_string -e$err_arg $out_string \
#        $CAFE_PARAM \
#		2> $EXPANSION_DIR/cafe/cafe_${type}_${k_values}.${STAMP}.err \
#		1> $EXPANSION_DIR/cafe/cafe_${type}_${k_values}.${STAMP}.out
#fi
n=$(expr $n + 1 )
}

OLD_FILTR_CONT_TAB(){
sed -n '/Families with largest size differentials:/,/^$/{/Families with largest size differentials:/!{/^$/!p}}' \
		  $EXPANSION_DIR/cafe/cafe_${type}_${k_values}.${STAMP}.err | \
		  sed "s/: .*//" | sort | uniq \
		  >> $EXPANSION_DIR/cafe/${type}/fam_to_remove_${type}_${k_values}.txt

cat $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt.large \
          <(grep -f $EXPANSION_DIR/cafe/${type}/fam_to_remove_${type}_${k_values}.txt \
		  $EXPANSION_DIR/cafe/contingency_table_cafe.txt) \
		  > $EXPANSION_DIR/cafe/filtered_cafe_input.txt.large
mv $EXPANSION_DIR/cafe/filtered_cafe_input.txt.large \
$EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt.large

grep -v -f $EXPANSION_DIR/cafe/${type}/fam_to_remove_${type}_${k_values}.txt \
		  $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
		  > $EXPANSION_DIR/cafe/contingency_table_cafe_filtered_${type}_${k_values}.txt
mv $EXPANSION_DIR/cafe/contingency_table_cafe_filtered_${type}_${k_values}.txt \
$EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt
}
FILTR_CONT_TAB(){
if [ "$MAX_DIFF_SIZE" -le 20 ] && [ "$MAX_DIFF_SIZE" -gt 5 ]
then
  MAX_DIFF_SIZE=$(expr $MAX_DIFF_SIZE - 5 )
elif [ "$MAX_DIFF_SIZE" -gt 20 ]
then
  MAX_DIFF_SIZE=$(expr $MAX_DIFF_SIZE - 10 )
else
  echo "CAFE fails with reasonable contingency tables: max differential allowed = $MAX_DIFF_SIZE"
  continue
fi

MODULES_LOAD R

Rscript --no-save $SCRIPTS/_clade_and_size_filter.r \
$EXPANSION_DIR/cafe/contingency_table_cafe.txt \
$MAX_SIZE \
$MIN_CLADE_SIZE \
$MAX_DIFF_SIZE

if [ "$(cat $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt | wc -l)" -le 1 ]
then
  echo "ERROR: contingency_table_cafe_filtered.txt is empty with max differential allowed = $MAX_DIFF_SIZE"
  exit
fi

}
LAMBDA_TREE_GEN(){
cat $EXPANSION_DIR/cafe/ultrametric_tree.treefile | \
	    sed "s/[():,]/\n/g" | grep . | grep "[Aa-Zz]" \
	    > $EXPANSION_DIR/cafe/tree_assemblies.txt
paste <(cat $EXPANSION_DIR/cafe/tree_assemblies.txt) \
	    <(sed "s/.*[0-9\.][0-9a-z]_//;s/_.*//" $EXPANSION_DIR/cafe/tree_assemblies.txt) \
	    > $EXPANSION_DIR/cafe/tree_assemblies.txt.mod
awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$2]=$3 FS $4 FS $5 FS $6 FS $7; next} $2 in a {$3= a[$2]}1' \
	    $TAXONOMY \
	    $EXPANSION_DIR/cafe/tree_assemblies.txt.mod \
	    > $EXPANSION_DIR/cafe/tree_assemblies.txt
rm $EXPANSION_DIR/cafe/tree_assemblies.txt.mod

if [ "$type" == "lambda_family" ]
then
	TAX_LEVEL=3
elif [ "$type" == "lambda_superfamily" ]
then
	TAX_LEVEL=4
fi

	    MODULES_LOAD R

Rscript --vanilla $SCRIPTS/_lambda_tree.r \
	    $EXPANSION_DIR/cafe/ultrametric_tree.treefile \
	    $EXPANSION_DIR/cafe/tree_assemblies.txt \
	    $TAX_LEVEL

cat $EXPANSION_DIR/cafe/ultrametric_separate_lambda.treefile | \
	    sed "s/:[0-9]\+[.][0-9]\+//g;s/|/:/g;s/)\([0-9]\)/):\1/g" | \
	    sed "s/):[0-9]\+;$/);/" \
	    > $EXPANSION_DIR/cafe/ultrametric_separate_lambda.treefile.mod
mv $EXPANSION_DIR/cafe/ultrametric_separate_lambda.treefile.mod \
	    $EXPANSION_DIR/cafe/ultrametric_separate_lambda.treefile
}
## splitting table for cafe
#CAFE_SPLIT(){

#echo "splitting large table at $(date)"

#awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$1;next} $2 in a {print $0}' \
#<(awk 'BEGIN{FS=OFS="\t"} NR>1{for(i=3;i<=NF;i++){if($i==0){$i=0}else{$i=1}}}1' $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt.large | \
#awk 'NR>1{{t=0} {for(i=3;i<=NF;) t+=$++i; $(NF+1)=(t/(NF-2)*100)}}1' | \
#awk 'NR>1{if($NF>50){print $2}}') \
#$EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt.large | head 
#}
# MAIN process --------------------------------------------------------------------------------
TABLE_INIT(){

cd $EXPANSION_DIR/cafe/

MODULES_LOAD R

Rscript --no-save $SCRIPTS/_clade_and_size_filter.r \
$EXPANSION_DIR/cafe/contingency_table_cafe.txt \
$MAX_SIZE \
$MIN_CLADE_SIZE \
$MAX_DIFF_SIZE
}
EXPANSION_CAFE(){
cd $EXPANSION_DIR/cafe/

cp $PHYLO_DIR/species_phylogeny/ultrametric_tree.treefile \
$EXPANSION_DIR/cafe/init_ultrametric_tree.treefile

sed -i "s/'//g" $EXPANSION_DIR/cafe/init_ultrametric_tree.treefile

head -1 $EXPANSION_DIR/cafe/contingency_table_cafe.txt | \
awk '{for(i=3; i<=NF; i++){print $i}}' \
> $EXPANSION_DIR/cafe/sp_list.txt

MODULES_LOAD R

Rscript --no-save $SCRIPTS/_changing_branch_length.r \
$EXPANSION_DIR/cafe/init_ultrametric_tree.treefile \
$ROOT_AGE \
$EXPANSION_DIR/cafe/sp_list.txt
# $MAX_BRANCH_LENGTH \

for law_root in base poisson
do
  if [ "$law_root" == "poisson" ]
  then
    POISSON="_poisson"
  else
    POISSON=""
  fi
  for type in lambda_1 # lambda_family lambda_superfamily
  do
    if [ ! -d "$EXPANSION_DIR/cafe/$type$POISSON" ]
    then
      mkdir -p $EXPANSION_DIR/cafe/$type$POISSON
    fi
    if [ "$type" == "lambda_1" ]
    then
      lambda_clade="lambda_clade_off"
  
  	k_val="k_val_off"
  
      TABLE_INIT
  	cd $EXPANSION_DIR/cafe/$type$POISSON
  	
      CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
      error_on lambda_off $k_val $lambda_clade $law_root
  
  	while (( "$(cat $EXPANSION_DIR/cafe/cafe_${type}${POISSON}_${k_values}.${STAMP}.err | wc -l)" > 4 ))
  	do
  	  echo "ERROR: Families with large size differentials, filtering table"
  	  FILTR_CONT_TAB
  
  	  CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
        error_on lambda_off $k_val $lambda_clade $law_root
      done
  
      cp results/Base_error_model.txt error_model.txt
  
  	CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
      error_off lambda_off $k_val $lambda_clade $law_root
  
      lambda=$(grep "^Lambda:" $(ls results/Base_results.txt | grep -v "family\|clade" ) | cut -d " " -f2)
  	echo $lambda
  	
  	FILTR_CONT_TAB
  	
  	CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt.large \
      error_off lambda_on $k_val $lambda_clade $law_root large
      
  	k_val="k_val_on"
  	for k_values in $K_VAL
  	do
        if [ ! -d "$EXPANSION_DIR/cafe/$type$POISSON/K_${k_values}" ]
        then
          mkdir $EXPANSION_DIR/cafe/$type$POISSON/K_${k_values}
        fi
  	  
        #TABLE_INIT
  	  cd $EXPANSION_DIR/cafe/$type$POISSON/K_${k_values}
        cp $EXPANSION_DIR/cafe/$type$POISSON/error_model.txt \
  	  $EXPANSION_DIR/cafe/$type$POISSON/K_${k_values}/
  	  
        CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
        error_off lambda_off $k_val $lambda_clade $law_root
  
  	  while (( "$(cat $EXPANSION_DIR/cafe/cafe_${type}${POISSON}_${k_values}.${STAMP}.err | wc -l)" > 4 ))
  	  do
  	    echo "ERROR: Families with large size differentials, filtering table"
  	    FILTR_CONT_TAB
  
  	    CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
          error_off lambda_off $k_val $lambda_clade $law_root
        done
  
        #cp results/Gamma_error_model.txt error_model.txt
  
  	  #CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
        #error_off lambda_off $k_val $lambda_clade
  	  
  	  lambda=$(grep "^Lambda:" $(ls results/Gamma_results.txt | grep -v "family\|clade" ) | cut -d " " -f2)
  	  echo $lambda
  	  
  	  FILTR_CONT_TAB
  	  
        CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt.large \
        error_off lambda_on $k_val $lambda_clade $law_root large
  
  	done
    else
      lambda_clade="lambda_clade_on"
  
  	k_val="k_val_off"
  
  	LAMBDA_TREE_GEN
  
  	CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
      error_on lambda_off $k_val $lambda_clade $law_root
  
  	while (( "$(cat $EXPANSION_DIR/cafe/cafe_${type}${POISSON}_${k_values}.${STAMP}.err | wc -l)" > 4 ))
  	do
  	  echo "ERROR: Families with large size differentials, filtering table"
  	  FILTR_CONT_TAB
  
  	  CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
        error_on lambda_off $k_val $lambda_clade $law_root
      done
  
        cp results/*error_model.txt error_model.txt
  
        CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
        error_off lambda_off $k_val $lambda_clade $law_root
  
      lambdas=$(grep "^Lambda:" $(ls results/*results.txt | grep -v "family\|clade" ) | cut -d " " -f2)
  	echo $lambdas
  	#CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
      #error_off lambda_on_m $k_val $lambda_clade small
  
      CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt.large \
      error_off lambda_on_m $k_val $lambda_clade $law_root large
  
  	k_val="k_val_on"
      for k_values in $K_VAL
      do
  	  if [ ! -d "$EXPANSION_DIR/cafe/$type${POISSON}/K_${k_values}" ]
        then
          mkdir $EXPANSION_DIR/cafe/$type${POISSON}/K_${k_values}
        fi
  
  	  cd $EXPANSION_DIR/cafe/$type${POISSON}/K_${k_values}
  
  	  cp ../error_model.txt error_model.txt
  	  #CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt \
        #error_off lambda_on_m $k_val $lambda_clade small
  
        CAFE_MAIN $EXPANSION_DIR/cafe/contingency_table_cafe_filtered.txt.large \
        error_off lambda_on_m $k_val $lambda_clade $law_root large
      done
    fi
  done
done
}
# execute
CONT_TAB_GEN
EXPANSION_CAFE
