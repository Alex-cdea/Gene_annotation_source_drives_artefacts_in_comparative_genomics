#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

INPUT_DIR=$1
PASSED=$2

BIN=$HOME/scripts/bin/

#### Options -------------------------------------------------------------------------------------

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------

#if [ ! -f "${INPUT_DIR}/Orthogroups_perseq.txt" ] || [ ! -s "${INPUT_DIR}/Orthogroups_perseq.txt" ]
#then
#  cat $INPUT_DIR/Orthogroups.tsv | tr '\r' '$' | sed "s/\$$//" \
#  > ${INPUT_DIR}/Orthogroups.tsv.mod
#  for orthogroups in $(cat ${INPUT_DIR}/Orthogroups.tsv.mod | sed "1"d | cut -f1)
#  do
#    for((nb_assemblies=1 ; nb_assemblies<=$(head -1 ${INPUT_DIR}/Orthogroups.tsv.mod | cut -f2- | awk -F'\t' '{print NF; exit}'); nb_assemblies++))
#    do
#      assemblies=$(head -1 ${INPUT_DIR}/Orthogroups.tsv.mod | cut -f$(expr $nb_assemblies + 1))
#      grep $orthogroups ${INPUT_DIR}/Orthogroups.tsv.mod | \
#      cut -f$(expr $nb_assemblies + 1) | \
#      sed "s/,/\n/g;s/ //g" | grep . | \
#      sed "s/^/${orthogroups}\t${assemblies}\t/"
#    done
#  done \
#  > ${INPUT_DIR}/Orthogroups_perseq.txt
#fi

if [ ! -f "${INPUT_DIR}/Orthogroups_perseq.txt" ] || [ ! -s "${INPUT_DIR}/Orthogroups_perseq.txt" ]
then
awk -F'\t' '
NR==1 { for(i=2;i<=NF;i++) hdr[i]=$i; next }
{
  og=$1
  for(i=2;i<=NF;i++) {
    if ($i == "") continue
    n = split($i, genes, /,[ ]*/)
    for(k=1;k<=n;k++) {
      gsub(/^ +| +$/, "", genes[k])
      if (genes[k] != "") print og "\t" hdr[i] "\t" genes[k]
    }
  }
}
' "$INPUT_DIR/Orthogroups.tsv" > "$INPUT_DIR/Orthogroups_perseq.txt"
fi

#cat \
#<(head -1 ${INPUT_DIR}/Orthogroups.GeneCount.tsv) \
#<(awk 'BEGIN{FS=OFS="\t"} {for(i=2;i<=NF-1;i++)if($i!=1)next}1' ${INPUT_DIR}/Orthogroups.GeneCount.tsv) \
#> ${INPUT_DIR}/Orthogroups.GeneCount.singlecopy.tsv

MODULES_LOAD R

cat << EOF | R --no-save
#tab = read.delim("${INPUT_DIR}/Orthogroups.GeneCount.tsv", header = T, sep="\t")
#tab\$test = ifelse(rowSums(tab[,c(2:(ncol(tab)-1))]) <= (ncol(tab)-2) & rowSums(tab[,c(2:(ncol(tab)-1))]) >= (((ncol(tab)-2)/100)*75), "TRUE","FALSE")
#tab=tab[which(tab\$test=="TRUE"),][,1:(ncol(tab)-1)]
#test = tab[,c(2:(ncol(tab)-1))] < 2
#test = test[which(apply(test, 1, all)),]
#tab = tab[rownames(test),]
#write.table(tab,"${INPUT_DIR}/Orthogroups.GeneCount.singlecopy_unfiltered.tsv",col.names=T,
#row.names=F,quote=F,sep="\t")
tab = read.delim("${INPUT_DIR}/Orthogroups.GeneCount.tsv", header = T, sep="\t")
passed = read.delim("${PASSED}", header = F, sep="\t")
tab_passed = tab[,colnames(tab) %in% c(colnames(tab)[1],unlist(passed),colnames(tab)[ncol(tab)])]
#tab_passed = tab
tab_passed\$test = ifelse(rowSums(tab_passed[,c(2:(ncol(tab_passed)-1))]) <= (ncol(tab_passed)-2) & rowSums(tab_passed[,c(2:(ncol(tab_passed)-1))]) >= (((ncol(tab_passed)-2)/100)*75), "TRUE","FALSE")
tab_passed=tab_passed[which(tab_passed\$test=="TRUE"),][,1:(ncol(tab_passed)-1)]
test = tab_passed[,c(2:(ncol(tab_passed)-1))] < 2
test = test[which(apply(test, 1, all)),]
tab_passed = tab_passed[rownames(test),]
tab = tab[tab[,1] %in% tab_passed[,1],]
write.table(tab,"${INPUT_DIR}/Orthogroups.GeneCount.singlecopy.tsv",col.names=T,
row.names=F,quote=F,sep="\t")
EOF

cut -f1 \
${INPUT_DIR}/Orthogroups.GeneCount.singlecopy.tsv | \
sed "1"d \
> ${INPUT_DIR}/Orthogroups.names.singlecopy.tsv

if [ ! -d "${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/complete" ]
then
mkdir -p ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/complete
else
rm -r ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/complete
mkdir -p ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/complete
fi

for orthogroups_sp in $(cut -f1 ${INPUT_DIR}/Orthogroups.names.singlecopy.tsv)
do
cp ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/${orthogroups_sp}.fa \
${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/complete/${orthogroups_sp}.fa
done

MODULES_LOAD SEQKIT

for single_copy_file in $(ls ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/complete/*.fa | xargs -n1 basename )
do
seqkit grep -f \
<(grep -f $PASSED ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/complete/$single_copy_file | sed "s/^>//;s/ .*//") \
${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/complete/$single_copy_file \
> ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/$single_copy_file
done

cp -r ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/single_copy/ \
$INPUT_DIR/../../

if [ ! -d "${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/complete" ]
then
mkdir -p ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/complete
else
rm -r ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/complete
mkdir -p ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/complete
fi

grep -v ${INPUT_DIR}/Orthogroups.names.singlecopy.tsv \
<(awk 'BEGIN{FS=OFS="\t"} NR==1 {next} {for(i=2; i<NF; i++) if($i >= 3) {print $1; next}}' ${INPUT_DIR}/Orthogroups.GeneCount.tsv ) \
> ${INPUT_DIR}/Orthogroups.names.multicopy.tsv

for orthogroups_sp in $(cut -f1 ${INPUT_DIR}/Orthogroups.names.multicopy.tsv) ###
do
cp ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/${orthogroups_sp}.fa \
${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/complete/${orthogroups_sp}.fa
done

#MODULES_LOAD SEQKIT

MIN_NB_G=$(awk 'BEGIN{FS=OFS="\t"}END{print ((NF -2) / 100) * 50}' ${INPUT_DIR}/Orthogroups.GeneCount.tsv | sed "s/\..*//")

for multi_copy_file in $(ls ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/complete/*.fa | xargs -n1 basename )
do
  seqkit grep -f \
  <(grep -f $PASSED ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/complete/$multi_copy_file | sed "s/^>//;s/ .*//") \
  ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/complete/$multi_copy_file \
  > ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/$multi_copy_file
  if [ ! -s "${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/$multi_copy_file" ] || [ "$(grep ">" ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/$multi_copy_file | wc -l)" -lt $MIN_NB_G ]
  then
    rm ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/$multi_copy_file
  fi
done

cp -r ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/multi_copy/ \
$INPUT_DIR/../../




OLD(){
if [ ! -d "${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/renamed/single_copy/" ]
then
mkdir -p ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/renamed/single_copy/
fi

for orthogroups in $(cut -f1 ${INPUT_DIR}/Orthogroups_perseq.txt | sort | uniq)
do
files=${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/${orthogroups}.fa
for seq in $(grep ">" $files | sed "s/>//;s/ .*//")
do
sp=$(grep ${orthogroups} ${INPUT_DIR}/Orthogroups_perseq.txt | grep $seq | cut -f2 | sed -n "1"p)
#echo $sp"@"$seq
sed "s/${seq}/${sp}@${seq}/" $files \
> $(dirname $files)/renamed/${orthogroups}.fa
done
done

for orthogroups_sp in $(cut -f1 ${INPUT_DIR}/Orthogroups.names.singlecopy.tsv)
do
cp ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/renamed/${orthogroups_sp}.fa \
${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/renamed/single_copy/${orthogroups_sp}.fa
done

cp -r ${INPUT_DIR/Orthogroups/Orthogroup_Sequences}/renamed/single_copy/ \
$INPUT_DIR/../../
}