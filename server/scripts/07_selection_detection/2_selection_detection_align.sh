#!/bin/bash

### Setting variables and directories ----------------------------------------------------------

orthogroup=$1
path_orthogroup=$2
multi_copy_cnt=$3

#orthogroup=OG0000033
#path_orthogroup=/lustre1/home/privman/alexandrac/DATA/05_Protein_clustering/orthofinder/out/multi_copy/complete/OG0000033.fa
#multi_copy_cnt=/lustre1/home/privman/alexandrac/DATA/08_selection_detection//paml/OG0000033.codeml
#orthogroup=OG0003780
#path_orthogroup=/lustre1/home/privman/alexandrac/DATA/05_Protein_clustering/orthofinder/out/multi_copy/OG0003780.fa
#multi_copy_cnt=/lustre1/home/privman/alexandrac/DATA/08_selection_detection/paml/OG0003780.codeml


THREADS=$4
JOB_NAME=$5

STEP=07_selection_detection
prefix="_NEW"


NEW_ANNOT=yes
PROGRAM=orthofinder

RE_DIR=1_HiTE
ANNOT_DIR="RNAprot_insecta" #"with_RNA_hymenoptera" #"with_RNA_insecta" #"protein_hymenoptera" # "protein_insecta_unbiased"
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
ORTHOGROUPS=$ORTHO_DIR/orthofinder_old/out/Orthogroups.GeneCount.tsv # $ORTHO_DIR/orthofinder/out/cds/
elif [ "$PROGRAM" = "orthomcl" ]
then
ORTHOGROUPS=
fi

for DIRS in $SELDET_DIR/mafft $SELDET_DIR/prank $SELDET_DIR/guidance $SELDET_DIR/agat_out/cds $SELDET_DIR/agat_out/prot $SELDET_DIR/paml $SELDET_DIR/iqtree
do
if  [ ! -d "$DIRS" ]
then
	mkdir -p $DIRS
fi
done

#### Options -------------------------------------------------------------------------------------

CNT_FILE=$HOME/config_files/codeml.cnt

ALIGN_SOFT=guidance
MAFFT_PREP_GUIDANCE_PARAM=$(echo "--genafpair --maxiterate 100 --thread $THREADS  --leavegappyregion --retree 2")
IQTREE_PREP_GUIDANCE_PARAM=$(echo "-T $THREADS --seqtype AA -m LG+I")
GUIDANCE_PARAM=$(echo "--seqType codon --program GUIDANCE2 --msaProgram PRANK --proc_num $THREADS --bootstraps $THREADS")
MAFFT_PARAM=$(echo "--genafpair --maxiterate 1000 --thread $THREADS --clustalout --leavegappyregion --retree 2")
PRANK_PARAM=$(echo "-f=fasta -protein -iterate=15 +F")
PAL2NAL_PARAM=$(echo "-codontable 1 -output paml  -nogap")
IQTREE_PARAM=$(echo "-T $THREADS --seqtype AA -m LG+I+G")

#### Modules and envs ----------------------------------------------------------------------------
MODULES_LOAD(){
to_load=$1

. $BIN/MODULES_LOAD.sh $to_load
}
#### Starting ------------------------------------------------------------------------------------
cleaning() {
	# Delete all useless files after Guidance2 succeeds
	# Can be runned even if all jobs aren't finished
	    #if [ -f "$SELDET_DIR/guidance/${orthogroup}/ENDS_OK" ]; then
		if [ -f "$SELDET_DIR/guidance/${orthogroup}.clu" ] && [ -s "$SELDET_DIR/guidance/${orthogroup}.clu" ]
		then
			#cd $SELDET_DIR/guidance/${orthogroup}/
			#rm -f COS.std *JalView* Seqs* *.tar.gz *html Sampled* *Without* *semphy.tree SampledOPVals.log
			#rm -f ENDS_OK G_CORRECT G_TRIM log 
			rm -r $SELDET_DIR/guidance/${orthogroup}*/
		fi
}
# cds orthogroups
CDS_ORTHO(){
MODULES_LOAD SEQKIT

grep -f $SELDET_DIR/agat_out/species_in_tree.txt <(grep ">" $path_orthogroup) | \
awk 'BEGIN{FS=OFS="\t"} {$2= ">seq_" ++c}1' | \
sed "s/|/_/g" \
> $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2;next} $1 in a {$3=a[$1]}1' \
<(cat $path_orthogroup | sed "s/|/_/g;/>/s/$/#/" | tr '\n' '|' | sed "s+|>+\n>+g;s+|++g;s+\#+\t+g" | \
awk -F '\t' 'BEGIN { OFS=FS } { $2 = gsub(".","",$2) }; 1') \
$SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt \
> $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt.mod

mv $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt.mod \
$SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt



#cp $path_orthogroup \
#$SELDET_DIR/agat_out/cds/$(basename $path_orthogroup)

#awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2;next} $1 in a{$0=a[$1]}1' \
#$SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt \
#$SELDET_DIR/agat_out/cds/$(basename $path_orthogroup) \
#> $SELDET_DIR/agat_out/cds/$(basename $path_orthogroup).mod

#mv $SELDET_DIR/agat_out/cds/$(basename $path_orthogroup).mod \
#$$SELDET_DIR/agat_out/cds/$(basename $path_orthogroup)

#sed -i "s/\*$//" $SELDET_DIR/agat_out/cds/$(basename $path_orthogroup)

for head in $(grep -f $SELDET_DIR/agat_out/species_in_tree.txt <(grep ">" $path_orthogroup) | sed "s/ .*//;s/>//")
do
  sp=$(echo $head | cut -d "@" -f1)
#  seq=$(echo $head | cut -d "@" -f2)
  seqkit grep -p $head $SELDET_DIR/agat_out/${sp}.nucl.fa #| \
#  sed "s/${seq}/${sp}@${seq}/"
done | sed "/>/s/|/_/g" \
> $SELDET_DIR/agat_out/cds/${orthogroup}.fa

for head in $(grep -f $SELDET_DIR/agat_out/species_in_tree.txt <(grep ">" $path_orthogroup) | sed "s/ .*//;s/>//")
do
  sp=$(echo $head | cut -d "@" -f1)
  seqkit grep -p $head $SELDET_DIR/agat_out/${sp}.prot.faa #| \
done | sed "/>/s/|/_/g" \
> $SELDET_DIR/agat_out/prot/${orthogroup}.fa

sed "/>/s/$/\t/" $SELDET_DIR/agat_out/prot/${orthogroup}.fa | \
tr "\n" ";" | sed "s/>/\n>/g;s/;//g" | grep . | sed "s/\*$//" | \
awk -F'\t' '$2 ~ "*" {print $1}' | sed "s/>//;s/ .*//" \
> $SELDET_DIR/agat_out/cds/${orthogroup}.seq_to_remove.txt

if [ -s "$SELDET_DIR/agat_out/cds/${orthogroup}.seq_to_remove.txt" ]
then
  seqkit grep -v -f $SELDET_DIR/agat_out/cds/${orthogroup}.seq_to_remove.txt \
  $SELDET_DIR/agat_out/prot/${orthogroup}.fa \
  > $SELDET_DIR/agat_out/prot/${orthogroup}.fa.mod

  seqkit grep -v -f $SELDET_DIR/agat_out/cds/${orthogroup}.seq_to_remove.txt \
  $SELDET_DIR/agat_out/cds/${orthogroup}.fa \
  > $SELDET_DIR/agat_out/cds/${orthogroup}.fa.mod

  awk -F'\t' 'NR==FNR{a[$1]=$1; next} {if($1 in a){}else {print $0}}' \
  <(sed "s/^/>/" $SELDET_DIR/agat_out/cds/${orthogroup}.seq_to_remove.txt) \
  $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt \
  > $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt.mod

  mv $SELDET_DIR/agat_out/prot/${orthogroup}.fa.mod \
  $SELDET_DIR/agat_out/prot/${orthogroup}.fa

  mv $SELDET_DIR/agat_out/cds/${orthogroup}.fa.mod \
  $SELDET_DIR/agat_out/cds/${orthogroup}.fa

  mv $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt.mod \
  $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt
fi

rm $SELDET_DIR/agat_out/cds/${orthogroup}.seq_to_remove.txt

awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2;next} $1 in a {$4=a[$1]}1' \
<(cat $SELDET_DIR/agat_out/prot/${orthogroup}.fa | \
sed "s/ .*//;s/|/_/g;/>/s/$/#/" | tr '\n' '|' | sed "s+|>+\n>+g;s+|++g;s+\#+\t+g" | \
awk -F '\t' 'BEGIN { OFS=FS } { $2 = gsub(".","",$2) }; 1') \
<(cat $SELDET_DIR/agat_out/cds/${orthogroup}.fa | \
sed "s/ .*//;s/|/_/g;/>/s/$/#/" | tr '\n' '|' | sed "s+|>+\n>+g;s+|++g;s+\#+\t+g" | \
awk -F '\t' 'BEGIN { OFS=FS } { $2 = gsub(".","",$2); $3= $2/3 }; 1') \
> $SELDET_DIR/agat_out/cds/${orthogroup}.report

#grep -f <(awk 'BEGIN{FS=OFS="\t"} {if($3 !~ "\\."){print $0}}' $SELDET_DIR/agat_out/cds/${orthogroup}.report | cut -f1) \
grep -f <(awk 'BEGIN{FS=OFS="\t"} {if($3 == $4){print $0}}' $SELDET_DIR/agat_out/cds/${orthogroup}.report | cut -f1) \
$SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt \
> $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt.mod

mv $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt.mod \
$SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt


if [ "$(cat $SELDET_DIR/agat_out/cds/${orthogroup}.report | wc -l)" -ne "$(cat $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt | wc -l)" ]
then
  seqkit grep -f <(cut -f1 $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt | sed "s/>//") \
  $SELDET_DIR/agat_out/prot/${orthogroup}.fa \
  > $SELDET_DIR/agat_out/prot/${orthogroup}.fa.mod

  seqkit grep -f <(cut -f1 $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt | sed "s/>//") \
  $SELDET_DIR/agat_out/cds/${orthogroup}.fa \
  > $SELDET_DIR/agat_out/cds/${orthogroup}.fa.mod

  mv $SELDET_DIR/agat_out/prot/${orthogroup}.fa.mod \
  $SELDET_DIR/agat_out/prot/${orthogroup}.fa

  mv $SELDET_DIR/agat_out/cds/${orthogroup}.fa.mod \
  $SELDET_DIR/agat_out/cds/${orthogroup}.fa
fi

#MODULES_LOAD GUIDANCE

#python $SCRIPTS/aa_to_cds.py \
#-a $path_orthogroup \
#-n $SELDET_DIR/agat_out/cds/${orthogroup}.fa \
#-f $SELDET_DIR/agat_out/cds/${orthogroup}.mod \
#-o $SELDET_DIR/agat_out/cds/${orthogroup}.completeseq \
#-d $SELDET_DIR/agat_out/cds/${orthogroup}.diag \
#-q
#sed "s/_codons.*//" $SELDET_DIR/agat_out/cds/${orthogroup}.mod \
#> $SELDET_DIR/agat_out/cds/${orthogroup}.fa
#rm $SELDET_DIR/agat_out/cds/${orthogroup}.completeseq
#rm $SELDET_DIR/agat_out/cds/${orthogroup}.diag

#awk '
#BEGIN { RS=">"; ORS="" } 
#NR > 1 {
#    # Split record into lines
#    n = split($0, lines, "\n")
#    header = lines[1]
#    seq = ""
#    # Concatenate all sequence lines
#    for (i = 2; i <= n; i++) seq = seq lines[i]
#    # Calculate length and trim if needed
#    len = length(seq)
#    r = len % 3
#    if (r > 0) seq = substr(seq, 1, len - r)
#    # Output header and sequence (wrapped at 60 chars)
#    print ">" header "\n"
#    for (i = 1; i <= length(seq); i += 60)
#        print substr(seq, i, 60) "\n"
#}' $SELDET_DIR/agat_out/cds/${orthogroup}.fa > $SELDET_DIR/agat_out/cds/${orthogroup}.mod
#mv $SELDET_DIR/agat_out/cds/${orthogroup}.mod $SELDET_DIR/agat_out/cds/${orthogroup}.fa

for((i=1;i<=$(wc -l $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt | cut -d " " -f 1);i++))
do
  id_in=$(sed -n "$i"p $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt | cut -f 1)
  id_out=$(sed -n "$i"p $SELDET_DIR/agat_out/cds/seq_id_list_${orthogroup}.txt | cut -f 2)
  sed -i "s/$id_in/$id_out/" \
  $SELDET_DIR/agat_out/cds/${orthogroup}.fa
  sed -i "s/$id_in/$id_out/" \
  $SELDET_DIR/agat_out/prot/${orthogroup}.fa
done
}
# mafft for guidance
MAFFT_PREP(){
MODULES_LOAD MAFFT

if [ ! -d "$SELDET_DIR/guidance/mafft" ]
then
  mkdir -p $SELDET_DIR/guidance/mafft
fi

if [ -f "$SELDET_DIR/agat_out/prot/${orthogroup}.fa" ] && [ -s "$SELDET_DIR/agat_out/prot/${orthogroup}.fa" ]
then
  mafft \
  $MAFFT_PREP_GUIDANCE_PARAM \
  $SELDET_DIR/agat_out/prot/${orthogroup}.fa \
  > $SELDET_DIR/guidance/mafft/${orthogroup}.fa
else
  echo "input for mafft (guidance) does not exist."
  exit
fi

}
# iqtree for guidance
IQTREE_PREP(){
MODULES_LOAD IQTREE

if [ ! -d "$SELDET_DIR/guidance/iqtree" ]
then
  mkdir -p $SELDET_DIR/guidance/iqtree
fi

if [ -f "$SELDET_DIR/guidance/mafft/${orthogroup}.fa" ] && [ -s "$SELDET_DIR/guidance/mafft/${orthogroup}.fa" ]
then
  iqtree2 -redo -s $SELDET_DIR/guidance/mafft/${orthogroup}.fa \
  --prefix $SELDET_DIR/guidance/iqtree/${orthogroup} \
  $IQTREE_PREP_GUIDANCE_PARAM
else
  echo "input for iqtree (guidance) does not exist."
  exit
fi


}
# GUIDANCE
GUIDANCE_ALIGN(){
MODULES_LOAD GUIDANCE


echo $'\n'"Running guidance at $(date)."

if [ ! -d "$SELDET_DIR/guidance/${orthogroup}" ]
then
  mkdir -p $SELDET_DIR/guidance/${orthogroup}
fi

if [ ! -f "$SELDET_DIR/guidance/${orthogroup}.clu" ] || [ ! -f "$SELDET_DIR/guidance/${orthogroup}.paml" ]
then
  perl $GUIDANCE \
  --seqfile $SELDET_DIR/agat_out/cds/${orthogroup}.fa \
  --outDir $SELDET_DIR/guidance/${orthogroup} \
  $GUIDANCE_PARAM
  #--MSA_Param "\-t=$SELDET_DIR/guidance/iqtree/${orthogroup}.treefile"

  if [ ! -f "$SELDET_DIR/guidance/${orthogroup}/ENDS_OK" ]
  then
    echo -e 'FAILED' >> $SELDET_DIR/guidance/${orthogroup}/guidance_fail.log
	exit
  else
    echo "Starting masking"
    for ((i=8; i>=0; i--))
	do
      if [[ "$i" -eq 0 ]]
	  then
        echo "The alignment of ${orthogroup} has a bad score, no threshold masks less than 20%" > $SELDET_DIR/guidance/${orthogroup}/BAD_ALN
        break
      fi
      mask="0.$i"
      perl $(dirname $GUIDANCE)/maskLowScoreResidues.pl \
      $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.aln.With_Names \
      $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.Guidance2_res_pair_res.scr \
      $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.${orthogroup}.cds.NNN$mask.aln \
	  $mask \
      nuc
	  python $SCRIPTS/guidance_correction.py \
	  -f translate -nucl $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.${orthogroup}.cds.NNN$mask.aln \
	  -aa $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.${orthogroup}.aa.NNN$mask.aln
	  masked=''
	  masked=$(python $SCRIPTS/guidance_correction.py -f masking -sf ${orthogroup} -aa $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.${orthogroup}.aa.NNN$mask.aln)
	  if [[ "$masked" -lt 20 ]]
	  then
	    echo "Final masking at $mask for subfamily ${orthogroup}"
	    break
      fi
      rm -f $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.*.NNN*.aln
	done
	if [ ! -f "$SELDET_DIR/guidance/${orthogroup}/BAD_ALN" ]
	then
	  # Checking for identical or fully masked sequences after translated to amino acids
	  check_seq=''
	  check_seq=$(python $SCRIPTS/guidance_correction.py -f seq_check -in $SELDET_DIR/guidance/${orthogroup} -sf ${orthogroup} -aa $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.${orthogroup}.aa.NNN$mask.aln)
	  echo "$check_seq" >> $SELDET_DIR/guidance/${orthogroup}/G_checkup.${orthogroup}.txt
	  touch $SELDET_DIR/guidance/${orthogroup}/G_CORREC
	fi
	if [ -f "$SELDET_DIR/guidance/${orthogroup}/G_CORREC" ]
	then
	  echo "starting trimming"
      cd $SELDET_DIR/guidance/${orthogroup}
      sleep 1s
      python $SCRIPTS/guidance_correction.py -f trim -in $SELDET_DIR/guidance/${orthogroup}/ \
	  -aa $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.${orthogroup}.aa.NNN$mask.aln \
	  -nucl $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.${orthogroup}.cds.NNN$mask.aln \
	  -log $SELDET_DIR/guidance/${orthogroup}/G_checkup.${orthogroup}.txt \
      && touch $SELDET_DIR/guidance/${orthogroup}/G_TRIM
	  if [ -f "$SELDET_DIR/guidance/${orthogroup}/G_TRIM" ]
      then
        mv $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.${orthogroup}.cds.NNN$mask.trim.aln \
        $SELDET_DIR/guidance/${orthogroup}.paml
		cp $SELDET_DIR/guidance/${orthogroup}.paml \
		$SELDET_DIR/paml/${orthogroup}.paml
        mv $SELDET_DIR/guidance/${orthogroup}/MSA.PRANK.${orthogroup}.aa.NNN$mask.trim.aln \
        $SELDET_DIR/guidance/${orthogroup}.clu
      fi
    fi
  fi
fi


cleaning
echo "Guidance finished at $(date)"

}
# MAFFT
MAFFT_ALIGN(){
MODULES_LOAD MAFFT
NAME="MAFFT"

echo $'\n'"Running mafft after clustering at $(date)."

#grep ">" $path_orthogroup | \
#awk 'BEGIN{FS=OFS="\t"} {$2= ">seq_" ++c}1' \
#> $SELDET_DIR/mafft/seq_id_list_${orthogroup}.txt

cp $SELDET_DIR/agat_out/prot/${orthogroup}.fa \
$SELDET_DIR/mafft/${orthogroup}.fa

#awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2;next} $1 in a{$0=a[$1]}1' \
#$SELDET_DIR/mafft/seq_id_list_${orthogroup}.txt \
#$SELDET_DIR/mafft/$(basename $path_orthogroup) \
#> $SELDET_DIR/mafft/$(basename $path_orthogroup).mod

#mv $SELDET_DIR/mafft/$(basename $path_orthogroup).mod \
#$SELDET_DIR/mafft/$(basename $path_orthogroup)

#for((i=1;i<=$(wc -l $SELDET_DIR/mafft/seq_id_list_${orthogroup}.txt | cut -d " " -f 1);i++))
#do
#  id_in=$(sed -n "$i"p $SELDET_DIR/mafft/seq_id_list_${orthogroup}.txt | cut -f 1)
#  id_out=$(sed -n "$i"p $SELDET_DIR/mafft/seq_id_list_${orthogroup}.txt | cut -f 2)
#  sed -i "s/$id_in/$id_out/" \
#  $SELDET_DIR/mafft/$(basename $path_orthogroup)
#done

mafft \
$MAFFT_PARAM \
$SELDET_DIR/mafft/${orthogroup}.fa \
> $SELDET_DIR/mafft/${orthogroup}.clu

rm $SELDET_DIR/mafft/${orthogroup}.fa

echo $'\n'"Mafft finished at $(date)."

}
# prank
PRANK_ALIGN(){
MODULES_LOAD PRANK

echo $'\n'"Running prank after clustering at $(date)."

#grep ">" $path_orthogroup | \
#awk 'BEGIN{FS=OFS="\t"} {$2= ">seq_" ++c}1' \
#> $SELDET_DIR/prank/seq_id_list_${orthogroup}.txt

cp $SELDET_DIR/agat_out/prot/${orthogroup}.fa \
$SELDET_DIR/prank/${orthogroup}.fa

#awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2;next} $1 in a{$0=a[$1]}1' \
#$SELDET_DIR/prank/seq_id_list_${orthogroup}.txt \
#$SELDET_DIR/prank/$(basename $path_orthogroup) \
#> $SELDET_DIR/prank/$(basename $path_orthogroup).mod

#mv $SELDET_DIR/prank/$(basename $path_orthogroup).mod \
#$SELDET_DIR/prank/$(basename $path_orthogroup)

sed -i "s/\*$//" $SELDET_DIR/prank/${orthogroup}.fa

prank \
$PRANK_PARAM \
-d=$SELDET_DIR/prank/${orthogroup}.fa \
-o=$SELDET_DIR/prank/${orthogroup}.clu

block_size=60

awk -v block_size="$block_size" '
BEGIN {
    print "CLUSTAL W alignment\n"
}
/^>/ {
    seqname = substr($0, 2)
    names[++n] = seqname
    seq[seqname] = ""
    next
}
{
    seq[seqname] = seq[seqname] $0
}

END {
    maxlen = 0
    for (i = 1; i <= n; i++) {
        if (length(names[i]) > maxlen) {
            maxlen = length(names[i])
        }
    }
    len = length(seq[names[1]])
    for (start = 1; start <= len; start += block_size) {
        for (i = 1; i <= n; i++) {
            name = names[i]
            s = substr(seq[name], start, block_size)
            printf "%-*s  %s\n", maxlen, name, s
        }
        print ""
    }
}
' $SELDET_DIR/prank/${orthogroup}.clu.best.fas \
> $SELDET_DIR/prank/${orthogroup}.clu

rm $SELDET_DIR/prank/${orthogroup}.clu.best.fas

rm $SELDET_DIR/prank/${orthogroup}.fa

echo $'\n'"Prank finished at $(date)."
}
# PAL2NAL
PAL2NAL_ALIGN(){
MODULES_LOAD PAL2NAL
NAME="PAL2NAL"

echo $'\n'"Running Pal2nal at $(date)."

pal2nal.pl \
$SELDET_DIR/$ALIGN_SOFT/${orthogroup}.clu \
$SELDET_DIR/agat_out/cds/${orthogroup}.fa \
$PAL2NAL_PARAM \
> $SELDET_DIR/paml/${orthogroup}.paml

if [ ! -s "$SELDET_DIR/paml/${orthogroup}.paml" ]
then
  rm $SELDET_DIR/paml/${orthogroup}.paml
  #rm $SELDET_DIR/prank/${orthogroup}.clu
  #rm $SELDET_DIR/agat_out/cds/${orthogroup}.fa
else
  ln -s $SELDET_DIR/$ALIGN_SOFT/${orthogroup}.clu \
  $SELDET_DIR/paml/${orthogroup}.clu
fi

echo $'\n'"Pal2nal finished at $(date)."
}
# CONFIG FILES
CONFIG_FILES_PREP(){
NAME="CONFIG_FILE_PREP"

echo $'\n'"Generating index at $(date)."

cp \
$CNT_FILE \
$SELDET_DIR/paml/${orthogroup}.cnt


sed -i \
"s/seqfile =.*/seqfile = ${orthogroup}.paml/ ; s/outfile =.*/outfile = ${orthogroup}.codeml/; s/treefile =.*/treefile = ${orthogroup}.ph/" \
$SELDET_DIR/paml/${orthogroup}.cnt

for n in 0 1 2 7 8
do 
  sed "s/NSsites =.*/NSsites = ${n}/ ; s/outfile =.*/outfile = ${orthogroup}.codeml.${n}/" \
  $SELDET_DIR/paml/${orthogroup}.cnt \
  > $SELDET_DIR/paml/${orthogroup}.cnt.${n}
done

echo $'\n'"Indexing finished at $(date)."

}
# iqtree 
IQTREE_TREE(){
if [ ! -f "$SELDET_DIR/iqtree/${orthogroup}.treefile" ]
then
  MODULES_LOAD IQTREE
  NAME="IQTREE"

  echo $'\n'"Running iqtree at $(date)."

  iqtree2 -redo -s $SELDET_DIR/$ALIGN_SOFT/${orthogroup}.clu \
  --prefix $SELDET_DIR/iqtree/${orthogroup}  \
  $IQTREE_PARAM

  ln -s $SELDET_DIR/iqtree/${orthogroup}.treefile \
  $SELDET_DIR/paml/${orthogroup}.ph
  
  echo $'\n'"iqtree finished at $(date)."
fi

MODULES_LOAD SEQKIT

seqkit grep -f \
<(sed "s/[();,:]/\n/g" $SELDET_DIR/paml/${orthogroup}.ph | grep "seq" ) \
$SELDET_DIR/paml/${orthogroup}.paml \
> $SELDET_DIR/paml/${orthogroup}.paml.mod

mv $SELDET_DIR/paml/${orthogroup}.paml.mod \
$SELDET_DIR/paml/${orthogroup}.paml

}
# godon
GODON_SEL_DET(){
if [ "$(cat $SELDET_DIR/paml/godon/godonBS.${orthogroup}.out | wc -l)" -le 3 ]
then
  MODULES_LOAD PAML

  if [ ! -d "$SELDET_DIR/paml/godon" ]
  then
    mkdir -p $SELDET_DIR/paml/godon
  fi


  echo $'\n'"Running godon (PAML) at $(date)."

  cd $SELDET_DIR/paml/godon

  godon test BS --m0-tree --all-branches --no-leaves \
  --out $SELDET_DIR/paml/godon/godonBS.${orthogroup}.out -p $THREADS --seed=-1 \
  $SELDET_DIR/paml/${orthogroup}.paml $SELDET_DIR/paml/${orthogroup}.ph

  echo $'\n'"PAML finished at $(date)."
fi
}
# statistics
GODON_STAT(){
if [ ! -f "$SELDET_DIR/paml/godon/godonBS.${orthogroup}.out" ]
then
  echo "something went wrong, couldn't find godonBS.${orthogroup}.out"
  exit
fi

MODULES_LOAD PYTHON3

echo $'\n'"Computing godon stats at $(date)."

cd $SELDET_DIR/paml/godon/
# Preparing csv file from godon result file
echo "sf,branch,lnull,lalt" > godonBS.${orthogroup}.out.csv
egrep "Testing branch|lnL0=|lnL1=" godonBS.${orthogroup}.out | \
awk '/^Testing branch 1\// { buf = $0 "\n"; line = NR; next } 
     NR > line { buf = buf $0 "\n" } 
     END { printf "%s", buf }' \
>> godonBS.${orthogroup}.out.csv
# Simple python command to handle the reformatting of the output from Godon (maybe move it into <godon_correction.py>)
python << PYTHON_COMMAND
import re
import os
sf = ""
godonfile = ""
for file in os.listdir():
	if file.endswith(".${orthogroup}.out.csv"):
		sf = "${orthogroup}"
		godonfile = file
with open(godonfile, "r") as godon:
	godon_content = godon.read()
godon_content = godon_content.replace("\n","")
godon_content = godon_content.replace("Testing branch ",f"\n{sf},")
godon_content = re.sub("/\d+lnL0=",",", godon_content)
godon_content = godon_content.replace(" lnL1=","")
with open(godonfile, "w") as godon_out:
	godon_out.write(godon_content + "\n")
PYTHON_COMMAND
if [ $? -ne 0 ]; then 
	echo "ERROR: Could not create file $SELDET_DIR/paml/godon/godonBS.${orthogroup}.out.csv" >&2 
	exit 1
fi
}
#### COMMANDS
if [ ! -f "$SELDET_DIR/$ALIGN_SOFT/${orthogroup}.clu" ] || [ ! -f "$SELDET_DIR/$ALIGN_SOFT/${orthogroup}.paml" ]
then
CDS_ORTHO
case $ALIGN_SOFT in
  guidance)
    #MAFFT_PREP
	#IQTREE_PREP
    GUIDANCE_ALIGN
	;;
  mafft)
    MAFFT_ALIGN
	PAL2NAL_ALIGN
	;;
  prank)
    PRANK_ALIGN
	PAL2NAL_ALIGN
    ;;
esac
fi
if [ -f "$SELDET_DIR/$ALIGN_SOFT/${orthogroup}.clu" ] && [ -f "$SELDET_DIR/$ALIGN_SOFT/${orthogroup}.paml" ]
then
  #CONFIG_FILES_PREP
  IQTREE_TREE
  GODON_SEL_DET
  GODON_STAT
fi