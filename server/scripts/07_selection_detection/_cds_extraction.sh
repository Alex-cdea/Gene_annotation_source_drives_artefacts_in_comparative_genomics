#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

IN_SPECIES=$1
IN_GENOME=$2
IN_GFF=$3
IN_IN=$4
IN_OUT=$5

IN_BASENAME_GENOME=$(basename ${IN_GENOME/.fna.gz/})


IN_WORKDIR=$HOME/DATA
IN_BIN=$HOME/scripts/bin/
IN_PHYLO_DIR=$IN_WORKDIR/06_Phylogeny
IN_TEMP=$IN_WORKDIR/tmp
IN_SCRIPTS=$HOME/scripts/06_Species_phylogeny

#### Modules and envs ----------------------------------------------------------------------------
#MODULES_LOAD(){
#to_load=$1

#. $BIN/MODULES_LOAD.sh $to_load
#}
#### Starting ------------------------------------------------------------------------------------
# Unzipping
UNZ_GFFFASTA(){
GFF_FASTA=$1

. $IN_BIN/UNZ_GFFFASTA.sh ${IN_GENOME} ${IN_GFF} ${GFF_FASTA}
}
# CDS extract
LONG_ISO_CDS_EXTRACT(){
#MODULES_LOAD AGAT

UNZ_GFFFASTA
if [ ! -f "$IN_OUT/$(basename ${INPUT_GFF/.gff/.nucl.fa})" ] || [ ! -s "$IN_OUT/$(basename ${INPUT_GFF/.gff/.nucl.fa})" ]
then

  echo $'\n'"Extracting longuest isoforms CDS at $(date)."

  UNZ_GFFFASTA FASTA
  grep -v "#" $IN_IN | cut -f 1 \
  > ${INPUT_GFF/.gff/.gff.tmp}

  grep ">" $INPUT_GEN | sed "s/ .*//;s/\t.*//;s/>//" \
  > ${INPUT_GEN/.fna/.fna.tmp}

  N_GFF_FNA=$(awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$1;next} $1 in a {print $1}' ${INPUT_GFF/.gff/.gff.tmp} ${INPUT_GEN/.fna/.fna.tmp} | wc -l)
  N_GFF=$(grep -v "#" $IN_IN | cut -f 1 | sort | uniq | wc -l)
  echo $N_GFF_FNA $N_GFF
  if [ "$N_GFF_FNA" -lt "$N_GFF" ] && [ ! -z "$(grep "chromosome:" $INPUT_GEN)" ]
  then
    sed "s/.*chromosome: />/" $INPUT_GEN \
    > ${INPUT_GEN/.fna/.cor.fna}
    INPUT_GEN=${INPUT_GEN/.fna/.cor.fna}
  fi

  agat_sp_extract_sequences.pl \
  --gff $IN_IN \
  -f $INPUT_GEN -t cds \
  -o $IN_OUT/$(basename ${INPUT_GFF/.gff/.nucl.fa})
  sed -i "s/:/_/g" $IN_OUT/$(basename ${INPUT_GFF/.gff/.nucl.fa})

  agat_sp_extract_sequences.pl \
  --gff $IN_IN \
  -f $INPUT_GEN -t cds -p \
  -o $IN_OUT/$(basename ${INPUT_GFF/.gff/.prot.faa})
  sed -i "s/:/_/g" $IN_OUT/$(basename ${INPUT_GFF/.gff/.prot.faa})
  
#  agat_sp_extract_sequences.pl \
#  --gff $IN_IN \
#  -f $INPUT_GEN -t cds -p \
#  -o $IN_OUT/$(basename ${INPUT_GFF/.gff/.faa})
#  sed -i "s/:/_/g" $IN_OUT/$(basename ${INPUT_GFF/.gff/.faa})
# || [ "$(grep -A 1 ">" $OUT/$(basename ${INPUT_GFF/.gff/.fa}) | grep -v "^--" | grep . | wc -l)" -lt "$(expr $(grep ">" $OUT/$(basename ${INPUT_GFF/.gff/.fa}) | wc -l) '*' 2)" ]
  #if [ ! -s "$OUT/$(basename ${INPUT_GFF/.gff/.fa})" ] 
  #then
	#awk 'BEGIN{FS==" ";i=1} />/{print $1, i++}' $INPUT_GEN | sed "s/>//;s/ /\t/" \
	#> ${INPUT_GEN/.fna/.fna.tmp}
	#awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$2]=$1;next} $1 in a {$1 = a[$1]}1' \
	#${INPUT_GEN/.fna/.fna.tmp} \
	#$IN \
	#> ${INPUT_GFF/.gff/.cor.gff}
	#INPUT_GFF=${INPUT_GFF/.gff/.cor.gff}

    #agat_sp_extract_sequences.pl \
    #--gff $PROTEINS/gff/$(basename ${INPUT_GFF/.cor.gff/.long_iso.gff}) \
    #-f $INPUT_GEN -t cds \
    #-o $OUT/$(basename ${INPUT_GFF/.cor.gff/.fa})
	#sed -i "s/:/_/g" $OUT/$(basename ${INPUT_GFF/.cor.gff/.fa})
  #fi
  
  rm $IN_TEMP/$(basename ${IN_GENOME/.fna.gz/})*.tmp
  rm $IN_TEMP/$(basename ${IN_GENOME/.fna.gz/})*.cor.*
  rm $IN_TEMP/$(basename ${IN_GENOME/.fna.gz/})*.index
fi
}
# executing
LONG_ISO_CDS_EXTRACT