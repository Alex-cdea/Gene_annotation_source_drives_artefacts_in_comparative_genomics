#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

IN=$1
OUT=$2

if [ -z "$IN" ] || [ -z "$OUT" ]
then
echo "You must precise the path of the directory containing your GFF and a path to your output directory."
echo "monoexon_report.sh path/to/GFF/dir/ path/to/output/dir/"
exit
fi

#### Starting ------------------------------------------------------------------------------------
# monoexoniq report
MONO_REPORT(){
echo $'\n'"writing mono-exonic report per species at $(date)"

if [ ! -d "$IN/monoexon/" ]
then
mkdir -p $IN/monoexon/
fi
echo "Species"$'\t'"Number of genes"$'\t'"Number of transcripts"$'\t'"Number of mRNA"$'\t'"Number of monoexonic (on exons)"$'\t'"Number of polyexonic (on exons)"$'\t'"Number of monoexonic (on CDS)"$'\t'"Number of polyexonic (on CDS)"$'\t'"percentage monoexonic" \
> $OUT/mono_exonic_gene_report.txt

for gff in $(ls $IN/*.gff | xargs -n1 basename)
do
sp=$(echo ${gff/.long_iso/} | sed "s/.gff$//" )
#nb_mRNA=$(grep $'\t'"gene"$'\t' $gff_file | wc -l)
nb_genes=$(grep $'\t'"gene"$'\t' $IN/$gff | wc -l)
nb_mRNA=$(grep $'\t'"mRNA"$'\t' $IN/$gff | wc -l)
nb_transcripts=$(grep $'\t'"transcript"$'\t' $IN/$gff | wc -l)
grep $'\t'"transcript"$'\t'"\|"$'\t'"mRNA"$'\t' $IN/$gff | \
sed "s/.*ID=//;s/;.*//" \
> $IN/monoexon/list_mRNA_transcripts_${gff}.txt
nb_mono_CDS=$(grep -f $IN/monoexon/list_mRNA_transcripts_${gff}.txt $IN/$gff | cut -f3,9 | sed "s/\t.*Parent=/\t/;s/;.*//" |  grep "^CDS"$'\t' | sort | uniq -c | sed "s/^ \+//;s/ /\t/g" | awk '{if($1==1) {print $1}}' | wc -l)
nb_mono_exon=$(grep -f $IN/monoexon/list_mRNA_transcripts_${gff}.txt $IN/$gff | cut -f3,9 | sed "s/\t.*Parent=/\t/;s/;.*//" |  grep "^exon"$'\t' | sort | uniq -c | sed "s/^ \+//;s/ /\t/g" | awk '{if($1==1) {print $1}}' | wc -l)
nb_poly_exon=$(grep -f $IN/monoexon/list_mRNA_transcripts_${gff}.txt $IN/$gff | cut -f3,9 | sed "s/\t.*Parent=/\t/;s/;.*//" |  grep "^exon"$'\t' | sort | uniq -c | sed "s/^ \+//;s/ /\t/g" | awk '{if($1>1) {print $1}}' | wc -l)
nb_poly_CDS=$(grep -f $IN/monoexon/list_mRNA_transcripts_${gff}.txt $IN/$gff | cut -f3,9 | sed "s/\t.*Parent=/\t/;s/;.*//" |  grep "^CDS"$'\t' | sort | uniq -c | sed "s/^ \+//;s/ /\t/g" | awk '{if($1>1) {print $1}}' | wc -l)
perc_mono=$(awk -v nb_mono="$nb_mono_CDS" -v nb_genes="$nb_genes" -vn=248 'BEGIN{print(nb_mono*100/nb_genes)}')
paste \
<(echo $sp) \
<(echo $nb_genes) \
<(echo $nb_transcripts) \
<(echo $nb_mRNA) \
<(echo $nb_mono_exon) \
<(echo $nb_poly_exon) \
<(echo $nb_mono_CDS) \
<(echo $nb_poly_CDS) \
<(echo $perc_mono) \
>> $OUT/mono_exonic_gene_report.txt

grep -f \
<(grep -f $IN/monoexon/list_mRNA_transcripts_${gff}.txt $IN/$gff | cut -f3,9 | sed "s/\t.*Parent=/\t/;s/;.*//" | grep "^exon"$'\t' | sort | uniq -c | sed "s/^ \+//;s/ /\t/g" | awk '{if($1==1) {print $3}}') \
$IN/$gff \
> $IN/monoexon/${gff}.monoexon.gff

rm $IN/monoexon/list_mRNA_transcripts_${gff}.txt
done
}
### commands
MONO_REPORT