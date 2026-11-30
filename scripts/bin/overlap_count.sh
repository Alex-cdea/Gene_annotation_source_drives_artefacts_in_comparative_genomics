#!/bin/bash

### Setting variables and directories ------------------------------------------------------------

IN=$1
OUT=$2

if [ -z "$IN" ]
then
echo "You must precise the path of your GFF file and to your output directory."
echo "overlap_count.sh path/to/file.gff out/dir/"
exit
fi

#### Starting ------------------------------------------------------------------------------------
# creating overlap table
OVERLAP_TAB(){
bedtools window -a $IN -b $IN -w 0 | \
grep -v $'\t'"region"$'\t' | \
awk 'BEGIN{FS=OFS="\t"} {if($3 == "mRNA" && $12 == "gene"){print $0}}' | \
awk 'BEGIN{FS=OFS="\t"} {if($4 != $13 || $5 != $14){print $0}}' | \
awk 'BEGIN{FS=OFS="\t"} {if(($13 >= $4 && $14 <= $5) || ($4 >= $13 && $5 <= $14)){$19 = "nested"} else {$19= "overlap"}}1' | \
awk 'BEGIN{FS=OFS="\t"} {if ($7 == $16) {$20="sens"} else {$20="antisens"}}1' | \
awk 'NR % 2 == 1' \
> $OUT/$(basename ${IN}).overlap.tsv

if [ -s "$OUT/$(basename ${IN}).overlap.tsv" ]
then
cut -f 19,20 $OUT/$(basename ${IN}).overlap.tsv | \
sort | uniq -c | \
sed "s/^ \+//;s/ /\t/;s/\t/ /2" \
> $OUT/$(basename ${IN}).overlap_summary.tsv

cut -f 1-9 $OUT/$(basename ${IN}).overlap.tsv \
> $OUT/$(basename ${IN}).overlap.gff

for string in overlap nested sens antisens
do
paste <(grep -w $string $OUT/$(basename ${IN}).overlap_summary.tsv | awk '{ sum += $1 } END { print sum }' ) \
<(echo "Total $string")
done \
>> $OUT/$(basename ${IN}).overlap_summary.tsv

sed -i "s/$/\t$(basename ${IN})/" $OUT/$(basename ${IN}).overlap_summary.tsv
else 
rm $OUT/$(basename ${IN}).overlap.tsv
for string in overlap nested sens antisens
do
paste <(echo "0") <(echo "Total $string")
done \
>> $OUT/$(basename ${IN}).overlap_summary.tsv
sed -i "s/$/\t$(basename ${IN})/" $OUT/$(basename ${IN}).overlap_summary.tsv
fi
}
# commands
OVERLAP_TAB