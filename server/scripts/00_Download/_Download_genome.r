#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

INPATH = argument[1]
CHROMOSOME = argument[2]
#ANNOT = argument[3]

#### script ####

file_path=INPATH
paste("Genome table: ",file_path,sep="")
tab = read.delim(file_path, header=F, sep="\t")
paste("Nb of species",nrow(tab),sep=":")

tab[,70] = sub("^_","",sub("_$","",gsub(" ","_",tab[,70])))
tab$Annotation. = ifelse(tab[,118]=="" | is.na(tab[,118])==TRUE,"no","yes")
tab[,109] = gsub(" ","",tab[,109])

#if(CHROMOSOME=="yes" & ANNOT == "yes"){
#file_end="annotated_chromosome"
#tab = tab[which(tab[,1]!="" & tab[,109]=="Chromosome" & tab$Annotation.=="yes"),]
#}else if(CHROMOSOME=="no" & ANNOT=="yes"){
#file_end="annotated"
#tab = tab[which(tab[,1]!="" & tab$Annotation.=="yes"),]
if(CHROMOSOME=="yes"){
file_end="chromosome"
tab = tab[which(tab[,1]!="" & tab[,109]=="Chromosome"),]
}else if(CHROMOSOME=="no"){
file_end="all_assemblies"
tab = tab[which(tab[,1]!=""),]
}else{
print("something went wrong... check your command arguments")
quit()
}

for(i in 1:nrow(tab)){
if(tab[i,115] != "" | is.na(tab[i,115]) == TRUE){
col1=tab[i,115]
col115=tab[i,1]
tab[i,1] = col1
tab[i,115] = col115
}
}

tab = tab[,c(70,1,115)]
tab = unique(tab)



paste("Nb of chromosome level annotated genomes",nrow(tab),sep=":")

write.table(tab,file=paste(sub(".tsv","",file_path),file_end,"csv",sep="."),
col.names=F,row.names=F,quote=F,sep=",")
