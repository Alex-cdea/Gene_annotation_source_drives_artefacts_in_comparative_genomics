#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)<=0) {
  stop("three arguments must be supplied (lists of mono/overlapping genes, Orthogroups.tsv).\n", call.=FALSE)
} 

GENELIST_MONO = argument[1]
GENELIST_OVERLAP = argument[2]
TAB = argument[3]
OUTPUT = paste(dirname(TAB),"mono_overlap_summary.txt",sep="/")

#### starting ####
genelist_mono = read.delim(GENELIST_MONO,header=F,sep="\t")
genelist_overlap = read.delim(GENELIST_OVERLAP,header=F,sep="\t")
tab = read.delim(TAB,header=T,sep="\t")

list_ortho=list()
for(orthogroups in unique(tab[,1])){
  for(assemblies in colnames(tab[,-1])){
    list_ortho[[orthogroups]][[assemblies]] = strsplit(tab[which(tab[,1]==orthogroups),c(assemblies)],", ")
	gene_in_mono = unlist(list_ortho[[orthogroups]][[assemblies]])[unlist(list_ortho[[orthogroups]][[assemblies]]) %in% unlist(genelist_mono)]
	gene_in_overlap = unlist(list_ortho[[orthogroups]][[assemblies]])[unlist(list_ortho[[orthogroups]][[assemblies]]) %in% unlist(genelist_overlap)]
	list_ortho[["table_split"]][[orthogroups]][[assemblies]] = c(orthogroups,assemblies,length(unlist(list_ortho[[orthogroups]][[assemblies]])), length(gene_in_mono), length(gene_in_overlap))
  }
  #print(orthogroups)
  list_ortho[["table"]][[orthogroups]] = do.call(rbind, list_ortho[["table_split"]][[orthogroups]])
}

f_tab = as.data.frame(do.call(rbind,list_ortho[["table"]]))
colnames(f_tab) = c("orthogroup","assembly","total_size","monoexon_size","overlap_size")

write.table(f_tab,OUTPUT,col.names=T,row.names=F,quote=F,sep="\t")

tab_sum = as.data.frame(apply(f_tab[,3:5],2, function(x) tapply(as.integer(x),f_tab[,1],sum)))
tab_sum$orthogroups = rownames(tab_sum)

write.table(tab_sum,paste(OUTPUT,".sum.txt",sep=""),col.names=T,row.names=F,quote=F,sep="\t")