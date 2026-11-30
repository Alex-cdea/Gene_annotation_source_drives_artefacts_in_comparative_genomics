# argument attribution
arguments = commandArgs(trailingOnly=TRUE)

if (length(arguments)==0) {
  stop("missing arguments (path/input_file path/output_file path_to_sql_table path_to_taxa_nodes+names path_to_prot_acc).n", call.=FALSE)
}


input=arguments[1] 
assembly=arguments[2]
type=arguments[3] 
output=arguments[4] 

# libraries
pkg_to_install = c("dplyr") 
pkg <- .packages(all.available = TRUE) 

for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T)
  }
}

for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}

# loading data
tab = read.delim(input,header=F,sep="\t")

#tab[is.na(tab)] <- "Not_attributed"

for(i in 1:4){ 
tab[,i] = as.factor(tab[,i])
}
# parsing
seq_list=list()

tab = na.omit(tab)

for(seq in unique(tab[,8])){
  
  if(length(unique(tab[,4][which(tab[,8]==seq)])) == 1){
    seq_list[["order"]][[seq]] = unique(tab[,4][which(tab[,8]==seq)])
  } else {
    seq_list[["ordersub"]][[seq]] = summary(tab[,4][which(tab[,8]==seq)])
    seq_list[["ordersub"]][[seq]] = seq_list[["ordersub"]][[seq]][order(seq_list[["ordersub"]][[seq]],decreasing=TRUE)]
    seq_list[["order"]][[seq]] = names(seq_list[["ordersub"]][[seq]][1])
  }
  
  if(length(unique(tab[,3][which(tab[,8]==seq)])) == 1){
    seq_list[["class"]][[seq]] = unique(tab[,3][which(tab[,8]==seq)])
  } else {
    seq_list[["classsub"]][[seq]] = summary(tab[,3][which(tab[,8]==seq)])
    seq_list[["classsub"]][[seq]] = seq_list[["classsub"]][[seq]][order(seq_list[["classsub"]][[seq]],decreasing=TRUE)]
    seq_list[["class"]][[seq]] = names(seq_list[["classsub"]][[seq]][1])
  }
  
  if(length(unique(tab[,2][which(tab[,8]==seq)])) == 1){
    seq_list[["phylum"]][[seq]] = unique(tab[,2][which(tab[,8]==seq)])
  } else {
    seq_list[["phylumsub"]][[seq]] = summary(tab[,2][which(tab[,8]==seq)])
    seq_list[["phylumsub"]][[seq]] = seq_list[["phylumsub"]][[seq]][order(seq_list[["phylumsub"]][[seq]],decreasing=TRUE)]
    seq_list[["phylum"]][[seq]] = names(seq_list[["phylumsub"]][[seq]][1])
  }
  
  if(length(unique(tab[,1][which(tab[,8]==seq)])) == 1){
    seq_list[["kingdom"]][[seq]] = unique(tab[,1][which(tab[,8]==seq)])
  } else {
    seq_list[["kingdomsub"]][[seq]] = summary(tab[,1][which(tab[,8]==seq)])
    seq_list[["kingdomsub"]][[seq]] = seq_list[["kingdomsub"]][[seq]][order(seq_list[["kingdomsub"]][[seq]],decreasing=TRUE)]
    seq_list[["kingdom"]][[seq]] = names(seq_list[["kingdomsub"]][[seq]][1])
  }
  
  if(seq_list[["order"]][[seq]] == "Hymenoptera"){
    seq_list[["tax"]][[seq]] = factor(seq_list[["order"]][[seq]])
  } else if (seq_list[["kingdom"]][[seq]] != "Eukaryota"){
    seq_list[["tax"]][[seq]] = factor(seq_list[["kingdom"]][[seq]])
  } else {
    seq_list[["tax"]][[seq]] = factor(seq_list[["phylum"]][[seq]])
  }
  
}

tab_tax = cbind(names(unlist(seq_list[["tax"]])),
      data.frame(unlist(seq_list[["tax"]]))) 

colnames(tab_tax) = c("Sequence","Taxonomy") 

tab_tax_sum = data.frame(summary(tab_tax$Taxonomy)) 
colnames(tab_tax_sum) = c("Count") 

tab_tax_sum$Taxonomy = row.names(tab_tax_sum) 
tab_tax_sum$Percentage = tab_tax_sum$Count / sum(tab_tax_sum$Count) * 100 
tab_tax_sum$Assembly = rep(c(assembly), nrow(tab_tax_sum))

# save results
write.table(tab_tax, file=paste(output,".det",sep=""),
            sep="\t", quote=FALSE, col.names=TRUE, row.names=FALSE)

# save results
write.table(tab_tax_sum, file=output,
            sep="\t", quote=FALSE, col.names=FALSE, row.names=FALSE)
