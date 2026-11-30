#### packages ####
pkg_to_install = c("ggplot2","cowplot","aplot","viridis","ggalluvial","dplyr","tidyverse",
"Rmisc","RColorBrewer")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T)
  }
}

for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}

#### starting ####

sum_hite = read.delim("DATA/02_TE_annotation/1_HiTE/TE_annot.tsv",header=F,sep="\t")
sum_hite[,6] = rep(c("HiTE"),nrow(sum_hite))
unique(sum_hite[,1])

sum_rm = read.delim("DATA/02_TE_annotation/2_RM/TE_annot.tsv",header=F,sep="\t")
sum_rm[,6] = rep(c("RM"),nrow(sum_rm))
unique(sum_rm[,1])

sum_TE = rbind(sum_hite,sum_rm)
colnames(sum_TE) = c("Type","Number_of_elements","Coverage","Percentage","Assembly","Soft")

sum_TE$Coverage = as.integer(sum_TE$Coverage)
sum_TE$Type = as.factor(sum_TE$Type)

str(sum_TE)
summary(sum_TE)

TE_list = list()
for(softs in unique(sum_TE$Soft)){
for(TEs in unique(sum_TE$Type)){
TE_list[[softs]][[TEs]][["Number_of_elements"]] = sum(sum_TE$Number_of_elements[which(sum_TE$Soft== softs & sum_TE$Type== TEs)])
TE_list[[softs]][[TEs]][["Coverage"]] = sum(sum_TE$Coverage[which(sum_TE$Soft== softs & sum_TE$Type== TEs)])
}
}

collapsed_tab_hite = cbind(do.call(rbind.data.frame,TE_list$HiTE),rep(c("HiTE"),nrow(do.call(rbind.data.frame,TE_list$HiTE))),rownames(do.call(rbind.data.frame,TE_list$HiTE)))
collapsed_tab_rm = cbind(do.call(rbind.data.frame,TE_list$RM),rep(c("RM"),nrow(do.call(rbind.data.frame,TE_list$RM))),rownames(do.call(rbind.data.frame,TE_list$RM)))
colnames(collapsed_tab_hite)[3:4] = c("Soft","Type")
colnames(collapsed_tab_rm)[3:4] = c("Soft","Type")

collapsed_tab = rbind(collapsed_tab_hite,collapsed_tab_rm)

#collapsed_tab$Number_of_elements = as.integer(collapsed_tab$Number_of_elements)
#collapsed_tab$Coverage = as.integer(collapsed_tab$Coverage)

write.table(collapsed_tab,"DATA/02_TE_annotation/HiTE_RM_comparision.tsv",col.names=T,row.names=F,sep="\t",quote=F)

ggplot(data=collapsed_tab,aes(y=Type,x=log10(Number_of_elements),fill=Soft)) +
geom_bar(stat="identity")
