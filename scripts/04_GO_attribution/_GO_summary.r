# argument attribution
arguments = commandArgs(trailingOnly=TRUE)

if (length(arguments)==0) {
  stop("missing arguments.n", call.=FALSE)
}


go=arguments[1]
database=arguments[2]
taxonomy=arguments[3]
OUT=arguments[4]

#database="/lustre1/home/privman/alexandrac/DATA/databases/gene_ontology/go.obo.tsv"
#go="/lustre1/home/privman/alexandrac/DATA/04_GO_annotation/GO_summary.go"
#OUT="/lustre1/home/privman/alexandrac/DATA/04_GO_annotation/"
#taxonomy="/lustre1/home/privman/alexandrac/DATA/FAM_taxonomy_full.tsv"

#### packages ####
pkg_to_install = c("ggplot2","cowplot","aplot","viridis","ggalluvial")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T,INSTALL_opts = '--no-lock')
  }
}


for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}
#### starting ####

tab_db = read.delim(database,header=F,sep="\t")
tab_go = read.delim(go,header=F,sep="\t")
tab_tax = read.delim(taxonomy,header=T,sep="\t")

GO_list=list()

for(assemblies in unique(tab_go[,3])){
    GO_list[[assemblies]] = data.frame("GO" = unlist(strsplit(tab_go[tab_go[,3] %in% assemblies,2],split=",")),
	                                 "assembly" = rep(assemblies, length(unlist(strsplit(tab_go[tab_go[,3] %in% assemblies,2],split=",")))))
}

tab_go_sp = do.call(rbind,GO_list)

tab_go_sp = as.data.frame(table(tab_go_sp))

tab_go_sp$name = tab_db[,2][match(tab_go_sp[,1],tab_db[,1])]
tab_go_sp$namespace = tab_db[,3][match(tab_go_sp[,1],tab_db[,1])]

tab_go_sp = tab_go_sp[order(tab_go_sp[,2],tab_go_sp[,3],decreasing=T),]

tab_go_sp$species = sub("[0-9]+.._","",
                                          sub("[0-9a-zA-Z]+_","",tab_go_sp[,2]))
tab_go_sp$genus = do.call(rbind,strsplit(tab_go_sp$species,split="_"))[,1]
tab_go_sp$family = tab_tax$Family_name[match(tab_go_sp$genus,tab_tax$Genus_name)]
tab_go_sp$superfamily = tab_tax$Superfamily_name[match(tab_go_sp$genus,tab_tax$Genus_name)]

colnames(tab_go_sp) = c("GO","assembly","Freq","name","namespace","species","genus","family","superfamily")

write.table(tab_go_sp,file=paste(OUT,"go_freq_perAssemly.tsv",sep="/"),
 col.names=T, row.names=F, quote=F, sep="\t")


tab_go_sp[,1] = factor(tab_go_sp[,1],levels= unique(tab_go_sp[,1]))

namespace_list=list()
for(nasp in na.omit(unique(tab_go_sp[,5]))){
namespace_list[["namespace"]][[nasp]] = tab_go_sp[tab_go_sp[,5] %in% nasp,]

ggplot(namespace_list[["namespace"]][[nasp]],aes(y=Freq,x=GO,col=family,group=assembly)) +
geom_line(size=0.1) +
theme(axis.text.x = element_blank())
ggsave(paste(OUT,"/family_",gsub(" ","",nasp),".png",sep=""),
 width = 50, height = 50, units = "cm", limitsize = FALSE)

ggplot(namespace_list[["namespace"]][[nasp]],aes(y=Freq,x=GO,col=superfamily,group=assembly)) +
geom_line(size=0.1) +
theme(axis.text.x = element_blank())
ggsave(paste(OUT,"/superfamily_",gsub(" ","",nasp),".png",sep=""),
 width = 50, height = 50, units = "cm", limitsize = FALSE)

ggplot(namespace_list[["namespace"]][[nasp]],aes(y=Freq,x=GO,col=assembly,group=assembly)) +
geom_line(size=0.1) +
theme(axis.text.x = element_blank(),
legend.position="none")
ggsave(paste(OUT,"/assembly_",gsub(" ","",nasp),".png",sep=""),
 width = 50, height = 50, units = "cm", limitsize = FALSE)
}

go_sum = data.frame(by(tab_go_sp[,3], tab_go_sp[,4], sum))
go_sum$name = rownames(go_sum)
go_sum$namespace = tab_go_sp[,5][match(go_sum$name,tab_go_sp[,4])]
go_sum = go_sum[order(go_sum[,1],decreasing=T),]

namespace_list=list()
for(nasp in unique(go_sum$namespace)){
namespace_list[["namespace"]][[nasp]] = go_sum[which(go_sum$namespace == nasp),]
namespace_list[["namespace_sum"]][[nasp]] = tab_go_sp[tab_go_sp[,4] %in% namespace_list[["namespace"]][[nasp]][,2],]
namespace_list[["namespace_sum"]][["100"]][[nasp]] = tab_go_sp[tab_go_sp[,4] %in% namespace_list[["namespace"]][[nasp]][c(1:100),2],]
colnames(namespace_list[["namespace_sum"]][["100"]][[nasp]]) = c("GO","assembly","Freq","name","namespace","species","genus","family","superfamily")
for(sp in unique(tab_go_sp[,2])){
namespace_list[["species"]][["namespace"]][["100"]][[nasp]][[sp]] = tab_go_sp[tab_go_sp[,5] %in% nasp & tab_go_sp[,2] %in% sp,][c(1:100),]
}
namespace_list[["species_cat"]][["100"]][[nasp]] = do.call(rbind,namespace_list[["species"]][["namespace"]][["100"]][[nasp]])
colnames(namespace_list[["species_cat"]][["100"]][[nasp]]) = c("GO","assembly","Freq","name","namespace","species","genus","family","superfamily")

namespace_list[["species_cat"]][["100"]][["mean"]][[nasp]] = by(namespace_list[["species_cat"]][["100"]][[nasp]][,3],namespace_list[["species_cat"]][["100"]][[nasp]][,1],mean)
namespace_list[["species_cat"]][["100"]][["sd"]][[nasp]] = by(namespace_list[["species_cat"]][["100"]][[nasp]][,3],namespace_list[["species_cat"]][["100"]][[nasp]][,1],sd)

}

for(nasp in unique(go_sum$namespace)){
ggplot(namespace_list[["namespace_sum"]][["100"]][[nasp]],aes(y=name,x=Freq,color=assembly,shape=assembly)) +
geom_point() +
scale_shape_manual(values=c(rep(1:17,length(unique(namespace_list[["namespace_sum"]][["100"]][["assembly"]])))[1:length(unique(namespace_list[["namespace_sum"]][["100"]][[nasp]][["assembly"]]))])) +
theme(legend.position="none")

ggsave(paste(OUT,"/top_100go_",gsub(" ","",nasp),".png",sep=""),
 width = 50, height = 50, units = "cm", limitsize = FALSE)

ggplot(namespace_list[["species_cat"]][["100"]][[nasp]],aes(y=name,x=Freq,color=assembly,shape=assembly)) + 
geom_point() +
scale_shape_manual(values=c(rep(1:17,length(unique(namespace_list[["species_cat"]][["100"]][["assembly"]])))[1:length(unique(namespace_list[["species_cat"]][["100"]][[nasp]][["assembly"]]))])) +
theme(legend.position="none")


ggsave(paste(OUT,"/top_100goSP_",gsub(" ","",nasp),".png",sep=""),
 width = 50, height = 50, units = "cm", limitsize = FALSE)
}




#for(assemblies in unique(tab_go[,3])){
#  for(genes in tab_go[tab_go[,3] %in% assemblies,1]){
#    GO_list[[assemblies]][[genes]] = strsplit(tab_go[tab_go[,3] %in% assemblies & tab_go[,1] %in% genes,2],split=",")
#  }
#}