#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)<=0) {
  stop("at least one argument must be supplied (contingency tab, treefile).\n", call.=FALSE)
} 

INPUT = argument[1]
TAX = argument[2]
OUTPUT = dirname(INPUT)

#### pkgs ####

pkg_to_install = c("ape","Biostrings","ggplot2","phytools","treeio","UpSetR",
"ComplexUpset","this.path")
bioc_pkg = c("ggtree","ComplexHeatmap")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i],repos = "http://cran.us.r-project.org",dependencies=T,INSTALL_opts = '--no-lock')
  }
}

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

for(i in 1:length(bioc_pkg)){
  if(is.element(bioc_pkg[i], pkg) == FALSE){
    BiocManager::install(bioc_pkg[i],dependencies=T,INSTALL_opts = '--no-lock')
  }
}

for(i in 1:length(c(pkg_to_install,bioc_pkg))){
  library(noquote(c(pkg_to_install,bioc_pkg)[i]),character.only = TRUE)
}

source(paste(this.dir(),"/make_comb_tab_mod.r",sep=""))

#### starting ####

tab = read.delim(INPUT,header=T,sep="\t")

rownames(tab) = tab[,1]
tab = tab[,-c(1,ncol(tab))]

tab = apply(tab,c(1,2),function(x) ifelse(x!=0,x<-1,x<-0))

#for(i in 1:nrow(tab)){
#  for(j in 1:ncol(tab)){
#    if(tab[i,j]==0){
#      tab[i,j] <- 0 
#    }else{
#      tab[i,j] <-1
#    }
#  }
#}

#t_tab = t(tab)

#tab = tab[,c(1:30)]
mdis = make_comb_mat(tab, mode = "distinct")
#comb_size(mdis)
#head(mdis)

ss = set_size(mdis[comb_size(mdis) >= 100])
#ss
cs = comb_size(mdis[comb_size(mdis) >= 100])
mdis_bis = mdis[comb_size(mdis) >= 100]

#head(mdis_bis)

#if(TAX != ""){

assemb_tab=data.frame("assemblies"=colnames(tab),
"species"=sub(".*[0-9]._","",sub(".*[0-9]_","",colnames(tab))))

assemb_tab$Genus = sub("_.*","",assemb_tab$species)

tax_tab=read.delim(TAX,header=T,sep="\t")

for(i in 1:ncol(tax_tab[,-c(1,2,3)])){
assemb_tab[,c(colnames(tax_tab)[(i+3)])] = tax_tab[,(i+3)][match(assemb_tab$Genus,tax_tab[,3])]
}

assemb_tab=assemb_tab[,-2]

phylo_class=rev(colnames(assemb_tab))

frm <- as.formula(paste("~",paste(phylo_class,collapse="/"),sep=" "))

genome_tax <- as.data.frame(unclass(assemb_tab),stringsAsFactors=TRUE)

str(genome_tax)

tr <- as.phylo(frm, data = genome_tax, collapse=FALSE)
tr$edge.length <- rep(1, nrow(tr$edge))

tree <- ggtree(tr) +
  theme_tree2() +
  geom_rootedge(rootedge = 0.05) +
  scale_x_reverse()

tip_order = as.data.frame(na.omit(cbind(tree[["data"]][["y"]],tree[["data"]][["label"]],tree[["data"]][["isTip"]])))
tip_order = tip_order[which(tip_order[,3]==TRUE),]
tip_order[,1] = as.integer(tip_order[,1])
tip_order = paste0(unlist(tip_order[order(tip_order[,1]),][2]))

groups=assemb_tab[,4][match(names(ss),assemb_tab[,1])]
groups

png(file=paste(OUTPUT,"/cluster_sum.png",sep=""),width = 120, height = 60, units = "cm",res = 300)

UpSet(mdis_bis,set_order = tip_order, 
      comb_order = rev(order(cs)),
      top_annotation = HeatmapAnnotation(
        "Species Intersections" = anno_barplot(cs, 
                                             ylim = c(0, max(cs)*1.1),
                                             border = FALSE, 
                                             gp = gpar(fill = "#0066CC",col="#0066CC"), 
                                             height = unit(300, "pt"),
                                             add_numbers = TRUE), 
                                             annotation_name_side = "left", 
                                             annotation_name_rot = 90),
    left_annotation = rowAnnotation(
      "Number of families per species" = anno_barplot(-ss, 
                                        baseline = 0,
                                        border = FALSE,
                                        axis_param = list(
                                          at = c(0, -200, -400, -600,-800),
                                          labels = c(0, 200, 400, 600,800),
                                          labels_rot = 0),
                                        gp = gpar(fill = "#990000",col="#990000"), 
                                        width = unit(300, "pt"))),
	  right_annotation = rowAnnotation(group =groups,show_annotation_name = FALSE,set_name = anno_text(set_name(mdis_bis))),
      comb_col = "#FF9900")
dev.off()
#}else{
#tip_order = names(ss)

#png(file=paste(OUTPUT,"/cluster_sum.png",sep=""),width = 120, height = 60, units = "cm",res = 300)

#UpSet(mdis_bis,set_order = tip_order, 
#      comb_order = rev(order(cs)),
#      top_annotation = HeatmapAnnotation(
#        "Species Intersections" = anno_barplot(cs, 
#                                             ylim = c(0, max(cs)*1.1),
#                                             border = FALSE, 
#                                             gp = gpar(fill = "#0066CC",col="#0066CC"), 
#                                             height = unit(300, "pt"),
#                                             add_numbers = TRUE), 
#                                             annotation_name_side = "left", 
#                                             annotation_name_rot = 90),
#    left_annotation = rowAnnotation(
#      "Number of families per species" = anno_barplot(-ss, 
#                                        baseline = 0,
#                                        border = FALSE,
#                                        axis_param = list(
#                                          at = c(0, -200, -400, -600,-800),
#                                          labels = c(0, 200, 400, 600,800),
#                                          labels_rot = 0),
#                                        gp = gpar(fill = "#990000",col="#990000"), 
#                                        width = unit(300, "pt"))),
#	  right_annotation = NULL,
#      comb_col = "#FF9900")
#dev.off()
#}

