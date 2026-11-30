#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("two arguments must be supplied (tree file, cafe tree file).\n", call.=FALSE)
} 

INPUT_TREE = argument[1]
INPUT_CAFE_TREE = argument[2]
OUT_PATH = dirname(INPUT_CAFE_TREE)

#### packages ####
pkg_to_install = c("ape","Biostrings","ggplot2","ggtree","phytools","treeio",
                   "ips","colorRamps","viridisLite","ggnewscale")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T,INSTALL_opts = '--no-lock')
  }
}

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("ggtree",dependencies=T,INSTALL_opts = '--no-lock')

for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}

#### loading tree ####
file = INPUT_TREE
tree <- treeio::read.beast(file)

ggtree(tree) +
  geom_tiplab(align=TRUE, linetype='dashed', linesize=.3) +
#  geom_nodelab(aes(label=Bootstrap),geom="text", hjust=-0.15,size=2.5) +
#  geom_nodepoint(aes(color=as.numeric(`SH-aLRT`)),size= 2.5, alpha=3/4) +
  theme_tree2() +
  ggexpand(0.5, direction = 1, side = "h")
ggsave(paste(dirname(file),"cafe_tree_base.png",sep="/"), width = 25, height = 20, units = "cm", limitsize = FALSE)

beast=tree

str(beast)

for(i in 1:length(beast@data[["Increase"]])){
  beast@data[["Increase/Decrease"]][[i]] = paste(beast@data[["Increase"]][[i]][2]," / ",
                                                 beast@data[["Decrease"]][[i]][1],sep="")
}

for(i in 1:length(beast@data[["Decrease"]])){
  beast@data[["Decrease_val"]][[i]] = beast@data[["Decrease"]][[i]][1]
}

for(i in 1:length(beast@data[["Increase"]])){
  beast@data[["Increase_val"]][[i]] = beast@data[["Increase"]][[i]][2]
}

for(i in 1:length(beast@data[["Decrease"]])){
  beast@data[["Decrease"]][[i]][1] = abs(as.numeric(beast@data[["Decrease"]][[i]][1]))/10000
}
for(i in 1:length(beast@data[["Increase"]])){
  beast@data[["Increase"]][[i]][2] = -(abs(as.numeric(beast@data[["Increase"]][[i]][2])))/10000
}

beast@data[["Gene_number"]] = as.numeric(beast@data[["Gene_number"]])
beast@data[["Gene_gain/loss_rate"]] = (as.numeric(beast@data[["Gene_number"]])*100)/max(na.omit(as.numeric(beast@data[["Gene_number"]])))
beast@data[["Expension_rate"]] = as.numeric(beast@data[["Expension_rate"]])
beast@data[["Expension_rate_round"]] = gsub(" ","",format(round(as.numeric(beast@data[["Expension_rate"]]),1),nsmall=1))

beast@data[["Increase/Decrease"]] = gsub("^","+",beast@data[["Increase/Decrease"]])
beast@data[["Family_gained"]] = gsub("$"," ",beast@data[["Family_gained"]])
beast@data[["Family_lost"]] = gsub("$"," ",beast@data[["Family_lost"]])

beast@phylo[["tip.label"]] = gsub("_"," ",beast@phylo[["tip.label"]])

colors_fig = rev(rainbow(16,start=0.65,end=1))

ggtree(beast) +
  geom_tiplab(aes(label=Node))+
  geom_nodelab(aes(label=Node))


tr <- ggtree(beast) +
  geom_tiplab(align=TRUE, linetype='dashed', linesize=.3,offset = 0.8,fontface=3) +
  geom_treescale(fontsize=3)+
  theme(plot.margin = unit(c(0,0,5,0), "mm"),legend.position = "left") +
  geom_text2(aes(label=`Increase/Decrease`, subset=Increase_val!="NA"&!isTip, x=x-(1*0.3)), color=colors_fig[length(colors_fig)], vjust=-0.3, size=3.5,fontface=2) +
  geom_text2(aes(label=`Increase/Decrease`, subset=Increase_val!="NA"&isTip, x=x+0.3), color=colors_fig[length(colors_fig)],  vjust=-0.3, size=3.5,fontface=2) +
  geom_text2(aes(label=Family_gained, subset=Family_gained!="NA"&!isTip, x=x-(1*0.3)), color="#009900", vjust=1.3, size=3.5,fontface=2) +
  geom_text2(aes(label=Family_gained, subset=Family_gained!="NA"&isTip, x=x+0.3), color="#009900", vjust=1.3, size=3.5,fontface=2) +
  geom_text2(aes(label=Family_lost, subset=Family_gained!="NA"&!isTip, x=x-(1*0.3)), color="#ff333c", vjust=2.6, size=3.5,fontface=2) +
  geom_text2(aes(label=Family_lost, subset=Family_gained!="NA"&isTip, x=x+0.3), color="#ff333c", vjust=2.6, size=3.5,fontface=2) +
  geom_point(aes(color=Expension_rate,size=Expension_rate),stroke=0,na.rm=T) +
  scale_size_continuous(range = c(1,9), guide="none") +
  scale_color_gradientn(colors = colors_fig) +
  labs(color = "Expension rate") +
  geom_rootedge(rootedge = 0.1) +
  ggexpand(0.5, direction = 1, side = "h") 

tr
ggsave(paste(dirname(file),"cafe_tree.png",sep="/"), width = 40, height = 30, units = "cm", limitsize = FALSE)

tr <- ggtree(beast) +
  geom_tiplab(align=TRUE, linetype='dashed', linesize=.3,offset = 0.8,fontface=3) +
  geom_treescale(fontsize=3)+
  theme(plot.margin = unit(c(0,0,5,0), "mm"),legend.position = "left") +
  geom_text2(aes(label=`Increase/Decrease`, subset=Increase_val!="NA"&!isTip, x=x-(1*0.3)), color=colors_fig[length(colors_fig)],  vjust=-0.3, size=3.5,fontface=2) +
#  geom_text2(aes(label=`Increase/Decrease`, subset=Increase_val!="NA"&isTip, x=x+0.13), color=colors_fig[length(colors_fig)],  vjust=-0.3, size=3.5,fontface=2) +
  geom_text2(aes(label=Family_gained, subset=Family_gained!="NA"&!isTip, x=x-(1*0.3)), color="#009900", vjust=1.3, size=3.5,fontface=2) +
#  geom_text2(aes(label=Family_gained, subset=Family_gained!="NA"&isTip, x=x+0.13), color="#009900", vjust=1.3, size=3.5,fontface=2) +
  geom_text2(aes(label=Family_lost, subset=Family_gained!="NA"&!isTip, x=x-(1*0.3)), color="#ff333c", vjust=2.6, size=3.5,fontface=2) +
#  geom_text2(aes(label=Family_lost, subset=Family_gained!="NA"&isTip, x=x+0.13), color="#ff333c", vjust=2.6, size=3.5,fontface=2) +
  geom_point(aes(color=Expension_rate,size=Expension_rate, subset=Expension_rate!="NA"&!isTip),stroke=0,na.rm=T) +
  scale_size_continuous(range = c(1,9), guide="none") +
  scale_color_gradientn(colors = colors_fig) +
  labs(color = "Expension rate") +
  geom_rootedge(rootedge = 0.1) +
  ggexpand(0.5, direction = 1, side = "h") 

tr
ggsave(paste(dirname(file),"cafe_tree_wA.png",sep="/"), width = 40, height = 30, units = "cm", limitsize = FALSE)

##### tree per fam #####
nope = function(){
file_fam <- INPUT_CAFE_TREE
#names_file <- read.table(NAME_LIST,
#                    header=F,sep="\t")
trees <- read.beast(file_fam)

for(i in 1:length(trees)){

tree_of_interest = trees[[names(tree)[i]]]

tree_of_interest@phylo[["tip.label"]] = gsub("_"," ",tree_of_interest@phylo[["tip.label"]])
tree_of_interest@data[["Genes"]] = as.integer(tree_of_interest@data[["Genes"]])

colors_fig = rainbow(16,start=0,end=0.2)

gt <- ggtree(tree_of_interest, aes(color=Significative), size=1) +
  geom_tiplab(align=TRUE, linetype='dotted', linesize=.1,offset = 0.05,fontface=3,
              color="black") +
#  geom_nodelab(aes(label=Node),geom="text", hjust=-0.15,size=2.5) +
  theme_tree2() +
  scale_color_manual(values=c("black","#3399FF")) +
  geom_rootedge(rootedge = 0.1) +
#  geom_text(aes(x=branch, label=Genes),vjust=-.5, size=3.5,fontface=2) + 
  xlim(NA, 1.5)

gt + new_scale_color() +
  geom_text(aes(x=branch, label=Genes, color=Genes),vjust=-.5, size=3.5,fontface=2) +
  scale_size_continuous() +
  scale_color_gradient(low = "#FF0000",
                       high = "#00CC00")

}
}