#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("one argument must be supplied (tree file).\n", call.=FALSE)
} 

INPUT = argument[1]
REROOT = argument[2]
OUTGROUP = argument[3]
OUT_PATH = dirname(INPUT)


#### packages ####
#pkg_to_install = c("ape","Biostrings","ggplot2","ggtree","phytools")
pkg_to_install = c("ape","phytools")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org")
  }
}

#if (!require("BiocManager", quietly = TRUE))
 # install.packages("BiocManager")

#BiocManager::install("ggtree")

for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}

#### loading tree ####

#setwd("C:/users/acerqueirad/Desktop")
#tree <- read.tree("C:/users/acerqueirad/Desktop/silix_supermatrix.treefile")
tree <- read.tree(INPUT)
if(REROOT == "outgroup" ){
rooted_tree = root(tree, grep(OUTGROUP,tree$tip.label,ignore.case=T))
} else if(REROOT == "midpoint"){
rooted_tree <- midpoint.root(tree)
#rooted_tree = tree
} else {
rooted_tree <- tree
}
dendrogram <- chronos(rooted_tree)
write.tree(dendrogram)

write.tree(dendrogram, paste(OUT_PATH,"ultrametric_tree.treefile",sep="/"))

#ultrametric_tree <- read.tree('my_ultra.tre')


#groupInfo <- split(ultrametric_tree$tip.label, gsub("_", " ", ultrametric_tree$tip.label))
#chiroptera <- groupOTU(ultrametric_tree, groupInfo)

#ggtree(ultrametric_tree) +
 # geom_tiplab()