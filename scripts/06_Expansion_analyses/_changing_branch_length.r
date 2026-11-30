#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("two arguments must be supplied (tree file and max branch length).\n", call.=FALSE)
} 

INPUT_TREE = argument[1]
#MAX_BR = argument[2]
ROOT_AGE = as.numeric(argument[2])
LIST_BRANCH = argument[3]
OUT_PATH = dirname(INPUT_TREE)

#### packages ####
pkg_to_install = c("ape","phytools")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org")
  }
}

for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}

#### loading tree ####
tree <- read.tree(INPUT_TREE)
list <- read.delim(LIST_BRANCH,header=F)

tree$tip.label = gsub("-",".",tree$tip.label)

tree = keep.tip(tree, unlist(list))

write.tree(tree,file=INPUT_TREE)

#max.edge.length = max(tree$edge.length)

#while (max.edge.length < MAX_BR) {
#i = i +1
#max.edge.length = max.edge.length * i
#}

root.edge.length=(max(dist.nodes(tree))/2)
i=ROOT_AGE/root.edge.length

tree$edge.length = tree$edge.length * i

MIN_BL <- 1.0  # in MY

repeat {
  short <- which(tree$edge.length < MIN_BL)
  if (length(short) == 0) break
  
  for (i in short) {
    deficit <- MIN_BL - tree$edge.length[i]
    tree$edge.length[i] <- MIN_BL
    
    parent_node <- tree$edge[i, 1]
    parent_edge_idx <- which(tree$edge[, 2] == parent_node)
    
    if (length(parent_edge_idx) > 0) {
      tree$edge.length[parent_edge_idx] <- max(MIN_BL, tree$edge.length[parent_edge_idx] - deficit)
    }
  }
}

tree <- force.ultrametric(tree, method = "extend")

write.tree(tree,file=paste(OUT_PATH,"ultrametric_tree.treefile",sep="/"))