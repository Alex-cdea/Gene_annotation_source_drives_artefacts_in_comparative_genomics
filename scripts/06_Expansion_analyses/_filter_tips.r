#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("two arguments must be supplied (tree file and list of species).\n", call.=FALSE)
} 

INPUT_TREE = argument[1]
LIST_BRANCH = argument[2]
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

write.tree(tree,file=paste(OUT_PATH,"ultrametric_tree.treefile",sep="/"))