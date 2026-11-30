#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("two arguments must be supplied (tree file, mapping table file).\n", call.=FALSE)
} 

INPUT_TREE = argument[1]
INPUT_TABLE = argument[2]
OUT_PATH = dirname(INPUT_TABLE)

#INPUT_TABLE="/lustre1/home/privman/alexandrac/DATA/08_selection_detection/paml/mapping_table.branch_length.csv"
#INPUT_TREE="/lustre1/home/privman/alexandrac/DATA/08_selection_detection/paml/sp_tree/species.treefile"
#OUT_PATH="/lustre1/home/privman/alexandrac/DATA/08_selection_detection/paml/"

#### packages ####
pkg_to_install = c("ape","phytools","treeio","ggplot2","ggtree")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T,INSTALL_opts = '--no-lock')
  }
}

for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}
#### loading table ####
tab = read.delim(INPUT_TABLE,header=T,sep=",")

tab$genome1 = do.call(rbind,strsplit(tab$Species.branch,"_"))[,2]
tab$genome2 = do.call(rbind,strsplit(tab$Species.branch,"_"))[,3]

#### loading tree ####
file = INPUT_TREE
tree <- read.tree(file)
dd = as.data.frame(fortify(tree))

write.table(dd,paste(OUT_PATH,"species_tree.tsv",sep="/"),quote=F,col.names=T,row.names=F,sep="\t")

node_tree = c()
for(i in 1:nrow(tab)){
node_tree[i] = findMRCA(tree,c(tab$genome1[i],tab$genome2[i]), type="node")
}

tab$node_tree = node_tree

write.table(tab,paste(OUT_PATH,"mapping_table.with_nodes.tsv",sep="/"),quote=F,col.names=T,row.names=F,sep="\t")
