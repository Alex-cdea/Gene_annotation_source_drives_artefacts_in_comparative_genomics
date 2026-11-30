#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("three arguments must be supplied (itree file, tab file with taxonomy for tree branches, tax level).\n", call.=FALSE)
} 

INPUT_TREE = argument[1]
INPUT_TAB = argument[2]
TAX_LEV =  argument[3]
TAX_LEV = as.numeric(TAX_LEV)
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

tab <- read.delim(INPUT_TAB,header=F,sep="\t")

tax_levels = cbind(levels(as.factor(tab[,TAX_LEV])),c(1:length(levels(as.factor(tab[,TAX_LEV])))))

tab$levels = tax_levels[,2][match(tab[,TAX_LEV],tax_levels[,1])]

tab$tree_lab = cbind(tree$tip.label,seq(1,length(tree$tip.label),1))[,2][match(tab[,1], cbind(tree$tip.label,seq(1,length(tree$tip.label),1))[,1])]

tree_tab = as.data.frame(cbind(tree$edge, tree$edge.length))
tree_tab$levels = tab$levels[match(tree_tab[,2],tab$tree_lab)]


res_tree=list()
for(k in 1:3){
tree_tab_list = list()
for(i in as.character(unique(tree_tab[,1]))){
tree_tab_list[[i]] = tree_tab[tree_tab[,1]==i,]
tree_tab_list[["levels"]][[i]] = unique(na.omit(tree_tab_list[[i]][,4]))[1]
}

tree_tab_list = data.frame("levels" = do.call(rbind,tree_tab_list[["levels"]]))
tree_tab_list$tree_lab = rownames(tree_tab_list)
tree_tab_list = tree_tab_list[,c(2,1)]

res_tree = rbind(tab[,c("tree_lab","levels")],tree_tab_list)

#tree_tab$levels2 = tree_tab_list[,2][match(tree_tab[,1],tree_tab_list[,1])]
tree_tab$levels = res_tree[,2][match(tree_tab[,2],res_tree[,1])]
#tree_tab$levels[is.na(tree_tab$levels)] <- 1
}


t = tree_tab[!tree_tab[,1] %in% tree_tab[,2],]
t_list=list()
for(i in as.character(unique(t[,1]))){
t_list[[i]] = t[t[,1]==i,][1,]
}

t_list = data.frame(do.call(rbind,t_list))
colnames(t_list)[c(1,2)] = colnames(tree_tab)[c(2,1)]

tree_tab = rbind(tree_tab,t_list)


node.label=tree_tab[order(tree_tab[,2]),][,4]
#plot(tree)
#nodelabels(text=node.label,node=tree_tab[order(tree_tab[,2]),][,2])

tree$node.label=node.label[-c(1:length(tree$tip.label))]
tree$tip.label=paste(tree$tip.label,node.label[c(1:length(tree$tip.label))],sep="|")

#plot(tree,show.node.label=T)

write.tree(tree,file=paste(OUT_PATH,"ultrametric_separate_lambda.treefile",sep="/"))