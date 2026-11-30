# argument attribution
arguments = commandArgs(trailingOnly=TRUE)

if (length(arguments)==0) {
  stop("missing arguments.n", call.=FALSE)
}


go=arguments[1]
OUT=arguments[2]


#go="/lustre1/home/privman/alexandrac/DATA/04_GO_annotation/go_freq_perAssemly.tsv"
#OUT="/lustre1/home/privman/alexandrac/DATA/04_GO_annotation/"

#### packages ####
pkg_to_install = c("ggplot2","cowplot","aplot","viridis","ggalluvial","ggbeeswarm")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T,INSTALL_opts = '--no-lock')
  }
}

BiocManager::install("edgeR")
library(edgeR)

for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}
#### starting ####

tab = read.delim(go,header=T,sep="\t")

tab_go = na.omit(tab)

#to_remove=c("GCA_910591665.1_Ectemnius_continuus","GCA_944319695.1_Tiphia_femorata",
#"rd019t_Exoneurella_tridentata","rd011y_Metapolybia_cingulata")

#tab_go = tab_go[! tab_go[,2] %in% to_remove,]

go_list=list()
for(assembly in unique(tab_go[,2])){
go_list[[assembly]] = tab_go[tab_go[,2] %in% assembly,c(1,3)]
}

go_matrix = do.call(cbind,go_list)
go_matrix = go_matrix[,c(1,2,seq(4,ncol(go_matrix),2))]
colnames(go_matrix) = gsub(".Freq","",colnames(go_matrix))
rownames(go_matrix) = go_matrix[,1]

go_matrix = go_matrix[rowSums(go_matrix[,-1])>0,]

fam_supfam_tab=data.frame(colnames(go_matrix[,-1]))
fam_supfam_tab$fam = tab_go[,8][match(fam_supfam_tab[,1],tab_go[,2])]
fam_supfam_tab$supfam = tab_go[,9][match(fam_supfam_tab[,1],tab_go[,2])]

write.table(go_matrix,paste(OUT,"/go_matrix.tsv",sep=""),
col.names=T,row.names=F,quote=F,sep="\t")

for(taxlev in c("fam","supfam")){
dge <- DGEList(go_matrix[,-1], group =fam_supfam_tab[,c(taxlev)])
dge <- calcNormFactors(dge)
mm <- model.matrix( ~ group, data=dge$samples)
#keep.exprs <- filterByExpr(dge)
#dge.filtr <- dge[keep.exprs,]
mm <- model.matrix( ~ group, data=dge$samples)#dge.filtr
v <- voom(dge, design = mm, plot = FALSE)#dge.filtr
fit <- lmFit(v, mm)
fit <- eBayes(fit)

tt = topTable(fit,n=Inf)

mask <- tt$adj.P.Val < 0.01 &
        abs(tt[,c(1:length(unique(fam_supfam_tab[,c(taxlev)]))-1)]) > log2(1.5)
mask=mask[which(apply(mask, 1, any)),]
tt <- tt[rownames(mask) %in% rownames(tt),]


tab_go_fam = tab[tab[,1] %in% rownames(tt)[c(1:100)],]

if(taxlev == "fam"){
ggplot(tab_go_fam,aes(y=name,x=Freq,color=family)) +
geom_violin(trim=FALSE)
}else if(taxlev == "supfam"){
ggplot(tab_go_fam,aes(y=name,x=Freq,color=superfamily)) +
geom_violin(trim=FALSE)
}

ggsave(paste(OUT,"/",taxlev,"ily_godif.png",sep=""),
 width = 30, height = 100, units = "cm", limitsize = FALSE)

if(taxlev == "fam"){
tab_go_fam$assembly = factor(tab_go_fam$assembly,
levels= unique(tab_go_fam$assembly[order(tab_go_fam$family)]))
}else if(taxlev == "supfam"){
tab_go_fam$assembly = factor(tab_go_fam$assembly,
levels= unique(tab_go_fam$assembly[order(tab_go_fam$superfamily)]))
}
ggplot(tab_go_fam,aes(y=name,fill=log10(Freq),x=assembly)) +
geom_tile() +
theme(axis.text.x = element_text(angle=90)) +
scale_fill_viridis(na.value=viridis(1))

ggsave(paste(OUT,"/",taxlev,"ily_godif_heatmap.png",sep=""),
 width = 100, height = 50, units = "cm", limitsize = FALSE)

}
