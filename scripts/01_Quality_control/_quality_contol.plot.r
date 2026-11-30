# argument attribution
arguments = commandArgs(trailingOnly=TRUE)

if (length(arguments)==0) {
  stop("missing arguments.n", call.=FALSE)
}

GFF_STAT=arguments[1]
QUAST_STAT=arguments[2]
BUSCO_G=arguments[3]
BUSCO_P=arguments[4]
INDEX=arguments[5]
OUT=arguments[6]
FAM=arguments[7]

#### packages ####
pkg_to_install = c("ggplot2","cowplot","aplot","viridis","ggalluvial","dplyr","tidyverse",
"Rmisc","ape")
bioconducteur_pkg = c("treeio","ggtree")

pkg_to_load = c(pkg_to_install,bioconducteur_pkg)

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T,INSTALL_opts = '--no-lock')
  }
}


if(is.element("BiocManager", pkg) == FALSE){
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
}
for(i in 1:length(bioconducteur_pkg)){
if(is.element(bioconducteur_pkg[i], pkg) == FALSE){
BiocManager::install(bioconducteur_pkg[i],force=T)
}
}

for(i in 1:length(pkg_to_load )){
  library(noquote(pkg_to_load[i]),character.only = TRUE)
}

#### starting ####

gff_tab = read.delim(GFF_STAT, header=F,sep="\t")
quast_tab = read.delim(QUAST_STAT, header=T,sep="\t")
buscog_tab = read.delim(BUSCO_G, header=F,sep="\t")
buscop_tab = read.delim(BUSCO_P, header=F,sep="\t")
index_tab = read.delim(INDEX, header=F,sep="\t")

list_species = data.frame("species" = sub(".*[0-9]._","",
							sub(".*[0-9]_","",quast_tab$Assembly)),
							"Assembly" = sub("(.*[0-9])_.*","\\1",
							sub("(.*[0-9].)_.*","\\1",quast_tab$Assembly)))
list_species$Assembly_sp = paste(list_species$Assembly,list_species$species,sep="_")
list_species$species = sub("(.[a-z]+_[a-z]+)_.*","\\1",list_species$species)

if(FAM != '' || is.na(FAM) == FALSE){
fam_tab = read.delim(FAM, header=T,sep="\t")

colour_plot = data.frame("families" = unique(fam_tab$Superfamily_name),
                         "colours" = rainbow(length(unique(fam_tab$Superfamily_name)),
					s=1,v=0.7))

}


image_width=40
image_hight=30*length(unique(quast_tab[-1,1]))/100

my_palette = c("aliceblue","#33CC99","#FF9933","#006666")

#### functions

convert_trees <- function(in_tree, out_tree,support) {
  input <- readLines(in_tree)
  output <- file(out_tree, "w")
  
  cat("#nexus\nBEGIN TREES;\n", file=output)
  
  for (line in input) {
    line <- gsub("^\\(", "TREE TAXONOMY = [&R] \\(", line)
    
    if(support == "2"){
      line <- gsub("\\)([0-9])", ")[&SH-aLRT=\\1", line)
      line <- gsub("/", ",Bootstrap=", line)
      line <- gsub("\\|;", ");", line)
      line <- gsub("Bootstrap=([0-9]+):", "Bootstrap=\\1]:", line)
    } else if(support=="1"){
      line <- gsub("\\)([0-9])", ")[&Bootstrap=\\1", line)
      line <- gsub("Bootstrap=([0-9]+):", "Bootstrap=\\1]:", line)
    } else if(support=="1b"){
      line <- gsub("\\)([0-9])", ")[&Bootstrap=\\1", line)
      line <- gsub("Bootstrap=([0-9]\\.[0-9]+):", "Bootstrap=\\1]:", line)
    } else if(support=="0"){
      line <- gsub("\\)([0-9])", ")[&Bootstrap=\\1", line)
      line <- gsub("Bootstrap=([0-9]\\.[0-9]+)", "Bootstrap=\\1]", line)
    } else if(support=="3"){
      line <- gsub("\\)([A-Z][a-z]+):", ")[&Taxa=\\1]:", line)
      #line <- gsub("\\)([A-Z][a-z]+):", "):", line)
    }
    
    cat(line, "\n", file=output)
  }
  
  cat("END;\n", file=output)
  close(output)
}


## tree taxonomy
genome_tax = list_species

genome_tax$Genus = sub("_.*","",sub(".*[0-9]_","",sub(".*[0-9]\\._","",genome_tax[,1])))

for(i in 1:ncol(fam_tab[,-c(1,2,3)])){
genome_tax[,c(colnames(fam_tab)[(i+3)])] = fam_tab[,(i+3)][match(genome_tax$Genus,fam_tab[,3])]
}

#genome_tax$Family = fam_tab$Family_name[match(genome_tax$Genus,fam_tab$Genus_name)]
#genome_tax$Superfamily = fam_tab$Superfamily_name[match(genome_tax$Genus,fam_tab$Genus_name)]
#genome_tax$Infreorder = fam_tab$Infraorder_name[match(genome_tax$Genus,fam_tab$Genus_name)]
#genome_tax$Suborder = fam_tab$Suborder_name[match(genome_tax$Genus,fam_tab$Genus_name)]
#genome_tax$Order = fam_tab$Order_name[match(genome_tax$Genus,fam_tab$Genus_name)]
#genome_tax$Class =  fam_tab$Class_name[match(genome_tax$Genus,fam_tab$Genus_name)]

frm <- as.formula(paste("~",paste(rev(colnames(genome_tax)[c(2:ncol(genome_tax))]),collapse="/"),sep=""))

genome_tax_g = genome_tax[genome_tax$Assembly_sp %in% buscog_tab[,4],]

genome_tax_g<-as.data.frame(unclass(genome_tax_g),stringsAsFactors=TRUE)
#str(genome_tax)

write.table(genome_tax_g,paste(OUT,"genome_taxonomy_complete.tsv",sep="/"),col.names = T,
            row.names = F,sep="\t",quote = F)

tr <- as.phylo(frm, data = genome_tax_g, collapse=FALSE)
tr$edge.length <- rep(1, nrow(tr$edge))
plot(tr, show.node.label=TRUE)

Nnode(tr)

tr_dis_matrix<-cophenetic(tr)

write.tree(tr, file = paste(OUT,"genome_tree_g.treefile",sep="/"))

convert_trees(paste(OUT,"genome_tree_g.treefile",sep="/"), paste(OUT,"genome_tree_g.nexus",sep="/"),3)

tree_g <- read.beast(paste(OUT,"genome_tree_g.nexus",sep="/"))
tree_plot_g <- ggtree(tree_g) + 
  geom_tiplab(align=TRUE,linetype='dotted', linesize=0.05,offset = 0.17,
              fontface=1,size=2,lineheight=4) +
  theme_tree2() +
  hexpand(0.5) 

#tree_plot

#### gff stats ####
colnames(gff_tab)=c("Model type","Value Type","Value","Dataset")

#### quast ####
colnames(quast_tab) = sub(" $","",
 gsub("\\.+"," ",colnames(quast_tab)))

quast_tab$GC_length = (quast_tab$`Total length` * (quast_tab$GC/100))

if(FAM != '' || is.na(FAM) == FALSE){

quast_tab$species = sub("(.[a-z]+_[a-z]_.*)","\\1",
					   sub(".*[0-9]._","",
                        sub(".*[0-9]_","",quast_tab$Assembly)))
						
quast_tab$genus = sub("_.*","",quast_tab$species)

quast_tab$family = fam_tab$Superfamily_name[match(quast_tab$genus,fam_tab$Genus_name)]

quast_tab = quast_tab[order(quast_tab$family),]

quast_tab$Assembly = factor(quast_tab$Assembly,
                            levels=quast_tab$Assembly[order(quast_tab$family)])

quast_tab$colours = colour_plot$colours[match(quast_tab$family,colour_plot$families)]
}

quast_plot <- ggplot(data=quast_tab,aes(x=Assembly, y=`Total length`,fill=log10(`N50`))) +
 geom_bar(stat="identity") +
 scale_fill_viridis_c(direction = -1,option = "D") +
 geom_bar(data=quast_tab,aes(x=Assembly, y=GC_length),
 stat="identity",fill="red",alpha=.7) +
 coord_flip() +
 theme(panel.grid.major = element_blank(),
 panel.grid.minor = element_blank(),
 panel.background = element_blank(),
 axis.line = element_blank())

quast_plotL <- ggplot(data=quast_tab,aes(x=Assembly, y=`Total length`,fill=log10(`N50`))) +
  geom_bar(stat="identity") +
  scale_fill_viridis_c(direction = -1,option = "D") +
  geom_bar(data=quast_tab,aes(x=Assembly, y=GC_length),
           stat="identity",fill="red",alpha=.7) +
  coord_flip() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())


if(FAM != '' || is.na(FAM) == FALSE){

quast_plot <- quast_plot +
  theme(axis.text.y = element_text(colour = quast_tab$colours))

}


quast_plot
ggsave(paste(dirname(QUAST_STAT),"quast_summary.png",sep="/"),
 width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()

#### Indexes ####
index_res <- function(){
sp_string=unique(index_tab[,6])

sp_list=list()
for(species in sp_string){
sp_list[["tab"]][[species]] = index_tab[which(index_tab[,6]==species),]
sp_list[["tab"]][[species]] = sp_list[["tab"]][[species]][order(sp_list[["tab"]][[species]][,2],decreasing=T),]
scaffold_order=sp_list[["tab"]][[species]][,1][order(sp_list[["tab"]][[species]][,2],decreasing=T)]
sp_list[["tab"]][[species]][,1] = factor(sp_list[["tab"]][[species]][,1],
 levels=scaffold_order)

sp_list[["N50"]][[species]] = quast_tab[which(quast_tab$Assembly==species),]
sp_list[["N50_scaffold"]][[species]] = sp_list[["tab"]][[species]][,1][which(sp_list[["tab"]][[species]][,2]==sp_list[["N50"]][[species]][,"N50"])]

sp_list[["tab_50"]][[species]] = sp_list[["tab"]][[species]][c(1:50),]
scaffold_order_50=sp_list[["tab_50"]][[species]][,1][order(sp_list[["tab_50"]][[species]][,2],decreasing=T)]
sp_list[["tab_50"]][[species]][,1] = factor(sp_list[["tab_50"]][[species]][,1],
 levels=scaffold_order_50)
 
sp_list[["plot"]][[species]] = ggplot(sp_list[["tab"]][[species]],aes(x=V1,y=V2,group=V6)) +
# geom_bar(stat="identity") +
 geom_line() +
 geom_area(fill="#339999",alpha=.5) +
 geom_vline(xintercept = sp_list[["N50_scaffold"]][[species]],
 color ="red", linewidth=0.5,linetype = "dashed") +
 ylab(species) +
 theme(panel.grid.major = element_blank(),
 panel.grid.minor = element_blank(),
 panel.background = element_blank(),
 axis.line = element_blank(),
 axis.title.x = element_blank(),
# axis.title.y = element_blank(),
 axis.text.x = element_blank(),
 axis.ticks.x = element_blank())

sp_list[["plot_50"]][[species]] = ggplot(sp_list[["tab_50"]][[species]],aes(x=V1,y=V2,group=V6)) +
 geom_line() +
 geom_area(fill="#FF6666",alpha=.5) +
 geom_vline(xintercept = sp_list[["N50_scaffold"]][[species]],
 color ="red", linewidth=0.5,linetype = "dashed") +
# ylab(species) +
 theme(panel.grid.major = element_blank(),
 panel.grid.minor = element_blank(),
 panel.background = element_blank(),
 axis.line = element_blank(),
 axis.title.x = element_blank(),
 axis.title.y = element_blank(),
 axis.text.x = element_blank(),
 axis.ticks.x = element_blank())
}

#index_plot_scaff = cowplot::plot_grid(plotlist=sp_list[["plot"]], nrow=length(sp_string))
#index_plot_50 = cowplot::plot_grid(sp_list[["plot_50"]], nrow=length(sp_string))
#index_plot_scaff = multiplot(plotlist=sp_list[["plot"]])
#index_plot_50 = multiplot(plotlist=sp_list[["plot_50"]])
#cowplot::plot_grid(index_plot_scaff,index_plot_50, ncol=2)

plot_list=list()
for(species in sp_string){
list_name_plot=paste(species,"plot",sep="_")
list_name_plot_50=paste(species,"plot_50",sep="_")
plot_list[[list_name_plot]] = sp_list[["plot"]][[species]]
plot_list[[list_name_plot_50]] = sp_list[["plot_50"]][[species]]
}

index_plot_scaff = cowplot::plot_grid(plotlist=plot_list)
index_plot_scaff

ggsave(paste(dirname(INDEX),"index_summary.png",sep="/"),
 width = image_width*5, height = image_hight*5, units = "cm", limitsize = FALSE)
dev.off()
}
#### busco genome ####
colnames(buscog_tab)=c("Number of BUSCO","Type of BUSCO","Total number of BUSCO in database","Dataset")
buscog_tab$`Percentage of BUSCO`=(buscog_tab$`Number of BUSCO`*100)/buscog_tab$`Total number of BUSCO in database`

buscog_tab$`Type of BUSCO` = sub(".*\\(","",
 sub("\\).*","",buscog_tab$`Type of BUSCO`))

length(unique(buscog_tab$Dataset))

buscog_tab$`Type of BUSCO` = factor(buscog_tab$`Type of BUSCO`,
 levels=c("S","D","F","M"))

if(FAM != '' || is.na(FAM) == FALSE){
buscog_tab$species = sub("(.[a-z]+_[a-z]_.*)","\\1",
						sub(".*[0-9]._","",
                        sub(".*[0-9]_","",buscog_tab$Dataset)))
buscog_tab$genus = sub("_.*","",buscog_tab$species)

buscog_tab$family = fam_tab$Superfamily_name[match(buscog_tab$genus,fam_tab$Genus_name)]

buscog_tab = buscog_tab[order(buscog_tab$family),]

buscog_tab$Dataset = factor(buscog_tab$Dataset,
                            levels=unique(buscog_tab$Dataset[order(buscog_tab$family)]))

buscog_tab$colours = colour_plot$colours[match(buscog_tab$family,colour_plot$families)]
}

buscog_plot <- ggplot(data=buscog_tab,aes(x=Dataset, y=`Percentage of BUSCO`,fill=`Type of BUSCO`)) +
 geom_bar(stat="identity") +
 coord_flip() +
 #scale_color_viridis(discrete = TRUE, option = "D")+
 #scale_fill_viridis(discrete = TRUE) +
 scale_color_manual(values = my_palette) +
 scale_fill_manual(values = my_palette) +
 geom_hline(yintercept=50,linewidth=1, linetype="dashed", color = "grey") +
 geom_hline(yintercept=100,linewidth=1, linetype="dashed", color = "black") +
 theme(panel.grid.major = element_blank(),
 panel.grid.minor = element_blank(),
 panel.background = element_blank(),
 axis.line = element_blank(),
 axis.title.x = element_blank(),
 axis.title.y = element_blank())

#ggplot(buscog_tab,aes(x = Dataset, y = `Percentage of BUSCO`, fill = `Type of BUSCO`)) +
#scale_fill_viridis_d(direction = -1,option = "A", alpha = .8) +
#geom_alluvium(aes(alluvium = `Type of BUSCO`), alpha = 1,color="white") +
#coord_flip() +
#theme(panel.grid.major = element_blank(),
#panel.grid.minor = element_blank(),
#panel.background = element_blank(),
#axis.line = element_blank(),
#axis.title.x = element_blank(),
#axis.title.y = element_blank(),
#axis.text.y = element_blank(),
#axis.ticks.y = element_blank())


buscog_plotL <- ggplot(data=buscog_tab,aes(x=Dataset, y=`Percentage of BUSCO`,fill=`Type of BUSCO`)) +
  geom_bar(stat="identity") +
  coord_flip() +
  scale_color_manual(values = my_palette) +
  scale_fill_manual(values = my_palette) +
  geom_hline(yintercept=50,linewidth=.5, linetype="dashed", color = "grey") +
  geom_hline(yintercept=100,linewidth=.5, linetype="dashed", color = "black") +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())


if(FAM != '' || is.na(FAM) == FALSE){

buscog_plot <- buscog_plot +
  theme(axis.text.y = element_text(colour = unique(buscog_tab[,c("Dataset","colours")])[,2]))

}


buscog_plot
ggsave(paste(dirname(BUSCO_G),"busco_genome_summary.png",sep="/"),
 width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()

#### busco proteome ####
colnames(buscop_tab)=c("Number of BUSCO","Type of BUSCO","Total number of BUSCO in database","Dataset")
buscop_tab$`Percentage of BUSCO`=(buscop_tab$`Number of BUSCO`*100)/buscop_tab$`Total number of BUSCO in database`

buscop_tab$`Type of BUSCO` = sub(".*\\(","",
 sub("\\).*","",buscop_tab$`Type of BUSCO`))

length(unique(buscop_tab$Dataset))

buscop_tab$`Type of BUSCO` = factor(buscop_tab$`Type of BUSCO`,
 levels=c("S","D","F","M"))

if(FAM != '' || is.na(FAM) == FALSE){

buscop_tab$species = sub("(.[a-z]+_[a-z]_.*)","\\1",
						sub(".*[0-9]._","",
                        sub(".*[0-9]_","",buscop_tab$Dataset)))
buscop_tab$genus = sub("_.*","",buscop_tab$species)

buscop_tab$family = fam_tab$Superfamily_name[match(buscop_tab$genus,fam_tab$Genus_name)]

buscop_tab = buscop_tab[order(buscop_tab$family),]

buscop_tab$Dataset = factor(buscop_tab$Dataset,
                            levels=unique(buscop_tab$Dataset[order(buscop_tab$family)]))

buscop_tab$colours = colour_plot$colours[match(buscop_tab$family,colour_plot$families)]
}

buscop_plot <- ggplot(data=buscop_tab,aes(x=Dataset, y=`Percentage of BUSCO`,fill=`Type of BUSCO`)) +
 geom_bar(stat="identity") +
 #geom_area(data=buscop_tab,aes(group=`Type of BUSCO`,fill=`Type of BUSCO`),
 #alpha=0.5) +
 #stat_smooth(data=buscop_tab,aes(colour=`Type of BUSCO`,group=`Type of BUSCO`,fill=`Type of BUSCO`),
 #geom = 'area', method = 'loess', span = 1/20,
 #alpha = 1/2,position = "stack") +
 coord_flip() +
 #scale_color_viridis(direction=-1, discrete = TRUE, option = "A")+
 #scale_fill_viridis(direction=-1, discrete = TRUE, option = "A") +
 scale_color_manual(values = my_palette) +
 scale_fill_manual(values = my_palette) +
 geom_hline(yintercept=50,linewidth=1, linetype="dashed", color = "grey") +
 geom_hline(yintercept=100,linewidth=1, linetype="dashed", color = "black") +
 theme(panel.grid.major = element_blank(),
 panel.grid.minor = element_blank(),
 panel.background = element_blank(),
 axis.line = element_blank(),
 axis.title.x = element_blank(),
 axis.title.y = element_blank())

#ggplot(buscop_tab,aes(x = Dataset, y = `Percentage of BUSCO`, fill = `Type of BUSCO`)) +
#scale_fill_viridis_d(direction = -1,option = "A", alpha = .8) +
#geom_alluvium(aes(alluvium = `Type of BUSCO`), alpha = 1,color="white") +
#coord_flip() +
#theme(panel.grid.major = element_blank(),
#panel.grid.minor = element_blank(),
#panel.background = element_blank(),
#axis.line = element_blank(),
#axis.title.x = element_blank(),
#axis.title.y = element_blank(),
#axis.text.y = element_blank(),
#axis.ticks.y = element_blank())


buscop_plotL <- ggplot(data=buscop_tab,aes(x=Dataset, y=`Percentage of BUSCO`,fill=`Type of BUSCO`)) +
  geom_bar(stat="identity") +
  coord_flip() +
  scale_color_manual(values = my_palette) +
  scale_fill_manual(values = my_palette) +
  geom_hline(yintercept=50,linewidth=.5, linetype="dashed", color = "grey") +
  geom_hline(yintercept=100,linewidth=.5, linetype="dashed", color = "black") +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

if(FAM != '' || is.na(FAM) == FALSE){

buscop_plot <- buscop_plot +
  theme(axis.text.y = element_text(colour = unique(buscop_tab[,c("Dataset","colours")])[,2]))

}


buscop_plot
ggsave(paste(dirname(BUSCO_P),"busco_proteome_summary.png",sep="/"),
 width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()

#### Plot layout ####

if(FAM != '' || is.na(FAM) == FALSE){
#quast_tab_shared = quast_tab[quast_tab$Assembly %in% buscog_tab$Dataset & quast_tab$Assembly %in% buscop_tab$Dataset,] 

dd = as.data.frame(cbind(tree_plot_g$data$y,tree_plot_g$data$label))
dd[,1] = as.numeric(dd[,1])
dd = na.omit(dd[order(dd[,1],decreasing=F),])
order_plot = dd[,2]

quast_plotL <- quast_plotL +
  theme(axis.text.y = element_text(colour = quast_tab$colours[match(order_plot,quast_tab$Assembly)]))
}

#cowplot::plot_grid(quast_plotL,buscog_plotL,buscop_plotL, ncol=3)
buscop_plotL %>% insert_left(buscog_plotL) %>% insert_left(quast_plotL)

ggsave(paste(OUT,"QC_summary_with_proteomes.png",sep="/"),
 width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()

tree_plot_g <- ggtree(tree_g) + 
  theme_tree2()

buscog_plotL %>% insert_left(quast_plotL) %>% insert_left(tree_plot_g)


ggsave(paste(OUT,"QC_summary.png",sep="/"),
 width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()
