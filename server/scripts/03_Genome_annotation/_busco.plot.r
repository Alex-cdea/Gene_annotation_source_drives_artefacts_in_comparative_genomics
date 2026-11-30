# argument attribution
arguments = commandArgs(trailingOnly=TRUE)

if (length(arguments)==0) {
  stop("missing arguments.n", call.=FALSE)
}


INPUT=arguments[1]
OUT=dirname(INPUT)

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

buscop_tab = read.delim(INPUT, header=F,sep="\t")

image_width=40
image_hight=30*length(unique(buscop_tab[,4]))/100

my_palette = c("aliceblue","#33CC99","#FF9933","#006666")


#### busco proteome ####
colnames(buscop_tab)=c("Number of BUSCO","Type of BUSCO","Total number of BUSCO in database","Dataset")
buscop_tab$`Percentage of BUSCO`=(buscop_tab$`Number of BUSCO`*100)/buscop_tab$`Total number of BUSCO in database`

buscop_tab$`Type of BUSCO` = sub(".*\\(","",
 sub("\\).*","",buscop_tab$`Type of BUSCO`))

length(unique(buscop_tab$Dataset))

buscop_tab$`Type of BUSCO` = factor(buscop_tab$`Type of BUSCO`,
 levels=c("S","D","F","M"))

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


#buscop_plotL <- ggplot(data=buscop_tab,aes(x=Dataset, y=`Percentage of BUSCO`,fill=`Type of BUSCO`)) +
#  geom_bar(stat="identity") +
#  coord_flip() +
#  scale_color_manual(values = my_palette) +
#  scale_fill_manual(values = my_palette) +
#  geom_hline(yintercept=50,linewidth=.5, linetype="dashed", color = "grey") +
#  geom_hline(yintercept=100,linewidth=.5, linetype="dashed", color = "black") +
#  theme(panel.grid.major = element_blank(),
#        panel.grid.minor = element_blank(),
#        panel.background = element_blank(),
#        axis.line = element_blank(),
#        axis.title.x = element_blank(),
#        axis.title.y = element_blank(),
#        axis.text.y = element_blank(),
#        axis.ticks.y = element_blank())

buscop_plot
ggsave(paste(OUT,"busco_proteome_summary.png",sep="/"),
 width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()
