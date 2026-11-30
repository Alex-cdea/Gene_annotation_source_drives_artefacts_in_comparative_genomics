#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)<=1) {
  stop("three arguments must be supplied (orhogroup input, unassigned gene input and output files).\n", call.=FALSE)
} 

INPUT = argument[1]
UN_GENES = argument[2]
OUTPUT = argument[3]

#### packages ####
pkg_to_install = c("ggplot2","aplot","viridis")

pkg_to_load = c(pkg_to_install)

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T,INSTALL_opts = '--no-lock')
  }
}

for(i in 1:length(pkg_to_load )){
  library(noquote(pkg_to_load[i]),character.only = TRUE)
}

#### loading ortho results ####
tab_main <- read.delim2(INPUT, header=TRUE, sep="\t")

unique_tab <- read.delim2(UN_GENES,header=T,sep="\t")


image_width=40
image_hight=30*ncol(tab_main[,-c(1,ncol(tab_main))])/100


tab_main = tab_main[,-ncol(tab_main)]

tab = tab_main

un_count_list=list()
for(i in colnames(unique_tab[,c(2:ncol(unique_tab))])){
un_count_list[[i]] = length(unique_tab[which(unique_tab[,i]!=""),i])
}

#head(tab)

for(i in 1:nrow(tab)){
  for(j in 2:ncol(tab)){
    if(tab[i,j]==0){
      tab[i,j] <- 0 
    }else{
      tab[i,j] <-1
    }
  }
}

#head(tab)

tab_main$percentage = (rowSums(tab[,-1]) * 100) / ncol(tab[,-1])

tab = tab_main

assembly_list = list()
for(k in 2:ncol(tab[,-ncol(tab)])){
name=colnames(tab)[k]
assembly_list[["tab"]][[name]] = tab[,c(k,ncol(tab))]
assembly_list[["tab"]][[name]] = assembly_list[["tab"]][[name]][which(assembly_list[["tab"]][[name]][,1]>1),]
sup75=sum(assembly_list[["tab"]][[name]][,1][which(assembly_list[["tab"]][[name]][,2]>75)])
sup50=sum(assembly_list[["tab"]][[name]][,1][which(assembly_list[["tab"]][[name]][,2]>50 & assembly_list[["tab"]][[name]][,2]<=75)])
sup25=sum(assembly_list[["tab"]][[name]][,1][which(assembly_list[["tab"]][[name]][,2]>25 & assembly_list[["tab"]][[name]][,2]<=50)])
inf25=sum(assembly_list[["tab"]][[name]][,1][which(assembly_list[["tab"]][[name]][,2]>((1*100)/ncol(tab[,-c(1,ncol(tab))])) & assembly_list[["tab"]][[name]][,2]<=25)])
spe=sum(assembly_list[["tab"]][[name]][,1][which(assembly_list[["tab"]][[name]][,2]==((1*100)/ncol(tab[,-c(1,ncol(tab))])))]) + un_count_list[[name]][]
assembly_list[["sum"]][[name]] = data.frame("portion"=c("specific","<25","25-50","50-75","75-100"),
"count"=c(spe,inf25,sup25,sup50,sup75),
"assembly"=rep(name,5))
}

portion_tab = do.call(rbind,assembly_list[["sum"]])



portion_tab$percentage = ((portion_tab[,2]*100)/max(portion_tab[,2]))

write.table(portion_tab, file = OUTPUT ,
quote=FALSE,col.names=TRUE,row.names=FALSE,sep="\t")

portion_tab$portion = factor(portion_tab$portion, 
						levels = c("specific","<25","25-50","50-75","75-100"))

ortho_plot <- ggplot(data=portion_tab,aes(x=assembly, y=count,fill=portion)) +
 geom_bar(stat="identity") +
 coord_flip() +
 scale_fill_viridis_d(option="H") +
 theme(panel.grid.major = element_blank(),
 panel.grid.minor = element_blank(),
 panel.background = element_blank(),
 axis.line = element_blank(),
 axis.title.x = element_blank(),
 axis.title.y = element_blank())

ortho_plot

ggsave(paste(dirname(OUTPUT),"orthology.png",sep="/"),
 width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()