# argument attribution
arguments = commandArgs(trailingOnly=TRUE)

if (length(arguments)==0) {
  stop("missing arguments.n", call.=FALSE)
}

INPUT=arguments[1]
OUTPUT=arguments[2]
FAM=arguments[3]
#SIZE=arguments[4]

#### packages ####
pkg_to_install = c("ggplot2","cowplot","aplot","viridis","ggalluvial","dplyr","tidyverse",
"Rmisc","RColorBrewer")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T)
  }
}

for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}

#### starting ####

TE_tab = read.delim(INPUT, header=F,sep="\t")


if(FAM != '' || is.na(FAM) == FALSE){
fam_tab = read.delim(FAM, header=T,sep="\t")

colour_plot = data.frame("families" = unique(fam_tab$Superfamily_name),
                         "colours" = rainbow(length(unique(fam_tab$Superfamily_name)),
                                        s=1,v=0.7))

}

#if(SIZE != '' || is.na(SIZE) == FALSE){
#quast_tab = read.delim(SIZE, header=T,sep="\t")
#}

image_width=30
image_hight=30*length(unique(TE_tab[,5]))/100

#### TE summary ####

colnames(TE_tab)=c("TE_type","Number_of_elements","Coverage_in_bp","Percentage","Assembly")

TE_tab$Coverage_in_bp = as.integer(TE_tab$Coverage_in_bp)

TE_tab$TE_type = sub("Other.*","DNA transposons Other",TE_tab$TE_type)
TE_tab$Percentage = as.numeric(sub("%","",TE_tab$Percentage)) 

Retroelements_list = c("SINEs","LINEs","LTR elements") 
LINEs_list = c("Penelope","CRE/SLACS","L2/CR1/Rex","R1/LOA/Jockey","R2/R4/NeSL","RTE/Bov-B","L1/CIN4")
LTR_list = c("BEL/Pao","Ty1/Copia","Gypsy/DIRS1","Retroviral") 
DNA_transposon_list = c("hobo-Activator","Tc1-IS630-Pogo","En-Spm","MuDR-IS905","PiggyBac","Tourist/Harbinger","DNA transposons Other")
all_TE_list = c("Retroelements","DNA transposons","Rolling-circles","Unclassified")

## plotting Repeat percentage against genome
TE_tab_total = TE_tab[which(TE_tab$TE_type == "Total"),]
TE_tab_TotIR = TE_tab[which(TE_tab$TE_type == "Total interspersed repeats"),]

#if(SIZE != '' || is.na(SIZE) == FALSE){
#TE_tab_total$genome_size = quast_tab$`Total length`[match(TE_tab_total$Assembly,quast_tab$Assembly))
#}

if(FAM != '' || is.na(FAM) == FALSE){

TE_tab_total$species = sub(".*[0-9]._","",
                        sub(".*[0-9]_","",TE_tab_total$Assembly)) # sub("_.*","",)
TE_tab_total$genus = sub("_.*","",TE_tab_total$species)

TE_tab_total$family = fam_tab$Superfamily_name[match(TE_tab_total$genus,fam_tab$Genus_name)] #fam_tab$Genus_name

TE_tab_total = TE_tab_total[order(TE_tab_total$family),]

TE_tab_total$Assembly = factor(TE_tab_total$Assembly,
                            levels=unique(TE_tab_total$Assembly[order(TE_tab_total$family)]))

TE_tab_total$colours = colour_plot$colours[match(TE_tab_total$family,colour_plot$families)]
}

TE_plot_total <- ggplot(data=TE_tab_total,aes(x=Assembly, y=Percentage)) +
         geom_bar(stat="identity",fill="#660099") +
         geom_bar(data=TE_tab_TotIR, aes(x=Assembly, y=Percentage),
                  stat="identity",fill="#009999") +
         coord_flip() +
  geom_hline(yintercept=50,linewidth=.5, linetype="dashed", color = "red") +
  geom_hline(yintercept=100,linewidth=.5, linetype="dashed", color = "grey") +
  scale_y_continuous(limits=c(0,100)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank()) 


if(FAM != '' || is.na(FAM) == FALSE){

TE_plot_total <- TE_plot_total +
  theme(axis.text.y = element_text(colour = unique(TE_tab_total[,c("Assembly","colours")])[,2]))

}


TE_plot_total

ggsave(paste(dirname(OUTPUT),"Total_Repeats_summary.png",sep="/"),
       width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()

## TE summary
TE_list=list()
for(sp in unique(TE_tab$Assembly)){
  TE_list[["Retroelements"]][["nb"]][[sp]] = sum(TE_tab$Number_of_elements[TE_tab$TE_type %in% Retroelements_list & TE_tab$Assembly %in% sp])
  TE_list[["Retroelements"]][["length"]][[sp]] = sum(TE_tab$Coverage_in_bp[TE_tab$TE_type %in% Retroelements_list & TE_tab$Assembly %in% sp]) * 100 / TE_tab$Coverage_in_bp[TE_tab$TE_type %in% c("Total") & TE_tab$Assembly %in% sp]
  TE_list[["DNA_transposons"]][["nb"]][[sp]] = sum(TE_tab$Number_of_elements[TE_tab$TE_type %in% DNA_transposon_list & TE_tab$Assembly %in% sp])
  TE_list[["DNA_transposons"]][["length"]][[sp]] = sum(TE_tab$Coverage_in_bp[TE_tab$TE_type %in% DNA_transposon_list & TE_tab$Assembly %in% sp]) * 100 / TE_tab$Coverage_in_bp[TE_tab$TE_type %in% c("Total") & TE_tab$Assembly %in% sp]
  TE_list[["LINEs"]][["nb"]][[sp]] = sum(TE_tab$Number_of_elements[TE_tab$TE_type %in% LINEs_list & TE_tab$Assembly %in% sp])
  TE_list[["LINEs"]][["length"]][[sp]] = sum(TE_tab$Coverage_in_bp[TE_tab$TE_type %in% LINEs_list & TE_tab$Assembly %in% sp]) * 100 / TE_tab$Coverage_in_bp[TE_tab$TE_type %in% c("Total") & TE_tab$Assembly %in% sp]
  TE_list[["LTR"]][["nb"]][[sp]] = sum(TE_tab$Number_of_elements[TE_tab$TE_type %in% LTR_list & TE_tab$Assembly %in% sp])
  TE_list[["LTR"]][["length"]][[sp]] = sum(TE_tab$Coverage_in_bp[TE_tab$TE_type %in% LTR_list & TE_tab$Assembly %in% sp]) * 100 / TE_tab$Coverage_in_bp[TE_tab$TE_type %in% c("Total") & TE_tab$Assembly %in% sp]
  TE_list[["TE"]][["nb"]][[sp]] = TE_tab$Number_of_elements[TE_tab$TE_type %in% all_TE_list & TE_tab$Assembly %in% sp]
  TE_list[["TE"]][["length"]][[sp]] = sum(TE_tab$Coverage_in_bp[TE_tab$TE_type %in% all_TE_list & TE_tab$Assembly %in% sp]) * 100 / TE_tab$Coverage_in_bp[TE_tab$TE_type %in% c("Total") & TE_tab$Assembly %in% sp]
  TE_list[["LINEs Other"]][["nb"]][[sp]] = c("LINEs Other",TE_tab$Number_of_elements[which(TE_tab$TE_type =="LINEs" & TE_tab$Assembly == sp)] - TE_list[["LINEs"]][["nb"]][[sp]],sp)
  TE_list[["LINEs Other"]][["length"]][[sp]] = c("LINEs Other",TE_tab$Coverage_in_bp[which(TE_tab$TE_type =="LINEs" & TE_tab$Assembly == sp)] - TE_list[["LINEs"]][["length"]][[sp]],sp)
  TE_list[["LTR elements Other"]][["nb"]][[sp]] = c("LTR elements Other",TE_tab$Number_of_elements[which(TE_tab$TE_type =="LTR elements" & TE_tab$Assembly == sp)] - TE_list[["LTR"]][["nb"]][[sp]],sp)
  TE_list[["LTR elements Other"]][["length"]][[sp]] = c("LTR elements Other",TE_tab$Coverage_in_bp[which(TE_tab$TE_type =="LTR elements" & TE_tab$Assembly == sp)] - TE_list[["LTR"]][["length"]][[sp]],sp)
  TE_list[["DNA transposons Other"]][["nb"]][[sp]] = c("DNA transposons Other",(TE_tab$Number_of_elements[which(TE_tab$TE_type =="DNA transposons" & TE_tab$Assembly == sp)] - TE_list[["DNA_transposons"]][["nb"]][[sp]]) + 
TE_tab$Number_of_elements[which(TE_tab$TE_type =="DNA transposons Other" & TE_tab$Assembly == sp)],sp)
TE_list[["DNA transposons Other"]][["length"]][[sp]] = c("DNA transposons Other",(TE_tab$Coverage_in_bp[which(TE_tab$TE_type =="DNA transposons" & TE_tab$Assembly == sp)] - TE_list[["DNA_transposons"]][["length"]][[sp]]) + 
TE_tab$Coverage_in_bp[which(TE_tab$TE_type =="DNA transposons Other" & TE_tab$Assembly == sp)],sp)
}

Other_tab_nb = rbind(do.call(rbind, TE_list[["LINEs Other"]][["nb"]]),
      do.call(rbind, TE_list[["LTR elements Other"]][["nb"]]),
      do.call(rbind, TE_list[["DNA transposons Other"]])[["nb"]])

TE_tab_count = TE_tab[! TE_tab$TE_type %in% c("DNA transposons Other"),c(1,2,5)]
colnames(Other_tab_nb)=colnames(TE_tab_count)

TE_tab_count = rbind(TE_tab_count,Other_tab_nb)

Other_tab_lg = rbind(do.call(rbind, TE_list[["LINEs Other"]][["length"]]),
      do.call(rbind, TE_list[["LTR elements Other"]][["length"]]),
      do.call(rbind, TE_list[["DNA transposons Other"]])[["length"]])

TE_tab_length = TE_tab[! TE_tab$TE_type %in% c("DNA transposons Other"),c(1,3,5)]
colnames(Other_tab_lg)=colnames(TE_tab_length)

TE_tab_length = rbind(TE_tab_length,Other_tab_lg) 

LINEs_list_c = c(LINEs_list,"LINEs Other")
LTR_list_c = c(LTR_list,"LTR elements Other")
DNA_transposon_list_c = c(DNA_transposon_list,"Rolling-circles")

my_palette = data.frame("TE_type" = c("SINEs",LINEs_list_c,LTR_list_c,DNA_transposon_list_c,"Unclassified"),
                       "colour" = c("#FF6666",brewer.pal(n = length(LINEs_list_c), name = "YlOrRd"),
                                  brewer.pal(n = length(LTR_list_c) + 1, name = "Greens")[-1],
                                  brewer.pal(n = length(DNA_transposon_list_c) + 1, name = "Blues")[-1],"#CCCCCC") )
## colour test
plot_test <- qplot(x=1:nrow(my_palette), y = 1, fill=factor(1:nrow(my_palette)), geom="tile") +
  scale_fill_manual(values =my_palette$colour) +
  theme_void()+
  theme(legend.position="none")


TE_tab_detailled=TE_tab_count[TE_tab_count$TE_type %in% my_palette$TE_type,]

for(sp in unique(TE_tab_detailled$Assembly)){
  TE_list[["Total"]][[sp]] = sum(as.integer(TE_tab_detailled$Number_of_elements[which(TE_tab_detailled$Assembly==sp)]))
  TE_list[["Percentage"]][[sp]] = as.integer(TE_tab_detailled$Number_of_elements[which(TE_tab_detailled$Assembly==sp)]) / as.integer(TE_list[["Total"]][[sp]]) * 100
  }

#TE_tab_detailled$Percentage = unlist(TE_list[["Percentage"]])

TE_tab_detailled$TE_type = factor(TE_tab_detailled$TE_type,
                                  levels=rev(my_palette$TE_type))


if(FAM != '' || is.na(FAM) == FALSE){

TE_tab_detailled$species = sub(".*[0-9]._","",
                        sub(".*[0-9]_","",TE_tab_detailled$Assembly))
TE_tab_detailled$genus = sub("_.*","",TE_tab_detailled$species)

TE_tab_detailled$family = fam_tab$Superfamily_name[match(TE_tab_detailled$genus,fam_tab$Genus_name)]

TE_tab_detailled = TE_tab_detailled[order(TE_tab_detailled$family),]

TE_tab_detailled$Assembly = factor(TE_tab_detailled$Assembly,
                            levels=unique(TE_tab_detailled$Assembly[order(TE_tab_detailled$family)]))

TE_tab_detailled$colours = colour_plot$colours[match(TE_tab_detailled$family,colour_plot$families)]
}

TE_plot_det <- ggplot(data=TE_tab_detailled,aes(x=Assembly, y=as.integer(Number_of_elements), fill=TE_type)) +
  geom_bar(stat="identity",position="fill") +
  coord_flip() +
  #scale_color_viridis(direction=-1, discrete = TRUE, option = "A")+ scale_fill_viridis(direction=-1, discrete = TRUE, option = "A") +
  scale_color_manual(values = rev(my_palette$colour)) +
  scale_fill_manual(values = rev(my_palette$colour)) +
    guides(fill = guide_legend(reverse=T))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())

if(FAM != '' || is.na(FAM) == FALSE){

TE_plot_det <- TE_plot_det +
  theme(axis.text.y = element_text(colour = unique(TE_tab_detailled[,c("Assembly","colours")])[,2]))

}

TE_plot_det
ggsave(paste(dirname(OUTPUT),"Detailled_TE_summary.png",sep="/"),
         width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()
# coverage plot
TE_tab_cov=TE_tab_length[TE_tab_length$TE_type %in% my_palette$TE_type,]

for(sp in unique(TE_tab_cov$Assembly)){
  TE_list[["Total"]][[sp]] = sum(as.integer(TE_tab_cov$Coverage_in_bp[which(TE_tab_cov$Assembly==sp)]))
  TE_list[["Percentage"]][[sp]] = as.integer(TE_tab_detailled$Coverage_in_bp[which(TE_tab_detailled$Assembly==sp)]) / as.integer(TE_list[["Total"]][[sp]]) * 100
  }


TE_tab_cov$TE_type = factor(TE_tab_cov$TE_type,
                                  levels=rev(my_palette$TE_type))
if(FAM != '' || is.na(FAM) == FALSE){

TE_tab_cov$species = sub(".*[0-9]._","",
                        sub(".*[0-9]_","",TE_tab_cov$Assembly))
TE_tab_cov$genus = sub("_.*","",TE_tab_cov$species)

TE_tab_cov$family = fam_tab$Superfamily_name[match(TE_tab_cov$genus,fam_tab$Genus_name)]

TE_tab_cov = TE_tab_cov[order(TE_tab_cov$family),]

TE_tab_cov$Assembly = factor(TE_tab_cov$Assembly,
                            levels=unique(TE_tab_cov$Assembly[order(TE_tab_cov$family)]))

TE_tab_cov$colours = colour_plot$colours[match(TE_tab_cov$family,colour_plot$families)]
}

TE_plot_cov <- ggplot(data=TE_tab_cov,aes(x=Assembly, y=as.integer(Coverage_in_bp), fill=TE_type)) +
  geom_bar(stat="identity",position="fill") +
  coord_flip() +
  #scale_color_viridis(direction=-1, discrete = TRUE, option = "A")+ scale_fill_viridis(direction=-1, discrete = TRUE, option = "A") +
  scale_color_manual(values = rev(my_palette$colour)) +
  scale_fill_manual(values = rev(my_palette$colour)) +
 # scale_y_continuous(limits=c(0,100)) +
    guides(fill = guide_legend(reverse=T))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())

if(FAM != '' || is.na(FAM) == FALSE){

TE_plot_cov <- TE_plot_cov +
  theme(axis.text.y = element_text(colour = unique(TE_tab_cov[,c("Assembly","colours")])[,2]))

}

TE_plot_cov
ggsave(paste(dirname(OUTPUT),"Coverage_TE_summary.png",sep="/"),
         width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()
# final plot


TE_plot_det <- TE_plot_det + theme(axis.text.y = element_blank(),
                    axis.ticks.y = element_blank())

TE_plot_cov <- TE_plot_cov + theme(axis.text.y = element_blank(),
                    axis.ticks.y = element_blank())
  
TE_plot_cov %>% insert_left(TE_plot_det) %>% insert_left(TE_plot_total)

ggsave(OUTPUT,
       width = image_width, height = image_hight, units = "cm", limitsize = FALSE)
dev.off()
