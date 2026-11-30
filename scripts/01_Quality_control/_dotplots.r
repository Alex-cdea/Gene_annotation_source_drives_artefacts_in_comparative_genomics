# argument attribution
arguments = commandArgs(trailingOnly=TRUE)

if (length(arguments)==0) {
  stop("missing arguments.n", call.=FALSE)
}

IN_PAF=arguments[1]
OUT=dirname(IN_PAF)

#### packages ####
pkg_to_install = c("devtools")
github_pkg = c("dwinter/pafr")

pkg_to_load = c(pkg_to_install,basename(github_pkg))

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org",dependencies=T,INSTALL_opts = '--no-lock')
  }
}

for(i in 1:length(github_pkg)){
if(is.element(basename(github_pkg[i]), pkg) == FALSE){
devtools::install_github(github_pkg)
}
}

for(i in 1:length(pkg_to_load)){
  library(noquote(pkg_to_load[i]),character.only = TRUE)
}

#### starting ####

ali <- read_paf(IN_PAF)

png(filename=paste(OUT,"Dotplot.png",sep="/"),width = 20,height = 20,units = "cm", res=300)
dotplot(ali,dashes=F,alignment_colour = "red", order_by = "size",label_seqs = T)
dev.off()

dis <- ggplot(ali, aes(alen)) + 
    geom_histogram(colour="black", fill="steelblue", bins=20) + 
    theme_bw(base_size=16) + 
    ggtitle("Distribution of alignment lengths") +
    scale_x_log10("Alignment-length")

dis
ggsave(paste(OUT,"Distrib.png",sep="/"),
 width = 20, height = 15, units = "cm", limitsize = FALSE)
dev.off()

long_ali <- subset(ali, alen > 5e3)
long_ali
#plot_synteny(long_ali, q_chrom="Q_chr3", t_chrom="T_chr4", centre=TRUE)

png(filename=paste(OUT,"Coverageplot.png",sep="/"),width = 40,height = 30,units = "cm", res=300)
plot_coverage(long_ali, fill='qname') +
   scale_fill_brewer(palette="Set1")
dev.off()