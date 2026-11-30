arguments = commandArgs(trailingOnly=TRUE)

if (length(arguments)==0) {
  stop("missing arguments (path/input_file path/output_file cut_off_value).n", call.=FALSE)
}

input=arguments[1]
output=arguments[2]
cut_off=arguments[3]

fai_file <- read.table(input, header=FALSE, stringsAsFactors=FALSE)

cut_off = as.integer(cut_off)
str(cut_off)
str(fai_file)

start=list()
end=list()
contig=list()
for(i in 1:nrow(fai_file)){
if(fai_file[i,2] > cut_off){
start[[i]] <- format(seq(1, fai_file[i,2],by=cut_off), scientific=FALSE)
end[[i]] <- format(unique(c(seq(cut_off, fai_file[i,2], by=cut_off),fai_file[i,2])), scientific=FALSE)
contig[[i]] <- rep(fai_file[i,1], length(start[[i]]))
} else {
start[[i]] <- format(c(1), scientific=FALSE)
end[[i]] <- format(c(fai_file[i,2]), scientific=FALSE)
contig[[i]] <- fai_file[i,1]
}
}

tab_bed <- cbind(unlist(contig),unlist(start),unlist(end))
tab_bed[,2] = as.integer(tab_bed[,2]) ; tab_bed[,3] = as.integer(tab_bed[,3])
str(tab_bed)
to_save = tab_bed

write.table(to_save, file=output, sep="\t", quote=FALSE, col.names=FALSE, row.names=FALSE)
