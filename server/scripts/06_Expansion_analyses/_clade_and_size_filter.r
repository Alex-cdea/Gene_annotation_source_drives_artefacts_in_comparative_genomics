#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("Four arguments must be supplied.\n", call.=FALSE)
} 

INPUT = argument[1]
MAX_SIZE = as.numeric(argument[2])
MIN_CLADE = as.numeric(argument[3])
MAX_DIFF_SIZE = as.numeric(argument[4])
#MAX_SD = argument[4]
OUT_PATH = dirname(INPUT)

### starting


tab <- read.delim2(INPUT, header=TRUE, sep="\t")

num_col = ncol(tab)

tab_filter1 = tab[! apply(tab[,c(3:num_col)],1,function(x) any(x > MAX_SIZE)),]


tab_filter2 = tab_filter1[! apply(tab_filter1[,c(3:num_col)],1,function(x) any(length(x[x == 0]) > MIN_CLADE)),]

tab_filter2_50 = tab[! apply(tab[,c(3:num_col)],1,function(x) any(length(x[x == 0]) > 50)),]

tab_filter3 = tab_filter2[! apply(tab_filter2[,c(3:num_col)],1,function(x) (max(x) - min(x)) > MAX_DIFF_SIZE),]

tab_stat = data.frame("Orthogroup"=tab_filter3[,2],
					"mean"=apply(tab_filter3[,c(3:num_col)],1, mean),
					"var"=apply(tab_filter3[,c(3:num_col)],1, var),
					"sd"=apply(tab_filter3[,c(3:num_col)],1, sd))
max_sd = quantile(tab_stat[,4],probs = seq(0, 1, 0.01))["99%"]

tab_stat_filter = tab_stat[which(tab_stat[,4] < max_sd),]

tab_filter = tab_filter3[tab_filter3[,2] %in% tab_stat_filter[,1],]

#head(tab_filter)

tab_filter_big = tab[ tab[,2] %in% tab_filter2_50[,2],]
tab_filter_big = tab_filter_big[! tab_filter_big[,2] %in% tab_filter[,2],]

write.table(tab_filter,
file = paste(OUT_PATH,"/contingency_table_cafe_filtered.txt",sep=""),
quote=FALSE,col.names=TRUE,row.names=FALSE,sep="\t")

write.table(tab_filter_big,
file = paste(OUT_PATH,"/contingency_table_cafe_filtered.txt.large",sep=""),
quote=FALSE,col.names=TRUE,row.names=FALSE,sep="\t")