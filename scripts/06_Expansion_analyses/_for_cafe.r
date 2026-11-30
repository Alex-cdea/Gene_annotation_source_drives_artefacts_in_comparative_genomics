#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("One arguments must be supplied (input tsv file).\n", call.=FALSE)
} 

INPUT = argument[1] 
OUT_PATH = dirname(INPUT)

#### loading results ####
tab <- read.delim2(INPUT, header=TRUE, sep="\t")

tab1 <- tab[,(-c((ncol(tab)):ncol(tab)))]

Desc = rep(c("(null)"),nrow(tab1))

tab1$Desc = Desc

c_table <- tab1[,c(ncol(tab1),1:(ncol(tab1)-1))]

##### filtering abnormal families
n_sp=ncol(c_table[,-c(1:2)])

#c_table$var = apply(c_table[,c(3:(n_sp+2))],1,function(x) var(x))

threshold <- 150

c_table$groups = apply(c_table[,c(3:(n_sp+2))],1,function(x)
length(unique(cumsum(abs(c(0, diff(sort(unlist(x))))) > threshold)+1))
)

c_table$keep = apply(c_table[,c(3:(n_sp+2))],1,function(x)
ifelse(quantile(cumsum(abs(c(0, diff(sort(unlist(x))))) > threshold)+1)[4]>1,"keep","")
)

c_table = c_table[c_table$groups==1 | c_table$keep=="keep",][,c(1:(n_sp+2))]

#### writting output ####

write.table(c_table, file = paste(OUT_PATH,"/contingency_table_cafe.txt",sep="") ,quote=FALSE,col.names=TRUE,row.names=FALSE,sep="\t")