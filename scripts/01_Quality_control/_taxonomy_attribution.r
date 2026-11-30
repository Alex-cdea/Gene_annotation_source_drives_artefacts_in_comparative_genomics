# argument attribution
arguments = commandArgs(trailingOnly=TRUE)

if (length(arguments)==0) {
  stop("missing arguments (path/input_file path/output_file path_to_sql_table path_to_taxa_nodes+names path_to_prot_acc).n", call.=FALSE)
}

input=arguments[1]
output=arguments[2]
sql_table=arguments[3]
tax_path=arguments[4]

# installing and loading libraries
packages_list = require("taxonomizr")
if(packages_list == "FALSE"){
install.packages("taxonomizr", repos="http://cran.us.r-project.org",dependencies=T)
}

library(taxonomizr)

# taxonomy database

if(file.exists(paste(sql_table,'accessionTaxa.sql',sep="/")) == FALSE){
read.names.sql(paste(tax_path,'names.dmp',sep="/"),paste(sql_table,'accessionTaxa.sql',sep="/"))
read.nodes.sql(paste(tax_path,'nodes.dmp',sep="/"),paste(sql_table,'accessionTaxa.sql',sep="/"))
read.accession2taxid(paste(tax_path,list.files(tax_path,'accession2taxid.gz$'),sep="/"),paste(sql_table,'accessionTaxa.sql',sep="/"))
}

tax_db=paste(sql_table,'accessionTaxa.sql',sep="/")

# loads your blast file

blastResults <- read.table(input, header=FALSE, stringsAsFactors=FALSE)

TABLE = grepl("\\.", blastResults[,2])

if(length(TABLE[TABLE == TRUE]) > length(TABLE[TABLE == FALSE])){
print("no base version")
length(TABLE[TABLE == TRUE])
length(TABLE[TABLE == FALSE])
taxaId <- accessionToTaxa(c(blastResults[,2]), tax_db)
} else if(length(TABLE[TABLE == TRUE]) < length(TABLE[TABLE == FALSE])){
print("base version")
length(TABLE[TABLE == TRUE])
length(TABLE[TABLE == FALSE])
taxaId <- accessionToTaxa(c(blastResults[,2]), tax_db, version="base")
}

print(taxaId)

tax <- getTaxonomy(taxaId, tax_db)

tax_to_save <- cbind(tax, blastResults)

# save results
write.table(tax_to_save, file=output, sep="\t", quote=FALSE, col.names=FALSE, row.names=FALSE)

nope = function(){
tax_to_save <- cbind(tax, blastResults[,c(2,1,3:12)])
colnames(tax_to_save) = c("superkingdom","phylum","class","order","family","genus","species","AccessionNumber","query","percentage_id","length","mistmatch","gapopen","query_start","query_end","sub_start","_sub_end","eval","score")

# save results
write.table(tax_to_save, file=output, sep="\t", quote=FALSE, col.names=TRUE, row.names=FALSE)
}
