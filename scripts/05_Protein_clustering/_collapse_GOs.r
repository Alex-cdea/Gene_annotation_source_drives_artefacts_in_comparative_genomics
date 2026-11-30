#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)<=1) {
  stop("two arguments must be supplied (input and output files).\n", call.=FALSE)
} 

INPUT = argument[1]
OUTPUT = argument[2]
TYPE = argument[3]

#### loading ortho results ####
tab <- read.delim2(INPUT, header=FALSE, sep="\t")

ortho_list = list()

length(unique(tab[,1]))

if(TYPE=="function"){
	print("Check 1")
	tab = tab[ ! apply(tab[,c(3:6)],1,function(x) all(x=="")),]
	length(unique(tab[,1]))
	for(i in 1:length(unique(tab[,1]))){
		orthogroup=unique(tab[,1])[i]
		ortho_list[["definition"]][[orthogroup]] = sub(",$","",sub("^,","",gsub(",+",",",paste0(tab[tab[,1] %in% orthogroup & ! tab[,3] %in% c("-"),3],collapse=","))))
		ortho_list[["name"]][[orthogroup]] = sub(",$","",sub("^,","",gsub(",+",",",paste0(tab[tab[,1] %in% orthogroup & ! tab[,4] %in% c("-"),4],collapse=","))))
		ortho_list[["GO"]][[orthogroup]] = sub(",$","",sub("^,","",gsub(",+",",",paste0(tab[tab[,1] %in% orthogroup & ! tab[,5] %in% c("-"),5],collapse=","))))
		ortho_list[["pfam"]][[orthogroup]] = sub(",$","",sub("^,","",gsub(",+",",",paste0(tab[tab[,1] %in% orthogroup & ! tab[,6] %in% c("-"),6],collapse=","))))
		ortho_list[["interm"]][["definition"]][[orthogroup]] = paste0(unique(unlist(strsplit(ortho_list[["definition"]][[orthogroup]],",")))[! unique(unlist(strsplit(ortho_list[["definition"]][[orthogroup]],","))) %in% ""],collapse=",")
		ortho_list[["interm"]][["name"]][[orthogroup]] = paste0(unique(unlist(strsplit(ortho_list[["name"]][[orthogroup]],",")))[! unique(unlist(strsplit(ortho_list[["name"]][[orthogroup]],","))) %in% ""],collapse=",")
		if(ortho_list[["interm"]][["name"]][[orthogroup]] == ""){
			ortho_list[["nb"]][["name"]][[orthogroup]] = c("")
		}else{
			ortho_list[["nb"]][["name"]][[orthogroup]] = data.frame("nb"=tapply(unlist(strsplit(ortho_list[["name"]][[orthogroup]],",")),unlist(strsplit(ortho_list[["name"]][[orthogroup]],",")),length),
			"string"=names(tapply(unlist(strsplit(ortho_list[["name"]][[orthogroup]],",")),unlist(strsplit(ortho_list[["name"]][[orthogroup]],",")),length)))
			ortho_list[["nb"]][["name"]][[orthogroup]] = ortho_list[["nb"]][["name"]][[orthogroup]][which(ortho_list[["nb"]][["name"]][[orthogroup]][,2]!=""),]
			ortho_list[["nb"]][["name"]][[orthogroup]]$V3 = paste(ortho_list[["nb"]][["name"]][[orthogroup]][,1],ortho_list[["nb"]][["name"]][[orthogroup]][,2],sep=":")
			ortho_list[["nb"]][["name"]][[orthogroup]] = ortho_list[["nb"]][["name"]][[orthogroup]][order(ortho_list[["nb"]][["name"]][[orthogroup]][,1],decreasing=T),]
			ortho_list[["nb"]][["name"]][[orthogroup]] = paste0(ortho_list[["nb"]][["name"]][[orthogroup]]$V3,collapse=",")
		}
		ortho_list[["interm"]][["GO"]][[orthogroup]] = paste0(unique(unlist(strsplit(ortho_list[["GO"]][[orthogroup]],",")))[! unique(unlist(strsplit(ortho_list[["GO"]][[orthogroup]],","))) %in% ""],collapse=",")
		if(ortho_list[["interm"]][["GO"]][[orthogroup]] == ""){
			ortho_list[["nb"]][["GO"]][[orthogroup]] = c("")
		}else{
			ortho_list[["nb"]][["GO"]][[orthogroup]] = data.frame("nb"=tapply(unlist(strsplit(ortho_list[["GO"]][[orthogroup]],",")),unlist(strsplit(ortho_list[["GO"]][[orthogroup]],",")),length),
			"string"=names(tapply(unlist(strsplit(ortho_list[["GO"]][[orthogroup]],",")),unlist(strsplit(ortho_list[["GO"]][[orthogroup]],",")),length)))
			ortho_list[["nb"]][["GO"]][[orthogroup]] = ortho_list[["nb"]][["GO"]][[orthogroup]][which(ortho_list[["nb"]][["GO"]][[orthogroup]][,2]!=""),]
			ortho_list[["nb"]][["GO"]][[orthogroup]]$V3 = paste(ortho_list[["nb"]][["GO"]][[orthogroup]][,1],ortho_list[["nb"]][["GO"]][[orthogroup]][,2],sep=":")
			ortho_list[["nb"]][["GO"]][[orthogroup]] = ortho_list[["nb"]][["GO"]][[orthogroup]][order(ortho_list[["nb"]][["GO"]][[orthogroup]][,1],decreasing=T),]
			ortho_list[["nb"]][["GO"]][[orthogroup]] = paste0(ortho_list[["nb"]][["GO"]][[orthogroup]]$V3,collapse=",")
		}
		ortho_list[["interm"]][["pfam"]][[orthogroup]] = paste0(unique(unlist(strsplit(ortho_list[["pfam"]][[orthogroup]],",")))[! unique(unlist(strsplit(ortho_list[["pfam"]][[orthogroup]],","))) %in% ""],collapse=",")
		ortho_list[["list"]][[orthogroup]] = c(ortho_list[["interm"]][["definition"]][[orthogroup]], ortho_list[["nb"]][["name"]][[orthogroup]], ortho_list[["nb"]][["GO"]][[orthogroup]], ortho_list[["interm"]][["pfam"]][[orthogroup]])
	}
}else{
	print("Check 2")
	tab = tab[ ! tab[,3]=="",]
	length(unique(tab[,1]))
	for(i in 1:length(unique(tab[,1]))){
		orthogroup=unique(tab[,1])[i]
		ortho_list[[orthogroup]] = sub(",$","",sub("^,","",gsub(",+",",",paste0(tab[tab[,1] %in% orthogroup & ! tab[,3] %in% c("-"),3],collapse=","))))
		ortho_list[["GO"]][[orthogroup]] = paste0(unique(unlist(strsplit(ortho_list[[orthogroup]],",")))[! unique(unlist(strsplit(ortho_list[[orthogroup]],","))) %in% ""],collapse=",")
		if(ortho_list[["GO"]][[orthogroup]] == ""){
			ortho_list[["nb"]][["GO"]][[orthogroup]] = c("")
		}else{
			ortho_list[["nb"]][["GO"]][[orthogroup]] = data.frame("nb"=tapply(unlist(strsplit(ortho_list[[orthogroup]],",")),unlist(strsplit(ortho_list[[orthogroup]],",")),length),
			"string"=names(tapply(unlist(strsplit(ortho_list[[orthogroup]],",")),unlist(strsplit(ortho_list[[orthogroup]],",")),length)))
			ortho_list[["nb"]][["GO"]][[orthogroup]] = ortho_list[["nb"]][["GO"]][[orthogroup]][which(ortho_list[["nb"]][["GO"]][[orthogroup]][,2]!=""),]
			ortho_list[["nb"]][["GO"]][[orthogroup]]$V3 = paste(ortho_list[["nb"]][["GO"]][[orthogroup]][,1],ortho_list[["nb"]][["GO"]][[orthogroup]][,2],sep=":")
			ortho_list[["nb"]][["GO"]][[orthogroup]] = ortho_list[["nb"]][["GO"]][[orthogroup]][order(ortho_list[["nb"]][["GO"]][[orthogroup]][,1],decreasing=T),]
			ortho_list[["nb"]][["GO"]][[orthogroup]] = paste0(ortho_list[["nb"]][["GO"]][[orthogroup]]$V3,collapse=",")
		}
		ortho_list[["list"]][[orthogroup]] = ortho_list[["nb"]][["GO"]][[orthogroup]]
	}
}
tab_go = data.frame("GO" = do.call(rbind,ortho_list[["list"]]))

tab_go$orthogourps = rownames(tab_go)

head(tab_go)

write.table(tab_go, file = OUTPUT ,
quote=FALSE,col.names=FALSE,row.names=FALSE,sep="\t")

#if(TYPE=="function"){
#colnames(tab_go) = c("definition","name","GO","pfam","orthogourps")
#}