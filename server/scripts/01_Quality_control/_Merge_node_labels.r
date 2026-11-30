#### arguments ####

argument = commandArgs(trailingOnly=TRUE)

if (length(argument)==0) {
  stop("four arguments must be supplied.\n", call.=FALSE)
} 

INPUT_DIR = argument[1]
CHAIN = argument[2]
PREFIX = argument[3]
CALIB = argument[4]
OUT_PATH = INPUT_DIR

#### packages ####
pkg_to_install = c("colorBlindness","rstudioapi","ape")

pkg <- .packages(all.available = TRUE)
for(i in 1:length(pkg_to_install)){
  if(is.element(pkg_to_install[i], pkg) == FALSE){
    install.packages(pkg_to_install[i], repos = "http://cran.us.r-project.org")
  }
}


for(i in 1:length(pkg_to_install)){
  library(noquote(pkg_to_install[i]),character.only = TRUE)
}

#-------------------#
# CLEAN ENVIRONMENT #
#-------------------#
#rm( list = ls( ) )

#---------------------------------------------------#
# SET WORKING DIRECTORY AND LOAD IN-HOUSE FUNCTIONS #
#---------------------------------------------------#
# Load colour-friendly package
# If you have not installed this package, you will need to install it. 
# You can uncomment the following line to do this:
#install.packages( "ColorBlindness" )
#library( colorBlindness )
# This package lets you find automatically the path
# If you have not installed this package, you will need to install it. 
# You can uncomment the following line to do this:
#install.packages( "rstudioapi" )
#library( rstudioapi ) 
# Get the path to current open R script and find main dir
#path_to_file <- getActiveDocumentContext()$path
#wd <- paste( dirname( path_to_file ), "/", sep = "" )
#setwd( wd )
# This script and the `Functions.R` script are saved under
# a directory called `scripts`. We will remove this part from 
# the path to find our home directory
#home_dir <- gsub( pattern = "scripts/", replacement = "", x = wd )
# Load main script with all functions required below
#source( file = "../../../src/Functions.R" )
#--------------------------------#
# DEFINE USER'S GLOBAL VARIABLES #
#--------------------------------#
# Read trees
## tt_list[[ j ]][[ 1 ]]: tree with node labels as of MCMCtree
## tt_list[[ j ]][[ 2 ]]: tree with node labels including PAML calibration and node name
# Put them in a list
dat <- dir(INPUT_DIR,pattern=paste(CHAIN,"$",sep=""))
tt_list <- vector( mode = "list", length = length(dat) )
names( tt_list ) <- dat
for( i in names(tt_list) ){
  INPUT=paste(INPUT_DIR,i,PREFIX,sep="/")
  cat( "[[ Evaluating dataset ", i, " ]]\n" )
  tt_list[[ i ]][[ 1 ]] <- ape::read.tree( file = INPUT )
  tt_list[[ i ]][[ 2 ]] <- ape::read.tree( file = CALIB )
}
# Start calibation information file for MCMC diagnostics with header
if( ! dir.exists( paste(OUT_PATH,"/calib_files",sep="") ) ){
  dir.create( paste(OUT_PATH,"/calib_files",sep="") ) 
}
for( i in 1:length(dat) ){
  write( x = "Calib;node;Prior", file = paste( OUT_PATH, "/calib_files/Calibnodes_",
                                               dat[i], ".csv", sep = "" ) )
  write( x = "Calib;node;Prior", file = paste( OUT_PATH, "/calib_files/Calibnodes_",
                                               dat[i], "_margVScal.csv",
                                               sep = "" ) )
}
# Now, populate the output file with the info for the rest of the nodes
for( j in 1:length(dat) ){
  # Start counter to see if that file has been created or not
  count_calVSmarg <- 0
  node.label = unique(tt_list[[ j ]][[2]]$edge[,1][order(tt_list[[ j ]][[2]]$edge[,1])])
  tt_list[[ j ]][[2]]$NODE_NAMES = node.label
  cat( "\n\n[[ Evaluating tree for dataset ", dat[j], " ]]\n" )
  for( i in 1:length( tt_list[[ j ]][[ 2 ]]$node.label ) ){
    
    if( tt_list[[ j ]][[ 2 ]]$node.label[i] != "" ){
      tmp_dist <- gsub( x = gsub( x = tt_list[[ j ]][[ 2 ]]$node.label[i],
                                  pattern = ".*-",
                                  replacement = "" ), pattern = "'",
                        replacement =  "" )
      tmp_name <- gsub( x = gsub( x = tt_list[[ j ]][[ 2 ]]$node.label[i],
                                  pattern = "-.*",
                                  replacement = "" ), pattern = "'",
                        replacement = "" )
	  tmp_node <- tt_list[[ j ]][[2]]$NODE_NAMES[i]
      is_notdist <- grep( x = tmp_dist, pattern = "flag" )

      if( length( is_notdist ) > 0 ){
        write( x = paste( tmp_name, ";", tmp_node,
                          ";", tmp_dist, sep = "" ), 
               file = paste( OUT_PATH,"/calib_files/Calibnodes_", dat[j], 
                             "_margVScal.csv", sep = "" ), append = TRUE )
        count_calVSmarg <- count_calVSmarg + 1
      }
      cat( paste( tmp_name, ";", tmp_node, ";", tmp_dist, "\n",
                  sep = "" ) )
      write( x = paste( tmp_name, ";", tmp_node, ";", tmp_dist,
                        sep = "" ), 
             file = paste( OUT_PATH,"/calib_files/Calibnodes_", dat[j], ".csv",
                           sep = "" ), append = TRUE )
    }
    
  }
  # Remove second csv if not needed
  if( count_calVSmarg <= 1 ){
    unlink( x = paste( OUT_PATH,"/calib_files/Calibnodes_", dat[j], "_margVScal.csv",
                       sep = "" ) )
  }
  
}

