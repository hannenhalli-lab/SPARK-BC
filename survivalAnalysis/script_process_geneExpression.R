####this is a general purpose script to process gene expression matrix###



library(argparse)

#message("###default values ensure that the script does not filter any rows based on deviation, NA values or median value\n")

parser <- ArgumentParser(description = "normalize / filter / log transform gene expression data")
parser$add_argument("--input_file", help = "gene by sample expression data")

#####options to tranform the data####
parser$add_argument("--log_transform", help = "should the output be log transformed", default = "yes")
parser$add_argument("--quantile_normalize", help = "should the output be quantile normalized", default = "yes")
parser$add_argument("--z_score", help = "should the genes be zscored", default = "no")

#####options to filter the data####
parser$add_argument("--remove_sd", type="double", help = "remove genes with zero standard deviation", default = -100.00)
parser$add_argument("--remove_na", type="double", help = "remove genes with xx percentage of na values", default = 500.00)
parser$add_argument("--remove_median", type="double", help = "cutoff to remove lowly expressed genes", default = -100000.00)

#####options to output the data####
parser$add_argument("--output_file", help = "Output name", default = "stdin")
parser$add_argument("--show_message", help = "Output name", default = "no")




args <- parser$parse_args()

suppressPackageStartupMessages( 
	{library(preprocessCore); library(dplyr)
	library(magrittr); library(glue) } 
	)





input_file <- args$input_file
log_transform <- args$log_transform
quantile_normalize <- args$quantile_normalize
z_score <- args$z_score
remove_sd <- args$remove_sd
remove_na <- args$remove_na
remove_median <- args$remove_median
output_file <- args$output_file
show_message <- args$show_message

#preProcessInput <- function(inputFile, na.cutoff sd.cutoff, median.cutoff, normalize, logT, zscore, positive = F) {
preProcessInput <- function(inputFile, na.cutoff, sd.cutoff, median.cutoff, normalize, logT, zscore) {
	if (length(grep("[A-Z]", inputFile[ ,1][1])) == 1) {
		inputFile <- inputFile[ ,-1] %>% set_rownames(inputFile[ ,1])
	}
	
	####removal cutoffs are applied prior to other transformations####
	na.percent <- apply(inputFile, 1, function(x) {sum(is.na(x))/ncol(inputFile)}) * 100
	na.indexes <- na.percent > na.cutoff ### store case to remove, i.e. too many NAs
	
	sd.value <- apply(inputFile, 1, function(x) {sd(x, na.rm = T)})
	sd.indexes <- sd.value < sd.cutoff ### store case to remove, i.e. too low variation####
	
	median.value <- apply(inputFile, 1, function(x) {median(x, na.rm = T)})
	median.indexes <- median.value < median.cutoff ### store case to remove, i.e. too low median value####
	
	indexes.remove <- na.indexes | sd.indexes | median.indexes ####remove any rows where either of the condition is true
	indexes.keep <- !indexes.remove
		
    if (logT == "yes") {
        inputFile <- log2(inputFile + 0.01)
    }
	if (normalize == "yes") {
		inputFile <- inputFile %>% data.matrix %>% normalize.quantiles %>% 
			set_rownames(rownames(inputFile)) %>% set_colnames(colnames(inputFile))
	}
	if (zscore == "yes") {
		inputFile <- inputFile %>% apply(., 1, scale) %>% t() %>% set_colnames(colnames(inputFile))
		#if (positive == T) {
		#	inputFile <- nneg(inputFile, "min")
		#}
	}
		
	subData <- inputFile[indexes.keep, ]
	
	#subData <- subData %>% t()
	return(subData)
}

if (show_message == "yes") {
	message("###reading input data")
}
sample.data <- read.table(input_file, sep = "\t", header = T, row.names = 1, check.names = F, nrows = 2)
n.cols <- ncol(sample.data)
col.classes <- c("character", rep("numeric", n.cols))
#print(col.classes)

input_data <- read.table(input_file, sep = "\t", header = T, row.names = 1, check.names = F, fill = T)
#print(head(input_data[ ,1:5]))
#print(dim(input_data))

if (show_message == "yes") {
	message("###processing input data")
}
output <- preProcessInput(inputFile = input_data, na.cutoff = remove_na, sd.cutoff = remove_sd, median.cutoff = remove_median, normalize = quantile_normalize, logT = log_transform, zscore = z_score)
output <- data.frame(output)

if (show_message == "yes") {
	message("###writing output")
}

#col_names <- c("H", colnames(output))
output <- output %>% mutate(H = rownames(output), .before = 1)
if (output_file == "stdin") {
	write.table(output, sep = "\t", quote = F, row.names = F, col.names = T)
} else {
	write.table(output, output_file, sep = "\t", quote = F, row.names = F, col.names = T)
}

if (show_message == "yes") {
	message("####done!")
}


