# Load libraries
library(GSVA)
library(GSEABase)



args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1L) {
    stop("Usage: Rscript run_ssgsea.R <cell_state_folder>")
}

cellState <- args[[1]]

if (!dir.exists(cellState)) {
    stop("Cell-state folder does not exist: ", cellState)
}

############################
# Read expression matrix
############################

expr <- read.table(
    "breast_TCGA_Gtex_gene_tpm.normalized.mtx.withGeneName.withHeader",
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
)

############################
# Extract gene names
############################

gene_names <- expr[,1]

############################
# Remove first column
############################

expr <- expr[,-1]

############################
# Keep only first occurrence
############################

keep <- !duplicated(gene_names)

expr <- expr[keep, ]
gene_names <- gene_names[keep]

############################
# Assign rownames
############################

rownames(expr) <- gene_names

############################
# Convert to numeric matrix
############################

expr <- as.matrix(expr)

mode(expr) <- "numeric"

############################
# Get all cell-state gene lists
############################

files <- list.files(cellState, pattern = "\\.list$", full.names = TRUE)

if (length(files) == 0L) {
    stop("No .list files found in: ", cellState)
}

############################
# Build gene set collection
############################

gene_sets <- list()

for (f in files) {

    # read gene list
    genes <- scan(
        f,
        what = character(),
        quiet = TRUE
    )

    # remove duplicates
    genes <- unique(genes)

    # remove empty lines
    genes <- genes[genes != ""]

    # retain genes present in expression matrix
    genes <- intersect(
        genes,
        rownames(expr)
    )

    # skip empty gene sets
    if (length(genes) == 0) {
        cat("Skipping", f, "- no matching genes\n")
        next
    }

    # use filename as cell-state name
    state_name <- sub("\\.list$", "", basename(f))

    gene_sets[[state_name]] <- genes

    cat(
        "Loaded",
        state_name,
        "-",
        length(genes),
        "genes\n"
    )
}

############################
# Create ssGSEA parameter object
############################

ssgsea_param <- ssgseaParam(
    exprData = expr,
    geneSets = gene_sets,
    alpha = 0.25,
    normalize = TRUE
)

############################
# Run ssGSEA
############################

ssgsea_scores <- gsva(ssgsea_param)

############################
# Reformat output
############################

ssgsea_scores <- t(ssgsea_scores)

############################
# Save output
############################

write.table(
    ssgsea_scores,
    file = file.path(cellState, "all_cellstate_ssgsea_scores.txt"),
    sep = "\t",
    quote = FALSE
)