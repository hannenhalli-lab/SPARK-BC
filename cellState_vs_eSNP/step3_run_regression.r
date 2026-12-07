#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
    stop("Usage: Rscript run_regression.R <cell_state_folder>", call. = FALSE)
}
cellState <- args[[1L]]
if (!dir.exists(cellState)) stop("Cell-state folder does not exist: ", cellState)

suffix <- "_GSEA_regressionInput\\.dataframe$"
files <- list.files(cellState, pattern = suffix, full.names = TRUE)
if (!length(files)) stop("No regression input files found in: ", cellState)

fit_file <- function(f) {
    dat <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
    dat <- dat[, !names(dat) %in% c("", "X"), drop = FALSE]

    required <- c("ssGSEA", "age", "purity")
    if (anyDuplicated(names(dat))) stop("duplicate column names")
    missing_cols <- setdiff(required, names(dat))
    if (length(missing_cols)) stop("missing columns: ", paste(missing_cols, collapse = ", "))

    snp <- setdiff(names(dat), c(required, "sample"))
    if (length(snp) != 1L) stop("could not uniquely identify the SNP column")
    if (!is.numeric(dat[[snp]])) stop("expected numeric genotype dosage for ", snp)

    # Keep the original SNP ID for reporting, including any punctuation.
    names(dat)[names(dat) == snp] <- "snp_dosage"
    model_data <- dat[, c(required, "snp_dosage"), drop = FALSE]
    model_data <- model_data[complete.cases(model_data), , drop = FALSE]
    if (length(unique(model_data$snp_dosage)) < 2L) {
        stop("no genotype variation among complete cases")
    }

    # Enter dosage last so an effect aliased with a covariate is flagged.
    fit <- lm(ssGSEA ~ age + purity + snp_dosage, data = model_data)
    if (df.residual(fit) < 1L) stop("no residual degrees of freedom")
    summ <- summary(fit)
    if (!"snp_dosage" %in% rownames(summ$coefficients)) {
        stop("SNP effect cannot be estimated after adjustment")
    }
    coef_row <- summ$coefficients["snp_dosage", ]
    if (!is.finite(coef_row[["Pr(>|t|)"]])) stop("SNP p-value is undefined")

    data.frame(
        CellState = sub(suffix, "", basename(f)),
        SNP = snp,
        Beta = coef_row[["Estimate"]],
        SE = coef_row[["Std. Error"]],
        T = coef_row[["t value"]],
        P = coef_row[["Pr(>|t|)"]],
        Adj_R2 = summ$adj.r.squared,
        stringsAsFactors = FALSE
    )
}

rows <- lapply(files, function(f) {
    message("Processing ", f)
    tryCatch(fit_file(f), error = function(e) {
        message("Skipping ", f, " - ", conditionMessage(e))
        NULL
    })
})
results <- do.call(rbind, rows)
if (is.null(results)) stop("No SNP regression results were produced for: ", cellState)

results$FDR <- p.adjust(results$P, method = "BH")
results <- results[order(results$P), , drop = FALSE]
output <- file.path(cellState, "eSNP_regression_results.txt")
write.table(results, file = output, sep = "\t", quote = FALSE, row.names = FALSE)
message("Wrote ", nrow(results), " of ", length(files), " regression results to ", output)
