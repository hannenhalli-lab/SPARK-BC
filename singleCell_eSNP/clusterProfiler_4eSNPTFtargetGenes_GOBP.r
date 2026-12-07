# 1. Load required libraries
library(clusterProfiler)
library(org.Hs.eg.db)  # Use org.Mm.eg.db if your data is Mouse
library(tidyr)
library(dplyr)
library(ggplot2)

# 2. Load your data
# Assuming your file is a CSV or Tab-delimited file
# Columns: [TF_Name] [Target_Genes][Gene_Count]
df <- read.table("Malignant_TF_gene_pairs.tsv", sep="\t", header=FALSE, 
                 col.names=c("TF", "Genes", "GeneCount"), stringsAsFactors=FALSE)

# 3. Handle the semicolon-separated genes
# We "separate_rows" to transform the data from:
# TF1 | GeneA;GeneB
# to:
# TF1 | GeneA
# TF1 | GeneB
df_clean <- df %>%
  separate_rows(Genes, sep = ";") %>%
  mutate(Genes = trimws(Genes)) # Remove any accidental spaces

# 4. Run clusterProfiler (compareCluster)
# We use enrichGO as the underlying function
# 'ont = BP' targets Biological Processes
ck <- compareCluster(Genes ~ TF, 
                      data = df_clean, 
                      fun = "enrichGO", 
                      OrgDb = org.Hs.eg.db, 
                      keyType = "SYMBOL",  # Change to "ENSEMBL" if your IDs look like ENSG...
                      ont = "BP", 
                      pAdjustMethod = "BH", 
                      pvalueCutoff = 0.05, 
                      qvalueCutoff = 0.1)

# 5. Simplify results (optional but recommended)
# This removes redundant GO terms to make the results easier to read
ck_simple <- simplify(ck, cutoff=0.7, by="p.adjust", select_fun=min)

# 6. Visualization
# Dotplot is the standard way to compare TFs
dotplot(ck_simple, showCategory = 5) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 7. Save results
write.csv(as.data.frame(ck_simple), "Malignant_TF_GO_Enrichment_Results.csv", row.names = FALSE)
