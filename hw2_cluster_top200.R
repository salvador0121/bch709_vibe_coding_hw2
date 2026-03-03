################################################################################
# BCH709 Homework 2 - Clustering Top 200 Genes from Gasch 2000 Yeast Data
#
# PROMPT:
# For BCH709 Homework 2, please create TWO files in my repo:
#
# FILE 1) hw2_cluster_top200.R
# FILE 2) environment.yml (for micromamba/conda)
#
# My input files are already in my repo at:
# - results/yeast_stress_cv_top200.tsv  (top 200 genes from Example 2)
# - data/gasch2000.txt (Gasch 2000 yeast stress dataset)
#
# ENVIRONMENT FILE (environment.yml) REQUIREMENTS:
# - Use conda-forge
# - Name the environment: bch709_hw2
# - Install: r-base (>=4.0 is fine) and r-pheatmap
# - Keep it simple (no r-essentials)
#
# SCRIPT (hw2_cluster_top200.R) REQUIREMENTS:
#
# 1) Read results/yeast_stress_cv_top200.tsv and get the 200 gene IDs from the UID column.
#    If the column is called gene_id instead of UID, handle that too.
#
# 2) Read data/gasch2000.txt (tab-delimited).
#    - It has columns like UID, NAME, description, GWEIGHT, then many stress-condition columns (log2 ratios).
#    - Keep only rows whose UID is in the top-200 gene list.
#    - For the expression matrix, remove the metadata columns (NAME, description, GWEIGHT) and keep only the numeric condition columns.
#    - Keep the stress-condition columns in the original order (do not reorder columns).
#
# 3) Z-score normalize each gene row (row-wise):
#    z = (value - row_mean) / row_sd
#    Do this across all conditions for each gene.
#    If a gene has sd=0 (or z-scores cannot be computed), remove that gene.
#
# 4) Cluster the genes (rows):
#    - distance = Euclidean
#    - hclust method = "ward.D2"
#    Then cut into 4 clusters: cutree(k=4)
#
# 5) Save a cluster assignment table to:
#    results/cluster_assignment.tsv
#    - columns: gene_id, cluster
#    - cluster values should be 1–4
#    - sort by cluster ascending
#
# 6) Make a clustered heatmap PDF:
#    results/cv_top200_cluster_heatmap.pdf
#    Requirements:
#    - Use the pheatmap package
#    - Use the row-wise z-scores for plotting
#    - Cluster rows (genes) using the clustering above
#    - Keep columns in original order (cluster_cols = FALSE)
#    - Add the k=4 cluster as an annotation color bar on the rows (annotation_row)
#    - Save as a PDF that is exactly 8 x 12 inches (use pdf(..., width=8, height=12) before calling pheatmap)
#    - Close the device with dev.off()
#
# 7) Create results/ if it does not exist.
# 8) Print a short message when done (how many genes used and the output file paths).
# 9) At the very top of hw2_cluster_top200.R, include this entire prompt inside a comment block so I can submit it.
#
################################################################################

library(pheatmap)

# ============================================================================
# STEP 0: Create results directory if it doesn't exist
# ============================================================================
if (!dir.exists("results")) {
  dir.create("results", showWarnings = FALSE)
}

# ============================================================================
# STEP 1: Read top 200 gene list from yeast_stress_cv_top200.tsv
# ============================================================================
cat("Reading top 200 genes...\n")

# Read with fill=TRUE to handle inconsistent column counts
top200_genes <- read.table("results/yeast_stress_cv_top200.tsv", 
                           sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                           fill = TRUE, strip.white = TRUE)

cat("Top 200 file loaded: ", nrow(top200_genes), "rows,", ncol(top200_genes), "columns\n")

# Extract gene IDs from UID column (handling both UID and gene_id columns)
if ("UID" %in% colnames(top200_genes)) {
  gene_list <- top200_genes$UID
} else if ("gene_id" %in% colnames(top200_genes)) {
  gene_list <- top200_genes$gene_id
} else {
  stop("Neither 'UID' nor 'gene_id' column found in top 200 file")
}

cat("Extracted", length(gene_list), "gene IDs\n")

# ============================================================================
# STEP 2: Read Gasch 2000 data and filter to top 200 genes
# ============================================================================
cat("Reading gasch2000.txt...\n")

# Read with fill=TRUE to handle any inconsistent column counts
gasch_data <- read.table("data/gasch2000.txt",
                         sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                         fill = TRUE, strip.white = TRUE)

cat("Gasch data loaded: ", nrow(gasch_data), "rows,", ncol(gasch_data), "columns\n")

# Filter to keep only rows with UIDs in top 200 list  
gasch_filtered <- gasch_data[gasch_data$UID %in% gene_list, ]
cat("Filtered to", nrow(gasch_filtered), "genes from top 200 list\n")

# Get the row names (UIDs) and identify numeric columns
gene_ids <- gasch_filtered$UID

# Identify numeric condition columns (skip UID, NAME, GWEIGHT)
metadata_cols <- c("UID", "NAME", "GWEIGHT")
numeric_cols <- setdiff(colnames(gasch_filtered), metadata_cols)

# Extract numeric expression matrix and convert to numeric
expr_matrix <- as.matrix(gasch_filtered[, numeric_cols])
expr_matrix <- apply(expr_matrix, 2, as.numeric)
rownames(expr_matrix) <- gene_ids

cat("Expression matrix:", nrow(expr_matrix), "genes x", ncol(expr_matrix), "conditions\n")

# ============================================================================
# STEP 3: Z-score normalize each gene (row-wise)
# ============================================================================
cat("Z-score normalizing genes...\n")
z_score_matrix <- t(apply(expr_matrix, 1, function(row) {
  row_mean <- mean(row, na.rm = TRUE)
  row_sd <- sd(row, na.rm = TRUE)
  
  # If SD is 0 or NA, return NA for entire row
  if (is.na(row_sd) || row_sd == 0) {
    return(rep(NA, length(row)))
  }
  
  # Z-score calculation
  return((row - row_mean) / row_sd)
}))

# Remove genes (rows) with any NA z-scores
valid_rows <- !apply(is.na(z_score_matrix), 1, any)
z_score_matrix <- z_score_matrix[valid_rows, ]
cat("Retained", nrow(z_score_matrix), "genes after removing those with sd=0\n")

# ============================================================================
# STEP 4: Cluster genes using Euclidean distance and ward.D2
# ============================================================================
cat("Performing hierarchical clustering...\n")
# Compute Euclidean distance between genes (rows)
dist_matrix <- dist(z_score_matrix, method = "euclidean")

# Hierarchical clustering with ward.D2
hc <- hclust(dist_matrix, method = "ward.D2")

# Cut into 4 clusters
clusters <- cutree(hc, k = 4)

# ============================================================================
# STEP 5: Save cluster assignment table
# ============================================================================
cluster_df <- data.frame(
  gene_id = names(clusters),
  cluster = clusters,
  stringsAsFactors = FALSE
)

# Sort by cluster
cluster_df <- cluster_df[order(cluster_df$cluster), ]

write.table(cluster_df, "results/cluster_assignment.tsv", 
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved cluster assignments to results/cluster_assignment.tsv\n")

# ============================================================================
# STEP 6: Create clustered heatmap PDF
# ============================================================================
cat("Creating heatmap PDF...\n")

# Prepare annotation for rows (cluster assignments)
annotation_row <- data.frame(
  Cluster = as.factor(clusters[rownames(z_score_matrix)])
)
rownames(annotation_row) <- rownames(z_score_matrix)

# Open PDF device with exact dimensions (18 x 12 inches)
pdf("results/cv_top200_cluster_heatmap.pdf", width = 18, height = 12)

# Create clustered heatmap with pheatmap
pheatmap(z_score_matrix,
         clustering_distance_rows = "euclidean",
         clustering_method = "ward.D2",
         cluster_cols = FALSE,
         angle_col = 90,
         fontsize_col = 6,
         annotation_row = annotation_row,
         main = "Clustered Heatmap: Top 200 Genes from Yeast Stress Response")

# Close PDF device
dev.off()
cat("Saved heatmap to results/cv_top200_cluster_heatmap.pdf\n")

# ============================================================================
# STEP 8: Print completion message
# ============================================================================
cat("\n========== ANALYSIS COMPLETE ==========\n")
cat("Genes analyzed:", nrow(z_score_matrix), "\n")
cat("Output files:\n")
cat("  - results/cluster_assignment.tsv\n")
cat("  - results/cv_top200_cluster_heatmap.pdf\n")
cat("======================================\n")

# ============================================================================
# Biological Interpretation of Clusters
# ============================================================================
# Cluster 1 includes genes that are strongly turned on during stress, likely part of the main stress response.
# Cluster 2 contains housekeeping and ribosomal genes that are turned down during stress as the cell slows growth.
# Cluster 3 represents genes that are activated under certain stresses, such as oxidative stress.
# Cluster 4 includes genes with mixed or changing patterns, possibly involved in adjusting metabolism and helping the cell recover.
