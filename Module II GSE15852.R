###############################################################################
# AI + Omics Research Internship (2025)
# Assignment #4: Microarray Data Preprocessing
# Project: GSE15852 - Breast Cancer vs Normal Tissue
# Date: 5 October 2025
###############################################################################

# ============================================================================
# 0. Install and Load Required Packages
# ============================================================================
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("GEOquery", "affy", "limma"), ask = FALSE, update = FALSE)
install.packages(c("dplyr", "matrixStats"))

library(GEOquery)
library(affy)
library(limma)
library(dplyr)
library(matrixStats)

# ============================================================================
# 1. Set Working Directory
# ============================================================================
setwd("C:/AI_and_Omics_Internship_2025/Module II GSE15852")

# ============================================================================
# 2. Extract CEL Files
# ============================================================================
if (!dir.exists("CEL_Files")) {
  untar("GSE15852_RAW.tar", exdir = "CEL_Files")
}

cel_files <- list.files("CEL_Files", pattern = "\\.CEL\\.gz$", full.names = TRUE)
cat("Total CEL files found:", length(cel_files), "\n")

# ============================================================================
# 3. Read CEL Files
# ============================================================================
raw_data <- ReadAffy(celfile.path = "CEL_Files")
cat("\n=== RAW DATA INFORMATION ===\n")
print(raw_data)

# ============================================================================
# 4. Quality Control BEFORE Normalization
# ============================================================================
cat("\n=== QC - BEFORE NORMALIZATION ===\n")
dir.create("Results", showWarnings = FALSE)

# Method 1: Distance-based outlier detection
raw_exprs <- log2(exprs(raw_data))
sample_dist <- dist(t(raw_exprs))
mean_dist <- mean(sample_dist)
sd_dist <- sd(sample_dist)
outlier_threshold <- mean_dist + 3 * sd_dist
outliers_before <- sum(as.matrix(sample_dist) > outlier_threshold, na.rm = TRUE) / 2

cat("Outliers detected BEFORE normalization:", outliers_before, "\n")

# Boxplot before normalization
pdf("Results/Boxplot_Before_Normalization.pdf", width = 14, height = 8)
boxplot(raw_exprs, outline = FALSE, las = 2, cex.axis = 0.6,
        main = "Before Normalization", col = "lightblue",
        ylab = "Log2 Intensity")
dev.off()

# ============================================================================
# 5. RMA Normalization
# ============================================================================
cat("\n=== PERFORMING RMA NORMALIZATION ===\n")
normalized_data <- rma(raw_data)
cat("RMA normalization completed!\n")

# ============================================================================
# 6. Extract Normalized Expression Matrix
# ============================================================================
norm_mat <- exprs(normalized_data)
cat("\nNormalized dimensions:", dim(norm_mat), "\n")
cat("Probes BEFORE filtering:", nrow(norm_mat), "\n")

# ============================================================================
# 7. Quality Control AFTER Normalization
# ============================================================================
cat("\n=== QC - AFTER NORMALIZATION ===\n")

# Distance-based outlier detection after normalization
sample_dist_norm <- dist(t(norm_mat))
mean_dist_norm <- mean(sample_dist_norm)
sd_dist_norm <- sd(sample_dist_norm)
outlier_threshold_norm <- mean_dist_norm + 3 * sd_dist_norm

# Count outliers
outlier_matrix <- as.matrix(sample_dist_norm) > outlier_threshold_norm
outlier_counts <- rowSums(outlier_matrix)
outlier_indices <- which(outlier_counts > 0)
outliers_after <- length(outlier_indices)

cat("Outliers detected AFTER normalization:", outliers_after, "\n")
if (outliers_after > 0) {
  cat("Outlier samples:\n")
  print(colnames(norm_mat)[outlier_indices])
}

# Boxplot AFTER normalization
pdf("Results/Boxplot_After_Normalization.pdf", width = 14, height = 8)
boxplot(norm_mat, outline = FALSE, las = 2, cex.axis = 0.6,
        main = "After RMA Normalization", col = "lightgreen",
        ylab = "Normalized Expression")
dev.off()

png("Results/Boxplot_After_Normalization.png", width = 1400, height = 800, res = 100)
boxplot(norm_mat, outline = FALSE, las = 2, cex.axis = 0.6,
        main = "After RMA Normalization", col = "lightgreen",
        ylab = "Normalized Expression")
dev.off()

# PCA Plot
pca_result <- prcomp(t(norm_mat), scale. = TRUE)
pca_variance <- summary(pca_result)$importance[2, 1:2] * 100

pdf("Results/PCA_After_Normalization.pdf", width = 10, height = 8)
plot(pca_result$x[, 1], pca_result$x[, 2],
     xlab = paste0("PC1 (", round(pca_variance[1], 1), "%)"),
     ylab = paste0("PC2 (", round(pca_variance[2], 1), "%)"),
     main = "PCA Plot After Normalization",
     pch = 19, col = "steelblue", cex = 1.5)
text(pca_result$x[, 1], pca_result$x[, 2], 
     labels = 1:nrow(pca_result$x), pos = 3, cex = 0.5, col = "red")
dev.off()

png("Results/PCA_After_Normalization.png", width = 1000, height = 800, res = 100)
plot(pca_result$x[, 1], pca_result$x[, 2],
     xlab = paste0("PC1 (", round(pca_variance[1], 1), "%)"),
     ylab = paste0("PC2 (", round(pca_variance[2], 1), "%)"),
     main = "PCA Plot After Normalization",
     pch = 19, col = "steelblue", cex = 1.5)
text(pca_result$x[, 1], pca_result$x[, 2], 
     labels = 1:nrow(pca_result$x), pos = 3, cex = 0.5, col = "red")
dev.off()

# ============================================================================
# 8. Filter Low-Intensity Probes (CORRECTED THRESHOLD)
# ============================================================================
cat("\n=== FILTERING LOW-INTENSITY PROBES ===\n")

row_med <- rowMedians(norm_mat)

pdf("Results/Median_Intensity_Distribution.pdf", width = 10, height = 6)
hist(row_med, breaks = 80, main = "Median Probe Intensity Distribution",
     xlab = "Median Log2 Expression", col = "skyblue", border = "white")
abline(v = 4, col = "red", lwd = 2, lty = 2)
text(4, par("usr")[4]*0.9, "Threshold = 4", pos = 4, col = "red")
dev.off()

# Apply more reasonable threshold
threshold <- 4
filtered_mat <- norm_mat[row_med > threshold, ]

cat("Filtering threshold:", threshold, "\n")
cat("Probes AFTER filtering:", nrow(filtered_mat), "\n")
cat("Probes removed:", nrow(norm_mat) - nrow(filtered_mat), "\n")

# ============================================================================
# 9. Process Phenotype Data
# ============================================================================
cat("\n=== PROCESSING PHENOTYPE DATA ===\n")

gse_list <- getGEO("GSE15852", GSEMatrix = TRUE, destdir = ".")
gse <- gse_list[[1]]
pheno <- pData(gse)

cat("\nSample types:\n")
print(table(pheno$source_name_ch1))

# ============================================================================
# 10. Define Groups (CORRECTED FACTOR LEVELS)
# ============================================================================
cat("\n=== DEFINING GROUPS ===\n")

# CORRECTED: Match actual column values
groups <- factor(pheno$source_name_ch1,
                 levels = c("normal breast tissue", "breast tumor tissue"),
                 labels = c("Normal", "Cancer"))

cat("\nGroup distribution:\n")
print(table(groups))

pheno$Group <- groups

normal_count <- sum(groups == "Normal")
cancer_count <- sum(groups == "Cancer")
total_samples <- length(groups)

cat("\nTotal:", total_samples, "| Normal:", normal_count, "| Cancer:", cancer_count, "\n")

# ============================================================================
# 11. Save Results
# ============================================================================
cat("\n=== SAVING RESULTS ===\n")
dir.create("Output", showWarnings = FALSE)

write.csv(filtered_mat, "Output/Filtered_Expression_GSE15852.csv", row.names = TRUE)
write.csv(pheno, "Output/Phenotype_GSE15852.csv", row.names = TRUE)
saveRDS(filtered_mat, "Output/Filtered_Expression_GSE15852.rds")
saveRDS(normalized_data, "Output/Normalized_Data_GSE15852.rds")

# ============================================================================
# 12. Summary Report
# ============================================================================
summary_report <- paste0(
  "===============================================\n",
  "  GSE15852 PREPROCESSING SUMMARY\n",
  "===============================================\n\n",
  "Dataset: GSE15852\n",
  "Total Samples: ", total_samples, " (Normal: ", normal_count, ", Cancer: ", cancer_count, ")\n\n",
  "Probes:\n",
  "  Before Filtering: ", nrow(norm_mat), "\n",
  "  After Filtering: ", nrow(filtered_mat), "\n",
  "  Removed: ", nrow(norm_mat) - nrow(filtered_mat), "\n",
  "  Threshold: ", threshold, "\n\n",
  "Quality Control:\n",
  "  Outliers BEFORE normalization: ", outliers_before, "\n",
  "  Outliers AFTER normalization: ", outliers_after, "\n\n",
  "Groups: Normal vs Cancer\n\n",
  "===============================================\n"
)

writeLines(summary_report, "Output/Summary_Report.txt")
cat(summary_report)

# ============================================================================
# 13. Save Session & Workspace
# ============================================================================
sink("Output/SessionInfo.txt")
sessionInfo()
sink()

# Save workspace for GitHub
save.image("GSE15852_Microarray_Analysis.RData")

