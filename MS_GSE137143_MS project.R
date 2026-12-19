# MS / GSE137143 

project_dir <- getwd()
setwd(project_dir)
set.seed(2026)
cell_types <- c("CD4", "CD8", "CD14")
panel6_features <- c("CD4_CSKMT", "CD4_RNR2", "CD4_OMG",
                     "CD14_CBX3P2", "CD14_FBXO40", "CD14_AGRP")
deg_dir <- project_dir
FDR_CUTOFF <- 0.05

# ===== 01 | DESeq2 — annotation, QC, differential expression =====

library(GEOquery)
library(DESeq2)
library(edgeR)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(stringr)
library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(PCAtools)
library(EnhancedVolcano)
library(circlize)
library(data.table)
library(grid)

cat("\nPackages loaded.\n")

annot <- fread("Human.GRCh38.p13.annot.tsv", header = TRUE, sep = "\t",
               stringsAsFactors = FALSE, data.table = FALSE)

cat("\nAnnotation file loaded.\n")
cat("  - Annotation dimensions:", dim(annot), "\n")
cat("  - Available columns:\n")
print(colnames(annot))
cat("  - First three rows:\n")
print(head(annot, 3))

geneid_col <- grep("GeneID|gene_id|Gene_ID", colnames(annot), value = TRUE, ignore.case = TRUE)[1]
symbol_col <- grep("Symbol|symbol|GeneSymbol", colnames(annot), value = TRUE, ignore.case = TRUE)[1]

if (is.na(geneid_col) || is.na(symbol_col)) {
  stop("GeneID or Symbol column not found in the annotation file.")
}

cat("  - GeneID column:", geneid_col, "\n")
cat("  - Symbol column:", symbol_col, "\n")

gene_map <- annot[, c(geneid_col, symbol_col)]
colnames(gene_map) <- c("GeneID", "Symbol")

gene_map <- gene_map[!is.na(gene_map$Symbol) & gene_map$Symbol != "" & gene_map$Symbol != "-", ]

gene_map <- gene_map[!duplicated(gene_map$GeneID), ]

cat("  - GeneID-to-symbol mappings:", nrow(gene_map), "\n")

count_file <- "GSE137143_raw_counts_GRCh38.p13_NCBI (1).tsv"
if (!file.exists(count_file)) {
  stop("Count matrix file not found.")
}

raw_counts <- fread(count_file, data.table = FALSE)

cat("\nCount matrix loaded.\n")
cat("  - Initial dimensions:", dim(raw_counts), "\n")
cat("  - First column name:", colnames(raw_counts)[1], "\n")
cat("  - First five values:\n")
print(head(raw_counts[, 1], 5))

gene_ids <- as.character(raw_counts[, 1])

matched_symbols <- gene_map$Symbol[match(gene_ids, gene_map$GeneID)]

final_names <- ifelse(is.na(matched_symbols), gene_ids, matched_symbols)

dup_names <- duplicated(final_names)
cat("  - Duplicate gene labels:", sum(dup_names), "\n")

if (sum(dup_names) > 0) {
  final_names <- make.unique(final_names, sep = "_")
  cat("  - Duplicate gene labels disambiguated with numeric suffixes.\n")
}

raw_counts <- raw_counts[, -1]
count_matrix <- as.matrix(raw_counts)
rownames(count_matrix) <- final_names

count_matrix <- count_matrix[rowSums(count_matrix) > 0, ]

cat("\n  - Final count matrix dimensions:", dim(count_matrix), "\n")
cat("  - First ten gene labels:\n")
print(head(rownames(count_matrix), 10))

gse <- getGEO("GSE137143", GSEMatrix = TRUE, getGPL = FALSE)[[1]]
metadata <- pData(gse)

metadata <- metadata %>%
  mutate(
    cell_type = case_when(
      str_detect(title, "CD14") ~ "CD14",
      str_detect(title, "CD4")  ~ "CD4",
      str_detect(title, "CD8")  ~ "CD8",
      TRUE ~ NA_character_
    ),
    condition = case_when(
      str_detect(title, "Healthy") ~ "Control",
      str_detect(title, "MS")      ~ "MS",
      TRUE ~ NA_character_
    ),
    donor = str_extract(title, "\\b\\d+[a-z]?\\b")
  )

metadata_clean <- metadata %>%
  filter(!is.na(cell_type), !is.na(condition), !is.na(donor)) %>%
  filter(!str_detect(title, "rep"))

cat("\nMetadata prepared.\n")
print(table(metadata_clean$cell_type, metadata_clean$condition))

common_samples <- intersect(colnames(count_matrix), metadata_clean$geo_accession)
count_matrix <- count_matrix[, common_samples]
metadata_clean <- metadata_clean[metadata_clean$geo_accession %in% common_samples, ]
metadata_clean <- metadata_clean[match(common_samples, metadata_clean$geo_accession), ]

cat("\nSample matching complete; matched samples:", length(common_samples), "\n")

cell_types <- c("CD4", "CD8", "CD14")

for (ct in cell_types) {
  cat("\n========================================\n")
  cat("Analysis started:", ct, "\n")
  cat("========================================\n")

  idx <- metadata_clean$cell_type == ct
  count_ct <- count_matrix[, idx]
  meta_ct <- metadata_clean[idx, ]
  meta_ct$condition <- factor(meta_ct$condition, levels = c("Control", "MS"))

  cat("\nSelected", ct, "samples:", ncol(count_ct), "\n")
  print(table(meta_ct$condition))

  dge <- DGEList(counts = count_ct, group = meta_ct$condition)
  keep <- filterByExpr(dge, group = meta_ct$condition,
                       min.count = 5, min.total.count = 10,
                       large.n = 30, min.prop = 0.2)
  count_ct <- count_ct[keep, ]

  cat("\nGene filtering complete.\n")
  cat("  - Before filtering:", nrow(dge$counts), "\n")
  cat("  - After filtering:", nrow(count_ct), "\n")

  dds <- DESeqDataSetFromMatrix(
    countData = count_ct,
    colData = meta_ct,
    design = ~ condition
  )
  dds <- DESeq(dds)

  cat("\nDESeq2 completed.\n")

  vsd <- vst(dds, blind = TRUE)
  mat_vst <- assay(vsd)

  cat("\nVST completed.\n")

  pca_obj <- pca(mat_vst, metadata = meta_ct, removeVar = 0.1)

  pca_biplot <- biplot(pca_obj,
                       colby = "condition",
                       colkey = c("Control" = "blue", "MS" = "red"),
                       hline = 0, vline = 0,
                       legendPosition = 'right',
                       title = paste("PCA -", ct))
  ggsave(paste0("PCA_biplot_", ct, ".png"), plot = pca_biplot, width = 8, height = 6)

  pca_scree <- screeplot(pca_obj, components = getComponents(pca_obj, 1:20))
  ggsave(paste0("PCA_scree_", ct, ".png"), plot = pca_scree, width = 8, height = 6)

  cat("\nPCA completed.\n")

  sampleDists <- dist(t(mat_vst))
  sampleDistMatrix <- as.matrix(sampleDists)
  rownames(sampleDistMatrix) <- paste(vsd$condition, vsd$donor, sep = "-")
  colnames(sampleDistMatrix) <- NULL
  colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

  heatmap_obj <- pheatmap::pheatmap(sampleDistMatrix,
                                    clustering_distance_rows = sampleDists,
                                    clustering_distance_cols = sampleDists,
                                    clustering_method = "complete",
                                    col = colors,
                                    silent = TRUE)

  png(paste0("Heatmap_clustering_", ct, ".png"), width = 900, height = 800)
  grid.newpage()
  grid.draw(heatmap_obj$gtable)
  dev.off()

  cat("\nSample-distance heatmap saved.\n")

  pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
  center <- colMeans(pca_data[, c("PC1", "PC2")])
  distances <- sqrt((pca_data$PC1 - center[1])^2 + (pca_data$PC2 - center[2])^2)
  threshold <- mean(distances) + 2 * sd(distances)
  outliers <- pca_data$name[distances > threshold]

  cat("\nOutlier detection:\n")
  cat("  - Threshold:", round(threshold, 2), "\n")
  cat("  - Number of outliers:", length(outliers), "\n")

  if (length(outliers) > 0) {
    cat("  - Outlier IDs:", paste(outliers, collapse = ", "), "\n")

    keep_samples <- !(colnames(count_ct) %in% outliers)
    count_ct <- count_ct[, keep_samples]
    meta_ct <- meta_ct[keep_samples, ]

    dds <- DESeqDataSetFromMatrix(countData = count_ct, colData = meta_ct, design = ~ condition)
    dds <- DESeq(dds)
    vsd <- vst(dds, blind = TRUE)
    mat_vst <- assay(vsd)

    cat("  - Outliers removed; remaining samples:", ncol(count_ct), "\n")

    sampleDists <- dist(t(mat_vst))
    sampleDistMatrix <- as.matrix(sampleDists)
    rownames(sampleDistMatrix) <- paste(vsd$condition, vsd$donor, sep = "-")
    colnames(sampleDistMatrix) <- NULL

    heatmap_obj2 <- pheatmap::pheatmap(sampleDistMatrix,
                                       clustering_distance_rows = sampleDists,
                                       clustering_distance_cols = sampleDists,
                                       clustering_method = "complete",
                                       col = colors,
                                       silent = TRUE)

    png(paste0("Heatmap_clustering_", ct, "_after_outlier_removal.png"), width = 900, height = 800)
    grid.newpage()
    grid.draw(heatmap_obj2$gtable)
    dev.off()

    cat("  - Heatmap after outlier removal saved.\n")
  } else {
    cat("  - No outliers identified.\n")
  }

  res <- results(dds, contrast = c("condition", "MS", "Control"),
                 alpha = 0.05,
                 independentFiltering = FALSE,
                 cooksCutoff = FALSE)
  res <- res[order(res$padj), ]
  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  res_df <- res_df[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]

  write.csv(res_df, paste0("DESeq2_results_", ct, ".csv"), row.names = FALSE)

  cat("\nDESeq2 results exported.\n")
  cat("  - Total tested genes:", nrow(res_df), "\n")
  cat("  - padj < 0.05:", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
  cat("  - padj < 0.1:", sum(res_df$padj < 0.1, na.rm = TRUE), "\n")

  sig_genes <- res_df %>% filter(padj < 0.05 & abs(log2FoldChange) >= 0.5)
  write.csv(sig_genes, paste0("DEG_significant_", ct, ".csv"), row.names = FALSE)

  broad_genes <- res_df %>% filter(padj < 0.05)
  write.csv(broad_genes, paste0("DEG_broad_", ct, ".csv"), row.names = FALSE)

  cat("\nCandidate genes filtered.\n")
  cat("  - Main threshold (padj < 0.05, |log2FC| >= 0.5):", nrow(sig_genes), "\n")
  cat("  - Broad threshold (padj < 0.05, no log2FC restriction):", nrow(broad_genes), "\n")
  cat("  - Higher expression (main):", sum(sig_genes$log2FoldChange > 0), "\n")
  cat("  - Lower expression (main):", sum(sig_genes$log2FoldChange < 0), "\n")

  if (nrow(sig_genes) > 0) {
    top_genes <- head(sig_genes$gene_id, 15)

    volcano_plot <- EnhancedVolcano(res_df,
                                    lab = res_df$gene_id,
                                    x = 'log2FoldChange',
                                    y = 'padj',
                                    selectLab = top_genes,
                                    title = paste("Volcano -", ct),
                                    pCutoff = 0.05,
                                    FCcutoff = 0.5,
                                    pointSize = 2.0,
                                    labSize = 4.0,
                                    drawConnectors = TRUE,
                                    widthConnectors = 0.5,
                                    max.overlaps = 30)
    ggsave(paste0("Volcano_Enhanced_", ct, ".png"), plot = volcano_plot, width = 9, height = 8)

    cat("\nVolcano plot saved.\n")
  }

  res_df$significant <- ifelse(res_df$padj < 0.05 & abs(res_df$log2FoldChange) >= 0.5,
                               "Significant", "Not Significant")

  ma_plot <- ggplot(res_df, aes(x = baseMean, y = log2FoldChange, color = significant)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_x_log10() +
    scale_color_manual(values = c("Significant" = "red", "Not Significant" = "grey")) +
    geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed", color = "blue") +
    labs(title = paste("MA Plot -", ct),
         x = "Mean Normalized Counts (log10)",
         y = "log2 Fold Change") +
    theme_minimal()
  ggsave(paste0("MA_plot_", ct, ".png"), plot = ma_plot, width = 8, height = 6)

  cat("MA plot saved.\n")

  if (nrow(sig_genes) > 0) {
    top_genes_heatmap <- head(sig_genes$gene_id, 50)
    top_genes_heatmap <- top_genes_heatmap[top_genes_heatmap %in% rownames(mat_vst)]

    if (length(top_genes_heatmap) > 1) {
      mat_top <- mat_vst[top_genes_heatmap, ]
      mat_scaled <- t(scale(t(mat_top)))

      ha <- HeatmapAnnotation(
        Condition = meta_ct$condition,
        col = list(Condition = c("Control" = "blue", "MS" = "red"))
      )

      ht <- Heatmap(mat_scaled,
                    name = "Z-score",
                    top_annotation = ha,
                    show_row_names = TRUE,
                    show_column_names = FALSE,
                    cluster_rows = TRUE,
                    cluster_columns = TRUE,
                    column_title = paste("Top 50 DEGs -", ct))

      png(paste0("Heatmap_Complex_", ct, ".png"), width = 900, height = 1100)
      draw(ht)
      dev.off()

      cat("Top-gene heatmap saved.\n")
    }
  }

  saveRDS(pca_obj, paste0("PCA_object_", ct, ".rds"))
  saveRDS(dds, paste0("DESeq2_object_", ct, ".rds"))
  saveRDS(res_df, paste0("res_df_", ct, ".rds"))
  saveRDS(sig_genes, paste0("sig_genes_", ct, ".rds"))
  saveRDS(broad_genes, paste0("broad_genes_", ct, ".rds"))

  cat("\nR objects saved.\n")
  cat("\nAnalysis finished:", ct, "\n")
}

cat("\n========================================\n")
cat("Analysis complete.\n")
cat("========================================\n")

# ===== 02 | Donor-matched TPM input matrices for exploratory ML =====

setwd(project_dir)

library(data.table)
library(dplyr)
library(stringr)
library(GEOquery)
library(tidyr)

cat("\nPackages loaded.\n")

extract_number <- function(x) {
  x <- as.character(x)
  result <- suppressWarnings(as.numeric(x))
  needs_extract <- is.na(result) & !is.na(x) & trimws(x) != ""
  if (any(needs_extract)) {
    result[needs_extract] <- suppressWarnings(
      as.numeric(str_extract(x[needs_extract], "\\d+\\.?\\d*"))
    )
  }
  return(result)
}

extract_text <- function(x) {
  x <- as.character(x)
  result <- trimws(x)
  has_prefix <- str_detect(result, ": ")
  if (any(has_prefix, na.rm = TRUE)) {
    result[has_prefix] <- trimws(str_extract(result[has_prefix], "(?<=: ).*"))
  }
  result[result == "" | is.na(result)] <- NA
  return(result)
}

annot <- fread("Human.GRCh38.p13.annot.tsv", header = TRUE, sep = "\t", data.table = FALSE)

geneid_col <- grep("GeneID|gene_id|Gene_ID", colnames(annot), value = TRUE, ignore.case = TRUE)[1]
symbol_col <- grep("Symbol|symbol|GeneSymbol", colnames(annot), value = TRUE, ignore.case = TRUE)[1]

if (is.na(geneid_col) || is.na(symbol_col)) {
  stop("GeneID or Symbol column not found in the annotation file.")
}

gene_map <- annot[, c(geneid_col, symbol_col)]
colnames(gene_map) <- c("GeneID", "Symbol")
gene_map <- gene_map[!is.na(gene_map$Symbol) & gene_map$Symbol != "" & gene_map$Symbol != "-", ]
gene_map <- gene_map[!duplicated(gene_map$GeneID), ]

cat("\nGeneID-to-symbol mapping created; rows:", nrow(gene_map), "\n")

tpm_data <- fread("GSE137143_norm_counts_TPM_GRCh38.p13_NCBI.tsv", data.table = FALSE)
cat("\nTPM file loaded; initial dimensions:", dim(tpm_data), "\n")

gene_ids <- as.character(tpm_data[, 1])
matched_symbols <- gene_map$Symbol[match(gene_ids, gene_map$GeneID)]
final_names <- ifelse(is.na(matched_symbols), gene_ids, matched_symbols)
final_names <- make.unique(final_names, sep = "_")

tpm_matrix <- as.matrix(tpm_data[, -1])
rownames(tpm_matrix) <- final_names

cat("  - TPM dimensions after annotation:", dim(tpm_matrix), "\n")

if (file.exists("metadata_raw.rds")) {
  metadata <- readRDS("metadata_raw.rds")
  cat("\nMetadata loaded from RDS.\n")
} else {
  gse <- getGEO("GSE137143", GSEMatrix = TRUE, getGPL = FALSE)[[1]]
  metadata <- pData(gse)
  saveRDS(metadata, "metadata_raw.rds")
  cat("\nMetadata downloaded from GEO and cached.\n")
}

cat("\nAvailable metadata columns:\n")
print(colnames(metadata))

if (!"title" %in% colnames(metadata)) {
  stop("The metadata title column is missing; check the data structure.")
}

metadata <- metadata %>%
  mutate(
    title_str = as.character(.data[["title"]]),
    cell_type = case_when(
      str_detect(title_str, "CD14") ~ "CD14",
      str_detect(title_str, "CD4")  ~ "CD4",
      str_detect(title_str, "CD8")  ~ "CD8",
      TRUE ~ NA_character_
    ),
    condition = case_when(
      str_detect(title_str, "Healthy") ~ "Control",
      str_detect(title_str, "MS")      ~ "MS",
      TRUE ~ NA_character_
    ),
    donor = str_extract(title_str, "\\b\\d+[a-z]?\\b")
  )

metadata_clean <- data.frame(
  geo_accession = metadata$geo_accession,
  cell_type     = metadata$cell_type,
  condition     = metadata$condition,
  donor         = metadata$donor,
  stringsAsFactors = FALSE
)

if ("age at exam:ch1" %in% colnames(metadata)) {
  metadata_clean$age <- extract_number(metadata[["age at exam:ch1"]])
  cat("\nNon-missing age values:", sum(!is.na(metadata_clean$age)), "\n")
} else {
  metadata_clean$age <- NA
  cat("\nAge metadata column not found.\n")
}

if ("gender:ch1" %in% colnames(metadata)) {
  gender_raw <- extract_text(metadata[["gender:ch1"]])
  gender_raw <- toupper(trimws(gender_raw))

  metadata_clean$gender <- case_when(
    gender_raw %in% c("F", "FEMALE") ~ "Female",
    gender_raw %in% c("M", "MALE")   ~ "Male",
    TRUE ~ gender_raw
  )

  cat("\nSex distribution:\n")
  print(table(metadata_clean$gender, useNA = "ifany"))
} else {
  metadata_clean$gender <- NA
  cat("\nSex metadata column not found.\n")
}

if ("disease duration:ch1" %in% colnames(metadata)) {
  metadata_clean$disease_duration <- extract_number(metadata[["disease duration:ch1"]])
  cat("\nNon-missing disease-duration values:",
      sum(!is.na(metadata_clean$disease_duration)), "\n")
} else {
  metadata_clean$disease_duration <- NA
}

if ("disease subtypes:ch1" %in% colnames(metadata)) {
  metadata_clean$disease_subtype <- extract_text(metadata[["disease subtypes:ch1"]])
  cat("\nDisease subtype distribution:\n")
  print(table(metadata_clean$disease_subtype, useNA = "ifany"))
} else {
  metadata_clean$disease_subtype <- NA
}

if ("edss:ch1" %in% colnames(metadata)) {
  metadata_clean$edss <- extract_number(metadata[["edss:ch1"]])
  cat("\nNon-missing EDSS values:", sum(!is.na(metadata_clean$edss)), "\n")
} else {
  metadata_clean$edss <- NA
}

metadata_clean <- metadata_clean %>%
  mutate(
    age              = as.numeric(age),
    disease_duration = as.numeric(disease_duration),
    edss             = as.numeric(edss),
    gender           = as.factor(gender),
    disease_subtype  = as.factor(disease_subtype),
    condition        = factor(condition, levels = c("Control", "MS")),
    cell_type        = factor(cell_type)
  )

metadata_clean <- metadata_clean %>%
  filter(!is.na(cell_type), !is.na(condition), !is.na(donor)) %>%
  filter(!str_detect(geo_accession, "rep"))

cat("\nMetadata cleaned; dimensions:", dim(metadata_clean), "\n")
cat("  - Group distribution:\n")
print(table(metadata_clean$condition))
cat("  - Cell population distribution:\n")
print(table(metadata_clean$cell_type))
cat("  - Sex distribution:\n")
print(table(metadata_clean$gender, useNA = "ifany"))
cat("  - Disease subtype distribution:\n")
print(table(metadata_clean$disease_subtype, useNA = "ifany"))
cat("  - EDSS summary:\n")
print(summary(metadata_clean$edss))
cat("  - Age summary:\n")
print(summary(metadata_clean$age))

cell_types <- c("CD4", "CD8", "CD14")

broad_base_names <- c(
  "CD4"  = "DEG_broad_CD4",
  "CD8"  = "DEG_broad_CD8",
  "CD14" = "DEG_broad_CD14"
)

find_broad_file <- function(base_name) {
  candidates <- c(
    paste0(base_name, ".csv"),
    paste0(base_name, ".CSV"),
    paste0(base_name, ".txt"),
    base_name
  )
  for (f in candidates) {
    if (file.exists(f)) return(f)
  }
  return(NA)
}

for (ct in cell_types) {
  cat("\n========================================\n")
  cat("Building ML input for:", ct, "\n")
  cat("========================================\n")

  broad_base <- broad_base_names[ct]
  broad_file <- find_broad_file(broad_base)

  if (is.na(broad_file)) {
    cat("  - Broad DEG file not found:", broad_base, "\n")
    next
  }

  broad_genes <- read.csv(broad_file, stringsAsFactors = FALSE)
  gene_list <- broad_genes$gene_id

  cat("  - File loaded:", broad_file, "\n")
  cat("  - Broad DEG genes:", length(gene_list), "\n")

  common_genes <- intersect(gene_list, rownames(tpm_matrix))
  cat("  - Genes overlapping TPM:", length(common_genes), "\n")

  if (length(common_genes) == 0) {
    cat("  - No matching genes found.\n")
    next
  }

  tpm_sub <- tpm_matrix[common_genes, , drop = FALSE]

  tpm_t <- as.data.frame(t(tpm_sub))
  tpm_t$geo_accession <- rownames(tpm_t)

  meta_ct <- metadata_clean[metadata_clean$cell_type == ct, ]

  common_samples <- intersect(meta_ct$geo_accession, tpm_t$geo_accession)
  if (length(common_samples) == 0) {
    cat("  - No matching samples found.\n")
    next
  }

  meta_ct <- meta_ct[meta_ct$geo_accession %in% common_samples, ]
  tpm_t <- tpm_t[tpm_t$geo_accession %in% common_samples, ]

  merged_data <- merge(meta_ct, tpm_t, by = "geo_accession", all = FALSE)

  output_file <- paste0("ML_input_", ct, ".csv")
  n_meta_cols <- ncol(meta_ct)

  tryCatch({
    write.csv(merged_data, output_file, row.names = FALSE)
    cat("  - File saved:", output_file, "\n")
  }, error = function(e) {
    output_file_alt <- paste0("ML_input_", ct, "_",
                              format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    write.csv(merged_data, output_file_alt, row.names = FALSE)
    cat("  - Primary output locked; saved as:", output_file_alt, "\n")
  })

  cat("  - Final dimensions:", dim(merged_data), "\n")
  cat("  - Number of samples:", nrow(merged_data), "\n")
  cat("  - Metadata columns:", n_meta_cols, "\n")
  cat("  - Gene columns:", ncol(merged_data) - n_meta_cols, "\n")
  cat("  - Group distribution:\n")
  print(table(merged_data$condition))
}

cat("\n========================================\n")
cat("ML input construction complete.\n")
cat("========================================\n")

# ===== 03 | Prepare DESeq2 Wald-ranked genes and stable NCBI identifiers =====

setwd(project_dir)

cran_packages <- c(
  "data.table", "dplyr", "ggplot2",
  "pheatmap", "msigdbr", "Matrix", "R.utils"
)

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

for (pkg in c("DESeq2", "edgeR", "fgsea")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

library(DESeq2)
library(edgeR)
library(fgsea)
library(data.table)
library(Matrix)
library(ggplot2)
library(pheatmap)
library(msigdbr)
library(dplyr)

if (!"collection" %in% names(formals(msigdbr::msigdbr))) {
  stop("msigdbr is outdated; update the package and restart R.")
}

if (!"fora" %in% getNamespaceExports("fgsea")) {
  stop("fgsea is outdated; update with BiocManager.")
}

cell_types <- c("CD4", "CD8", "CD14")
FDR_CUTOFF <- 0.05

out_dir <- "Post_DEG_results"
dir.create(out_dir, showWarnings = FALSE)

save_table <- function(x, filename) {

  x <- as.data.frame(x)

  for (column in names(x)) {
    if (is.list(x[[column]])) {
      x[[column]] <- vapply(
        x[[column]],
        function(z) paste(z, collapse = ";"),
        character(1)
      )
    }
  }

  write.csv(
    x, file.path(out_dir, filename),
    row.names = FALSE, na = "",
    fileEncoding = "UTF-8"
  )
}

annotation_file <- "Human.GRCh38.p13.annot.tsv"
count_file <- "GSE137143_raw_counts_GRCh38.p13_NCBI (1).tsv"

needed_files <- c(
  annotation_file,
  count_file,
  paste0("DESeq2_results_", cell_types, ".csv"),
  paste0("DESeq2_object_", cell_types, ".rds")
)

if (!all(file.exists(needed_files))) {
  stop(
    "Missing input files:\n",
    paste(needed_files[!file.exists(needed_files)], collapse = "\n")
  )
}

annot <- fread(
  annotation_file,
  data.table = FALSE,
  colClasses = "character"
)

geneid_col <- grep(
  "GeneID|gene_id|Gene_ID",
  names(annot), value = TRUE, ignore.case = TRUE
)[1]

symbol_col <- grep(
  "Symbol|symbol|GeneSymbol",
  names(annot), value = TRUE, ignore.case = TRUE
)[1]

if (is.na(geneid_col) || is.na(symbol_col)) {
  stop("GeneID or Symbol column not found in the annotation file.")
}

gene_map <- annot[, c(geneid_col, symbol_col)]
names(gene_map) <- c("GeneID", "Symbol")

gene_map <- gene_map[
  !is.na(gene_map$Symbol) &
    gene_map$Symbol != "" &
    gene_map$Symbol != "-",
]

gene_map <- gene_map[!duplicated(gene_map$GeneID), ]

original_ids <- fread(
  count_file,
  select = 1,
  colClasses = "character",
  data.table = FALSE
)[[1]]

if (
  anyNA(original_ids) ||
  anyDuplicated(original_ids) > 0 ||
  !all(grepl("^[0-9]+$", original_ids))
) {
  stop("The first column of the count file must contain unique NCBI Gene IDs.")
}

symbols <- gene_map$Symbol[match(original_ids, gene_map$GeneID)]

labels <- ifelse(is.na(symbols), original_ids, symbols)

id_map <- data.frame(
  gene_id = make.unique(labels, sep = "_"),
  EntrezID = original_ids,
  Symbol = symbols,
  stringsAsFactors = FALSE
)

save_table(id_map, "Gene_ID_mapping.csv")

DE <- list()
DDS <- list()
ranks <- list()
sample_tables <- list()

numeric_columns <- c(
  "baseMean", "log2FoldChange", "lfcSE",
  "stat", "pvalue", "padj"
)

for (ct in cell_types) {

  x <- read.csv(
    paste0("DESeq2_results_", ct, ".csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  if (!all(c("gene_id", numeric_columns) %in% names(x))) {
    stop("Required columns are missing from the results file for ", ct)
  }

  x$gene_id <- as.character(x$gene_id)

  if (anyNA(x$gene_id) || anyDuplicated(x$gene_id) > 0) {
    stop("Gene IDs in the results file require review for ", ct)
  }

  for (column in numeric_columns) {
    old <- x[[column]]
    x[[column]] <- suppressWarnings(as.numeric(old))

    if (any(!is.na(old) & is.na(x[[column]]))) {
      stop("Non-numeric value in column ", column, " for cell population ", ct)
    }
  }

  x <- left_join(x, id_map, by = "gene_id")

  if (anyNA(x$EntrezID)) {
    save_table(
      x %>% filter(is.na(EntrezID)),
      paste0("CHECK_mapping_", ct, ".csv")
    )
    stop("Incomplete gene ID mapping for ", ct, "; see CHECK file.")
  }

  dds <- readRDS(paste0("DESeq2_object_", ct, ".rds"))

  if (!setequal(rownames(dds), x$gene_id)) {
    stop("The CSV and DESeq2 object do not originate from the same analysis for ", ct)
  }

  x$cell_type <- ct
  x$present_in_DE <- TRUE

  DE[[ct]] <- x
  DDS[[ct]] <- dds

  md <- as.data.frame(colData(dds))
  md$sample_id <- colnames(dds)
  md$cell_type <- ct
  sample_tables[[ct]] <- md

  ranked <- x %>%
    filter(is.finite(stat), is.finite(pvalue))

  ranked <- ranked[order(-ranked$stat, ranked$EntrezID), ]

  if (anyDuplicated(ranked$EntrezID) > 0) {
    stop("Duplicate Entrez IDs in the ranked list for ", ct)
  }

  ranks[[ct]] <- setNames(ranked$stat, ranked$EntrezID)

  save_table(
    ranked %>% select(gene_id, EntrezID, stat),
    paste0("Ranked_genes_", ct, ".csv")
  )

  cat(
    "\n", ct,
    "\n", ct, "| Sample count:", ncol(dds),
    "| Ranked genes:", length(ranks[[ct]]),
    "\n"
  )
}

de_all <- bind_rows(DE)

save_table(
  bind_rows(sample_tables),
  "Final_RNAseq_samples.csv"
)

# ===== 04 | Hallmark GSEA (fgseaMultilevel; full signed Wald ranking) =====


make_pathways <- function(db) {

  membership <- db %>%
    filter(!is.na(ncbi_gene), ncbi_gene != "") %>%
    transmute(
      pathway = gs_name,
      EntrezID = as.character(ncbi_gene)
    ) %>%
    distinct()

  split(membership$EntrezID, membership$pathway)
}

pathway_labels <- function(x) {
  x <- gsub("_", " ", x)
  vapply(
    x,
    function(z) paste(strwrap(z, width = 55), collapse = "\n"),
    character(1)
  )
}

gene_labels <- setNames(id_map$gene_id, id_map$EntrezID)

run_gsea <- function(ct, pathways, database) {

  set.seed(2026 + match(ct, cell_types))

  result <- as.data.frame(
    fgseaMultilevel(
      pathways = pathways,
      stats = ranks[[ct]],
      minSize = 15,
      maxSize = 500,
      eps = 0,
      scoreType = "std",
      nPermSimple = 10000,
      nproc = 1
    )
  )

  if (nrow(result) == 0) {
    stop("GSEA returned no results for ", database, " and ", ct)
  }

  result <- result[order(result$padj, result$pval, na.last = TRUE), ]
  result$cell_type <- ct
  result$database <- database

  result$leadingEdge_labels <- vapply(
    result$leadingEdge,
    function(ids) {
      paste(unname(gene_labels[as.character(ids)]), collapse = ";")
    },
    character(1)
  )

  selected_panel <- panel_results %>%
    filter(cell_type == ct, !is.na(EntrezID))

  result$panel_hits <- vapply(
    result$leadingEdge,
    function(ids) {
      paste(
        selected_panel$feature[
          selected_panel$EntrezID %in% as.character(ids)
        ],
        collapse = ";"
      )
    },
    character(1)
  )

  prefix <- paste(database, ct, sep = "_")

  save_table(result, paste0(prefix, "_GSEA_all.csv"))
  saveRDS(result, file.path(out_dir, paste0(prefix, "_GSEA.rds")))

  significant <- result %>%
    filter(!is.na(padj), padj < FDR_CUTOFF, is.finite(NES))

  save_table(
    significant,
    paste0(prefix, "_GSEA_significant.csv")
  )

  cat("\n", prefix, ": significant pathways =", nrow(significant), "\n")

  if (anyNA(result$pval)) {
    warning(prefix, ": some pathways have missing P values; inspect fgsea warnings.")
  }

  if (nrow(significant) == 0) return(result)

  top <- head(significant, 15)

  p <- ggplot(
    top,
    aes(NES, reorder(pathway, NES), fill = NES > 0)
  ) +
    geom_col() +
    geom_vline(xintercept = 0, color = "grey50") +
    scale_y_discrete(labels = pathway_labels) +
    scale_fill_manual(
      values = c("FALSE" = "#2166AC", "TRUE" = "#B2182B")
    ) +
    labs(
      title = prefix,
      subtitle = "All displayed pathways: BH FDR < 0.05",
      x = "Normalized enrichment score",
      y = NULL
    ) +
    theme_bw() +
    theme(legend.position = "none")

  print(p)

  ggsave(
    file.path(out_dir, paste0(prefix, "_barplot.png")),
    plot = p, width = 12,
    height = max(5, nrow(top) * 0.6 + 2),
    dpi = 300
  )

  indices <- c(
    which(significant$NES > 0)[1],
    which(significant$NES < 0)[1]
  )

  for (i in indices[!is.na(indices)]) {

    pathway <- significant$pathway[i]
    direction <- ifelse(significant$NES[i] > 0, "positive", "negative")

    curve <- plotEnrichment(pathways[[pathway]], ranks[[ct]]) +
      labs(
        title = prefix,
        subtitle = pathway_labels(pathway),
        caption = paste(
          "NES =", round(significant$NES[i], 2),
          "| BH FDR =", signif(significant$padj[i], 3)
        )
      )

    print(curve)

    ggsave(
      file.path(out_dir, paste0(prefix, "_curve_", direction, ".png")),
      plot = curve, width = 10, height = 6, dpi = 300
    )
  }

  result
}

hallmark_db <- msigdbr(
  db_species = "HS",
  species = "Homo sapiens",
  collection = "H"
)

hallmark_pathways <- make_pathways(hallmark_db)

saveRDS(
  hallmark_db,
  file.path(out_dir, "Hallmark_database_used.rds")
)

hallmark_results <- list()

for (ct in cell_types) {
  hallmark_results[[ct]] <- run_gsea(
    ct, hallmark_pathways, "Hallmark"
  )
}

# ===== 05 | GO BP/MF/CC and Reactome GSEA =====

for (ont in c("BP", "MF", "CC")) {
  database <- paste0("GO_", ont)
  db <- msigdbr::msigdbr(db_species="HS", species="Homo sapiens",
                        collection="C5", subcollection=paste0("GO:", ont))
  pathways <- make_pathways(db)
  saveRDS(db, file.path(out_dir, paste0(database, "_database_used.rds")))
  for (ct in cell_types) {
    run_gsea(ct, pathways, database)
  }
}
reactome_db <- msigdbr::msigdbr(db_species="HS", species="Homo sapiens",
                               collection="C2", subcollection="CP:REACTOME")
reactome_pathways <- make_pathways(reactome_db)
saveRDS(reactome_db, file.path(out_dir, "Reactome_database_used.rds"))
for (ct in cell_types) run_gsea(ct, reactome_pathways, "Reactome")

# ===== 06 | Direction-specific post-DEG over-representation analysis =====

run_ora_saved <- function(ct, database, pathways, direction) {
  x <- DE[[ct]]
  bg <- intersect(x$EntrezID[is.finite(x$pvalue)], unique(unlist(pathways, use.names=FALSE)))
  fore <- x$EntrezID[!is.na(x$padj) & x$padj < FDR_CUTOFF &
                     (if (direction == "Up") x$log2FoldChange > 0 else x$log2FoldChange < 0)]
  fore <- intersect(fore, bg)
  if (length(fore) == 0L) return(invisible(NULL))
  ans <- as.data.frame(fgsea::fora(pathways=pathways, genes=fore,
                                  universe=bg, minSize=15, maxSize=500))
  key <- paste("ORA", database, ct, direction, sep="_")
  save_table(ans, paste0(key,"_all.csv"))
  save_table(ans[!is.na(ans$padj) & ans$padj < FDR_CUTOFF,,drop=FALSE],
             paste0(key,"_significant.csv"))
  invisible(ans)
}
for (ont in c("BP", "MF", "CC")) {
  db <- paste0("GO_",ont)
  pathways <- make_pathways(readRDS(file.path(out_dir, paste0(db,"_database_used.rds"))))
  for (ct in cell_types) for (direction in c("Up","Down"))
    run_ora_saved(ct,db,pathways,direction)
}
for (ct in cell_types) for (direction in c("Up","Down"))
  run_ora_saved(ct,"Reactome",reactome_pathways,direction)

# ===== 07 | WGCNA — expression QC, signed networks, module–disease associations =====


if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bio_packages <- c(
  "DESeq2", "impute", "preprocessCore",
  "GO.db", "AnnotationDbi"
)

missing_bio <- bio_packages[
  !vapply(bio_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_bio) > 0) {
  BiocManager::install(
    missing_bio,
    ask = FALSE,
    update = FALSE
  )
}

cran_packages <- c(
  "WGCNA", "ggplot2", "dplyr",
  "pheatmap", "ggrepel", "digest", "sandwich"
)

missing_cran <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_cran) > 0) {
  install.packages(missing_cran)
}

library(DESeq2)
library(ggplot2)
library(dplyr)
library(pheatmap)
library(ggrepel)
library(WGCNA)

WGCNA::disableWGCNAThreads()

set.seed(2026)


deg_dir <- project_dir

wgcna_dir <- file.path(project_dir, "WGCNA_results")

dir.create(
  wgcna_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cell_types <- c("CD4", "CD8", "CD14")

required_files <- c(
  file.path(
    deg_dir,
    paste0("DESeq2_object_", cell_types, ".rds")
  ),
  file.path(
    deg_dir,
    paste0("DESeq2_results_", cell_types, ".csv")
  )
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "Missing files:\n",
    paste(missing_files, collapse = "\n")
  )
}

panel <- data.frame(feature = panel6_features, stringsAsFactors = FALSE)

panel$cell_type <- sub("_.*$", "", panel$feature)
panel$gene_id <- sub("^[^_]+_", "", panel$feature)

min_normalized_count <- 5
min_sample_fraction <- 0.20

power_override <- c(
  CD4 = NA_real_,
  CD8 = NA_real_,
  CD14 = NA_real_
)

cache_version <- list(
  workflow = "WGCNA_v1",
  R = as.character(getRversion()),
  WGCNA = as.character(packageVersion("WGCNA")),
  DESeq2 = as.character(packageVersion("DESeq2"))
)

w_csv <- function(x, filename, directory = wgcna_dir) {

  write.csv(
    x,
    file = file.path(directory, filename),
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
}

w_figure <- function(
    plot_object, filename, directory,
    width = 9, height = 6) {

  ggplot2::ggsave(
    filename = file.path(directory, paste0(filename, ".png")),
    plot = plot_object,
    width = width,
    height = height,
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )

  ggplot2::ggsave(
    filename = file.path(directory, paste0(filename, ".pdf")),
    plot = plot_object,
    width = width,
    height = height,
    limitsize = FALSE
  )
}

w_base_figure <- function(
    filename, directory, draw,
    width = 10, height = 6) {

  for (extension in c("pdf", "png")) {

    path <- file.path(
      directory,
      paste0(filename, ".", extension)
    )

    if (extension == "pdf") {
      grDevices::pdf(path, width = width, height = height)
    } else {
      grDevices::png(
        path,
        width = width,
        height = height,
        units = "in",
        res = 300
      )
    }

    tryCatch(
      draw(),
      finally = grDevices::dev.off()
    )
  }
}

w_column <- function(metadata, candidates) {

  found <- candidates[candidates %in% names(metadata)]

  if (length(found) == 0) {
    stop(
      "Required colData column not found: ",
      paste(candidates, collapse = " / ")
    )
  }

  as.character(metadata[[found[1]]])
}

w_cached <- function(path, key, calculate) {

  if (file.exists(path)) {

    previous <- tryCatch(
      readRDS(path),
      error = function(e) NULL
    )

    if (
      is.list(previous) &&
      identical(previous$key, key)
    ) {
      message("Reading cache: ", basename(path))
      return(previous$value)
    }
  }

  value <- calculate()

  saveRDS(
    list(key = key, value = value),
    path
  )

  value
}

w_bicor <- function(x, y = NULL) {

  WGCNA::bicor(
    x = x,
    y = y,
    use = "pairwise.complete.obs",
    maxPOutliers = 0.05,
    pearsonFallback = "individual",
    nThreads = 1
  )
}

inputs <- list()

for (ct in cell_types) {

  message("\nPreparing: ", ct)

  ct_dir <- file.path(wgcna_dir, ct)
  dir.create(ct_dir, showWarnings = FALSE)

  dds_file <- file.path(
    deg_dir,
    paste0("DESeq2_object_", ct, ".rds")
  )

  input_key <- digest::digest(
    list(
      version = cache_version,
      source_md5 = unname(tools::md5sum(dds_file)),
      min_count = min_normalized_count,
      min_fraction = min_sample_fraction,
      duplicate_policy = "exclude_all_repeated_donor_samples",
      missing_covariates = "complete_cases"
    ),
    algo = "xxhash64"
  )

  inputs[[ct]] <- w_cached(
    path = file.path(ct_dir, "Prepared_input.rds"),
    key = input_key,

    calculate = function() {

      dds <- readRDS(dds_file)

      if (!inherits(dds, "DESeqDataSet")) {
        stop("Input file does not contain a DESeqDataSet: ", dds_file)
      }

      raw_meta <- as.data.frame(
        SummarizedExperiment::colData(dds)
      )

      raw_meta <- raw_meta[colnames(dds), , drop = FALSE]

      meta <- data.frame(
        sample_id = colnames(dds),

        donor = trimws(
          w_column(raw_meta, "donor")
        ),

        condition = w_column(raw_meta, "condition"),

        stringsAsFactors = FALSE
      )

      age_text <- w_column(
        raw_meta,
        c("age at exam:ch1", "age", "age.at.exam.ch1")
      )

      meta$age <- suppressWarnings(
        as.numeric(
          trimws(sub("^[^:]*:\\s*", "", age_text))
        )
      )

      sex_text <- w_column(
        raw_meta,
        c("gender:ch1", "gender", "sex", "gender.ch1")
      )

      sex_text <- toupper(
        trimws(sub("^[^:]*:\\s*", "", sex_text))
      )

      meta$sex <- ifelse(
        sex_text %in% c("M", "MALE"),
        "Male",
        ifelse(
          sex_text %in% c("F", "FEMALE"),
          "Female",
          NA_character_
        )
      )

      if (
        anyNA(meta$condition) ||
        any(!meta$condition %in% c("Control", "MS"))
      ) {
        stop("Invalid condition labels for ", ct)
      }

      if (
        anyNA(meta$donor) ||
        any(!nzchar(meta$donor))
      ) {
        stop("Donor IDs missing for some samples in ", ct)
      }

      repeated_donor <- duplicated(meta$donor) |
        duplicated(meta$donor, fromLast = TRUE)

      meta$reason <- "Included"

      meta$reason[
        !is.finite(meta$age) | is.na(meta$sex)
      ] <- "Missing_age_or_sex"

      meta$reason[
        repeated_donor
      ] <- "Repeated_donor_unresolved"

      meta$cell_type <- ct
      sample_qc <- meta

      meta <- meta[
        meta$reason == "Included",
        ,
        drop = FALSE
      ]

      meta$condition <- factor(
        meta$condition,
        levels = c("Control", "MS")
      )

      meta$sex <- droplevels(
        factor(meta$sex, levels = c("Female", "Male"))
      )

      rownames(meta) <- meta$sample_id

      if (
        nrow(meta) < 20 ||
        any(table(meta$condition) < 3)
      ) {
        stop("Insufficient independent samples for ", ct)
      }

      covariates <- character(0)

      if (length(unique(meta$age)) > 1) {
        covariates <- c(covariates, "age")
      }

      if (nlevels(meta$sex) > 1) {
        covariates <- c(covariates, "sex")
      }

      design_matrix <- stats::model.matrix(
        stats::reformulate(c("condition", covariates)),
        data = meta
      )

      if (qr(design_matrix)$rank < ncol(design_matrix)) {
        stop("Disease and covariate model is not estimable for ", ct)
      }

      dds <- dds[, meta$sample_id]

      if (
        is.null(DESeq2::sizeFactors(dds)) &&
        is.null(DESeq2::normalizationFactors(dds))
      ) {
        stop("DESeqDataSet lacks stored normalization factors for ", ct)
      }

      normalized_counts <- DESeq2::counts(
        dds,
        normalized = TRUE
      )

      expression_pass <- rowSums(
        normalized_counts >= min_normalized_count
      ) >= ceiling(min_sample_fraction * ncol(dds))

      vsd <- DESeq2::varianceStabilizingTransformation(
        dds,
        blind = FALSE
      )

      vst_matrix <- SummarizedExperiment::assay(vsd)

      if (!all(is.finite(vst_matrix))) {
        stop("Invalid values in VST matrix for ", ct)
      }

      variance_pass <- apply(
        vst_matrix,
        1,
        stats::sd
      ) > 0

      gene_qc <- data.frame(
        gene_id = rownames(vst_matrix),

        qc_status = ifelse(
          !expression_pass,
          "Low_expression",
          ifelse(
            !variance_pass,
            "Zero_variance",
            "Included"
          )
        ),

        cell_type = ct,

        stringsAsFactors = FALSE
      )

      keep_genes <- expression_pass & variance_pass

      datExpr <- t(
        vst_matrix[keep_genes, , drop = FALSE]
      )

      qc <- WGCNA::goodSamplesGenes(
        datExpr,
        verbose = 3
      )

      if (!all(qc$goodSamples)) {
        stop(
          "Invalid sample identified during QC: ",
          paste(
            rownames(datExpr)[!qc$goodSamples],
            collapse = ", "
          )
        )
      }

      failed_genes <- colnames(datExpr)[!qc$goodGenes]

      gene_qc$qc_status[
        gene_qc$gene_id %in% failed_genes
      ] <- "Failed_gene_QC"

      datExpr <- datExpr[
        ,
        qc$goodGenes,
        drop = FALSE
      ]

      if (ncol(datExpr) < 100) {
        stop("Too few genes remain to construct the network for ", ct)
      }

      stopifnot(
        identical(rownames(datExpr), meta$sample_id),
        !anyDuplicated(meta$donor),
        !anyDuplicated(colnames(datExpr))
      )

      list(
        datExpr = datExpr,
        metadata = meta,
        covariates = covariates,
        sample_qc = sample_qc,
        gene_qc = gene_qc
      )
    }
  )

  w_csv(
    inputs[[ct]]$sample_qc,
    "Sample_QC.csv",
    ct_dir
  )

  w_csv(
    inputs[[ct]]$gene_qc,
    "Gene_QC.csv",
    ct_dir
  )
}

input_summary <- dplyr::bind_rows(
  lapply(cell_types, function(ct) {

    x <- inputs[[ct]]

    data.frame(
      cell_type = ct,
      n_samples = nrow(x$datExpr),
      n_Control = sum(x$metadata$condition == "Control"),
      n_MS = sum(x$metadata$condition == "MS"),
      n_genes = ncol(x$datExpr),
      n_excluded = sum(x$sample_qc$reason != "Included")
    )
  })
)

print(input_summary)

w_csv(
  input_summary,
  "WGCNA_input_summary.csv"
)

for (ct in cell_types) {

  x <- inputs[[ct]]
  meta <- x$metadata

  ct_dir <- file.path(wgcna_dir, ct)

  sample_tree <- stats::hclust(
    stats::dist(x$datExpr),
    method = "average"
  )

  annotation_colors <- cbind(
    Condition = ifelse(
      meta$condition == "MS",
      "#B2182B",
      "#2166AC"
    ),

    Sex = ifelse(
      meta$sex == "Male",
      "#6A3D9A",
      "#E6AB02"
    ),

    Age = as.vector(
      WGCNA::numbers2colors(
        meta$age,
        signed = FALSE
      )
    )
  )

  w_base_figure(
    filename = "Sample_clustering",
    directory = ct_dir,

    draw = function() {

      WGCNA::plotDendroAndColors(
        dendro = sample_tree,
        colors = annotation_colors,
        groupLabels = colnames(annotation_colors),
        dendroLabels = FALSE,
        main = paste(ct, "| Sample clustering")
      )
    }
  )
}

powers_to_test <- c(1:10, seq(12, 30, 2))

power_rows <- list()

for (ct in cell_types) {

  message("\nSoft threshold: ", ct)

  X <- inputs[[ct]]$datExpr
  ct_dir <- file.path(wgcna_dir, ct)

  sft_key <- digest::digest(
    list(
      version = cache_version,
      expression = X,
      powers = powers_to_test,
      network = "signed",
      correlation = "bicor",
      maxPOutliers = 0.05
    ),
    algo = "xxhash64"
  )

  sft <- w_cached(
    path = file.path(ct_dir, "Soft_threshold.rds"),
    key = sft_key,

    calculate = function() {

      WGCNA::pickSoftThreshold(
        data = X,
        powerVector = powers_to_test,
        RsquaredCut = 0.80,
        networkType = "signed",
        corFnc = WGCNA::bicor,

        corOptions = list(
          use = "p",
          maxPOutliers = 0.05,
          pearsonFallback = "individual",
          nThreads = 1
        ),

        blockSize = 1000,
        verbose = 5
      )
    }
  )

  fit <- sft$fitIndices

  fit$signed_R2 <- -sign(fit$slope) * fit$SFT.R.sq

  w_csv(
    fit,
    "Soft_threshold_table.csv",
    ct_dir
  )

  p1 <- ggplot(
    fit,
    aes(x = Power, y = signed_R2)
  ) +
    geom_line(color = "#2166AC") +
    geom_point(size = 2.5, color = "#2166AC") +
    geom_text(
      aes(label = Power),
      vjust = -0.7,
      size = 3
    ) +
    geom_hline(
      yintercept = 0.80,
      linetype = 2,
      color = "#B2182B"
    ) +
    labs(
      title = paste(ct, "| Scale-free topology fit"),
      y = "Signed scale-free topology fit"
    ) +
    theme_bw(base_size = 12)

  p2 <- ggplot(
    fit,
    aes(x = Power, y = mean.k.)
  ) +
    geom_line(color = "#1B7837") +
    geom_point(size = 2.5, color = "#1B7837") +
    labs(
      title = paste(ct, "| Mean connectivity"),
      y = "Mean connectivity"
    ) +
    theme_bw(base_size = 12)

  w_figure(p1, "Soft_threshold_fit", ct_dir)
  w_figure(p2, "Soft_threshold_connectivity", ct_dir)

  candidates <- fit$Power[
    is.finite(fit$signed_R2) &
      fit$signed_R2 >= 0.80 &
      fit$slope < 0
  ]

  selected_power <- if (
    is.finite(power_override[ct])
  ) {

    as.numeric(power_override[ct])

  } else if (length(candidates) > 0) {

    min(candidates)

  } else {

    NA_real_
  }

  power_rows[[ct]] <- data.frame(
    cell_type = ct,
    power = selected_power,

    selection = ifelse(
      is.finite(power_override[ct]),
      "Manual_after_QC",
      "First_fit_at_least_0.80"
    )
  )
}

power_table <- dplyr::bind_rows(power_rows)

w_csv(
  power_table,
  "Selected_powers.csv"
)

print(power_table)

if (anyNA(power_table$power)) {

  stop(
    "No suitable soft-thresholding power was selected automatically for: ",
    paste(
      power_table$cell_type[is.na(power_table$power)],
      collapse = ", "
    ),
    "\nInspect the Sample_clustering and Soft_threshold diagnostic plots."
  )
}

power_by_cell <- setNames(
  power_table$power,
  power_table$cell_type
)

network_parameters <- list(
  networkType = "signed",
  TOMType = "signed",

  corType = "bicor",
  maxPOutliers = 0.05,
  pearsonFallback = "individual",

  maxBlockSize = 4000,
  minModuleSize = 30,

  deepSplit = 2,
  mergeCutHeight = 0.25,

  pamRespectsDendro = TRUE,
  numericLabels = FALSE,

  randomSeed = 2026,
  nThreads = 1,

  saveTOMs = FALSE,
  verbose = 3
)

nets <- list()

for (ct in cell_types) {

  message("\nBuilding network: ", ct)

  X <- inputs[[ct]]$datExpr
  ct_dir <- file.path(wgcna_dir, ct)

  network_key <- digest::digest(
    list(
      version = cache_version,
      expression = X,
      power = as.numeric(power_by_cell[ct]),
      parameters = network_parameters
    ),
    algo = "xxhash64"
  )

  nets[[ct]] <- w_cached(
    path = file.path(ct_dir, "Network.rds"),
    key = network_key,

    calculate = function() {

      do.call(
        WGCNA::blockwiseModules,

        c(
          list(
            datExpr = X,
            power = as.numeric(power_by_cell[ct])
          ),
          network_parameters
        )
      )
    }
  )

  net <- nets[[ct]]

  assignments <- data.frame(
    gene_id = colnames(X),
    module = as.character(net$colors),
    cell_type = ct
  )

  assignments$module_id <- paste(
    ct,
    assignments$module,
    sep = "_"
  )

  w_csv(
    assignments,
    "Gene_modules.csv",
    ct_dir
  )

  module_sizes <- as.data.frame(
    table(assignments$module)
  )

  names(module_sizes) <- c(
    "module",
    "n_genes"
  )

  w_csv(
    module_sizes,
    "Module_sizes.csv",
    ct_dir
  )

  for (b in seq_along(net$dendrograms)) {

    w_base_figure(
      filename = paste0("Gene_dendrogram_block_", b),
      directory = ct_dir,

      draw = function() {

        WGCNA::plotDendroAndColors(
          dendro = net$dendrograms[[b]],

          colors = net$colors[
            net$blockGenes[[b]]
          ],

          groupLabels = "Modules",
          dendroLabels = FALSE,

          hang = 0.03,
          addGuide = TRUE,
          guideHang = 0.05,

          main = paste(ct, "| Block", b)
        )
      }
    )
  }
}

association_rows <- list()

for (ct in cell_types) {

  meta <- inputs[[ct]]$metadata
  covariates <- inputs[[ct]]$covariates

  MEs <- nets[[ct]]$MEs

  MEs <- MEs[
    ,
    colnames(MEs) != "MEgrey",
    drop = FALSE
  ]

  if (ncol(MEs) == 0) {
    next
  }

  stopifnot(nrow(MEs) == nrow(meta))

  me_export <- cbind(
    data.frame(sample_id = meta$sample_id),
    as.data.frame(MEs)
  )

  w_csv(
    me_export,
    "Module_eigengenes.csv",
    file.path(wgcna_dir, ct)
  )

  model_formula <- stats::reformulate(
    c("condition", covariates),
    response = "ME"
  )

  for (me_name in colnames(MEs)) {

    module_color <- sub("^ME", "", me_name)

    model_data <- meta

    model_data$ME <- as.numeric(
      scale(MEs[, me_name])
    )

    fit <- stats::lm(
      model_formula,
      data = model_data
    )

    robust_vcov <- sandwich::vcovHC(
      fit,
      type = "HC3"
    )

    beta <- unname(
      stats::coef(fit)["conditionMS"]
    )

    se <- sqrt(
      robust_vcov["conditionMS", "conditionMS"]
    )

    df_residual <- stats::df.residual(fit)

    pvalue <- 2 * stats::pt(
      -abs(beta / se),
      df = df_residual
    )

    critical_value <- stats::qt(
      0.975,
      df = df_residual
    )

    module_id <- paste(
      ct,
      module_color,
      sep = "_"
    )

    association_rows[[module_id]] <- data.frame(
      cell_type = ct,
      module = module_color,
      module_id = module_id,

      module_size = sum(
        nets[[ct]]$colors == module_color
      ),

      n_Control = sum(meta$condition == "Control"),
      n_MS = sum(meta$condition == "MS"),

      beta_MS = beta,
      SE_HC3 = se,

      CI_low = beta - critical_value * se,
      CI_high = beta + critical_value * se,

      pvalue = pvalue,

      model = paste(
        deparse(model_formula),
        collapse = ""
      )
    )
  }
}

module_associations <- dplyr::bind_rows(
  association_rows
)

if (nrow(module_associations) == 0) {
  stop("No non-grey modules were identified for testing.")
}

module_associations <- module_associations %>%
  group_by(cell_type) %>%
  mutate(
    FDR_within_cell = p.adjust(pvalue, method = "BH")
  ) %>%
  ungroup()

module_associations$FDR_global <- p.adjust(
  module_associations$pvalue,
  method = "BH"
)

module_associations <- module_associations %>%
  arrange(FDR_global)

w_csv(
  module_associations,
  "Module_MS_associations.csv"
)

print(
  module_associations %>%
    select(
      module_id,
      module_size,
      beta_MS,
      CI_low,
      CI_high,
      FDR_global
    ) %>%
    head(20)
)

for (ct in cell_types) {

  plot_data <- module_associations %>%
    filter(cell_type == ct) %>%
    arrange(pvalue) %>%
    head(20)

  if (nrow(plot_data) == 0) {
    next
  }

  plot_data$significant <- (
    plot_data$FDR_global < 0.05
  )

  p <- ggplot(
    plot_data,

    aes(
      x = beta_MS,
      y = reorder(module_id, beta_MS),
      color = significant
    )
  ) +
    geom_vline(
      xintercept = 0,
      linetype = 2,
      color = "grey55"
    ) +
    geom_segment(
      aes(
        x = CI_low,
        xend = CI_high,
        yend = reorder(module_id, beta_MS)
      ),
      linewidth = 0.7
    ) +
    geom_point(size = 3) +
    scale_color_manual(
      values = c(
        "FALSE" = "grey55",
        "TRUE" = "#B2182B"
      ),
      labels = c(
        "FALSE" = "Global FDR >= 0.05",
        "TRUE" = "Global FDR < 0.05"
      )
    ) +
    labs(
      title = paste(ct, "| Adjusted module-MS associations"),
      subtitle = "Up to 20 modules with the smallest P values",
      x = "Adjusted MS effect on standardized eigengene",
      y = NULL,
      color = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")

  w_figure(
    p,
    "Module_MS_forest",
    file.path(wgcna_dir, ct),
    width = 10,
    height = max(5, 0.30 * nrow(plot_data) + 2)
  )
}

for (ct in cell_types) {

  meta <- inputs[[ct]]$metadata

  MEs <- nets[[ct]]$MEs

  MEs <- MEs[
    ,
    colnames(MEs) != "MEgrey",
    drop = FALSE
  ]

  if (ncol(MEs) == 0) {
    next
  }

  traits <- cbind(
    MS = as.numeric(meta$condition == "MS"),
    Age = meta$age,
    Male = as.numeric(meta$sex == "Male")
  )

  variable_traits <- apply(
    traits,
    2,
    stats::sd
  ) > 0

  traits <- traits[
    ,
    variable_traits,
    drop = FALSE
  ]

  correlations <- stats::cor(
    MEs,
    traits,
    method = "pearson"
  )

  rownames(correlations) <- paste(
    ct,
    sub("^ME", "", rownames(correlations)),
    sep = "_"
  )

  labels <- matrix(
    sprintf("%.2f", correlations),
    nrow = nrow(correlations),
    dimnames = dimnames(correlations)
  )

  ph <- pheatmap::pheatmap(
    correlations,

    color = colorRampPalette(
      c("#2166AC", "white", "#B2182B")
    )(101),

    breaks = seq(-1, 1, length.out = 102),

    display_numbers = labels,
    number_color = "black",

    cluster_rows = nrow(correlations) > 1,
    cluster_cols = FALSE,

    border_color = NA,
    fontsize = 10,

    main = paste(ct, "| Descriptive module-trait correlations"),

    silent = TRUE
  )

  w_figure(
    ph$gtable,
    "Module_trait_heatmap",
    file.path(wgcna_dir, ct),
    width = 8,
    height = max(5, 0.24 * nrow(correlations) + 2)
  )
}

w_kWithin <- function(X, power, chunk_size = 200) {

  n_genes <- ncol(X)
  connectivity <- numeric(n_genes)

  for (start in seq(1, n_genes, by = chunk_size)) {

    selected <- start:min(
      start + chunk_size - 1,
      n_genes
    )

    correlations <- w_bicor(
      X[, selected, drop = FALSE],
      X
    )

    if (!all(is.finite(correlations))) {
      stop("Invalid correlation during kWithin calculation.")
    }

    correlations[correlations > 1] <- 1
    correlations[correlations < -1] <- -1

    adjacency <- (
      (1 + correlations) / 2
    ) ^ power

    connectivity[selected] <- rowSums(adjacency) - 1
  }

  connectivity
}

gene_metrics <- list()

for (ct in cell_types) {

  message("\nGene metrics: ", ct)

  X <- inputs[[ct]]$datExpr
  meta <- inputs[[ct]]$metadata
  net <- nets[[ct]]

  ct_dir <- file.path(wgcna_dir, ct)

  metrics_key <- digest::digest(
    list(
      version = cache_version,
      expression = X,
      colors = net$colors,
      eigengenes = net$MEs,
      power = as.numeric(power_by_cell[ct]),
      covariates = meta,
      panel = panel,
      kWithin = "panel_containing_modules_only"
    ),
    algo = "xxhash64"
  )

  gene_metrics[[ct]] <- w_cached(
    path = file.path(ct_dir, "Gene_metrics.rds"),
    key = metrics_key,

    calculate = function() {

      MEs <- net$MEs

      MEs <- MEs[
        ,
        colnames(MEs) != "MEgrey",
        drop = FALSE
      ]

      tab <- data.frame(
        gene_id = colnames(X),
        cell_type = ct,
        module = as.character(net$colors),
        stringsAsFactors = FALSE
      )

      tab$module_id <- paste(
        ct,
        tab$module,
        sep = "_"
      )

      module_sizes <- table(tab$module)

      tab$module_size <- as.integer(
        module_sizes[tab$module]
      )

      tab$kME <- NA_real_

      if (ncol(MEs) > 0) {

        membership <- w_bicor(
          X,
          as.matrix(MEs)
        )

        for (module_color in setdiff(unique(tab$module), "grey")) {

          me_name <- paste0("ME", module_color)

          if (!me_name %in% colnames(membership)) {
            next
          }

          selected <- which(
            tab$module == module_color
          )

          tab$kME[selected] <- membership[
            selected,
            me_name
          ]
        }
      }

      covariates <- inputs[[ct]]$covariates

      nuisance_formula <- if (length(covariates) > 0) {
        stats::reformulate(covariates)
      } else {
        ~ 1
      }

      nuisance_matrix <- stats::model.matrix(
        nuisance_formula,
        data = meta
      )

      residual_expression <- stats::lm.fit(
        nuisance_matrix,
        X
      )$residuals

      residual_condition <- stats::lm.fit(
        nuisance_matrix,
        as.numeric(meta$condition == "MS")
      )$residuals

      tab$GS_partial_cor <- as.numeric(
        stats::cor(
          residual_expression,
          residual_condition
        )
      )

      tab <- tab %>%
        group_by(module) %>%
        mutate(
          kME_rank = rank(
            -kME,
            ties.method = "min",
            na.last = "keep"
          ),

          kME_top_percent = 100 * kME_rank / n()
        ) %>%
        ungroup()

      tab$kWithin <- NA_real_

      panel_genes <- panel$gene_id[
        panel$cell_type == ct
      ]

      panel_modules <- unique(
        tab$module[
          tab$gene_id %in% panel_genes
        ]
      )

      panel_modules <- setdiff(
        panel_modules,
        "grey"
      )

      for (module_color in panel_modules) {

        message(
          ct,
          " | kWithin: ",
          module_color
        )

        selected <- which(
          tab$module == module_color
        )

        tab$kWithin[selected] <- w_kWithin(
          X = X[
            ,
            tab$gene_id[selected],
            drop = FALSE
          ],

          power = as.numeric(power_by_cell[ct])
        )
      }

      tab
    }
  )

  w_csv(
    gene_metrics[[ct]],
    "Gene_metrics.csv",
    ct_dir
  )
}

all_gene_metrics <- dplyr::bind_rows(
  gene_metrics
)

w_csv(
  all_gene_metrics,
  "All_gene_metrics.csv"
)

all_gene_qc <- dplyr::bind_rows(
  lapply(
    cell_types,
    function(ct) inputs[[ct]]$gene_qc
  )
)

de_tables <- lapply(cell_types, function(ct) {

  x <- read.csv(
    file.path(
      deg_dir,
      paste0("DESeq2_results_", ct, ".csv")
    ),

    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  data.frame(
    cell_type = ct,
    gene_id = as.character(x$gene_id),
    DE_log2FC = x$log2FoldChange,
    DE_FDR = x$padj
  )
})

all_de <- dplyr::bind_rows(de_tables)

stopifnot(
  !anyDuplicated(
    all_de[c("cell_type", "gene_id")]
  )
)

panel_results <- panel %>%
  left_join(
    all_gene_qc,
    by = c("cell_type", "gene_id")
  ) %>%
  left_join(
    all_gene_metrics,
    by = c("cell_type", "gene_id")
  ) %>%
  left_join(
    module_associations,
    by = c(
      "cell_type",
      "module",
      "module_id",
      "module_size"
    )
  ) %>%
  left_join(
    all_de,
    by = c("cell_type", "gene_id")
  )

panel_results$status <- panel_results$qc_status

panel_results$status[
  is.na(panel_results$status)
] <- "Not_in_saved_DDS"

panel_results$status[
  which(panel_results$module == "grey")
] <- "Grey_unassigned"

panel_results$status[
  which(
    !is.na(panel_results$module) &
      panel_results$module != "grey"
  )
] <- "Assigned"

stopifnot(
  nrow(panel_results) == length(panel6_features),
  !anyDuplicated(panel_results$feature)
)

w_csv(
  panel_results,
  "Fixed_panel_WGCNA.csv"
)

print(
  panel_results %>%
    select(
      feature,
      status,
      module_id,
      kME,
      kME_rank,
      kME_top_percent,
      kWithin,
      DE_log2FC,
      DE_FDR,
      beta_MS,
      FDR_global
    )
)

assigned_panel <- panel_results %>%
  filter(
    status == "Assigned",
    is.finite(kME)
  )

if (nrow(assigned_panel) > 0) {

  p <- ggplot(
    assigned_panel,

    aes(
      x = kME,
      y = reorder(feature, kME)
    )
  ) +
    geom_segment(
      aes(
        x = 0,
        xend = kME,
        yend = reorder(feature, kME)
      ),
      color = "grey75",
      linewidth = 0.8
    ) +
    geom_point(
      aes(color = module),
      size = 4
    ) +
    scale_color_identity() +
    coord_cartesian(xlim = c(-1, 1)) +
    labs(
      title = "Module membership of the fixed ML panel",
      x = "kME: gene-module eigengene correlation",
      y = NULL
    ) +
    theme_bw(base_size = 12)

  w_figure(
    p,
    "Fixed_panel_kME",
    wgcna_dir,
    width = 10,
    height = 6
  )
}

panel_module_ids <- unique(
  assigned_panel$module_id
)

if (length(panel_module_ids) > 0) {

  scatter_data <- all_gene_metrics %>%
    filter(
      module_id %in% panel_module_ids,
      is.finite(kME),
      is.finite(GS_partial_cor)
    ) %>%
    left_join(
      panel,
      by = c("cell_type", "gene_id")
    )

  labelled_data <- scatter_data %>%
    filter(!is.na(feature))

  p <- ggplot(
    scatter_data,
    aes(x = kME, y = GS_partial_cor)
  ) +
    geom_hline(
      yintercept = 0,
      color = "grey75",
      linetype = 2
    ) +
    geom_point(
      color = "grey65",
      alpha = 0.35,
      size = 1
    ) +
    geom_point(
      data = labelled_data,
      color = "#B2182B",
      size = 3
    ) +
    ggrepel::geom_text_repel(
      data = labelled_data,
      aes(label = gene_id),
      color = "#B2182B",
      size = 3.5,
      max.overlaps = Inf,
      seed = 2026
    ) +
    facet_wrap(
      ~ module_id,
      ncol = 2
    ) +
    labs(
      title = "Fixed-panel genes within their co-expression modules",
      x = "Module membership: kME",
      y = "Partial correlation with MS"
    ) +
    theme_bw(base_size = 12)

  w_figure(
    p,
    "Panel_modules_kME_vs_MS",
    wgcna_dir,
    width = 12,
    height = max(
      6,
      3.5 * ceiling(length(panel_module_ids) / 2)
    )
  )
}

eigengene_plot_rows <- list()

for (ct in cell_types) {

  selected_modules <- assigned_panel %>%
    filter(cell_type == ct) %>%
    pull(module) %>%
    unique()

  if (length(selected_modules) == 0) {
    next
  }

  meta <- inputs[[ct]]$metadata
  MEs <- nets[[ct]]$MEs

  for (module_color in selected_modules) {

    me_name <- paste0("ME", module_color)
    module_id <- paste(ct, module_color, sep = "_")

    eigengene_plot_rows[[module_id]] <- data.frame(
      sample_id = meta$sample_id,
      condition = meta$condition,
      module_id = module_id,

      eigengene_z = as.numeric(
        scale(MEs[, me_name])
      )
    )
  }
}

eigengene_plot_data <- dplyr::bind_rows(
  eigengene_plot_rows
)

if (nrow(eigengene_plot_data) > 0) {

  p <- ggplot(
    eigengene_plot_data,

    aes(
      x = condition,
      y = eigengene_z,
      fill = condition
    )
  ) +
    geom_boxplot(
      width = 0.55,
      outlier.shape = NA,
      alpha = 0.55
    ) +
    geom_jitter(
      width = 0.12,
      size = 1.3,
      alpha = 0.5
    ) +
    facet_wrap(
      ~ module_id,
      ncol = 2
    ) +
    scale_fill_manual(
      values = c(
        "Control" = "#2166AC",
        "MS" = "#B2182B"
      )
    ) +
    labs(
      title = "Eigengenes of panel-containing modules",
      subtitle = "Unadjusted distributions; adjusted associations are reported separately",
      x = NULL,
      y = "Standardized module eigengene"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "none")

  w_figure(
    p,
    "Panel_module_eigengenes",
    wgcna_dir,
    width = 11,
    height = max(
      6,
      3.5 * ceiling(length(panel_module_ids) / 2)
    )
  )
}

module_gene_dir <- file.path(
  wgcna_dir,
  "Panel_module_gene_lists"
)

dir.create(
  module_gene_dir,
  showWarnings = FALSE
)

for (ct in cell_types) {

  background <- data.frame(
    gene_id = colnames(inputs[[ct]]$datExpr)
  )

  w_csv(
    background,
    paste0("WGCNA_background_", ct, ".csv"),
    module_gene_dir
  )
}

for (module_id in panel_module_ids) {

  module_genes <- all_gene_metrics %>%
    filter(.data$module_id == .env$module_id) %>%
    arrange(desc(kME))

  w_csv(
    module_genes,
    paste0("Module_genes_", module_id, ".csv"),
    module_gene_dir
  )
}

panel_counts <- assigned_panel %>%
  group_by(module_id) %>%
  summarise(
    n_panel = n(),
    panel_features = paste(feature, collapse = "; "),
    .groups = "drop"
  )

module_prioritization <- module_associations %>%
  left_join(
    panel_counts,
    by = "module_id"
  ) %>%
  mutate(
    n_panel = ifelse(
      is.na(n_panel),
      0L,
      n_panel
    ),

    category = case_when(
      n_panel > 0 & FDR_global < 0.05 ~
        "Panel_module_MS_associated",

      n_panel > 0 ~
        "Panel_module_not_significant",

      FDR_global < 0.05 ~
        "MS_associated_without_panel",

      TRUE ~
        "Other_module"
    )
  ) %>%
  arrange(
    FDR_global,
    desc(n_panel)
  )

w_csv(
  module_prioritization,
  "Module_prioritization.csv"
)

capture.output(
  sessionInfo(),
  file = file.path(
    wgcna_dir,
    "SessionInfo.txt"
  )
)

print(
  module_prioritization %>%
    filter(n_panel > 0) %>%
    select(
      module_id,
      module_size,
      n_panel,
      panel_features,
      beta_MS,
      FDR_global,
      category
    )
)

# ===== 08 | Map six selected ML features to existing cell-specific WGCNA modules =====


deg_dir <- project_dir
wg_dir <- file.path(project_dir, "WGCNA_results")
out_dir <- file.path(wg_dir, "Panel6")
module_gene_dir <- file.path(out_dir, "Panel_module_gene_lists")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(module_gene_dir, recursive = TRUE, showWarnings = FALSE)

features <- c(
  "CD4_CSKMT", "CD4_RNR2", "CD4_OMG",
  "CD14_CBX3P2", "CD14_FBXO40", "CD14_AGRP"
)
stopifnot(length(features) == 6L, !anyDuplicated(features))
panel6 <- data.frame(feature = features, stringsAsFactors = FALSE)
panel6$cell_type <- sub("_.*$", "", panel6$feature)
panel6$gene_id <- sub("^[^_]+_", "", panel6$feature)

read_checked <- function(path, required) {
  if (!file.exists(path)) stop("Missing required file: ", path)
  tab <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                  na.strings = c("", "NA"))
  missing <- setdiff(required, names(tab))
  if (length(missing)) {
    stop(basename(path), " is missing columns: ", paste(missing, collapse = ", "))
  }
  tab
}
write_out <- function(tab, name, directory = out_dir) {
  write.csv(tab, file.path(directory, name), row.names = FALSE,
            fileEncoding = "UTF-8", na = "")
}
make_key <- function(x) paste(x$cell_type, x$gene_id, sep = "::")
check_unique <- function(x, what) {
  if (anyNA(x$cell_type) || anyNA(x$gene_id) || anyDuplicated(make_key(x))) {
    stop("Duplicate or missing cell-type/gene identifiers in ", what)
  }
}

cell_types <- c("CD4", "CD8", "CD14")
metrics_list <- lapply(cell_types, function(ct) {
  z <- read_checked(file.path(wg_dir, ct, "Gene_metrics.csv"),
                    c("gene_id", "cell_type", "module", "module_id",
                      "module_size", "kME", "kME_rank", "kME_top_percent",
                      "GS_partial_cor", "kWithin"))
  if (!all(z$cell_type == ct)) stop("Unexpected cell type in metrics: ", ct)
  z$gene_id <- as.character(z$gene_id)
  check_unique(z, paste(ct, "Gene_metrics.csv"))
  z
})
metrics <- do.call(rbind, metrics_list)
rownames(metrics) <- NULL
check_unique(metrics, "combined gene metrics")

qc_list <- lapply(cell_types, function(ct) {
  z <- read_checked(file.path(wg_dir, ct, "Gene_QC.csv"),
                    c("gene_id", "cell_type", "qc_status"))
  z$gene_id <- as.character(z$gene_id)
  if (!all(z$cell_type == ct)) stop("Unexpected cell type in QC: ", ct)
  check_unique(z, paste(ct, "Gene_QC.csv"))
  z
})
gene_qc <- do.call(rbind, qc_list)
check_unique(gene_qc, "combined gene QC")

assoc <- read_checked(file.path(wg_dir, "Module_MS_associations.csv"),
                      c("module_id", "cell_type", "module", "module_size",
                        "beta_MS", "CI_low", "CI_high", "FDR_global"))
if (anyDuplicated(assoc$module_id)) stop("Duplicate module IDs in association table")

de_list <- lapply(cell_types, function(ct) {
  z <- read_checked(file.path(deg_dir, paste0("DESeq2_results_", ct, ".csv")),
                    c("gene_id", "log2FoldChange", "padj"))
  z$gene_id <- as.character(z$gene_id)
  z$cell_type <- ct
  z <- z[, c("cell_type", "gene_id", "log2FoldChange", "padj")]
  check_unique(z, paste(ct, "DESeq2 results"))
  z
})
de <- do.call(rbind, de_list)
check_unique(de, "combined DESeq2 results")

pkey <- make_key(panel6)
mi <- match(pkey, make_key(metrics))
qi <- match(pkey, make_key(gene_qc))
di <- match(pkey, make_key(de))

panel6$qc_status <- gene_qc$qc_status[qi]
metric_fields <- setdiff(names(metrics), c("cell_type", "gene_id"))
for (nm in metric_fields) panel6[[nm]] <- metrics[[nm]][mi]
panel6$DE_log2FC <- de$log2FoldChange[di]
panel6$DE_FDR <- de$padj[di]

ai <- match(panel6$module_id, assoc$module_id)
association_fields <- c("n_Control", "n_MS", "beta_MS", "SE_HC3",
                        "CI_low", "CI_high", "pvalue", "FDR_global")
for (nm in intersect(association_fields, names(assoc))) {
  panel6[[nm]] <- assoc[[nm]][ai]
}

panel6$status <- ifelse(
  is.na(panel6$qc_status), "Not_in_saved_DDS",
  ifelse(!is.na(panel6$module) & panel6$module == "grey", "Grey_unassigned",
         ifelse(!is.na(panel6$module) & panel6$module != "grey", "Assigned",
                ifelse(panel6$qc_status != "Included", panel6$qc_status,
                       "Not_in_network")))
)

recalculate_missing_kWithin <- TRUE
panel6$kWithin_newly_computed <- FALSE

if (recalculate_missing_kWithin) {
  missing_ki <- which(panel6$status == "Assigned" & !is.finite(panel6$kWithin))
  if (length(missing_ki)) {
    power_file <- file.path(wg_dir, "Selected_powers.csv")
    have_inputs <- file.exists(power_file) &&
      all(file.exists(file.path(wg_dir, panel6$cell_type[missing_ki], "Prepared_input.rds"))) &&
      requireNamespace("WGCNA", quietly = TRUE)

    if (!have_inputs) {
      warning("Missing Prepared_input.rds, Selected_powers.csv or WGCNA; ",
              "kWithin remains NA for some features. Module mapping and kME are unaffected.")
    } else {
      powers <- read_checked(power_file, c("cell_type", "power"))
      if (anyDuplicated(powers$cell_type)) stop("Duplicate cell types in Selected_powers.csv")
      for (ct in unique(panel6$cell_type[missing_ki])) {
        saved <- readRDS(file.path(wg_dir, ct, "Prepared_input.rds"))
        prepared <- if (is.list(saved) && "value" %in% names(saved)) saved$value else saved
        if (is.null(prepared$datExpr)) stop("No datExpr in Prepared_input.rds: ", ct)
        X <- prepared$datExpr
        beta <- as.numeric(powers$power[match(ct, powers$cell_type)])
        if (!is.finite(beta) || beta <= 0) stop("Invalid soft-threshold power: ", ct)
        for (i in intersect(which(panel6$cell_type == ct), missing_ki)) {
          neighbors <- metrics$gene_id[
            metrics$cell_type == ct & metrics$module_id == panel6$module_id[i]
          ]
          neighbors <- setdiff(neighbors, panel6$gene_id[i])
          if (!(panel6$gene_id[i] %in% colnames(X)) ||
              !all(neighbors %in% colnames(X))) {
            warning("Expression data do not contain all module genes for ", panel6$feature[i])
            next
          }
          if (!length(neighbors)) next
          cor_vec <- as.numeric(WGCNA::bicor(
            x = X[, panel6$gene_id[i], drop = FALSE],
            y = X[, neighbors, drop = FALSE],
            use = "pairwise.complete.obs", maxPOutliers = 0.05,
            pearsonFallback = "individual", nThreads = 1
          ))
          if (!all(is.finite(cor_vec))) {
            warning("Non-finite correlations for ", panel6$feature[i]); next
          }
          cor_vec <- pmin(1, pmax(-1, cor_vec))
          panel6$kWithin[i] <- sum(((1 + cor_vec) / 2)^beta)
          panel6$kWithin_newly_computed[i] <- TRUE
        }
      }
    }
  }
}

stopifnot(nrow(panel6) == 6L, !anyDuplicated(panel6$feature))
write_out(panel6, "Panel6_WGCNA.csv")
write_out(panel6[, c("feature", "cell_type", "gene_id", "qc_status", "status",
                       "module_id", "kME", "kWithin", "kWithin_newly_computed")],
          "Panel6_presence_and_QC.csv")

assigned <- panel6[panel6$status == "Assigned" & is.finite(panel6$kME), , drop = FALSE]
module_ids <- unique(assigned$module_id)
module_counts <- if (length(module_ids)) {
  do.call(rbind, lapply(module_ids, function(mid) {
    features_here <- assigned$feature[assigned$module_id == mid]
    data.frame(module_id = mid, n_panel_features = length(features_here),
               panel_features = paste(features_here, collapse = "; "),
               stringsAsFactors = FALSE)
  }))
} else data.frame(module_id = character(), n_panel_features = integer(),
                  panel_features = character())

selected_modules <- assoc[match(module_ids, assoc$module_id), , drop = FALSE]
if (nrow(selected_modules) != length(module_ids) ||
    (length(module_ids) && anyNA(selected_modules$module_id))) {
  stop("Selected module is missing from Module_MS_associations.csv")
}
if (length(module_ids)) {
  k <- match(selected_modules$module_id, module_counts$module_id)
  selected_modules$n_panel_features <- module_counts$n_panel_features[k]
  selected_modules$panel_features <- module_counts$panel_features[k]
  selected_modules$MS_associated <- !is.na(selected_modules$FDR_global) &
    selected_modules$FDR_global < 0.05
  selected_modules <- selected_modules[order(selected_modules$FDR_global,
                                              na.last = TRUE), , drop = FALSE]
}
write_out(selected_modules, "Panel6_module_followup.csv")

for (ct in cell_types) {
  z <- metrics[metrics$cell_type == ct, "gene_id", drop = FALSE]
  write_out(z, paste0("WGCNA_background_", ct, ".csv"), module_gene_dir)
}
for (mid in module_ids) {
  z <- metrics[metrics$module_id == mid, , drop = FALSE]
  z <- z[order(z$kME, decreasing = TRUE, na.last = TRUE), , drop = FALSE]
  write_out(z, paste0("Module_genes_", mid, ".csv"), module_gene_dir)
}

if (nrow(assigned) && requireNamespace("ggplot2", quietly = TRUE)) {
  plot_panel <- assigned
  plot_panel$feature <- factor(plot_panel$feature,
                               levels = rev(panel6$feature))
  p1 <- ggplot2::ggplot(plot_panel,
                        ggplot2::aes(x = kME, y = feature, color = module_id)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, color = "grey70") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = kME, yend = feature),
                          linewidth = 0.7) +
    ggplot2::geom_point(size = 3) +
    ggplot2::coord_cartesian(xlim = c(-1, 1)) +
    ggplot2::labs(x = "Module membership (kME)", y = NULL,
                  title = "WGCNA mapping of the six ML features", color = "Module") +
    ggplot2::theme_bw(base_size = 11)
  ggplot2::ggsave(file.path(out_dir, "Panel6_kME.pdf"), p1,
                  width = 9, height = 5.5)
  ggplot2::ggsave(file.path(out_dir, "Panel6_kME.png"), p1,
                  width = 9, height = 5.5, dpi = 300, bg = "white")

  p2 <- ggplot2::ggplot(selected_modules,
                        ggplot2::aes(x = beta_MS,
                                     y = reorder(module_id, beta_MS),
                                     color = cell_type)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, color = "grey70") +
    ggplot2::geom_segment(ggplot2::aes(x = CI_low, xend = CI_high,
                                      yend = reorder(module_id, beta_MS)),
                           linewidth = 0.7) +
    ggplot2::geom_point(size = 2.8) +
    ggplot2::labs(x = "Adjusted difference in standardized module eigengene (MS vs control)",
                  y = NULL, color = "Cell type",
                  title = "MS associations of modules containing six-feature panel genes") +
    ggplot2::theme_bw(base_size = 11)
  ggplot2::ggsave(file.path(out_dir, "Panel6_module_MS_associations.pdf"), p2,
                  width = 10, height = max(4.5, 0.6 * nrow(selected_modules) + 2))
  ggplot2::ggsave(file.path(out_dir, "Panel6_module_MS_associations.png"), p2,
                  width = 10, height = max(4.5, 0.6 * nrow(selected_modules) + 2),
                  dpi = 300, bg = "white")
}

writeLines(c(
  "WGCNA networks were not rebuilt; existing gene metrics and module associations were used.",
  "Original output files under WGCNA_results were not overwritten.",
  "The six-feature panel was taken from Materials and Methods (3).",
  "Grey_unassigned means the gene was included in the network but did not receive a colored module.",
  "If a gene is absent from Gene_QC or from the network, do not infer a module.",
  "The reported global FDR refers to module-level MS association, not gene-level statistical significance.",
  "kWithin was calculated on demand only where it was absent from the saved gene metrics."
), con = file.path(out_dir, "README_Panel6.txt"))
capture.output(sessionInfo(), file = file.path(out_dir, "SessionInfo_Panel6.txt"))
print(panel6[, c("feature", "status", "module_id", "kME", "kWithin",
                 "DE_FDR", "FDR_global")], row.names = FALSE)
cat("\nSix-gene panel mapping saved to: ", out_dir, "\n", sep = "")
cat("Assigned: ", sum(panel6$status == "Assigned"),
    " / 6; unassigned or absent: ", sum(panel6$status != "Assigned"), "\n", sep = "")

# ===== 9 | WGCNA module over-representation (3 primary + 2 exploratory modules) =====

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(ReactomePA)
  library(org.Hs.eg.db)
})
module_or_dir <- file.path(project_dir, "Post_WGCNA_enrichment")
dir.create(module_or_dir, recursive=TRUE, showWarnings=FALSE)
module_ids <- c("CD4_brown", "CD4_blue", "CD14_turquoise", "CD4_yellow", "CD14_brown")
read_idmap <- read.csv(file.path(project_dir,"Post_DEG_results","Gene_ID_mapping.csv"),
                       colClasses=c(EntrezID="character"), stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(read_idmap$gene_id))
id_by_symbol <- setNames(as.character(read_idmap$EntrezID), read_idmap$gene_id)
module_data <- list()
for (mid in module_ids) {
  ct <- sub("_.*$", "", mid)
  metric_file <- file.path(project_dir, "WGCNA_results", ct, "Gene_metrics.csv")
  if (!file.exists(metric_file)) stop("Missing original gene metrics for ", mid)
  metrics <- read.csv(metric_file, stringsAsFactors=FALSE)
  if (!all(c("gene_id", "module_id") %in% names(metrics)))
    stop("Gene_metrics.csv lacks gene_id/module_id: ", ct)
  gene_symbols <- unique(metrics$gene_id[metrics$module_id == mid])
  background_symbols <- unique(metrics$gene_id)
  ids <- unique(na.omit(id_by_symbol[gene_symbols]))
  bg <- unique(na.omit(id_by_symbol[background_symbols]))
  if (!length(ids) || !length(bg)) stop("Empty module or background mapping: ", mid)
  module_data[[mid]] <- list(ids=intersect(ids, bg), bg=bg)
}
run_module_ora <- function(mid, ontology) {
  x <- module_data[[mid]]
  if (ontology == "Reactome") {
    res <- ReactomePA::enrichPathway(gene=x$ids, universe=x$bg,
              organism="human", minGSSize=10,maxGSSize=500,
              pvalueCutoff=1,qvalueCutoff=1, pAdjustMethod="BH",readable=FALSE)
  } else {
    res <- clusterProfiler::enrichGO(gene=x$ids, universe=x$bg,
              OrgDb=org.Hs.eg.db::org.Hs.eg.db, keyType="ENTREZID",
              ont=ontology,minGSSize=10,maxGSSize=500,
              pvalueCutoff=1,qvalueCutoff=1,pAdjustMethod="BH",readable=FALSE)
  }
  tab <- as.data.frame(res)
  if (!nrow(tab)) return(data.frame())
  tab$module_id <- mid
  tab$database <- ontology
  tab
}
all_module_ora <- do.call(rbind, Filter(nrow, unlist(lapply(module_ids, function(mid)
  lapply(c("BP","MF","CC","Reactome"), function(ont) run_module_ora(mid,ont))),
  recursive=FALSE)))
if (is.null(all_module_ora)) stop("No module enrichment results")
all_module_ora$pooled_FDR <- NA_real_
for (db in unique(all_module_ora$database)) {
  ix <- which(all_module_ora$database==db)
  all_module_ora$pooled_FDR[ix] <- p.adjust(all_module_ora$pvalue[ix],method="BH")
}
write.csv(all_module_ora,file.path(module_or_dir,"Module_enrichment_pooled_FDR.csv"),row.names=FALSE)
write.csv(all_module_ora[all_module_ora$pooled_FDR < .05,,drop=FALSE],
          file.path(module_or_dir,"Module_enrichment_pooled_significant.csv"),row.names=FALSE)

# ===== 11 | Publication-ready WGCNA figures from existing six-feature outputs =====


wg_dir <- file.path(project_dir, "WGCNA_results")
panel_dir <- file.path(wg_dir, "Panel6")
figure_dir <- file.path(panel_dir, "Journal_figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

for (pkg in c("ggplot2", "ggrepel")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Please install ", pkg, ": install.packages('", pkg, "')")
  }
}

read_csv <- function(path, cols) {
  if (!file.exists(path)) stop("Input file missing: ", path)
  d <- utils::read.csv(path, check.names = FALSE,
                       stringsAsFactors = FALSE, na.strings = c("", "NA"))
  missing <- setdiff(cols, names(d))
  if (length(missing)) {
    stop(basename(path), " missing columns: ", paste(missing, collapse = ", "))
  }
  d
}

write_plot <- function(p, name, width, height) {
  ggplot2::ggsave(
    filename = file.path(figure_dir, paste0(name, ".pdf")),
    plot = p, device = "pdf", width = width, height = height,
    units = "in", useDingbats = FALSE, bg = "white", limitsize = FALSE
  )
  ggplot2::ggsave(
    filename = file.path(figure_dir, paste0(name, ".tiff")),
    plot = p, device = "tiff", width = width, height = height,
    units = "in", dpi = 600, compression = "lzw", bg = "white",
    limitsize = FALSE
  )
  message("Saved ", name, " (.pdf and .tiff)")
}

journal <- function(base_size = 10) {
  ggplot2::theme_classic(base_size = base_size, base_family = "sans") +
    ggplot2::theme(
      axis.line = ggplot2::element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = 0.35),
      axis.text = ggplot2::element_text(colour = "black"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", colour = "black"),
      legend.key = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(face = "plain"),
      plot.margin = ggplot2::margin(7, 14, 7, 9)
    )
}

nice_module <- function(ids) sub("_", " ", ids, fixed = TRUE)

panel_file <- file.path(panel_dir, "Panel6_WGCNA.csv")
panel <- read_csv(panel_file,
                  c("feature", "gene_id", "cell_type", "status",
                    "module_id", "kME", "GS_partial_cor"))

expected <- c("CD4_CSKMT", "CD4_RNR2", "CD4_OMG",
              "CD14_CBX3P2", "CD14_FBXO40", "CD14_AGRP")
if (nrow(panel) != 6L || anyDuplicated(panel$feature) ||
    !setequal(panel$feature, expected)) {
  stop("Panel6_WGCNA.csv does not contain exactly the six expected features")
}
panel <- panel[match(expected, panel$feature), , drop = FALSE]
stopifnot(all(panel$feature == paste(panel$cell_type, panel$gene_id, sep = "_")))
panel$kME <- as.numeric(panel$kME)
panel$GS_partial_cor <- as.numeric(panel$GS_partial_cor)

reported_assignments <- c(CSKMT = "CD4_brown", RNR2 = "CD4_grey",
                          OMG = "CD4_blue", CBX3P2 = "CD14_brown",
                          FBXO40 = "CD14_turquoise", AGRP = "CD14_turquoise")
if (!identical(as.character(panel$module_id),
               unname(reported_assignments[panel$gene_id]))) {
  stop("Module assignments differ from the latest 6-gene output. Inspect Panel6_WGCNA.csv")
}
assigned <- panel[panel$status == "Assigned" & is.finite(panel$kME), , drop = FALSE]
unassigned <- panel[panel$status != "Assigned" | !is.finite(panel$kME), , drop = FALSE]
if (nrow(assigned) != 5L || nrow(unassigned) != 1L ||
    !identical(as.character(unassigned$gene_id), "RNR2")) {
  stop("Expected five assigned genes and unassigned RNR2; inspect the input")
}

module_ids <- c("CD4_blue", "CD4_brown", "CD14_turquoise", "CD14_brown")
if (!setequal(unique(assigned$module_id), module_ids)) {
  stop("Unexpected feature-containing modules")
}
module_names <- stats::setNames(nice_module(module_ids), module_ids)

module_colors <- stats::setNames(
  vapply(strsplit(module_ids, "_", fixed = TRUE),
         function(z) tail(z, 1L), character(1L)), module_ids
)
module_shapes <- c("CD4_blue" = 21L, "CD4_brown" = 22L,
                   "CD14_turquoise" = 24L, "CD14_brown" = 23L)

association <- read_csv(file.path(wg_dir, "Module_MS_associations.csv"),
                        c("module_id", "cell_type", "module", "beta_MS",
                          "CI_low", "CI_high", "FDR_global", "n_Control", "n_MS"))
if (anyDuplicated(association$module_id)) stop("Duplicated module IDs")
a <- association[match(module_ids, association$module_id), , drop = FALSE]
if (nrow(a) != 4L || anyNA(a$module_id)) {
  stop("At least one 6-gene module is absent from Module_MS_associations.csv")
}
for (nm in c("beta_MS", "CI_low", "CI_high", "FDR_global")) {
  if (any(!is.finite(a[[nm]]))) stop("Non-finite ", nm, " in module associations")
}
if (any(a$CI_low >= a$beta_MS | a$CI_high <= a$beta_MS)) {
  stop("Module CI does not include its reported coefficient")
}

panel$gene_label <- factor(panel$gene_id,
                           levels = rev(sub("^[^_]+_", "", expected)))
assigned$gene_label <- factor(assigned$gene_id, levels = levels(panel$gene_label))
unassigned$gene_label <- factor(unassigned$gene_id, levels = levels(panel$gene_label))

p_membership <- ggplot2::ggplot() +
  ggplot2::geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
  ggplot2::geom_segment(
    data = assigned,
    ggplot2::aes(x = 0, xend = kME, y = gene_label, yend = gene_label),
    linewidth = 0.55, colour = "grey40"
  ) +
  ggplot2::geom_point(
    data = assigned,
    ggplot2::aes(x = kME, y = gene_label, fill = module_id, shape = module_id),
    size = 3.1, stroke = 0.40, colour = "black"
  ) +
  ggplot2::geom_text(
    data = assigned,
    ggplot2::aes(x = kME, y = gene_label, label = sprintf("%.3f", kME)),
    hjust = -0.35, size = 3.0, colour = "black"
  ) +
  ggplot2::geom_text(
    data = unassigned,
    ggplot2::aes(x = 0.03, y = gene_label), label = "Unassigned (grey)",
    hjust = 0, size = 3.0, colour = "grey30"
  ) +
  ggplot2::scale_fill_manual(name = "WGCNA module",
                             values = module_colors, breaks = module_ids,
                             labels = unname(module_names[module_ids])) +
  ggplot2::scale_shape_manual(name = "WGCNA module",
                              values = module_shapes, breaks = module_ids,
                              labels = unname(module_names[module_ids])) +
  ggplot2::scale_x_continuous(breaks = seq(-1, 1, 0.5)) +
  ggplot2::coord_cartesian(xlim = c(-1, 1.02), clip = "off") +
  ggplot2::labs(x = "Module membership (kME)", y = NULL) +
  journal(10) +
  ggplot2::theme(legend.position = "bottom", legend.box = "horizontal")
write_plot(p_membership, "01_Panel6_module_membership", 7.0, 4.4)

metrics <- lapply(c("CD4", "CD14"), function(ct) {
  x <- read_csv(file.path(wg_dir, ct, "Gene_metrics.csv"),
                c("cell_type", "gene_id", "module_id", "kME", "GS_partial_cor"))
  if (any(x$cell_type != ct)) stop("Wrong cell type in Gene_metrics: ", ct)
  x
})
metrics <- do.call(rbind, metrics)
background <- metrics[
  metrics$module_id %in% module_ids & is.finite(metrics$kME) &
    is.finite(metrics$GS_partial_cor), , drop = FALSE
]
if (!nrow(background)) stop("No valid background gene metrics")
background$key <- paste(background$cell_type, background$gene_id)
assigned$key <- paste(assigned$cell_type, assigned$gene_id)
background <- background[!(background$key %in% assigned$key), , drop = FALSE]

plot_order <- unname(module_names[module_ids])
background$module_label <- factor(nice_module(background$module_id), levels = plot_order)
selected_scatter <- assigned[is.finite(assigned$GS_partial_cor), , drop = FALSE]
if (nrow(selected_scatter) != 5L) {
  stop("All five assigned genes need a saved GS_partial_cor for the scatterplots")
}
selected_scatter$module_label <- factor(
  nice_module(selected_scatter$module_id), levels = plot_order
)

p_scatter <- ggplot2::ggplot() +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                      colour = "grey55", linewidth = 0.35) +
  ggplot2::geom_point(
    data = background,
    ggplot2::aes(x = kME, y = GS_partial_cor),
    size = 0.42, alpha = 0.26, colour = "grey50"
  ) +
  ggplot2::geom_point(
    data = selected_scatter,
    ggplot2::aes(x = kME, y = GS_partial_cor,
                 fill = module_id, shape = module_id),
    size = 3.1, stroke = 0.45, colour = "black"
  ) +
  ggrepel::geom_text_repel(
    data = selected_scatter,
    ggplot2::aes(x = kME, y = GS_partial_cor, label = gene_id),
    seed = 2026, min.segment.length = 0, size = 3.0,
    max.overlaps = Inf, box.padding = 0.32, point.padding = 0.14,
    segment.size = 0.32, segment.colour = "grey30"
  ) +
  ggplot2::facet_wrap(~ module_label, ncol = 2) +
  ggplot2::scale_fill_manual(name = "Selected feature module",
                             values = module_colors, breaks = module_ids,
                             labels = unname(module_names[module_ids])) +
  ggplot2::scale_shape_manual(name = "Selected feature module",
                              values = module_shapes, breaks = module_ids,
                              labels = unname(module_names[module_ids])) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(
    x = "Module membership (kME)",
    y = "Partial correlation with disease group",
    caption = "Grey points: other genes in the corresponding module."
  ) +
  journal(10) +
  ggplot2::theme(legend.position = "bottom")
write_plot(p_scatter, "02_Panel6_MM_vs_partial_correlation", 7.7, 6.8)

a$module_label <- factor(nice_module(a$module_id), levels = rev(plot_order))
a$significant <- a$FDR_global < 0.05
a$fdr_string <- sprintf("%.4f", a$FDR_global)

left_limit <- min(a$CI_low, 0)
right_limit <- max(a$CI_high, 0)
span <- max(0.2, right_limit - left_limit)
label_position <- right_limit + 0.06 * span

p_forest <- ggplot2::ggplot(a, ggplot2::aes(y = module_label)) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                      linewidth = 0.35, colour = "grey45") +
  ggplot2::geom_segment(
    ggplot2::aes(x = CI_low, xend = CI_high, yend = module_label),
    linewidth = 0.65, colour = "black"
  ) +
  ggplot2::geom_point(ggplot2::aes(x = beta_MS, fill = significant),
                      shape = 21, size = 2.9, stroke = 0.55,
                      colour = "black") +
  ggplot2::geom_text(ggplot2::aes(x = label_position, label = fdr_string),
                     hjust = 0, size = 3.0) +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"),
                             guide = "none") +
  ggplot2::annotate("text", x = label_position, y = length(module_ids) + 0.6,
                    label = "Global FDR", hjust = 0, size = 3.0,
                    fontface = "bold") +
  ggplot2::coord_cartesian(
    xlim = c(left_limit - 0.10 * span, right_limit + 0.48 * span),
    ylim = c(0.6, length(module_ids) + 0.85), clip = "off"
  ) +
  ggplot2::labs(
    x = "Adjusted difference in standardized eigengene (MS - control)", y = NULL,
    caption = "Points: estimates; bars: 95% HC3 confidence intervals. Filled: global FDR < 0.05."
  ) +
  journal(10)
write_plot(p_forest, "03_Panel6_module_associations_forest", 7.5, 3.9)

eigengene_rows <- list()
for (ct in unique(a$cell_type)) {
  ai <- a[a$cell_type == ct, , drop = FALSE]
  e <- read_csv(file.path(wg_dir, ct, "Module_eigengenes.csv"), "sample_id")
  q <- read_csv(file.path(wg_dir, ct, "Sample_QC.csv"),
                c("sample_id", "condition", "reason"))
  q <- q[q$reason == "Included", , drop = FALSE]
  if (anyDuplicated(e$sample_id) || anyDuplicated(q$sample_id)) {
    stop("Duplicated sample IDs for ", ct)
  }
  j <- match(e$sample_id, q$sample_id)
  if (anyNA(j)) stop("Eigengenes do not match included WGCNA samples for ", ct)
  group <- as.character(q$condition[j])
  if (!all(group %in% c("Control", "MS"))) stop("Invalid group for ", ct)

  for (i in seq_len(nrow(ai))) {
    mid <- ai$module_id[i]
    col <- paste0("ME", ai$module[i])
    if (!col %in% names(e)) stop("Eigengene missing: ", col)
    values <- as.numeric(e[[col]])
    if (!all(is.finite(values)) || !is.finite(stats::sd(values)) ||
        stats::sd(values) == 0) stop("Invalid eigengene for ", mid)
    if (sum(group == "Control") != ai$n_Control[i] ||
        sum(group == "MS") != ai$n_MS[i]) {
      stop("WGCNA sample counts do not match saved module model: ", mid)
    }
    eigengene_rows[[mid]] <- data.frame(
      module_id = mid,
      module_label = nice_module(mid),
      condition = factor(group, levels = c("Control", "MS")),
      eigengene_z = as.numeric(scale(values)),
      stringsAsFactors = FALSE
    )
  }
}
eigengene <- do.call(rbind, eigengene_rows)
eigengene$module_label <- factor(eigengene$module_label, levels = plot_order)

max_abs <- max(abs(eigengene$eigengene_z), na.rm = TRUE)
max_abs <- max(2, ceiling(max_abs * 2) / 2)

p_box <- ggplot2::ggplot(eigengene,
                         ggplot2::aes(x = condition, y = eigengene_z)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                      colour = "grey60", linewidth = 0.35) +
  ggplot2::geom_boxplot(
    ggplot2::aes(fill = condition), width = 0.5,
    colour = "black", outlier.shape = NA, linewidth = 0.5
  ) +
  ggplot2::geom_jitter(width = 0.11, height = 0,
                       colour = "black", alpha = 0.35, size = 0.70) +
  ggplot2::facet_wrap(~module_label, ncol = 2) +
  ggplot2::scale_fill_manual(values = c(Control = "white", MS = "grey70"),
                             guide = "none") +
  ggplot2::coord_cartesian(ylim = c(-max_abs, max_abs)) +
  ggplot2::labs(
    x = NULL, y = "Standardized module eigengene",
    caption = "Boxplots: median and interquartile range; dots: individual WGCNA samples. Unadjusted values."
  ) +
  journal(10)
write_plot(p_box, "04_Panel6_module_eigengene_boxplots", 7.7, 6.6)

pa <- p_forest + ggplot2::labs(title = "A") +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12),
                 legend.position = "none")
pb <- p_membership + ggplot2::labs(title = "B") +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12),
                 legend.position = "bottom")

render_combo <- function() {
  grid::grid.newpage()
  lay <- grid::grid.layout(1L, 2L,
       widths = grid::unit(c(1.10, 1.05), "null"))
  grid::pushViewport(grid::viewport(layout = lay))
  print(pa, vp = grid::viewport(layout.pos.row = 1L, layout.pos.col = 1L),
        newpage = FALSE)
  print(pb, vp = grid::viewport(layout.pos.row = 1L, layout.pos.col = 2L),
        newpage = FALSE)
  grid::popViewport()
}

pdf_file <- file.path(figure_dir, "05_Panel6_combined_association_membership.pdf")
grDevices::pdf(pdf_file, width = 13.6, height = 5.6, useDingbats = FALSE)
tryCatch(render_combo(), finally = grDevices::dev.off())
tiff_file <- file.path(figure_dir, "05_Panel6_combined_association_membership.tiff")
grDevices::tiff(tiff_file, width = 13.6, height = 5.6,
                  units = "in", res = 600, compression = "lzw")
tryCatch(render_combo(), finally = grDevices::dev.off())
message("Saved 05_Panel6_combined_association_membership (.pdf and .tiff)")

utils::write.csv(panel[, c("gene_id", "feature", "status", "module_id",
                         "kME", "GS_partial_cor")],
                 file.path(figure_dir, "Figure_data_six_features.csv"),
                 row.names = FALSE, na = "")
utils::write.csv(a[, c("module_id", "beta_MS", "CI_low", "CI_high",
                      "FDR_global", "n_Control", "n_MS")],
                 file.path(figure_dir, "Figure_data_module_associations.csv"),
                 row.names = FALSE)

writeLines(c(
  "FIGURE 1: Original six-feature set; kME and module assignments from Panel6_WGCNA.csv.",
  "FIGURE 2: Module membership against SIGNED partial correlation with disease group.",
  "            Do not describe y as absolute gene significance or gene P-value.",
  "FIGURE 3: Covariate-adjusted module eigengene association; 95% HC3 CI, global BH FDR.",
  "FIGURE 4: WGCNA eigengene distributions; descriptive, unadjusted boxplots.",
  "FIGURE 5: Compact panels A/B for journal manuscript.",
  "Canonical WGCNA colors (blue/brown/turquoise) are used for module identity.",
  "CD4 brown and CD14 brown intentionally share brown but differ in point shape.",
  "RNR2 is grey/unassigned. It has no module kME.",
  "No modules or models were recomputed; all numeric positions are read from data.",
  "No test-group sample sizes were invented; plots use saved WGCNA cohorts.",
  "Do not confuse 6-feature panel with earlier 10- or 11-feature figures."
), file.path(figure_dir, "Figure_notes.txt"))

capture.output(utils::sessionInfo(),
               file = file.path(figure_dir, "SessionInfo.txt"))
cat("\nFinished. Figure directory:\n", figure_dir, "\n", sep = "")
print(panel[, c("gene_id", "status", "module_id", "kME")], row.names = FALSE)



