library(Matrix)
library(monocle3)
library(RcppML)  
library(biomaRt)
library(tidyverse)
library(celldex)
library(SingleR)
library(readr)
library(dplyr)
library(tidyr)
library(writexl)
library(ggplot2)
library(viridisLite)
library(projectR)
library(pheatmap)

#Filter ScRNAseq dataset (i.e. restricted to mesenchymal-like/fibroblast cells) before the following analysis
#nmf test on scRNAseq_filtered_clusters
counts_matrix_Sc <- assay(RNAseq, "counts")
logcounts_matrix_Sc <- log10(counts_matrix_Sc + 1)
assay(RNAseq, "logcounts") <- logcounts_matrix_Sc

set.seed(123)
k <- 15 
nmf_result_Sc <- nmf(A = logcounts_matrix_Sc, k = k)

rownames(nmf_result_Sc$w) <- rownames(logcounts_matrix_Sc)
colnames(nmf_result_Sc$h) <- colnames(logcounts_matrix_Sc)

ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
gene_annotations <- getBM(attributes = c("ensembl_gene_id", "external_gene_name"), mart = ensembl)
gene_names <- setNames(gene_annotations$external_gene_name, gene_annotations$ensembl_gene_id)
rownames(nmf_result_Sc$w) <- gene_names[rownames(nmf_result_Sc$w)]

nmf_result_Sc$w <- nmf_result_Sc$w[!is.na(rownames(nmf_result_Sc$w)),]

top_genes_per_factor <- apply(nmf_result_Sc$w, 2, function(x) {
  genes <- rownames(nmf_result_Sc$w)
  top_genes <- genes[order(x, decreasing = TRUE)]
  return(top_genes[1:100]) })

df <- as.data.frame(top_genes_per_factor)
write.csv(df, "scRNAseq_filtered_NMF.csv", row.names = FALSE)

head(cbind(colData(RNAseq),t(nmf_result_Sc$h)))
colData(RNAseq) <- cbind(colData(RNAseq),t(nmf_result_Sc$h))

#nmf on xenium_filtered_clusters
assayNames(Xenium)
expression_matrix <- assays(Xenium)$counts
logcounts_matrix_X <- log1p(expression_matrix) / log(10)

assay(Xenium, "logcounts") <- logcounts_matrix_X

set.seed(123)
k <- 18 
nmf_result <- nmf(A = logcounts_matrix_X, k = k)
rownames(nmf_result$w) <- rownames(logcounts_matrix_X)
colnames(nmf_result$h) <- colnames(logcounts_matrix_X)

ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
gene_annotations <- getBM(attributes = c("ensembl_gene_id", "external_gene_name"), mart = ensembl)
gene_names <- setNames(gene_annotations$external_gene_name, gene_annotations$ensembl_gene_id)
rownames(nmf_result$w) <- gene_names[rownames(nmf_result$w)]
head(rownames(nmf_result$w))
nmf_result$w <- nmf_result$w[!is.na(rownames(nmf_result$w)), ]

top_genes_per_factor <- apply(nmf_result$w, 2, function(x) {
  genes <- rownames(nmf_result$w)
  top_genes <- genes[order(x, decreasing = TRUE)]
  return(top_genes[1:100])})

df <- as.data.frame(top_genes_per_factor)
df
write.csv(df, "xenium_filtered_NMF.csv", row.names = FALSE) 

colData(Xenium) <- cbind(colData(Xenium),t(nmf_result$h))

#ProjectR
logcounts_matrix_Sc_matrix <- as.matrix(logcounts_matrix_Sc)
nmf_W <- nmf_result$w #from Xenium
projected_xenium_on_scrna <- projectR(data = logcounts_matrix_Sc_matrix, loadings = nmf_W, full = TRUE, bootstrapPval=TRUE)
scRNA_patterns<-colData(RNAseq)[,paste0("V",c(1:15))]
corrplot::corrplot(cor(as.matrix(scRNA_patterns),t(as.matrix(projected_xenium_on_scrna$projection)),method="spearman"))
corrplot::corrplot(cor(as.matrix(scRNA_patterns),t(as.matrix(projected_xenium_on_scrna$projection)),method="spearman"), method="number")

#Plot 
cor_mat <- cor(as.matrix(scRNA_patterns),
  t(as.matrix(projected_xenium_on_scrna$projection)),
  method = "spearman")

pheatmap(cor_mat,
  color = colorRampPalette(c("blue", "white", "red"))(101),
  breaks = seq(-1, 1, length.out = 102),  
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize_number = 8,
  border_color = "grey70",
  main = "Correlation between nmfs",
  angle_col = 90)

#Plot scNmf vs scClusters
metadata <- colData(RNAseq) %>% as.data.frame()
heatmap_data <- metadata %>%
  group_by(cluster) %>%
  summarise(across(V1:V15, mean, na.rm = TRUE))

heatmap_matrix <- as.matrix(heatmap_data[, -1]) 
rownames(heatmap_matrix) <- heatmap_data$cluster  
spearman_cor_matrix <- cor(t(heatmap_matrix), method = "spearman")
pheatmap(heatmap_matrix, 
         scale = "row",  
         clustering_distance_rows = as.dist(1 - spearman_cor_matrix), 
         clustering_distance_cols = "correlation",  
         clustering_method = "complete",
         color = colorRampPalette(c("blue", "white", "red"))(50),  
         main = "Pattern (V1 - V18) Relevance to Clusters (Spearman Correlation)",
         display_numbers = TRUE, 
         number_format = "%.2f", 
         fontsize_row = 10,
         fontsize_col = 10)

#Plot XNmf vs XClusters
metadata <- colData(Xenium) %>% as.data.frame()
heatmap_data <- metadata %>%
  group_by(cluster) %>%
  summarise(across(V1:V18, mean, na.rm = TRUE))

heatmap_matrix <- as.matrix(heatmap_data[, -1])  
rownames(heatmap_matrix) <- heatmap_data$cluster
spearman_cor_matrix <- cor(t(heatmap_matrix), method = "spearman")

pheatmap(heatmap_matrix, 
         scale = "row",  
         clustering_distance_rows = as.dist(1 - spearman_cor_matrix),  
         clustering_distance_cols = "correlation",  
         clustering_method = "complete",
         color = colorRampPalette(c("blue", "white", "red"))(50),  
         main = "Pattern (V1 - V18) Relevance to Clusters (Spearman Correlation)",
         display_numbers = TRUE,
         number_format = "%.2f", 
         fontsize_row = 10,
         fontsize_col = 10)



