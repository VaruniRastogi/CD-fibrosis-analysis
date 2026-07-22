#RNAseq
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

#Sample metadata 
sample_metadata <- data.frame(
  sample_id = paste0("H", sprintf("%02d", 1:10)),
  Condition = c("Normal", "Normal", "Normal", "CD", "CD", "CD", "CD", "CD", "CD", "CD"),
  Tissue = c("Mucosa", "Mucosa", "Full-thickness", "Mucosa", "Full-thickness", "Full-thickness",
             "Full-thickness", "Full-thickness", "Full-thickness", "Full-thickness"),
  Fibrosis = c("No", "No", "No", "Yes", "No", "Yes", "Yes", "Yes", "Yes", "Yes"),
  Stricture = c("No", "No", "No", "No", "No", "Yes", "No", "Yes", "No", "Yes"),
  Location = c("Proximal", "Proximal", "Distal", "Distal", "Terminal ileum", "Ileocecal valve",
               "Terminal ileum", "Terminal ileum", "Proximal", "Ileocecal valve"),
  Age = c(65, 60, 60, 40, 20, 20, 30, 30, 40, 40),
  Gender = c("F", "F", "F", "M", "F", "F", "F", "F", "F", "F"),
  hx = c("Untreated CRC", "Untreated CRC", "Untreated CRC", "Proctitis anal", "6MP and IFX",
         "6MP and IFX", "Anal and ICV", "Anal and ICV", "NA", "NA"),
  stringsAsFactors = FALSE)

combined_path <- "path/to/filtered_feature_bc_matrix" #Directory containing the combined 10x feature-barcode matrix

gene_info_all  <- read_tsv(file.path(combined_path, "features.tsv.gz"),
                           col_names = c("gene_id"))
cell_info_all  <- read_tsv(file.path(combined_path, "barcodes.tsv.gz"),
                           col_names = c("barcode"))
counts_all     <- readMM(file.path(combined_path, "matrix.mtx.gz"))

rownames(gene_info_all)  <- gene_info_all$gene_id
rownames(cell_info_all)  <- cell_info_all$barcode
rownames(counts_all)     <- gene_info_all$gene_id
colnames(counts_all)     <- cell_info_all$barcode

dim(counts_all)     

process_sample <- function(sample_id, metadata_df,
                           counts_all, gene_info_all) {
  base_path <- "~/Desktop/H1_H10"  #Parent directory containing sample-specific barcode folders for H01–H10      
  sample_path <- file.path(base_path, sample_id)
  
  bc_sample <- read_tsv(file.path(sample_path, "barcodes.tsv.gz"),
                        col_names = "barcode")
  
  bc_keep <- intersect(bc_sample$barcode, colnames(counts_all))
  
  if (length(bc_keep) == 0) {
    stop("No barcodes for ", sample_id, " found in the combined matrix.")}
  
  if (length(bc_keep) < nrow(bc_sample)) {
    warning("For ", sample_id, ", only ",
            length(bc_keep), " / ", nrow(bc_sample),
            " barcodes found in combined matrix. Some cells were filtered earlier.")}
  
  counts_sample <- counts_all[, bc_keep, drop = FALSE]
  
  cellMetadata <- data.frame(
    barcode = bc_keep,
    row.names = bc_keep,
    stringsAsFactors = FALSE)
  
  geneMetadata <- data.frame(
    gene_id = rownames(counts_all),
    row.names = rownames(counts_all),
    stringsAsFactors = FALSE)
  
  sample_cds <- monocle3::new_cell_data_set(
    counts_sample,
    cell_metadata = cellMetadata,
    gene_metadata = geneMetadata)
  
  sample_row <- metadata_df[metadata_df$sample_id == sample_id, ]
  colData(sample_cds)$Subject <- sample_row$sample_id
  colData(sample_cds)$Condition <- sample_row$Condition
  colData(sample_cds)$Tissue <- sample_row$Tissue
  colData(sample_cds)$Fibrosis <- sample_row$Fibrosis
  colData(sample_cds)$Stricture <- sample_row$Stricture
  colData(sample_cds)$Location <- sample_row$Location
  colData(sample_cds)$Age <- sample_row$Age
  colData(sample_cds)$Gender <- sample_row$Gender
  colData(sample_cds)$hx <- sample_row$hx
sample_cds}

sample_ids <- sample_metadata$sample_id

for (sample_id in sample_ids) {sample_cds <- process_sample(
    sample_id,
    metadata_df = sample_metadata,
    counts_all = counts_all,
    gene_info_all = gene_info_all)
  assign(sample_id, sample_cds)}

tot_counts <- lapply(sample_ids, function(sample_id) {
  sample <- get(sample_id)
  counts <- assay(sample, "counts")
  colSums(counts)})

names(tot_counts) <- sample_ids
summaries <- lapply(tot_counts, summary)

RNAseq <- combine_cds(list(H01, H02, H03, H04, H05, H06, H07, H08, H09, H10))
colData(RNAseq)
assay(RNAseq, "counts")
cell_meta <- as.data.frame(colData(RNAseq))
total_cells <- ncol(RNAseq)
total_cells
cell_meta <- as.data.frame(colData(RNAseq))
cell_meta %>%
  mutate(group = case_when(
      Condition == "Normal" ~ "Normal",
      Condition == "CD" & Fibrosis == "Yes" ~ "CD_fibrosis",
      Condition == "CD" & Fibrosis == "No" ~ "CD_no_fibrosis",
      TRUE ~ "Other")) %>%
  count(group, name = "n_cells") %>%
  mutate(percent = round(100 * n_cells / sum(n_cells), 2))

ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
mart <- biomaRt::useMart(
  biomart = "ENSEMBL_MART_ENSEMBL",
  dataset = "hsapiens_gene_ensembl",
  host = "https://www.ensembl.org")

t2g <- biomaRt::getBM(
  attributes = c("ensembl_gene_id",
                 "external_gene_name",
                 "chromosome_name",
                 "start_position",
                 "end_position"),mart = mart)

fData(RNAseq)$gene_id_trimmed <- stringr::str_split_fixed(fData(RNAseq)$gene_id,pattern = "\\.", n = 2)[, 1]

fData(RNAseq) <- dplyr::left_join(as.data.frame(fData(RNAseq)),t2g,by = c("gene_id_trimmed" = "ensembl_gene_id"),keep = TRUE)

fData(RNAseq)$gene_short_name <- fData(RNAseq)$external_gene_name
head(fData(RNAseq))

nDims <- 40
RNAseq <- monocle3::preprocess_cds(RNAseq, num_dim = nDims, method = "PCA", norm_method = "log", verbose = T)
plot_pc_variance_explained(RNAseq)

nDims <-25
RNAseq <- monocle3::preprocess_cds(RNAseq, num_dim = nDims, method = "PCA", norm_method = "log", verbose = T)
plot_pc_variance_explained(RNAseq)

RNAseq <- detect_genes(RNAseq)
cellCutoff <- 20 

expressed_genes <- row.names(subset(
  rowData(RNAseq),
  num_cells_expressed >= cellCutoff))
length(expressed_genes)

hist(rowData(RNAseq)$num_cells_expressed, col = "red", breaks = 50, main = "Number of cells expressing a given gene")
hist(log10(rowData(RNAseq)$num_cells_expressed), col = "red", breaks = 50, main = "log10 Number of cells expressing a given gene")
abline(v = log10(cellCutoff), lty = "dashed")

RNAseq <- RNAseq[expressed_genes, ]
rowData(RNAseq)$mean_cpc <- Matrix::rowMeans(assay(RNAseq))
hist(log10(rowData(RNAseq[expressed_genes, ])$mean_cpc), col = "purple", breaks = 50, main = "Mean RNA copies per cell")
hist(colData(RNAseq)$num_genes_expressed, col = "darkgreen", breaks = 50, main = "Number of genes expressed per cell")

mito_genes <- rowData(RNAseq)$gene_id[grepl("^MT-", rowData(RNAseq)$gene_short_name)]
colData(RNAseq)$mt_reads <- Matrix::colSums(assay(RNAseq)[mito_genes, ])
colData(RNAseq)$total_reads <- Matrix::colSums(assay(RNAseq))
colData(RNAseq)$mito_ratio <- colData(RNAseq)$mt_reads / colData(RNAseq)$total_reads
ggplot(as.data.frame(colData(RNAseq)),
  aes(x = num_genes_expressed, y = mito_ratio)) +
  geom_point() +
  labs(x = "Number of genes", y = "Mitochondrial ratio") +
  scale_color_brewer(palette = "Set1") +
  theme(legend.position = "none") +
  ggtitle("Number of genes vs Mitochondrial ratio") +
  monocle3:::monocle_theme_opts()

RNAseq <- reduce_dimension(RNAseq,verbose = TRUE, reduction_method = "UMAP", cores = 4)
plot_cells(RNAseq)

plot_cells(RNAseq, color_cells_by = "num_genes_expressed", cell_size = 0.75)
plot_cells(RNAseq, color_cells_by = "mito_ratio", cell_size = 0.75)

RNAseq <- cluster_cells(RNAseq, verbose = TRUE,resolution = 6.5e-5)
plot_cells(RNAseq, color_cells_by = "cluster", cell_size = 0.75, group_label_size = 5, show_trajectory_graph = FALSE) + ggtitle("Normal and CD")

colData(RNAseq)$cluster = clusters(RNAseq)

#ggplot
p <- ggplot(colData(RNAseq), aes(x=num_genes_expressed,y=mito_ratio,color=cluster)) + geom_point() + facet_wrap('cluster') 
p

#excluding clusters with high mt
clusters_to_remove <- c(13)
cluster_info <- colData(RNAseq)$cluster  
cells_to_keep <- !cluster_info %in% clusters_to_remove
RNAseq <- RNAseq[, cells_to_keep]
plot_cells(RNAseq, color_cells_by = "cluster", cell_size = 0.75, group_label_size = 5, show_trajectory_graph = FALSE) + 
  ggtitle("Normal and CD (Filtered)")

nDims <- 40
RNAseq <- monocle3::preprocess_cds(RNAseq, num_dim = nDims, method = "PCA", norm_method = "log", verbose = T)
plot_pc_variance_explained(RNAseq)

nDims <-25
RNAseq <- monocle3::preprocess_cds(RNAseq, num_dim = nDims, method = "PCA", norm_method = "log", verbose = T)
plot_pc_variance_explained(RNAseq)

RNAseq <- detect_genes(RNAseq)
cellCutoff <- 20 

expressed_genes <- row.names(subset(rowData(RNAseq),num_cells_expressed >= cellCutoff))
length(expressed_genes)

hist(rowData(RNAseq)$num_cells_expressed, col = "red", breaks = 50, main = "Number of cells expressing a given gene")
hist(log10(rowData(RNAseq)$num_cells_expressed), col = "red", breaks = 50, main = "log10 Number of cells expressing a given gene")
abline(v = log10(cellCutoff), lty = "dashed")

RNAseq <- RNAseq[expressed_genes, ]
rowData(RNAseq)$mean_cpc <- Matrix::rowMeans(assay(RNAseq))
hist(log10(rowData(RNAseq[expressed_genes, ])$mean_cpc), col = "purple", breaks = 50, main = "Mean RNA copies per cell")
hist(colData(RNAseq)$num_genes_expressed, col = "darkgreen", breaks = 50, main = "Number of genes expressed per cell")

mito_genes <- rowData(RNAseq)$gene_id[grepl("^MT-", rowData(RNAseq)$gene_short_name)]
colData(RNAseq)$mt_reads <- Matrix::colSums(assay(RNAseq)[mito_genes, ])
colData(RNAseq)$total_reads <- Matrix::colSums(assay(RNAseq))
colData(RNAseq)$mito_ratio <- colData(RNAseq)$mt_reads / colData(RNAseq)$total_reads
ggplot(as.data.frame(colData(RNAseq)),
  aes(x = num_genes_expressed, y = mito_ratio)) +
  geom_point() +
  labs(x = "Number of genes", y = "Mitochondrial ratio") +
  scale_color_brewer(palette = "Set1") +
  theme(legend.position = "none") +
  ggtitle("Number of genes vs Mitochondrial ratio") +
  monocle3:::monocle_theme_opts()

RNAseq <- reduce_dimension(RNAseq,verbose = TRUE, reduction_method = "UMAP", cores = 4)
plot_cells(RNAseq)

plot_cells(RNAseq, color_cells_by = "num_genes_expressed", cell_size = 0.75)
plot_cells(RNAseq, color_cells_by = "mito_ratio", cell_size = 0.75)

RNAseq <- cluster_cells(RNAseq, verbose = TRUE,resolution = 5e-5)
plot_cells(RNAseq, color_cells_by = "cluster", cell_size = 0.75, group_label_size = 5, show_trajectory_graph = FALSE) + ggtitle("Normal and CD")

colData(RNAseq)$cluster = clusters(RNAseq)
colData(RNAseq)$cluster

colData(RNAseq)$cluster <- clusters(RNAseq)

system.time(marker_test_res <- top_markers(RNAseq,
                                           group_cells_by = "cluster",
                                           reference_cells = 500, cores = 4))

marker_test_df <- as.data.frame(marker_test_res)
get_top_markers <- function(markers_df, n = 10) {
  markers_df %>%
    group_by(cell_group) %>%
    top_n(n, wt = -marker_test_p_value) %>%
    arrange(cell_group, marker_test_p_value)}

top_markers_df <- get_top_markers(marker_test_df, n = 20)
output_file <- "scRNAseq_all_clusters.csv"
write.csv(top_markers_df, file = output_file, row.names = FALSE)

# Map cluster number -> name, and store in colData
ClusterName <- c(
  "1"  = "Epithelial cells",
  "2"  = "Immune cells",
  "3"  = "Epithelial cells",
  "4"  = "Immune cells",
  "5"  = "Immune cells",
  "6"  = "Immune cells",
  "7"  = "Epithelial cells",
  "8"  = "Epithelial cells",
  "9"  = "Smooth Muscles/Fibroblasts",
  "10" = "Smooth Muscles/Fibroblasts",
  "11" = "Lymphovascular",
  "12" = "Epithelial cells",
  "13" = "Epithelial cells",
  "14" = "Immune cells",
  "15" = "Neural cells",
  "16" = "Epithelial cells",
  "17" = "Immune cells",
  "18" = "Lymphovascular",
  "19" = "Immune cells",
  "20" = "Epithelial cells")

colData(RNAseq)$cluster_name <- ClusterName[as.character(colData(RNAseq)$cluster)]

colData(RNAseq)$cluster_name <- factor(colData(RNAseq)$cluster_name)

cluster_colors <- c(
  "Epithelial cells"            = "#D95F02",  
  "Immune cells"                = "#1B9E77",  
  "Smooth Muscles/Fibroblasts"  = "#7B3294",  
  "Lymphovascular"              = "#7570B3",  
  "Neural cells"                = "#E6AB02")

cluster_colors <- c(
  "Smooth Muscles/Fibroblasts" = "#7B3294",
  "Immune cells"              = "grey80",
  "Epithelial cells"          = "grey80",
  "Lymphovascular"            = "grey80",
  "NA"                        = "grey80",
  "Neural cells"              = "grey80")

library(ggplot2)

p <- plot_cells(
  RNAseq,
  color_cells_by        = "cluster_name",  # <-- key change
  label_cell_groups     = FALSE,
  label_leaves          = FALSE,
  label_branch_points   = FALSE,
  show_trajectory_graph = FALSE,
  cell_size             = 0.75) + ggtitle("Normal and CD – Cell-type Annotated")

p + scale_color_manual(
    values   = cluster_colors,
    na.value = "grey85") +
  theme(legend.position = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 8))

table(colData(RNAseq)$cluster_name)
cell_counts <- as.data.frame(table(cluster_name = colData(RNAseq)$cluster_name))

cell_counts
write.csv(cell_counts, "cluster_cell_counts.csv", row.names = FALSE)

colData(RNAseq)
samples_keep <- c(
  "H02",
  "H06",
  "H07",
  "H08",
  "H09",
  "H10")

RNAseq_sub <- RNAseq[,colData(RNAseq)$Subject %in% samples_keep]

table(colData(RNAseq_sub)$Subject)

p_sub <- plot_cells(
  RNAseq_sub,
  color_cells_by        = "cluster_name",
  label_cell_groups     = FALSE,
  label_leaves          = FALSE,
  label_branch_points   = FALSE,
  show_trajectory_graph = FALSE,
  cell_size             = 0.75) + ggtitle("Normal and CD – Selected Samples")

p_sub + scale_color_manual(
    values   = cluster_colors,
    na.value = "grey85" ) +
  theme_void() +
  theme(legend.position = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 8))

saveRDS(RNAseq, file = "RNAseq.rds")


