library(Matrix)
library(monocle3)
library(RcppML)
library(biomaRt)
library(tidyverse)
library(celldex)
library(SingleR)
library(readr)
library(writexl)
library(ggplot2)
library(viridisLite)

#On Rockfish Server
sample_metadata <- data.frame(
  sample_id = c( "0006604__Region_1__20240424__171147","0006604__Region_2__20240424__171147",
                 "0006604__Region_3__20240424__171147","0006638__Region_1__20240424__171147",
                 "0006638__Region_2__20240424__171147", "0006638__Region_3__20240424__171147",
                 "0024903__Region_1__20240417__164607", "0024903__Region_2__20240417__164607",
                 "0024903__Region_3__20240417__164607","0024906__Region_1__20240417__164607",
                 "0024906__Region_2__20240417__164607", "0024906__Region_3__20240417__164607"),
  Location = c("Proximal colon", "Proximal colon", "Ileocecal valve", "Terminal ileum",  
               "Proximal colon", "Terminal ileum", "Terminal ileum", "Ileocecal valve",
               "Terminal ileum", "Ileocecal valve", "Ileocecal valve", "Terminal ileum"),
  Condition = c("Normal", "CD", "CD", "CD", "CD", "CD", "Normal", "CD", "CD", "Normal", "CD", "CD"),
  Tissue = c("Full thickness", "Full thickness", "Full thickness", "Full thickness", "Full thickness",
             "Full thickness", "Full thickness", "Full thickness", "Full thickness", "Mucosa submucosa",
             "Full thickness", "Full thickness"),
  Stricture = c( "No", "No", "Yes", "No", "Yes", "Yes", "No", "Yes", "Yes", "No", "Yes", "No"),
  Fibrosis = c("No", "Yes", "Yes", "Yes", "Yes", "Yes", "No", "Yes", "Yes", "No", "Yes", "Yes"),
  Geboes_inflammation_score = c( 0, 3, 9, 10, 4, 11, 0, 7, 3, 0, 2, 5),
  Chiorean_fibrosis_score = c(0, 1, 2, 2, 2, 3, 0, 3, 3, 0, 2, 3),
  Age_Sex = c("60F", "40F", "40F", "30F", "30F", "30F", "70F", "20F", "40F", "70F", "20F", "20F"),
  stringsAsFactors = FALSE)

process_sample <- function(sample_id, metadata_df) {
  base_path <- "~/Xenium"  # base path
  sample_path <- file.path(base_path, sample_id)
  
  geneMetadata <- as.data.frame(read_tsv(file.path(sample_path, "features.tsv.gz"), col_names = c("gene_id")))
  cellMetadata <- as.data.frame(read_tsv(file.path(sample_path, "barcodes.tsv.gz"), col_names = c("barcode")))
  counts <- Matrix::readMM(file.path(sample_path, "matrix.mtx.gz"))
  
  rownames(cellMetadata) <- cellMetadata$barcode
  rownames(geneMetadata) <- geneMetadata$gene_id
  colnames(counts) <- rownames(cellMetadata)
  rownames(counts) <- rownames(geneMetadata)
  
  sample_data <- monocle3::new_cell_data_set(counts, cell_metadata = cellMetadata, gene_metadata = geneMetadata)
  sample_metadata <- metadata_df[metadata_df$sample_id == sample_id,]
  
  colData(sample_data)$Subject <- sample_metadata$sample_id
  colData(sample_data)$Condition <- sample_metadata$Condition
  colData(sample_data)$Tissue <- sample_metadata$Tissue
  colData(sample_data)$Fibrosis <- sample_metadata$Fibrosis
  colData(sample_data)$Fibrosis_Stage <- sample_metadata$Fibrosis_Stage
  colData(sample_data)$Stricture <- sample_metadata$Stricture
  colData(sample_data)$Location <- sample_metadata$Location
  colData(sample_data)$Age_Sex <- sample_metadata$Age_Sex
 
  return(sample_data)}

sample_ids <- sample_metadata$sample_id
samples <- lapply(sample_ids, function(sample_id) {
  process_sample(sample_id, metadata_df = sample_metadata)})

# Combine all samples into one Monocle3 object
Xenium <- combine_cds(samples)

ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
t2g <- biomaRt::getBM(attributes = c(
  "ensembl_gene_id",
  "external_gene_name",
  "chromosome_name",
  "start_position",
  "end_position"), mart = ensembl)

fData(Xenium)$gene_id_trimmed <- stringr::str_split_fixed(fData(Xenium)$gene_id, pattern = "\\.", 2)[, 1]
fData(Xenium) <- dplyr::left_join(as.data.frame(fData(Xenium)), t2g, by = c("gene_id_trimmed" = "ensembl_gene_id"), keep = TRUE)
fData(Xenium)$gene_short_name <- fData(Xenium)$external_gene_name

zero_cells <- colSums(counts(Xenium)) == 0
sum(zero_cells)
Xenium <- Xenium[, colSums(counts(Xenium)) != 0]
Xenium <- estimate_size_factors(Xenium)
head(size_factors(Xenium))

nDims <- 40
Xenium <- monocle3::preprocess_cds(Xenium, num_dim = nDims, method = "PCA", norm_method = "log", verbose = T)
plot_pc_variance_explained(Xenium)

nDims <-18
Xenium <- monocle3::preprocess_cds(Xenium, num_dim = nDims, method = "PCA", norm_method = "log", verbose = T)
plot_pc_variance_explained(Xenium)

Xenium <- detect_genes(Xenium)
cellCutoff <- 20 

expressed_genes <- row.names(subset(
  rowData(Xenium),
  num_cells_expressed >= cellCutoff))
length(expressed_genes)

hist(rowData(Xenium)$num_cells_expressed, col = "red", breaks = 50, main = "Number of cells expressing a given gene")
hist(log10(rowData(Xenium)$num_cells_expressed), col = "red", breaks = 50, main = "log10 Number of cells expressing a given gene")
abline(v = log10(cellCutoff), lty = "dashed")

Xenium <- reduce_dimension(Xenium,verbose = TRUE, reduction_method = "UMAP")
plot_cells(Xenium)
plot_cells(Xenium, color_cells_by = "num_genes_expressed", cell_size = 0.75)

Xenium <- cluster_cells(Xenium_Rockfish, verbose = TRUE,resolution = 5e-7)
plot_cells(Xenium, color_cells_by = "cluster", cell_size = 0.75, group_label_size = 5, show_trajectory_graph = FALSE) + ggtitle("Normal and CD")

saveRDS(Xenium, file = "Xenium_Rockfish.rds")
#File saved and exported from the server

#Loading the file on Comp
Xenium_Rockfish <- readRDS(file = "~/Downloads/Xenium_Rockfish.rds")

#Sample-level Analysis
Xenium_Rockfish
expr_mat <- assay(Xenium_Rockfish, "counts")
meta <- as.data.frame(colData(Xenium_Rockfish))
sample_ids <- meta$sample
gene_map <- rowData(Xenium_Rockfish)
valid_genes <- !grepl("Codeword|NegControl", rownames(gene_map))
expr_mat <- assay(Xenium_Rockfish, "counts")
expr_mat_filtered <- expr_mat[valid_genes, ]
pseudobulk <- t(rowsum(t(expr_mat_filtered), group = sample_ids))
pseudobulk_log <- log1p(pseudobulk)
pca_res <- prcomp(t(pseudobulk_log), scale. = FALSE)
var_explained <- (pca_res$sdev^2) / sum(pca_res$sdev^2)
pca_df <- data.frame(
  PC1 = pca_res$x[,1],
  PC2 = pca_res$x[,2],
  sample = colnames(pseudobulk_log))
sample_meta <- meta %>%
  select(sample,Subject, Tissue, Condition, Stricture, Fibrosis, Fibrosis_Stage, Location, Age_Sex) %>%
  distinct()
sample_meta$sample <- as.character(sample_meta$sample)
pca_df <- left_join(pca_df, sample_meta, by = "sample")
pseudobulk <- t(rowsum(t(expr_mat), group = sample_ids))

ggplot(pca_df, aes(x = PC1, y = PC2, color = Fibrosis)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("Yes" = "#B22222",  # deep red
                                "No"  = "darkgrey")) + theme_classic()

#Cell-level analysis - Figure2
system.time(
  marker_test_res <- top_markers(Xenium_Rockfish,
                                 group_cells_by = "cluster",
                                 reference_cells = 500, cores = 4))

marker_test_df <- as.data.frame(marker_test_res)
get_top_markers <- function(markers_df, n = 15) {
  markers_df %>%
    group_by(cell_group) %>%
    top_n(n, wt = -marker_test_p_value) %>%
    arrange(cell_group, marker_test_p_value)}

top_markers_df <- get_top_markers(marker_test_df, n = 20)
output_file <- "xenium_all_clusters.csv"
write.csv(top_markers_df, file = output_file, row.names = FALSE)
top_markers_df <- read.csv("xenium_all_clusters.csv")
gene_metadata <- as.data.frame(fData(Xenium_Rockfish))
gene_mapping <- gene_metadata %>%
  dplyr::select(ensembl_gene_id = gene_id, gene_name = SYMBOL.x) # Adjust if needed
top_markers_with_names <- top_markers_df %>%
  dplyr::left_join(gene_mapping, by = c("gene_id" = "ensembl_gene_id"))
top_markers_with_names
write.csv(top_markers_with_names, "xenium_all_clusters.csvs", row.names = FALSE)

colData(Xenium_Rockfish)$cluster = clusters(Xenium_Rockfish)
head(fData(Xenium_Rockfish))
fData(Xenium_Rockfish)$gene_short_name <- fData(Xenium_Rockfish)$X2

#Annotation
cluster_labels <- c(
  `1`  = "Smooth Muscles/Fibroblasts",
  `2`  = "Smooth Muscles/Fibroblasts",
  `3`  = "Smooth Muscles/Fibroblasts",
  `4`  = "Epithelial cells",
  `5`  = "Immune cells",
  `6`  = "Lymphovascular",
  `7`  = "Immune cells",
  `8`  = "Immune cells",
  `9`  = "Lymphovascular",
  `10` = "Immune cells",
  `11` = "Smooth Muscles/Fibroblasts",
  `12` = "Immune cells",
  `13` = "Immune cells",
  `14` = "Smooth Muscles/Fibroblasts",
  `15` = "Immune cells",
  `16` = "Epithelial cells",
  `17` = "Smooth Muscles/Fibroblasts",
  `18` = "Epithelial cells",
  `19` = "Immune cells")

colData(Xenium_Rockfish)$cluster_annotation <- cluster_labels[as.character(colData(Xenium_Rockfish)$cluster)]

plot_cells(
  Xenium_Rockfish,
  color_cells_by = "cluster_annotation",
  cell_size = 0.75,
  show_trajectory_graph = FALSE) +
  ggtitle("Xenium Dataset") +
  theme(legend.position = "right")

library(dplyr)
library(writexl)

#Cell_count
cell_counts <- as.data.frame(colData(Xenium_Rockfish)) %>%
  count(cluster_annotation, name = "n_cells") %>%
  arrange(desc(n_cells))
print(cell_counts)
write_xlsx(cell_counts, "Xenium_cluster_annotation_counts.xlsx")

p <- plot_cells(
  Xenium_Rockfish,
  color_cells_by = "cluster_annotation",
  label_cell_groups = FALSE,
  show_trajectory_graph = FALSE,
  cell_size = 0.75)

cluster_colors <- c(
  "Smooth Muscles/Fibroblasts" = "#7B3294", 
  "Immune cells"              = "#1B9E77", 
  "Epithelial cells"          = "#D95F02", 
  "Lymphovascular"            = "#7570B3",  
  "NA"                         = "grey80")

cluster_colors <- c(
  "Smooth Muscles/Fibroblasts" = "#7B3294",
  "Immune cells"              = "grey80",
  "Epithelial cells"          = "grey80",
  "Lymphovascular"            = "grey80",
  "NA"                         = "grey80")



p +
  scale_color_manual(values = cluster_colors, na.value = "grey85") +
  ggtitle("Xenium Dataset") +
  theme(legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"))


#Overlapping Samples 
colnames(colData(Xenium_Rockfish))
subjects_keep <- c(
  "0024903__Region_2__20240417__164607",
  "0006638__Region_1__20240424__171147",
  "0006638__Region_3__20240424__171147",
  "0006604__Region_2__20240424__171147",
  "0006604__Region_3__20240424__171147",
  "0006604__Region_1__20240424__171147")

Xenium_Rockfish_subset <- Xenium_Rockfish[,colData(Xenium_Rockfish)$Subject %in% subjects_keep]
table(colData(Xenium_Rockfish_subset)$Subject)

p <- plot_cells(
  Xenium_Rockfish_subset,
  color_cells_by = "cluster_annotation",
  label_cell_groups = FALSE,
  show_trajectory_graph = FALSE,
  cell_size = 0.75)

cluster_colors <- c(
  "Smooth Muscles/Fibroblasts" = "#7B3294",  
  "Immune cells"              = "#1B9E77", 
  "Epithelial cells"          = "#D95F02",  
  "Lymphovascular"            = "#7570B3", 
  "NA"                         = "grey80")

cluster_colors <- c(
  "Smooth Muscles/Fibroblasts" = "#7B3294",
  "Immune cells"              = "grey80",
  "Epithelial cells"          = "grey80",
  "Lymphovascular"            = "grey80",
  "NA"                         = "grey80")


p +
  scale_color_manual(values = cluster_colors, na.value = "grey85") +
  ggtitle("Xenium Dataset") +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"))

head(colData(Xenium_Rockfish)[, c("cluster", "cluster_annotation")])

#Filtering out epithelial cells and immune cells from object with all samples
cluster_fil <- colData(Xenium_Rockfish)[colData(Xenium_Rockfish)$cluster %in% c(1, 2, 3, 9, 10, 11, 14, 17, 22, 23, 24, 25, 26, 27, 28, 29, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40), ]
Xenium <- Xenium_Rockfish[, colnames(Xenium_Rockfish) %in% rownames(cluster_fil)]
plot_cells(Xenium)

nDims <- 40
Xenium <- monocle3::preprocess_cds(Xenium, num_dim = nDims, method = "PCA", norm_method = "log", verbose = T)
plot_pc_variance_explained(Xenium)

nDims <-18 
Xenium <- monocle3::preprocess_cds(Xenium, num_dim = nDims, method = "PCA", norm_method = "log", verbose = T)
plot_pc_variance_explained(Xenium)

Xenium <- detect_genes(Xenium)
cellCutoff <- 20 

expressed_genes <- row.names(subset(
  rowData(Xenium),
  num_cells_expressed >= cellCutoff))
length(expressed_genes)

hist(rowData(Xenium)$num_cells_expressed, col = "red", breaks = 50, main = "Number of cells expressing a given gene")

hist(log10(rowData(Xenium)$num_cells_expressed), col = "red", breaks = 50, main = "log10 Number of cells expressing a given gene")
abline(v = log10(cellCutoff), lty = "dashed")

colData(Xenium)

Xenium <- reduce_dimension(Xenium,verbose = TRUE, reduction_method = "UMAP", cores = 4)
plot_cells(Xenium)

plot_cells(Xenium, color_cells_by = "num_genes_expressed", cell_size = 0.75)
length(unique(colData(Xenium)$Subject))

Xenium <- cluster_cells(Xenium, verbose = TRUE,resolution = 5e-6)
plot_cells(Xenium, color_cells_by = "cluster", cell_size = 0.75, group_label_size = 5, show_trajectory_graph = FALSE) 

str(clusters(Xenium))
colData(Xenium)$cluster = clusters(Xenium)
colData(Xenium)$cluster

system.time(marker_test_res <- top_markers(Xenium, group_cells_by = "cluster", reference_cells = 500, cores = 9))
colnames(marker_test_res)
marker_test_df <- as.data.frame(marker_test_res)
get_top_markers <- function(markers_df, n = 15) { markers_df %>% group_by(cell_group) %>%
top_n(n, wt = -marker_test_p_value) %>% arrange(cell_group, marker_test_p_value)}
top_markers_df <- get_top_markers(marker_test_df, n = 20)
output_file <- "xenium_filtered_clusters.csv"
write.csv(top_markers_df, file = output_file, row.names = FALSE)

fData(Xenium)$gene_short_name <- fData(Xenium)$SYMBOL.x
head(fData(Xenium)$gene_short_name)

top_markers_df <- read.csv("xenium_filtered_clusters.csv")
gene_metadata <- as.data.frame(fData(Xenium))
gene_mapping <- gene_metadata %>% dplyr::select(ensembl_gene_id = gene_id, gene_name = SYMBOL.x)
top_markers_with_names <- top_markers_df %>% dplyr::left_join(gene_mapping, by = c("gene_id" = "ensembl_gene_id"))
top_markers_with_names
write.csv(top_markers_with_names, "xenium_filtered_clusters.csv", row.names = FALSE)

#For Visulaization in Xenium Explorer
cell_data <- as.data.frame(colData(Xenium)[, c("barcode", "cluster")])
colnames(cell_data) <- c("cell_id", "group")
duplicated_cell_id <- cell_data$cell_id[duplicated(cell_data$cell_id)]
duplicated_cell_id
rows_with_duplicates <- cell_data[cell_data$cell_id %in% duplicated_cell_id, ]
cell_data_cleaned <- cell_data[!cell_data$cell_id %in% duplicated_cell_id, ]
write.csv(cell_data_cleaned, file = "barcode_cluster.csv", row.names = FALSE)

#Annotation SuppleFigure 1
cl <- as.character(colData(Xenium)$cluster)
MP_clusters <- c("20","25","34","14","28","16","15","21","23","18")
OuterMP_clusters <- c("9","22")
colData(Xenium)$layer <- ifelse(
  cl == "2", "MM",
  ifelse(cl == "3", "MS",
         ifelse(cl %in% OuterMP_clusters, "Outer MP",
                ifelse(cl %in% MP_clusters, "MP", "Other"))))

colData(Xenium)$layer <- factor(
  colData(Xenium)$layer,
  levels = c("MM", "MS", "Outer MP", "MP", "Other"))

table(colData(Xenium)$layer)
library(ggplot2)
plot_cells(
  Xenium_MM,
  color_cells_by = "layer",
  cell_size = 0.8,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE) +
  scale_color_manual(values = c(
    "MM"       = "#FFFF00",
    "MS"       = "#FF0000",
    "Outer MP" = "#ADD8E6",
    "MP"       = "#ADD8E6",
    "Other"    = "grey70"))


#WaldTest
table(colData(Xenium)$Fibrosis)
colData(Xenium)$Fibrosis <- as.factor(colData(Xenium)$Fibrosis)
Xenium_W <- fit_models(Xenium, model_formula_str = "~ Fibrosis")
wald_results <- coefficient_table(Xenium_W) %>%
  filter(term == "FibrosisYes", q_value < 0.05) %>%
  arrange(q_value)
write_xlsx(wald_results, "xenium_filtered_WaldTest.xlsx")

logfc_cutoff <- 0.1      
p_cutoff     <- 0.05
volc_df <- wald_results %>%
  mutate(
    logFC = estimate,
    p_for_plot = if_else(
      p_value == 0,
      min(p_value[p_value > 0], na.rm = TRUE) / 10,
      p_value),
    neg_log10_p = -log10(p_for_plot),
    sig = case_when(
      logFC <= -logfc_cutoff & p_value < p_cutoff ~ "Downregulated",
      logFC >=  logfc_cutoff & p_value < p_cutoff ~ "Upregulated",
      TRUE                                        ~ "Not significant"),
    sig = factor(sig, levels = c("Downregulated", "Not significant", "Upregulated")))
label_df <- volc_df %>%
  filter(sig != "Not significant") %>%        
  arrange(p_value) %>%                        
  group_by(sig) %>%                           
  slice_head(n = 4) %>%                      
  ungroup()

ggplot(volc_df, aes(x = logFC, y = neg_log10_p)) +
  geom_point(aes(color = sig), size = 1.6, alpha = 0.8) +
  geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), 
             linetype = "dotted") +
  geom_hline(yintercept = -log10(p_cutoff), 
             linetype = "dotted") +
  geom_text_repel(
    data = label_df,
    aes(label = gene_short_name, color = sig),
    size = 3,
    box.padding = 0.4,
    point.padding = 0.2,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c(
      "Downregulated"   = "#00BFC4",   
      "Not significant" = "grey80",
      "Upregulated"     = "#F8766D")) +
  theme_classic() +
  labs(
    title = "Fibrosis vs Non-fibrosis",
    x = "Model coefficient (ln scale, Fibrosis effect)",
    y = "-log10 p-value",
    color = "Fibrosis")

#Interactive Version F2E
p <- ggplot(volc_df, aes(
  x = logFC,
  y = neg_log10_p,
  color = sig,
  text = gene_short_name)) +
  geom_point(size = 1.6, alpha = 0.8) +
  geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff),
    linetype = "dotted") +
  geom_hline(yintercept = -log10(p_cutoff),
    linetype = "dotted") +
  scale_color_manual(
    values = c("Downregulated"   = "#00BFC4",
      "Not significant" = "grey80",
      "Upregulated"     = "#F8766D")) +
  theme_classic() +
  labs(title = "Fibrosis vs Non-fibrosis",
    x = "Model coefficient (ln scale, Fibrosis effect)",
    y = "-log10 p-value",
    color = "Fibrosis")

ggplotly(p, tooltip = "text")

#DotPlot-Figure3
coldata <- colData(Xenium) %>% as.data.frame()
coldata$Group <- NA_character_

coldata$Group[coldata$cluster == 2 & coldata$Fibrosis == "No"] <- "MM_N"
coldata$Group[coldata$cluster == 2 & coldata$Fibrosis == "Yes"] <- "MM_CD"
coldata$Group[coldata$cluster == 3 & coldata$Fibrosis == "No"] <- "MS_N"
coldata$Group[coldata$cluster == 3 & coldata$Fibrosis == "Yes"] <- "MS_CD"

#for avg count
coldata$Group[coldata$cluster == 2] <- "MM"
coldata$Group[coldata$cluster == 3] <- "MS"

coldata$Group[coldata$cluster %in% c(4, 27)] <- "Fibrosis_1"
coldata$Group[coldata$cluster %in% c(11, 26)] <- "Fibrosis_2"
coldata$Group[coldata$cluster %in% c(20,25,34,14,28,16,30)] <- "MP"
coldata$Group[coldata$cluster %in% c(15,21,23,18)]    <- "Inner MP"
coldata$Group[coldata$cluster %in% c(22,9)]           <- "Outer MP"
coldata$Group[coldata$cluster == 6]          <- "Serosal Fibrosis"

colData(Xenium)$Group <- coldata$Group

group_order <- c("MM_N","Fibrosis_1","Fibrosis_2","MS_N","MP","Inner MP","Outer MP","Serosal Fibrosis")

colData(Xenium)$Group_detailed1 <- factor(colData(Xenium)$Group,levels = group_order)

genes_of_interest <- c(
  "GREM1","TGFBR3","TGFB1","RSPO2","WNT2B","FZD7","SFRP2","ACTA2","SYNPO2",
  "LMOD1","PLN","AQP1","COL1A1","COL3A1","COL6A1","SPARCL1","THBS1","NPNT",
  "ITGA7","DPT","VCAN","IGFBP5","IGFBP7","CLU","FN1","SOD2","GPX3","A2M",
  "DPYSL3","WWTR1","SOCS3","OSMR","ANXA1","PLPP3","CCL2","SLC2A3","MAF",
  "ADH1C","RARRES2","ALDH1B1","CPE","CXCL14","PLCL1","KCNH2","TACR2")

p <- plot_genes_by_group(
  cds = Xenium,
  markers = genes_of_interest,
  group_cells_by = "Group_detailed1",
  ordering_type = "maximal_on_diag",
  max.size = 2.7) +
  scale_x_discrete(limits = rev(group_order)) +
  scale_y_discrete(limits = genes_of_interest) +  
  scale_color_viridis_c(option = "plasma") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  coord_flip()
p

p + scale_color_gradientn(
  colors = viridisLite::plasma(256)[25:230])

p <- plot_genes_by_group(
  cds = Xenium,
  markers = genes_of_interest,
  group_cells_by = "Group_detailed1",
  ordering_type = "maximal_on_diag",
  max.size = 2.7) +
  scale_x_discrete(limits = rev(group_order)) +
  scale_y_discrete(limits = genes_of_interest,
    position = "right") +
  scale_color_gradientn(
    colors = viridisLite::plasma(256)[25:230]) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "right",
    legend.box = "vertical",
    plot.margin = margin(5.5, 40, 5.5, 5.5)) +
  coord_flip()

p

p <- plot_genes_by_group(
  cds = Xenium,
  markers = genes_of_interest,
  group_cells_by = "Group_detailed1",
  ordering_type = "maximal_on_diag",
  max.size = 2.7) +
  scale_x_discrete(limits = rev(group_order)) +
  scale_y_discrete(
    limits = genes_of_interest,
    position = "right") +
  scale_color_gradientn(
    colors = viridisLite::plasma(256)[25:230]) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "right",
    legend.box = "vertical",
    plot.margin = margin(5.5, 40, 5.5, 5.5)) +
  coord_flip()

p

#Bar Plot Supplementary Figure2
group_order <- c("MM","Fibrosis_1","Fibrosis_2","MS")
exclude_subject <- "0006604__Region_1__20240424__171147"

cd <- colData(Xenium) %>% as.data.frame()
cd1 <- cd %>%mutate(sample_id = paste(Subject, sample, sep = "__S"),
    Status = case_when(
      Fibrosis == "Yes" ~ "Fibrosis",
      Fibrosis == "No"  ~ "No fibrosis",TRUE ~ NA_character_))

cd1 %>% select(sample_id, Subject, sample, Fibrosis, Status) %>% distinct() %>% head()
cd2 <- cd1 %>% filter(Subject != exclude_subject)
totals <- cd2 %>% group_by(sample_id) %>%
  summarise(
    total_cells = n(),
    Status = first(na.omit(Status)),
    .groups = "drop")
totals %>% arrange(desc(total_cells)) %>% head()

counts <- cd2 %>%filter(!is.na(Group_detailed1)) %>%
  mutate(Group_detailed1 = factor(Group_detailed1, levels = group_order)) %>%
  count(sample_id, Group_detailed1, name = "n_layer") %>%
  group_by(sample_id) %>%
  complete(Group_detailed1 = factor(group_order, levels = group_order),
           fill = list(n_layer = 0)) %>%ungroup()

counts %>% arrange(sample_id, Group_detailed1) %>% head(12)

counts_props <- counts %>% left_join(totals, by = "sample_id") %>% mutate(prop = n_layer / total_cells)

counts_props %>% select(sample_id, Group_detailed1, n_layer, total_cells, prop) %>% head(12)

avg_props <- counts_props %>%
  filter(!is.na(Status)) %>%
  group_by(Status, Group_detailed1) %>%
  summarise(mean_prop = mean(prop, na.rm = TRUE),
    sd_prop   = sd(prop,   na.rm = TRUE),
    n_samples = n_distinct(sample_id),
    se_prop   = sd_prop / sqrt(n_samples),
    .groups = "drop") %>%
  mutate(Group_detailed1 = factor(Group_detailed1, levels = group_order)) %>%
  arrange(Group_detailed1, Status)

avg_props
avg_props_t <- counts_props %>%
  filter(!is.na(Status)) %>%
  group_by(Group_detailed1) %>%
  summarise(mean_F = mean(prop[Status == "Fibrosis"], na.rm = TRUE),
    mean_N = mean(prop[Status == "No fibrosis"], na.rm = TRUE),
    sd_F   = sd(prop[Status == "Fibrosis"], na.rm = TRUE),
    sd_N   = sd(prop[Status == "No fibrosis"], na.rm = TRUE),
    n_F    = sum(!is.na(prop[Status == "Fibrosis"])),
    n_N    = sum(!is.na(prop[Status == "No fibrosis"])),
    p_val  = ifelse(length(na.omit(prop[Status == "Fibrosis"])) > 1 &
        length(na.omit(prop[Status == "No fibrosis"])) > 1,
      t.test(prop[Status == "Fibrosis"], prop[Status == "No fibrosis"])$p.value,
      NA_real_),.groups = "drop") %>%
  mutate(Group_detailed1 = factor(Group_detailed1, levels = group_order)) %>% arrange(Group_detailed1)

avg_props_t
avg_props_long <- avg_props_t %>%
  select(Group_detailed1, starts_with("mean_"), starts_with("sd_"), p_val) %>%
  pivot_longer(cols = c(mean_F, mean_N, sd_F, sd_N),
    names_to = c(".value", "Status"),
    names_pattern = "(mean|sd)_([FN])") %>%
  mutate(Status = recode(Status, F = "Fibrosis", N = "No fibrosis"),
    mean_pct = mean * 100,
    sd_pct = sd * 100)

p_bar <- ggplot(avg_props_long, aes(x = Group_detailed1, y = mean_pct, fill = Status)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.6, alpha = 0.9) +
  geom_errorbar(aes(ymin = (mean_pct - sd_pct), ymax = (mean_pct + sd_pct)),
    position = position_dodge(width = 0.72),
    width = 0.22, linewidth = 0.45) +
  geom_text(aes(label = sprintf("%.1f", mean_pct)),
    position = position_dodge(width = 0.72),
    vjust = -0.4, size = 3.3, fontface = "bold") +
  geom_text(data = avg_props_t,
    aes(x = Group_detailed1,
      y = max(avg_props_long$mean_pct + avg_props_long$sd_pct, na.rm = TRUE) * 1.05,
      label = paste0("p=", formatC(p_val, format = "e", digits = 2))),
    inherit.aes = FALSE,size = 3,vjust = -0.5,color = "black",fontface = "italic") +
  scale_x_discrete(limits = group_order, drop = FALSE) +
  labs(x = "Layer",y = "Mean % of ALL cells in sample (±SD)",fill = "") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
    panel.grid.minor = element_blank()) +
  ylim(0, max(avg_props_long$mean_pct + avg_props_long$sd_pct, na.rm = TRUE) * 1.3)

p_bar


