# scMINER analysis of Control_LH7 and RIF endometrium
# MICA, SJARACNe, Enrichr-KG and X2K were run separately where noted.

library(anndata)
library(Biobase)
library(cluster)
library(dplyr)
library(ggplot2)
library(scMINER)
library(Seurat)

if (!dir.exists("scRNAseq")) {
  createProjectSpace(project_dir = ".", project_name = "scRNAseq")
}

data_dir <- file.path("scRNAseq", "DATA")
plot_dir <- file.path("scRNAseq", "PLOT")
sjaracne_dir <- file.path("scRNAseq", "SJARACNe")
gene_list_dir <- file.path(data_dir, "Gene_lists_for_external_tools")

dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(gene_list_dir, recursive = TRUE, showWarnings = FALSE)

# Prepare the data

adata <- read_h5ad("GSE250130_LH7_RIF_6000cells.h5ad")

adata_seurat <- CreateSeuratObject(
  counts = t(as.matrix(adata$X)),
  meta.data = adata$obs
)

meta.data <- adata_seurat@meta.data

feature.data <- data.frame(rownames(adata_seurat@assays$RNA))
colnames(feature.data) <- "geneSymbol"
rownames(feature.data) <- feature.data$geneSymbol

expression <- as.data.frame(adata_seurat@assays$RNA$counts)
expression <- expression[, colnames(expression) %in% rownames(meta.data)]

eset <- createSparseEset(
  input_matrix = expression,
  cellData = meta.data,
  featureData = feature.data,
  projectID = "scRNAseq",
  addMetaData = TRUE
)

saveRDS(eset, "GSE250130_LH7_RIF_6000cells_eset.rds")

# MICA clustering

generateMICAinput(
  input_eset = eset,
  output_file = "GSE250130_LH7_RIF_6000cells_MICA_input.txt",
  overwrite = TRUE
)

# MICA is run outside R. Continue when the nck2-nck5 output files are available.
mica_files <- c(
  nck2 = "MICA_MDS_output_nc2/clustering_UMAP_euclidean_19_2.txt",
  nck3 = "MICA_MDS_output_nc3/clustering_UMAP_euclidean_19_3.txt",
  nck4 = "MICA_MDS_output_nc4/clustering_UMAP_euclidean_19_4.txt",
  nck5 = "MICA_MDS_output_nc5/clustering_UMAP_euclidean_19_5.txt"
)

eset_nck2 <- addMICAoutput(
  input_eset = eset,
  mica_output_file = mica_files["nck2"],
  visual_method = "umap"
)

eset_nck3 <- addMICAoutput(
  input_eset = eset,
  mica_output_file = mica_files["nck3"],
  visual_method = "umap"
)

eset_nck4 <- addMICAoutput(
  input_eset = eset,
  mica_output_file = mica_files["nck4"],
  visual_method = "umap"
)

eset_nck5 <- addMICAoutput(
  input_eset = eset,
  mica_output_file = mica_files["nck5"],
  visual_method = "umap"
)

saveRDS(eset_nck2, file.path(data_dir, "GSE250130_LH7_RIF_MICA_nck2_eset.rds"))
saveRDS(eset_nck3, file.path(data_dir, "GSE250130_LH7_RIF_MICA_nck3_eset.rds"))
saveRDS(eset_nck4, file.path(data_dir, "GSE250130_LH7_RIF_MICA_nck4_eset.rds"))
saveRDS(eset_nck5, file.path(data_dir, "GSE250130_LH7_RIF_MICA_nck5_eset.rds"))

p_nck2 <- MICAplot(
  input_eset = eset_nck2,
  color_by = "clusterID",
  X = "UMAP_1",
  Y = "UMAP_2",
  point.size = 0.3,
  fontsize.cluster_label = 6
)

p_nck3 <- MICAplot(
  input_eset = eset_nck3,
  color_by = "clusterID",
  X = "UMAP_1",
  Y = "UMAP_2",
  point.size = 0.3,
  fontsize.cluster_label = 6
)

p_nck4 <- MICAplot(
  input_eset = eset_nck4,
  color_by = "clusterID",
  X = "UMAP_1",
  Y = "UMAP_2",
  point.size = 0.3,
  fontsize.cluster_label = 6
)

p_nck5 <- MICAplot(
  input_eset = eset_nck5,
  color_by = "clusterID",
  X = "UMAP_1",
  Y = "UMAP_2",
  point.size = 0.3,
  fontsize.cluster_label = 6
)

# Compare the clustering solutions

eset_list <- list(
  nck2 = eset_nck2,
  nck3 = eset_nck3,
  nck4 = eset_nck4,
  nck5 = eset_nck5
)

calculate_silhouette <- function(eset_object, solution_name) {
  metadata <- pData(eset_object)

  silhouette_data <- data.frame(
    cellID = rownames(metadata),
    clusterID = as.factor(metadata$clusterID),
    UMAP_1 = as.numeric(metadata$UMAP_1),
    UMAP_2 = as.numeric(metadata$UMAP_2),
    stringsAsFactors = FALSE
  )

  silhouette_data <- silhouette_data[
    complete.cases(silhouette_data[, c("clusterID", "UMAP_1", "UMAP_2")]),
    ,
    drop = FALSE
  ]

  umap_distance <- dist(
    silhouette_data[, c("UMAP_1", "UMAP_2")],
    method = "euclidean"
  )

  silhouette_result <- cluster::silhouette(
    as.integer(silhouette_data$clusterID),
    umap_distance
  )

  data.frame(
    cellID = silhouette_data$cellID,
    clusterID = silhouette_data$clusterID,
    silhouette_width = silhouette_result[, "sil_width"],
    solution = solution_name,
    stringsAsFactors = FALSE
  )
}

silhouette_results <- lapply(
  names(eset_list),
  function(x) calculate_silhouette(eset_list[[x]], x)
)
names(silhouette_results) <- names(eset_list)

silhouette_summary <- data.frame(
  solution = names(silhouette_results),
  n_clusters = sapply(eset_list, function(x) length(unique(pData(x)$clusterID))),
  n_cells = sapply(silhouette_results, nrow),
  mean_silhouette = sapply(
    silhouette_results,
    function(x) mean(x$silhouette_width)
  ),
  stringsAsFactors = FALSE
)

silhouette_summary$solution <- factor(
  silhouette_summary$solution,
  levels = c("nck2", "nck3", "nck4", "nck5")
)

write.csv(
  silhouette_summary,
  file.path(data_dir, "MICA_silhouette_summary_nck2_to_nck5.csv"),
  row.names = FALSE
)

p_silhouette <- ggplot(
  silhouette_summary,
  aes(x = solution, y = mean_silhouette)
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = round(mean_silhouette, 3)),
    vjust = -0.4,
    size = 4
  ) +
  labs(
    x = "MICA clustering solution",
    y = "Mean silhouette width"
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(plot_dir, "MICA_mean_silhouette_comparison.png"),
  p_silhouette,
  width = 8,
  height = 6,
  dpi = 300
)

# Characterise the nck5 clusters

cluster_DE_nck5 <- getDE(
  input_eset = eset_nck5,
  group_by = "clusterID",
  use_method = "limma"
)

top10_cluster_markers_nck5 <- getTopFeatures(
  input_table = cluster_DE_nck5,
  number = 10
)

write.csv(
  cluster_DE_nck5,
  file.path(data_dir, "GSE250130_LH7_RIF_nck5_cluster_DE.csv"),
  row.names = FALSE
)

write.csv(
  top10_cluster_markers_nck5,
  file.path(data_dir, "GSE250130_LH7_RIF_nck5_top10_cluster_markers.csv"),
  row.names = FALSE
)

signature_table <- data.frame(
  signature_name = c(
    rep("Epithelial", 3),
    rep("Stromal", 3),
    rep("Endothelial", 3),
    rep("T_cells", 3),
    rep("B_cells", 2),
    rep("NK_cells", 3),
    rep("Myeloid", 3)
  ),
  signature_feature = c(
    "EPCAM", "KRT18", "KRT19",
    "COL1A1", "COL3A1", "DCN",
    "PECAM1", "VWF", "EMCN",
    "CD3D", "CD3E", "TRAC",
    "CD79A", "MS4A1",
    "NKG7", "GNLY", "KLRD1",
    "LYZ", "FCER1G", "C1QC"
  ),
  weight = 1,
  stringsAsFactors = FALSE
)

signature_table <- signature_table[
  signature_table$signature_feature %in% rownames(exprs(eset_nck5)),
  ,
  drop = FALSE
]

p_signature_nck5 <- draw_bubbleplot(
  input_eset = eset_nck5,
  signature_table = signature_table,
  group_by = "clusterID",
  xlabel.angle = 45
)

p_marker_nck5 <- feature_bubbleplot(
  input_eset = eset_nck5,
  features = signature_table$signature_feature,
  group_by = "clusterID",
  xlabel.angle = 45
)

ggsave(
  file.path(plot_dir, "nck5_signature_score_bubbleplot.png"),
  p_signature_nck5,
  width = 10,
  height = 7,
  dpi = 300
)

ggsave(
  file.path(plot_dir, "nck5_marker_bubbleplot.png"),
  p_marker_nck5,
  width = 14,
  height = 7,
  dpi = 300
)

# Prepare the SJARACNe input

generateSJARACNeInput(
  input_eset = eset,
  group_name = "condition",
  sjaracne_dir = file.path(sjaracne_dir, "by_condition"),
  species_type = "hg",
  driver_type = "TF_SIG"
)

pData(eset)$SJARACNe_group <- "All_LH7_RIF"

generateSJARACNeInput(
  input_eset = eset,
  group_name = "SJARACNe_group",
  sjaracne_dir = file.path(sjaracne_dir, "all_cells"),
  species_type = "hg",
  driver_type = "TF_SIG"
)

# Check the composition of the 1,000 cells used for the combined network.
combined_exp_file <- list.files(
  file.path(sjaracne_dir, "all_cells"),
  pattern = "\\.exp\\.txt$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(combined_exp_file) != 1) {
  stop("Expected one combined SJARACNe expression file.")
}

sjaracne_expression <- read.table(
  combined_exp_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE
)

sjaracne_cells <- colnames(sjaracne_expression)[-(1:2)]
sjaracne_cells_fixed <- sub("\\.1$", "-1", sjaracne_cells)
sjaracne_condition_counts <- table(
  pData(eset)[sjaracne_cells_fixed, "condition"]
)

print(sjaracne_condition_counts)

# SJARACNe is run outside R. Continue when both consensus networks are available.
# Calculate network activity

network_root <- file.path(
  sjaracne_dir,
  "all_cells",
  "All_LH7_RIF"
)

tf_network <- file.path(
  network_root,
  "TF",
  "consensus_network_ncol_.txt"
)

sig_network <- file.path(
  network_root,
  "SIG",
  "consensus_network_ncol_.txt"
)

network_stats <- drawNetworkQC(
  sjaracne_dir = file.path(sjaracne_dir, "all_cells"),
  generate_html = FALSE
)

write.table(
  network_stats,
  file.path(data_dir, "network_stats.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

activity.eset <- getActivity_individual(
  input_eset = eset,
  network_file.tf = tf_network,
  network_file.sig = sig_network,
  driver_type = "TF_SIG"
)

saveRDS(
  activity.eset,
  file.path(data_dir, "GSE250130_LH7_RIF_activity_eset.rds")
)

# Differential activity and top drivers

da_res <- getDA(
  input_eset = activity.eset,
  group_by = "condition",
  g1 = c("RIF"),
  g0 = c("Control_LH7"),
  use_method = "t.test"
)

write.table(
  da_res,
  file.path(data_dir, "DifferentialActivity_RIF_vs_Control.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(
  da_res,
  file.path(data_dir, "DifferentialActivity_RIF_vs_Control.rds")
)

da_sig <- da_res[
  !is.na(da_res$FDR) & da_res$FDR < 0.05,
  ,
  drop = FALSE
]

positive_drivers <- da_sig[
  !is.na(da_sig$Zscore) & da_sig$Zscore > 0,
  ,
  drop = FALSE
]

negative_drivers <- da_sig[
  !is.na(da_sig$Zscore) & da_sig$Zscore < 0,
  ,
  drop = FALSE
]

positive_drivers <- positive_drivers[
  order(positive_drivers$Zscore, decreasing = TRUE),
  ,
  drop = FALSE
]

negative_drivers <- negative_drivers[
  order(negative_drivers$Zscore),
  ,
  drop = FALSE
]

top50_positive <- head(positive_drivers, 50)
top50_negative <- head(negative_drivers, 50)

top50_positive$Activity_direction <- "Higher_activity_in_RIF"
top50_negative$Activity_direction <- "Higher_activity_in_Control_LH7"

top50_both_directions <- rbind(top50_positive, top50_negative)

write.table(
  top50_positive,
  file.path(data_dir, "Top50_Drivers_RIF_vs_Control_LH7_by_Zscore.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  top50_negative,
  file.path(data_dir, "Top50_Drivers_Control_LH7_vs_RIF_by_Zscore.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  top50_both_directions,
  file.path(data_dir, "Top50_Drivers_Both_Directions_by_Zscore.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

top50_rif_genes <- unique(sub("_(TF|SIG)$", "", top50_positive$feature))
top50_control_genes <- unique(sub("_(TF|SIG)$", "", top50_negative$feature))
top50_combined_genes <- unique(c(top50_rif_genes, top50_control_genes))

writeLines(top50_rif_genes, file.path(gene_list_dir, "Top50_RIF_genes.txt"))
writeLines(top50_control_genes, file.path(gene_list_dir, "Top50_Control_genes.txt"))
writeLines(
  top50_combined_genes,
  file.path(gene_list_dir, "Top50_RIF_Control_combined_genes_X2K.txt")
)

# Identify hidden drivers

de_res <- getDE(
  input_eset = eset,
  group_by = "condition",
  g1 = c("RIF"),
  g0 = c("Control_LH7"),
  use_method = "limma"
)

da_for_merge <- da_res %>%
  mutate(gene = sub("_(TF|SIG)$", "", feature)) %>%
  select(
    gene,
    driver_feature = feature,
    DA_log2FC = log2FC,
    DA_Pval = Pval,
    DA_FDR = FDR,
    DA_Zscore = Zscore
  )

de_for_merge <- de_res %>%
  transmute(
    gene = feature,
    DE_log2FC = log2FC,
    DE_Pval = Pval,
    DE_FDR = FDR,
    DE_Zscore = Zscore
  )

da_de <- inner_join(da_for_merge, de_for_merge, by = "gene")

candidate_hidden <- da_de %>%
  filter(
    !is.na(DA_FDR),
    !is.na(DE_FDR),
    DA_FDR < 0.05,
    DE_FDR >= 0.05
  ) %>%
  mutate(
    Activity_direction = case_when(
      DA_Zscore > 0 ~ "Higher_activity_in_RIF",
      DA_Zscore < 0 ~ "Higher_activity_in_Control_LH7",
      TRUE ~ "No_direction"
    )
  ) %>%
  arrange(desc(abs(DA_Zscore)))

top30_hidden_rif <- candidate_hidden %>%
  filter(Activity_direction == "Higher_activity_in_RIF") %>%
  arrange(desc(DA_Zscore)) %>%
  distinct(gene, .keep_all = TRUE) %>%
  slice_head(n = 30)

top30_hidden_control <- candidate_hidden %>%
  filter(Activity_direction == "Higher_activity_in_Control_LH7") %>%
  arrange(DA_Zscore) %>%
  distinct(gene, .keep_all = TRUE) %>%
  slice_head(n = 30)

write.table(
  candidate_hidden,
  file.path(data_dir, "Candidate_Hidden_Drivers_RIF_vs_Control_LH7.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  top30_hidden_rif,
  file.path(data_dir, "Top30_Hidden_Drivers_RIF.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  top30_hidden_control,
  file.path(data_dir, "Top30_Hidden_Drivers_Control_LH7.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(
  top30_hidden_rif$gene,
  file.path(gene_list_dir, "Top30_Hidden_RIF_Genes_Enrichr.txt")
)

writeLines(
  top30_hidden_control$gene,
  file.path(gene_list_dir, "Top30_Hidden_Control_LH7_Genes_Enrichr.txt")
)

combined_hidden <- rbind(
  transform(top30_hidden_rif, Source_list = "RIF"),
  transform(top30_hidden_control, Source_list = "Control_LH7")
)

combined_hidden <- combined_hidden[
  order(abs(combined_hidden$DA_Zscore), decreasing = TRUE),
  ,
  drop = FALSE
]

combined_hidden_unique <- combined_hidden[
  !duplicated(combined_hidden$gene),
  ,
  drop = FALSE
]

write.table(
  combined_hidden_unique,
  file.path(gene_list_dir, "Top30_Hidden_Combined_Unique.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(
  combined_hidden_unique$gene,
  file.path(gene_list_dir, "Top30_Hidden_Combined_Genes_Enrichr.txt")
)

# The gene lists above were analysed with Enrichr-KG and X2K outside R.
# Plot the X2K regulator activity summaries.

condition_data <- read.csv(
  file.path(data_dir, "X2K_TFs_Kinases_activity_by_condition.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cluster_data <- read.csv(
  file.path(data_dir, "X2K_TFs_Kinases_activity_by_nck5_cluster.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

kinase_order <- c(
  "PLK1", "AKT1", "IKBKB", "STK11", "PRKCZ",
  "AURKA", "CHUK", "MAPK8", "CSNK2A1", "BUB1B"
)

tf_order <- c(
  "TBX21", "GFI1", "NFKB2", "SP110",
  "RUNX3", "FOXP3", "BATF", "RELB"
)

display_order <- c(kinase_order, tf_order)

condition_data$Gene <- factor(
  condition_data$Gene,
  levels = rev(display_order)
)

cluster_data$Gene <- factor(
  cluster_data$Gene,
  levels = rev(display_order)
)

condition_data$Regulator_type <- factor(
  condition_data$Regulator_type,
  levels = c("Kinase", "Transcription factor")
)

cluster_data$Regulator_type <- factor(
  cluster_data$Regulator_type,
  levels = c("Kinase", "Transcription factor")
)

condition_data$condition <- factor(
  condition_data$condition,
  levels = c("Control_LH7", "RIF")
)

cluster_data$clusterID <- factor(
  cluster_data$clusterID,
  levels = as.character(1:5)
)

heatmap_theme <- theme_classic(base_size = 13) +
  theme(
    axis.title.y = element_blank(),
    axis.text.x = element_text(face = "bold", colour = "black"),
    axis.text.y = element_text(face = "bold", colour = "black"),
    axis.ticks = element_blank(),
    panel.spacing.y = grid::unit(0.12, "cm"),
    strip.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.8
    ),
    strip.text.y.right = element_text(
      angle = 270,
      face = "bold",
      margin = margin(6, 6, 6, 6)
    ),
    plot.title = element_text(face = "bold", hjust = 0)
  )

condition_limit <- max(abs(condition_data$Mean_Z_activity), na.rm = TRUE)

p_condition <- ggplot(
  condition_data,
  aes(x = condition, y = Gene, fill = Mean_Z_activity)
) +
  geom_tile() +
  facet_grid(
    rows = vars(Regulator_type),
    scales = "free_y",
    space = "free_y"
  ) +
  scale_fill_gradient2(
    low = "#9E2F2B",
    mid = "white",
    high = "#403E9B",
    midpoint = 0,
    limits = c(-condition_limit, condition_limit),
    name = "Mean\nZ-activity"
  ) +
  labs(
    title = "X2K-predicted regulators: activity in RIF and Control",
    x = NULL
  ) +
  heatmap_theme

cluster_limit <- max(abs(cluster_data$Mean_Z_activity), na.rm = TRUE)

p_cluster <- ggplot(
  cluster_data,
  aes(x = clusterID, y = Gene, fill = Mean_Z_activity)
) +
  geom_tile() +
  facet_grid(
    rows = vars(Regulator_type),
    scales = "free_y",
    space = "free_y"
  ) +
  scale_fill_gradient2(
    low = "#A9443B",
    mid = "white",
    high = "#44419E",
    midpoint = 0,
    limits = c(-cluster_limit, cluster_limit),
    name = "Mean\nZ-activity"
  ) +
  labs(
    title = "X2K-predicted regulators across nck5 cell clusters",
    x = "nck5 cluster"
  ) +
  heatmap_theme

ggsave(
  file.path(plot_dir, "X2K_regulator_activity_by_condition_heatmap.png"),
  p_condition,
  width = 8.6,
  height = 9.8,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(plot_dir, "X2K_regulator_activity_by_nck5_cluster_heatmap.png"),
  p_cluster,
  width = 10.7,
  height = 9.5,
  dpi = 300,
  bg = "white"
)

# Plot the selected genes on the nck5 UMAP

selected_genes <- c(
  "RELA",
  "IKBKB",
  "TBX21",
  "CCND1",
  "RBL1"
)

selected_genes <- selected_genes[
  selected_genes %in% rownames(exprs(eset_nck5))
]

p_selected_genes <- feature_scatterplot(
  input_eset = eset_nck5,
  features = selected_genes,
  ncol = 3,
  location_x = "UMAP_1",
  location_y = "UMAP_2",
  point.size = 0.5,
  legend.key_height = 0.3,
  legend.key_width = 0.2,
  fontsize.legend_title = 8,
  fontsize.legend_text = 6,
  fontsize.axis_title = 8,
  legend.position = "none"
)

ggsave(
  file.path(
    plot_dir,
    "nck5_final_RIF_candidate_genes_UMAP.png"
  ),
  p_selected_genes,
  width = 14,
  height = 9,
  dpi = 300
)
