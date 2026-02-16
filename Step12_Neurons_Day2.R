setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(dplyr)
library(Seurat)
library(ggplot2)

set.seed(22)

colors <- c(RColorBrewer::brewer.pal(n = 8, "Set2")[-7],
            RColorBrewer::brewer.pal(n = 8, "Accent")[-4],
            RColorBrewer::brewer.pal(n = 8, "Set1")[-6], rainbow(31), rainbow(50))[-c(16,19)]

e <- new.env()
source("local_paths.R", local = e)

dir <- e$step12_dir
dir.create(dir)
setwd(dir)


# Preprocessing ----

# data E2A
sample_name <- "E2A"
sample_name <- paste0("C57Bl_", sample_name)
print(sprintf("Sample: %s", sample_name))

data_path <- sprintf("%s/%s", e$step12_dbl, sample_name)
data <- data.table::fread(file.path(data_path, "DF_scDbl_corrected_filt_counts.tsv")) %>%
  tibble::column_to_rownames("V1")

data <- CreateSeuratObject(
  counts = data,
  project = sample_name,
  min.cells = 0,
  min.features = 0
)
print(data)

# mito
data <- PercentageFeatureSet(data, pattern = "^mt-",
                             col.name = "percent.mt")

# chor.pl
data <- PercentageFeatureSet(data, features = c("Ttr", "Folr1", "Clic6", "Kl", "Ecrg4"),
                             col.name = "chor.pl")

# blood
blood <- grep("Hb[abgeqz]", rownames(data), value = T)
blood <- setdiff(blood, "Hbegf")
data <- PercentageFeatureSet(data,
                             features = blood,
                             col.name = "percent.hb")

# add meta
data[["strain"]] <- ifelse(grepl("BTBR", sample_name), "BTBR", "C57Bl")
print(unique(data$strain))
data[["run"]] <- ifelse(grepl("CA|E1A|E2A", sample_name), "run1", "run2")
print(unique(data$run))
data[["condition"]] <- ifelse(grepl("exp|E1A", sample_name), "exp", "ctrl")
print(unique(data$condition))
data$sample <- data$orig.ident
data$strain_condition <- paste0(data$strain, "_", data$condition)
print(unique(data$strain_condition))

data <- SCTransform(data,
                    method = "glmGamPoi",
                    vst.flavor = "v2",
                    vars.to.regress = c("percent.mt", "chor.pl"),
                    variable.features.n = 4000,
                    verbose = TRUE)
data <- RunPCA(data, npcs = 50)
ElbowPlot(data, ndims = 50)
data <- FindNeighbors(data, dims = 1:20, reduction = "pca")
data <- FindClusters(data, resolution = seq(0.1, 1, 0.1))
data <- RunUMAP(data, dims = 1:20,
                reduction = "pca")
DimPlot(data)

cell_markers <- c(
  # neurons:
  "Tmem130",
  # oligodendrocytes:
  "Plp1", "Bmp4", "Vcan",
  # astrocytes:
  "Agt",
  # ependymocytes:
  "Dnah3",
  # tanycytes:
  "Crym",
  # venc
  "Pecam1",
  # smooth muscle
  "Acta2",
  # peri
  "Pdgfrb",
  # microglia:
  "Tmem119",
  # MF
  "Mrc1",
  # leptomeningeal
  "Slc6a13",
  # choroid plexus, epithelial
  "Ttr", "Folr1"
)

FeaturePlot(data,
            cell_markers,
            ncol = 5, slot = "data",
            cols = c("grey85", "firebrick2"),
            pt.size = 0.3, order = T,
            raster=FALSE,
            reduction = "umap")
ggsave(filename = file.path(dir, "markers.jpeg"),
       dpi = 400, width = 25, height = 15)
saveRDS(data, file = file.path(dir, "E2A.rds"))


# Neurons ----
neuro <- subset(data, SCT_snn_res.0.1 %in% c(1,4,5))
neuro <- SCTransform(neuro,
                    method = "glmGamPoi",
                    vst.flavor = "v2",
                    vars.to.regress = c("percent.mt", "chor.pl"),
                    variable.features.n = 4000,
                    verbose = TRUE)
neuro <- RunPCA(neuro, npcs = 50)
ElbowPlot(neuro, ndims = 50)
neuro <- FindNeighbors(neuro, dims = 1:20, reduction = "pca")
neuro <- FindClusters(neuro, resolution = seq(0.1, 1, 0.1))
neuro <- RunUMAP(neuro, dims = 1:20,
                reduction = "pca")
DimPlot(neuro)

FeaturePlot(neuro,
            c("Tmem130", "Gad1", "Gad2", "Slc17a6", "Slc17a7"),
            ncol = 3, slot = "data",
            cols = c("grey85", "firebrick2"),
            pt.size = 0.3, order = T,
            raster=FALSE,
            reduction = "umap")
ggsave(filename = file.path(dir, "neuro_markers_neuro.jpeg"),
       dpi = 400, width = 18, height = 8)

saveRDS(neuro, file = file.path(dir, "E2A_neuro.rds"))


# Reference-based annotation ----

# reference
data_ref <- readRDS(file.path(e$step12_ref_dir, "neuro_filt3_v4.rds"))

# data Day 2
data <- readRDS(file.path(dir, "E2A_neuro.rds"))

## Mapping ----
anchors <- FindTransferAnchors(reference = data_ref,
                               query = data,
                               dims = 1:30,
                               normalization.method = "SCT",
                               reference.reduction = "pca",
                               reference.assay = "integrated",
                               query.assay = "SCT")
predictions <- TransferData(anchorset = anchors,
                            refdata = data_ref$anno_broad,
                            dims = 1:30)
predictions <- predictions %>%
  mutate(predicted.id_mod_0.3 = ifelse(prediction.score.max >= 0.3, predicted.id, "Unassigned_score"))

data <- AddMetaData(data, metadata = predictions)

saveRDS(data, file = file.path(dir, "E2A_neuro_map.rds"))

### UMAP ----
DimPlot(data, group.by = "predicted.id",
        cols = colors, label = T, repel = T) &
  theme(
    axis.line = element_line(linewidth = 0.2),
    axis.text.x = element_text(size = 10, color = "black", angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 10, color = "black", angle = 0, hjust = 0.5),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    panel.grid = element_blank()
  )
ggsave(filename = file.path(dir, "neuro_map_all_umap.png"),
       dpi = 400, width = 6, height = 4)


# Activated neurons ----

genes <- c("Arc", "Bdnf", "Btg2", "Fos", "Fosl2", "Homer1", "Npas4", "Nr4a1")

neuro <- readRDS(file.path(dir, "E2A_neuro_map.rds"))
neuro <- NormalizeData(neuro, assay = "RNA")
neuro <- ScaleData(neuro, assay = "RNA")

data <- readRDS(file.path(e$step12_ref_dir, "neuro_ft_filt3.rds"))
## add metadata
new_ident <- readRDS(file.path(e$step12_dir_ct,"neuro_ft_filt3", "anno_broad.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno_broad")
new_ident <- readRDS(file.path(e$step12_dir_ct, "neuro_ft_filt3", "anno.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno")
new_ident <- readRDS(file.path(e$step12_dir_ct,
                               "neuro_ft_filt3", "IEG.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "IEG")



DefaultAssay(data) <- "RNA"
DefaultAssay(neuro) <- "RNA"

mat_data  <- GetAssayData(data,  assay = "RNA", layer = "data")
mat_neuro <- GetAssayData(neuro, assay = "RNA", layer = "data")

# thresholds from data (all neurons)
genes_thresh <- setNames(
  vapply(genes, function(g) {
    as.numeric(quantile(mat_data[g, ], 0.9, na.rm = TRUE))
  }, numeric(1)),
  genes
)

# active cells in neuro (48h)
active_cells <- Reduce(union, lapply(genes, function(g) {
  e <- mat_neuro[g, ]
  names(e)[e > genes_thresh[g]]
}))

neuro$CellID <- Cells(neuro)
neuro$IEG <- ifelse(neuro$CellID %in% active_cells, "Activated", "not_Activated")




## Barplots ----

df <- FetchData(neuro, c("IEG", "predicted.id")) 
colnames(df)[2] <- "anno"
df <- df %>% 
  group_by(anno, IEG) %>% 
  summarise(n = n()) %>% 
  ungroup() %>% 
  group_by(anno) %>% 
  summarise(n_all = sum(n), IEG, n) %>% 
  distinct() %>% 
  mutate(pct = n / n_all) %>% 
  filter(IEG == "Activated") %>% 
  mutate(strain = "C57Bl",
         condition = "exp_day2") %>% 
  select(anno, strain, condition, pct)
df$anno <- factor(df$anno,
                  levels = c("CGE-derived", "MGE-derived",
                             "CEAm", "CEAc.l", "CEAc.l_act",
                             "IA", "LA", "BA", "Unassigned") %>% rev())
strainA <- "C57Bl"
strainB <- "BTBR"
anno_col <- "anno_broad"
sample_col <- "sample"
meta <- data@meta.data %>% tibble::rownames_to_column("cell_id")
meta[[anno_col]] <- as.character(meta[[anno_col]])
meta$strain <- factor(meta$strain, levels = c(strainA, strainB))
summary_table <- meta %>%
  group_by(!!sym(anno_col), strain, condition) %>% 
  summarise(
    n_total = n(),
    n_active = sum(IEG == "Activated"),
    pct = ifelse(n_total > 0, n_active / n_total, NA_real_),
    .groups = "drop"
  ) %>% 
  mutate(
    condition = ifelse(condition == "exp",
                       "exp_day1", condition),
    anno = anno_broad
  ) %>% 
  select(anno, strain, condition, pct)

df_plot <- rbind(df, summary_table)
df_plot$anno <- factor(df_plot$anno,
                       levels = c("CGE-derived", "MGE-derived",
                                  "CEAm", "CEAc.l", "CEAc.l_act",
                                  "IA", "LA", "BA", "Unassigned"))

ggplot(df_plot %>% 
         filter(strain == "C57Bl") %>% 
         mutate(condition = factor(
           condition, levels = c("exp_day2", "exp_day1", "ctrl") %>% rev(),
           labels = c("48h", "24h", "Control") %>% rev()
         ),
         anno = factor(anno, levels = levels(df_plot$anno) %>% rev())),
       aes(y=anno, x=pct, fill=condition, group=condition)) +
  geom_col(position=position_dodge(preserve = "single"), 
           width = 0.7, color = "white") +
  facet_grid(. ~ condition, scales = "fixed") +
  scale_fill_manual(values = c("#B2DFEE", "#EEDC82", "#A2CD5A")) +
  labs(y="Fraction of activated cells") +
  theme_bw() &
  theme(
    axis.line.x = element_line(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12, face = "bold", color = "black"),
    axis.title = element_blank(),
    axis.ticks.y = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 15, color = "black", face = "bold")
  ) 
ggsave(filename = file.path(dir, paste0("neuro_", anno_col, "_pct_hor_byDay", ".png")),
       dpi = 800, 
       width = 7, height = 3.5)
