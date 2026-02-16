# Analysis of neurons filtered from low quality cells

setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(dplyr)
library(Seurat)
library(ggplot2)

set.seed(22)

print(Sys.time())

# Prep ----

ct <- "neuro_ft_filt2"

## dirs
e <- new.env()
source("local_paths.R", local = e)

plots_dir <- file.path(e$step6_plots_dir, ct)
dir_de <- file.path(plots_dir, "DE")
dir.create(dir_de)
dir_out <- file.path(plots_dir, "out")
dir.create(dir_out)

## data
data <- readRDS(file.path(e$step6_dir_data,
                          sprintf("%s.rds", ct)))

### add umap
# method <- "cca"; i <- 20
# data <- RunUMAP(data, 
#                 reduction = sprintf("integrated.%s", method), 
#                 dims = 1:15, 
#                 n.neighbors = i, min.dist = 0.4,
#                 reduction.name = sprintf("umap.%s_%s_pc.15_md.0.4", method,i))
umap <- read.csv(file.path(e$step6_plots_dir, ct, "umaps_redo", 
                           "umap.cca_20_pc.15_md.0.4.csv"),
                 row.names = 1) %>% as.matrix()
colnames(umap) <- c("UMAP_1", "UMAP_2")
data@reductions$umap <- CreateDimReducObject(embeddings = umap, global = T,
                                             assay = "SCT", key = "umap_")
red <- "umap"


# Clustering ----

data <- FindClusters(data, resolution = 8,
                     graph.name = "SCT_snn_cca",
                     cluster.name = "cca_clusters_8")

DimPlot(data,
        reduction = red,
        cols = colors, alpha = 0.3,
        label = T, label.size = 5.5,
        group.by = "cca_clusters_8") + labs(title = NULL) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  )
ggsave(filename = file.path(dir_out, "umap_whole_cca_8_alpha0.3.png"),
       dpi = 400, width = 9, height = 5.5)


# Main features ----

myFeaturePlot(data,
              c("Gad1", "Gad2", "Slc32a1", 
                "Slc17a7", "Slc17a6"),
              ncol = 3, slot = "data",
              cols = c("grey85", "firebrick2"),
              pt.size = 0.8, order = T, title.size = 15,
              raster=FALSE,
              reduction = red, 
              keep.axis.titles = F, 
              keep.axis.numbers = F,
              keep.axis.ticks = F, 
              keep.axis.lines = F) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  )
ggsave(filename = file.path(dir_out, "main_features_whole.png"),
       dpi = 400, width = 10, height = 5)

data$cca_clusters_8_order <- factor(data$cca_clusters_8,
                                    levels = c(setdiff(c(0:49), 
                                                       c(19,13,31,43,34,40,26,33,38,25,42)),
                                               19,13,31,43,34,40,26,33,38,25,42))
DotPlot(data,
        c("Gad1", "Gad2", "Slc32a1", "Slc17a7", "Slc17a6"),
        cols = c("grey85", "firebrick2"), 
        group.by = "cca_clusters_8_order") +
  coord_flip() + RotatedAxis() &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    axis.title = element_blank(),
    plot.margin = margin(60,3,50,3)
  )
ggsave(filename = file.path(dir_out, "main_features_whole_dot.png"),
       dpi = 400, width = 18, height = 3)


# DE ----
res_select <- "cca_clusters_8"
Idents(data) <- res_select
DimPlot(data, reduction = red, label = T) + NoLegend()

dir.create(file.path(dir_de, res_select))

DefaultAssay(data) <- "SCT"

markers <- FindAllMarkers(data,
                          test.use = "MAST",
                          only.pos = T,
                          logfc.threshold = 0.25,
                          min.pct = 0.25,
                          verbose = T)
write.csv(markers,
          file = file.path(dir_de, res_select, "markers.csv"),
          quote = F, row.names = F)

markers <- read.csv(file.path(dir_de, res_select, "markers.csv")) %>% 
  filter(p_val_adj < 0.05)

for (cl in unique(markers$cluster)) {
  FeaturePlot(data,
              features = (markers %>%
                            filter(cluster == cl) %>%
                            arrange(-avg_log2FC))$gene[1:15],
              order = T,
              cols = c("grey85", "firebrick2"),
              pt.size = 0.2,
              ncol = 5,
              reduction = red,
              raster = F)
  ggsave(filename = file.path(dir_de, res_select, sprintf("%s.jpeg", cl)),
         dpi = 400, width = 18, height = 9)

  FeaturePlot(data,
              features = (markers %>%
                            filter(cluster == cl) %>%
                            mutate(pct.diff = pct.1 - pct.2) %>%
                            arrange(-pct.diff))$gene[1:15],
              order = T,
              cols = c("grey85", "firebrick2"),
              pt.size = 0.2,
              ncol = 5,
              reduction = red,
              raster = F)
  ggsave(filename = file.path(dir_de, res_select, sprintf("pct_%s.jpeg", cl)),
         dpi = 400, width = 18, height = 9)
}

DotPlot(data,
        features = (markers %>% group_by(cluster) %>%
                      slice_max(order_by = avg_log2FC, n = 5))$gene %>%
          unique(),
        cols = c("grey85", "firebrick2")) +
  RotatedAxis()
ggsave(filename = file.path(dir_de, res_select, "dot_markers_all.jpeg"),
       dpi = 400, width = 35, height = 12)

DotPlot(data,
        features = (markers %>% group_by(cluster) %>%
                      slice_max(order_by = avg_log2FC, n = 5))$gene %>%
          unique(),
        cols = c("grey85", "firebrick2"),
        cluster.idents = T) +
  RotatedAxis()
ggsave(filename = file.path(dir_de, res_select, "dot_markers_all_cluster.jpeg"),
       dpi = 400, width = 35, height = 12)

# Clusters ----
## Top DE ----
### Cluster 42 top markers ----

myFeaturePlot(data,
              (markers %>%
                 filter(cluster == 42) %>%
                 arrange(-avg_log2FC))$gene[1:6],
              ncol = 3, slot = "data",
              cols = c("grey85", "firebrick2"),
              pt.size = 0.5, order = T, title.size = 15,
              raster=FALSE,
              reduction = red, 
              keep.axis.titles = F, 
              keep.axis.numbers = F,
              keep.axis.ticks = F, 
              keep.axis.lines = F) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  )
ggsave(filename = file.path(dir_out, "42_topDE_whole.png"),
       dpi = 400, width = 8.5, height = 4.5)


### Cluster 25 top markers ----

myFeaturePlot(data,
              (markers %>%
                 filter(cluster == 25) %>%
                 arrange(-avg_log2FC))$gene[1:6],
              ncol = 3, slot = "data",
              cols = c("grey85", "firebrick2"),
              pt.size = 0.5, order = T, title.size = 15,
              raster=FALSE,
              reduction = red, 
              keep.axis.titles = F, 
              keep.axis.numbers = F,
              keep.axis.ticks = F, 
              keep.axis.lines = F) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  )
ggsave(filename = file.path(dir_out, "25_topDE_whole.png"),
       dpi = 400, width = 8.5, height = 4.5)


## Hochgerner map ----

predictions <- readRDS(file.path(e$step6_hochgerner_map, "predictions.rds"))
data <- AddMetaData(data, metadata = predictions)

data$predicted.id_mod_0.3 <- 
  factor(data$predicted.id_mod_0.3,
         levels = c(setdiff(unique(data$predicted.id_mod_0.3) %>% stringr::str_sort(numeric = T),
                            "Unassigned"),
                    "Unassigned"))

### Cluster 42 ----

df <- FetchData(data, c("predicted.id_mod_0.3", "cca_clusters_8")) %>% 
  filter(cca_clusters_8 == 42) %>% 
  group_by(predicted.id_mod_0.3) %>% 
  summarise(n = n()) %>% 
  arrange(-n)
df

### Cluster 25 ----

df <- FetchData(data, c("predicted.id_mod_0.3", "cca_clusters_8")) %>% 
  filter(cca_clusters_8 == 25) %>% 
  group_by(predicted.id_mod_0.3) %>% 
  summarise(n = n()) %>% 
  arrange(-n)
df


# All + glut ----

glut <- readRDS(file.path(e$step6_dir_data,
                          sprintf("%s.rds", "neuro_ft_filt2_glut_cca8")))

red.glut <- "umap.harmony"

## Umap ----

DimPlot(glut,
        reduction = red.glut,
        cols = colors[-c(6,9,12:14)], alpha = 0.8,
        label = T, label.size = 5.5,
        group.by = "harmony_clusters_1") + labs(title = NULL) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  )
ggsave(filename = file.path(dir_out, "umap_glut_harmony_1_alpha0.8.png"),
       dpi = 1000, width = 3.5, height = 2.5)

## Markers ----

p1 <- myFeaturePlot(data,
                    c("Rspo2", "Grp", "Ccn2", "Arhgap25", "Igfn1"),
                    ncol = 5, slot = "data",
                    cols = c("grey85", "firebrick2"),
                    pt.size = 0.4, order = T, title.size = 10,
                    raster=FALSE,
                    reduction = red, 
                    keep.axis.titles = F, 
                    keep.axis.numbers = F,
                    keep.axis.ticks = F, 
                    keep.axis.lines = F) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  )
p2 <- myFeaturePlot(glut,
                    c("Rspo2", "Grp", "Ccn2", "Arhgap25", "Igfn1"),
                    ncol = 5, slot = "data",
                    cols = c("grey85", "firebrick2"),
                    pt.size = 0.4, order = T, title.size = 0, 
                    raster=FALSE,
                    reduction = red.glut, 
                    keep.axis.titles = F, 
                    keep.axis.numbers = F,
                    keep.axis.ticks = F, 
                    keep.axis.lines = F) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  )
cowplot::plot_grid(p1, p2, ncol = 1)
ggsave(filename = file.path(dir_out, "glut_features.png"),
       dpi = 1000, width = 12, height = 3.5)

# GABA and glutamatergic neurons reintegrated based on cca_clusters_8 division Suppl.Fig.1C)
# Cluster 42 was excluded from the analysis (all neurons, cca_cluters_8)
# Clusters 5,7 were excluded from the analysis (glutamatergic neurons, harmony_clusters_1)