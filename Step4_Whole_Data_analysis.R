# Here we show processing of data after all filtering of low quality and
# outlying cells.

setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(Seurat)
library(ggplot2)
library(dplyr)
library(wesanderson)

set.seed(22)

# Dirs ----
e <- new.env()
source("local_paths.R", local = e)

dir <- e$step4_dir
plots_dir <- file.path(dir, "plots_after_int")
dir.create(plots_dir)

dir_f <- file.path(dir, "features")
dir.create(dir_f)

dir_de <- file.path(dir, "DE")
dir.create(dir_de)

dir_data <- file.path(dir, "data")
dir.create(dir_data)


# Object ----
obj <- readRDS(file.path(dir, "obj_norm_PREP.rds"))

## add umap 

# umap was run previously and results were saved 
# data <- RunUMAP(data,
#                 return.model = T,
#                 reduction = "integrated.cca",
#                 dims = 1:20,
#                 n.neighbors = 23, 
#                 reduction.name = "umap.cca_23")

umap <- read.csv(file.path(dir, "umaps_redo",
                           "umap.cca_23.csv"),
                 row.names = 1) %>% as.matrix()
colnames(umap) <- c("UMAP_1", "UMAP_2")
obj@reductions$umap <- CreateDimReducObject(embeddings = umap, global = T,
                                            assay = "SCT", key = "umap_")
red <- "umap"


# Annotation ----

## Markers ----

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

FeaturePlot(obj,
            cell_markers,
            ncol = 5, slot = "data",
            cols = c("grey85", "firebrick2"),
            pt.size = 0.01, order = T,
            raster=FALSE,
            reduction = red)
ggsave(filename = file.path(dir_f, "markers.jpeg"),
       dpi = 400, width = 25, height = 15)


## DE ----

res_select <- "cca_clusters_0.4"

Idents(obj) <- res_select
markers <- FindAllMarkers(obj,
                          assay = "SCT",
                          test.use = "MAST",
                          only.pos = T,
                          logfc.threshold = 0.5, min.pct = 0.5,
                          verbose = T)
markers.filt <- markers  %>%
  filter(p_val_adj < 0.05) %>% 
  group_by(cluster) %>% 
  arrange(-avg_log2FC)

write.csv(markers,
          file = file.path(dir_de, "markers_res.csv"),
          row.names = F,
          quote = F)
write.csv(markers.filt,
          file = file.path(dir_de, "markers_res_filt.csv"),
          row.names = F,
          quote = F)

FeaturePlot(obj, 
            features = (markers.filt %>% 
                          group_by(cluster) %>% 
                          slice_max(order_by = avg_log2FC, n = 5))$gene,
            order = T,
            cols = c("grey90", "firebrick2"),
            ncol = 10,
            reduction = red,
            raster = F)
ggsave(filename = file.path(dir_de, "markers_res_filt_top5FC.jpeg"),
       dpi = 200, width = 40, height = 20)


## Assign cell types -----

Idents(obj) <- res_select
id <- obj@meta.data[, c(res_select, "sample"), drop = F] %>%
  tibble::rownames_to_column("cell") %>%
  merge(FetchData(obj, c("umapcca_1", "umapcca_2")) %>%
          tibble::rownames_to_column("cell"),
        by = "cell")
colnames(id)
colnames(id)[2] <- "res"
id <- id %>% mutate(cell_type = case_when(
  res == 17 & umapcca_1 < -2 & umapcca_2 < 4.5 ~ "Progenitors",
  res == 17 ~ "Neurons",
  res %in% c(10,16) ~ "Neurons",
  res %in% c(2,6,7,12) ~ "mOD",
  res %in% c(18,19,9,11) ~ "OPC/COP",
  res %in% c(0,3,4) ~ "Astrocytes",
  res == 20 ~ "MF_1",
  res %in% c(5,8) ~ "MG",
  res == 22 ~ "MF_2",
  res %in% c(1,21) ~ "Endo_1",
  res == 15 ~ "Endo_2",
  res %in% c(13,14) ~ "Mural",
  res == 23 ~ "Lepto",
  TRUE ~ "Missed" # additional check that all cells are assigned
))
cell_types <- id$cell_type
names(cell_types) <- id$cell
cell_types <- factor(cell_types, levels = c("Neurons", "Astrocytes",
                                            "OPC/COP", "mOD",
                                            "MG", "MF_1", "MF_2",
                                            "Endo_1", "Endo_2", "Mural",
                                            "Lepto", "Progenitors"))

saveRDS(cell_types, file = file.path(dir_data, "cell_types.rds"))

write.csv(as.data.frame(obj@meta.data),
          file = file.path(dir_data, "meta.csv"),
          quote = F, row.names = T)

obj <- AddMetaData(obj, 
                   metadata = cell_types, 
                   col.name = "Cell_type")
DimPlot(obj, group.by = "Cell_type", 
        reduction =  red,
        label = F, label.size = 4,
        repel = T,
        cols = colors)


## DE for cell types ----

Idents(obj) <- "Cell_type"
markers <- FindAllMarkers(obj,
                          assay = "SCT",
                          test.use = "MAST",
                          only.pos = T,
                          logfc.threshold = 0.5, min.pct = 0.5,
                          verbose = T)
markers.filt <- markers  %>%
  filter(p_val_adj < 0.05) %>% 
  group_by(cluster) %>% 
  arrange(-avg_log2FC)

write.csv(markers,
          file = file.path(dir_de, "markers_ct.csv"),
          row.names = F,
          quote = F)
write.csv(markers.filt,
          file = file.path(dir_de, "markers_ct_filt.csv"),
          row.names = F,
          quote = F)

FeaturePlot(obj, 
            features = (markers.filt %>% 
                          group_by(cluster) %>% 
                          slice_max(order_by = avg_log2FC, n = 5))$gene,
            order = T,
            cols = c("grey90", "firebrick2"),
            ncol = 10,
            reduction = "umap.cca",
            raster = F)
ggsave(filename = file.path(dir_de, "markers_ct_filt_top5FC.jpeg"),
       dpi = 200, width = 40, height = 20)



# Figure plots ----

Idents(obj) <- "Cell_type"
dir.create(file.path(dir, "figure"))

DimPlot(obj,
        reduction = red,
        group.by = "Cell_type",
        cols = c(colors[1],
                 wes_palette("GrandBudapest2")[c(1,2,4)],
                 colors[2], wes_palette("GrandBudapest2")[3],
                 wes_palette("GrandBudapest1")[2],
                 wes_palette("AsteroidCity3")[1],
                 wes_palette("GrandBudapest1")[1],
                 wes_palette("AsteroidCity3")[3], 
                 "wheat", "grey70"),
        pt.size = 1.5) +
  labs(title = NULL) &
  theme(
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  )
ggsave(filename = file.path(dir, "figure", paste0("umap_ct_nolbl", ".png")),
       dpi = 600, bg = "transparent",
       width = 8, height = 5.5)

