setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(dplyr)
library(Seurat)
library(ggplot2)
library(wesanderson)
library(stringr)

set.seed(22)

e <- new.env()
source("local_paths.R", local = e)

# GABA ----

ct <- "neuro_ft_filt3_gaba"

## dirs
plots_dir <- file.path(e$step7_plots_dir, ct)
dir_de <- file.path(plots_dir, "DE")
dir.create(dir_de)

dir_ct <- e$step7_dir_ct

## data
data <- readRDS(file.path(e$step7_dir_data,
                          sprintf("%s.rds", ct)))
red <- "umap.cca"

## Clustering ----

res_select <- "cca_clusters_2.5"
Idents(data) <- res_select
DimPlot(data, reduction = red, label = T) + NoLegend()

## DE ----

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

## Assign -----
id <- FetchData(data, c("cca_clusters_2.5")) %>%
  tibble::rownames_to_column("cell")
colnames(id)[2] <- c("res")
new_id <- id %>% mutate(
  new_id = case_when(
    res == 24 ~ "1_GABA_Htr3a.Crb1",
    res == 14 ~ "2_GABA_Vip.Crh",
    res == 25 ~ "3_GABA_Sncg.Krt73",
    res == 23 ~ "4_GABA_Ndnf.Npy",
    res %in% c(13,27) ~ "5_GABA_Pthlh.Crabp1",
    res == 19 ~ "6_GABA_Sst.Eya1",
    res == 18 ~ "7_GABA_Sst.Npy",
    res %in% c(11,0,7,26) ~ "8_GABA_Prlr.Gpr101",
    res == 9 ~ "9_GABA_Prkcd.Ezr",
    res == 1 ~ "10_GABA_Adora2a.Gpr6",
    res %in% c(3,15,21) ~ "11_GABA_Adora2a.Calcrl",
    res %in% c(22,6,10) ~ "12_GABA_Drd1",
    res == 17 ~ "13_GABA_Drd1.Gpr149",
    res == 20 ~ "14_GABA_Fosl2",
    res %in% c(16,2,5,4,12) ~ "15_GABA_Tshz1.Drd1",
    res == 8 ~ "16_GABA_Tshz1.Adra2a",
    TRUE ~ "Unknown" # additional check for missed cells
  )
)
new_ident <- setNames(new_id$new_id, new_id$cell)
new_ident <- factor(new_ident,
                    levels = stringr::str_sort(unique(new_ident),
                                               numeric = T))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno")
DimPlot(data,
        reduction = red,
        group.by = "anno")
saveRDS(new_ident, file = file.path(plots_dir, "anno.rds"))

new_id <- new_id %>%
  mutate(n = gsub("(\\d+)_GABA.*", "\\1", new_id),
         broad = case_when(
           n %in% c(1,2,3,4) ~ "CGE-derived",
           n %in% c(5,6,7) ~ "MGE-derived",
           n %in% c(8) ~ "CEAm",
           n %in% c(14) ~ "CEAc.l_act",
           n %in% c(9:13) ~ "CEAc.l",
           n %in% c(15,16) ~ "IA"
         ))
new_ident <- setNames(new_id$broad, new_id$cell)
new_ident <- factor(new_ident, levels = c("CGE-derived", "MGE-derived",
                                          "CEAm", "CEAc.l", "CEAc.l_act", "IA", "MEA"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno_broad")
DimPlot(data,
        reduction = red,
        group.by = "anno_broad", label = T)
saveRDS(new_ident, file = file.path(plots_dir, "anno_broad.rds"))


# Glut ----

ct <- "neuro_ft_filt3_glut"

## dirs
plots_dir <- file.path(e$step7_plots_dir, ct)
dir_de <- file.path(plots_dir, "DE")
dir.create(dir_de)

dir_ct <- e$step7_dir_ct

## data
data <- readRDS(file.path(e$step7_dir_data,
                          sprintf("%s.rds", ct)))
red <- "umap.harmony"

## Features ----

FeaturePlot(data,
            c("Slc17a6", "Slc17a7", "Grp", 
              "Cpne8", "Dcn", "Calb2",
              "Rspo2", "Sema3e", "Nr4a2",
              "S100b", "Adamts2"),
            ncol = 4, slot = "data",
            cols = c("grey85", "firebrick2"),
            pt.size = 1.2, order = T,
            raster=FALSE,
            reduction = red)

## Clustering ----

res_select <- "harmony_clusters_0.5"
Idents(data) <- res_select
DimPlot(data, reduction = red, label = T) + NoLegend()

## Assign -----
res_select <- "harmony_clusters_0.5"
id <- FetchData(data, res_select) %>%
  tibble::rownames_to_column("cell")
colnames(id)[2] <- c("res")
new_id <- id %>% mutate(
  new_id = case_when(
    res %in% c(0,1) ~ "1_VGLUT1_Grp",
    res %in% c(2,3,4) ~ "2_VGLUT1_Rspo2",
    TRUE ~ "Missed" # additional check for missed cells
  )
) 
new_ident <- setNames(new_id$new_id, new_id$cell)
data <- AddMetaData(data, metadata = new_ident, col.name = "anno")
DimPlot(data,
        reduction = red, label = T,
        group.by = "anno") + NoLegend()
saveRDS(new_ident, file = file.path(plots_dir, "anno.rds"))

# broad
res_select <- "harmony_clusters_0.5"
id <- FetchData(data, res_select) %>%
  tibble::rownames_to_column("cell")
colnames(id)[2] <- c("res")
new_id <- id %>% mutate(
  new_id = case_when(
    res %in% c(0,1) ~ "LA",
    res %in% c(2,3,4) ~ "BA",
    TRUE ~ "Missed" # additional check for missed cells
  )
) 
new_ident <- setNames(factor(new_id$new_id, levels = c("LA", "BA")), 
                      new_id$cell)
data <- AddMetaData(data, metadata = new_ident, col.name = "anno_broad")
DimPlot(data,
        reduction = red,
        group.by = "anno_broad")
saveRDS(new_ident, file = file.path(plots_dir, "anno_broad.rds"))


# All ----

ct <- "neuro_ft_filt3"

## dirs
plots_dir <- file.path(e$step7_plots_dir, ct)
dir_de <- file.path(plots_dir, "DE")
dir.create(dir_de)
dir.create(file.path(plots_dir, "figure"))

dir_ct <- e$step7_dir_ct

## data
data <- readRDS(file.path(e$step7_dir_data,
                          sprintf("%s.rds", ct)))

### add umap
# method <- "cca"; i <- 15
# data <- RunUMAP(data, 
#                 reduction = sprintf("integrated.%s", method), 
#                 dims = 1:15, 
#                 n.neighbors = i, min.dist = 0.4,
#                 reduction.name = sprintf("umap.%s_%s_pc.15_md.0.4", method,i))
umap <- read.csv(file.path(e$step7_plots_dir, ct, "umaps_redo",
                           "umap.cca_15_pc.15_md.0.4.csv"),
                 row.names = 1) %>% as.matrix()
colnames(umap) <- c("UMAP_1", "UMAP_2")
data@reductions$umap <- CreateDimReducObject(embeddings = umap, global = T,
                                             assay = "SCT", key = "umap_")
red <- "umap"

## add metadata
# add anno from gaba / glut
# broad
new_ident1 <- readRDS(file.path(file.path(e$step7_dir,
                                          "neuro_ft_filt3_gaba"), 
                                "anno_broad.rds"))
new_ident2 <- readRDS(file.path(file.path(e$step7_dir,
                                          "neuro_ft_filt3_glut"), 
                                "anno_broad.rds"))
new_ident3 <- setNames(rep("Unassigned", length(setdiff(Cells(data), 
                                                        c(names(new_ident1), 
                                                          names(new_ident2))))),
                       setdiff(Cells(data), c(names(new_ident1), 
                                              names(new_ident2))))
new_ident <- factor(c(as.character(new_ident1), 
                      as.character(new_ident2),
                      new_ident3),
                    levels = c(levels(new_ident1)[-7],
                               "LA", "BA", "Unassigned"))
new_ident <- setNames(new_ident, 
                      c(names(new_ident1), names(new_ident2), names(new_ident3)))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno_broad")
saveRDS(new_ident,
        file.path(dir_ct, "anno_broad.rds"))

# anno
new_ident1 <- readRDS(file.path(file.path(e$step7_dir,
                                          "neuro_ft_filt3_gaba"), 
                                "anno.rds"))
new_ident2 <- readRDS(file.path(file.path(e$step7_dir,
                                          "neuro_ft_filt3_glut"), 
                                "anno.rds"))
new_ident3 <- setNames(rep("Unassigned", length(setdiff(Cells(data), 
                                                        c(names(new_ident1), 
                                                          names(new_ident2))))),
                       setdiff(Cells(data), c(names(new_ident1), 
                                              names(new_ident2))))
new_ident <- factor(c(as.character(new_ident1), 
                      as.character(new_ident2),
                      new_ident3),
                    levels = c(levels(new_ident1),
                               "1_VGLUT1_Grp", "2_VGLUT1_Rspo2", 
                               "Unassigned"))
new_ident <- setNames(new_ident, 
                      c(names(new_ident1), names(new_ident2), names(new_ident3)))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno")
saveRDS(new_ident,
        file.path(dir_ct, "anno.rds"))
 

## Plots ----

x <- case_when(
  grepl("GABA",  data$anno) ~ gsub("^(\\d+)_GABA.*",  "\\1",  data$anno),
  grepl("VGLUT", data$anno) ~ paste0(gsub("^(\\d+)_VGLUT\\d+.*", "\\1", data$anno), " "),
  grepl("Unassigned", data$anno) ~ " ",
  TRUE ~ NA_character_
)
lv <- c(
  str_sort(unique(x[grepl("^\\d+$",  x)]), numeric = TRUE),
  str_sort(unique(x[grepl("^\\d+ $", x)]), numeric = TRUE),
  " "
)
data <- AddMetaData(data, factor(setNames(x, Cells(data)), 
                                 levels = lv), col.name = "anno_n2")

DimPlot(data,
        reduction = red,
        group.by = "anno_n2",
        cols = c(wes_palette("Rushmore1")[c(1)], # 1
                 wes_palette("Royal1")[c(3,4)], # 2-3
                 "mistyrose2",# 4
                 wes_palette("Royal2")[3], # 5
                 "pink3", # 6
                 wes_palette("GrandBudapest2")[1], # 7
                 wes_palette("Royal2")[2], # 8
                 # wes_palette("Rushmore1")[3],
                 wes_palette("AsteroidCity3", 4, type = "continuous")[1], # 9
                 wes_palette("AsteroidCity1", 13, type = "continuous")[c(1:4)], # 10-13
                 wes_palette("AsteroidCity1", 5, type = "continuous")[3], # 14
                 wes_palette("AsteroidCity1", 20, type = "continuous")[c(8, 12)], # 15-16
                 
                 # wes_palette("AsteroidCity3", 10, type = "continuous")[10], 
                 wes_palette("GrandBudapest1")[2], # 17
                 wes_palette("GrandBudapest2")[2], # 18
                 # wes_palette("GrandBudapest2"),
                 # wes_palette("Chevalier1")[2],
                 "grey70" # 19
        ),
        label = T, repel = F,
        pt.size = 3.5, label.size = 8) +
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
ggsave(filename = file.path(plots_dir, "figure", paste0("umap_anno_n2", ".png")),
       dpi = 600, bg = "transparent",
       width = 7, height = 5.5)


## DE ----

res_select <- "anno"
Idents(data) <- res_select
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


## Features ----

myFeaturePlot(data,
              c(
                "Gad1", "Slc32a1", "Slc17a7", "Slc17a6",
                "Htr3a", "Crb1", 
                "Vip", "Crh", 
                "Sncg", "Krt73",
                "Ndnf", "Npy", 
                "Crabp1", "Pthlh",
                "Sst", "Eya1",
                "Prlr", "Gpr101", 
                "Prkcd", "Ezr", 
                "Fosl2",
                "Adora2a", "Gpr6", "Calcrl",
                "Drd1", "Gpr149", 
                "Tshz1", "Adra2a",
                "Rspo2", "Grp"),
              ncol = 6, slot = "data",
              cols = c("grey85", "firebrick2"),
              pt.size = 0.4, order = T, title.size = 15,
              raster=FALSE,
              reduction = red, 
              keep.axis.titles = F, 
              keep.axis.numbers = F,
              keep.axis.ticks = F, 
              keep.axis.lines = F,
              legend.key.size = unit(0.3, "cm"),
              legend.text.size = 8) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  )
ggsave(filename = file.path(dir_ft, "anno_selected.png"),
       dpi = 800, width = 15, height = 10)

DotPlot(data, group.by = "anno",
        features = c("Gad1", "Slc32a1", "Slc17a7", "Slc17a6",
                     "Htr3a", "Crb1", "Vip", "Crh", "Sncg", "Krt73",
                     "Ndnf", "Npy", "Crabp1", "Pthlh","Sst", "Eya1",
                     "Prlr", "Gpr101", "Prkcd", "Ezr", "Fosl2",
                     "Adora2a", "Gpr6", "Calcrl",
                     "Drd1", "Gpr149", "Tshz1", "Adra2a",
                     "Rspo2", "Grp") %>% rev(),
        cols = c("grey85", "firebrick2")) +
  RotatedAxis() + coord_flip() +
  theme(axis.title = element_blank(),
        plot.margin = margin(2,2,2,18))
ggsave(filename = file.path(dir_ft, "anno_selected_dot_flip.jpeg"),
       dpi = 400, width = 8, height = 7.2)