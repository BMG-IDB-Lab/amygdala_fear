setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(dplyr)
library(Seurat)
library(ggplot2)
library(pheatmap)
set.seed(22)

e <- new.env()
source("local_paths.R", local = e)

## dirs
dir_map <- e$step9_dir_map
dir.create(dir_map)

# Data ----

## query dataset
ct <- "neuro_ft_filt3"
data <- readRDS(file.path(e$step7_dir_data,
                          sprintf("%s.rds", ct)))
umap <- read.csv(file.path(e$plots_dir, ct, "umaps_redo",
                           "umap.cca_15_pc.15_md.0.4.csv"),
                 row.names = 1) %>% as.matrix()
colnames(umap) <- c("UMAP_1", "UMAP_2")
data@reductions$umap <- CreateDimReducObject(embeddings = umap, global = T,
                                             assay = "SCT", key = "umap_")
red <- "umap"

## reference dataset
obj <- readRDS(file.path(e$step9_ref_dir, "neuro.rds"))


# Mapping ----

anchors <- FindTransferAnchors(reference = obj, 
                               query = data, 
                               dims = 1:30,
                               normalization.method = "SCT",
                               reference.reduction = "pca", 
                               reference.assay = "integrated",
                               query.assay = "SCT")
predictions <- TransferData(anchorset = anchors, 
                            refdata = obj$celltype, 
                            dims = 1:30)
predictions <- predictions %>% 
  mutate(predicted.id_mod_0.3 = ifelse(prediction.score.max >= 0.3, predicted.id, "Unassigned"))
saveRDS(predictions, file = file.path(dir_map, "predictions.rds"))


# Plots ----

data <- AddMetaData(data, metadata = predictions)

data$predicted.id_mod_0.3 <- 
  factor(data$predicted.id_mod_0.3,
         levels = c(setdiff(unique(data$predicted.id_mod_0.3) %>% stringr::str_sort(numeric = T),
                            "Unassigned"),
                    "Unassigned"))

DimPlot(data,
        reduction = red,
        cols = c(colors[1:45], "grey60"),
        group.by = "predicted.id_mod_0.3",
        label = F) +
  labs(title = NULL)
ggsave(filename = file.path(dir_map, paste0("umap", ".png")),
       dpi = 600, bg = "transparent",
       width = 14, height = 5.5)


tab <- table(data$anno, data$predicted.id_mod_0.3)
tab_norm <- prop.table(tab, margin = 1)
pheatmap(tab_norm,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("white", "red"))(100),
         fontsize_row = 8,
         fontsize_col = 8, angle_col = 90,
         filename = file.path(dir_map, "anno.jpeg"),
         width = 10, height = 4.5,
         main = "Reference based annotation")