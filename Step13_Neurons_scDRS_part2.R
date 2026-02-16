setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(dplyr)
library(Seurat)
library(ggplot2)

set.seed(22)

e <- new.env()
source("local_paths.R", local = e)

# Prep ----

ct <- "neuro_ft_filt3"

## dirs
dir <- e$step13_dir

## data
data <- readRDS(file.path(e$step7_dir_data,
                          sprintf("%s.rds", ct)))

### add umap
umap <- read.csv(file.path(e$step7_plots_dir, ct, "umaps_redo",
                           "umap.cca_15_pc.15_md.0.4.csv"),
                 row.names = 1) %>% as.matrix()
colnames(umap) <- c("UMAP_1", "UMAP_2")
data@reductions$umap <- CreateDimReducObject(embeddings = umap, global = T,
                                             assay = "SCT", key = "umap_")
red <- "umap"

# genes correlation 
df <- read.csv(file.path(dir, "gene_cor.csv"),
               row.names = 1)
gene_list <- split(df$genes, df$Disease)


# add module score to data
DefaultAssay(data) <- "SCT"
data <- AddModuleScore(data, 
                       features = gene_list, 
                       assay = "SCT")
for (i in seq_along(names(gene_list))) {
  data <- AddModuleScore(data, 
                         features = gene_list[i], 
                         name = names(gene_list[i]),
                         assay = "SCT")
  data@meta.data[,names(gene_list[i])] <- data@meta.data[,paste0(names(gene_list[i]),1)]
}
FeaturePlot(data,
            names(gene_list)[c(6,1,5)],
            ncol = 2, slot = "data",
            # cols = c("grey85", "firebrick2"),
            pt.size = 0.8, order = T,
            raster=FALSE,
            reduction = "umap") &
  scale_colour_gradientn(colours = rev(viridis::viridis(n = 10, direction = -1, option = "inferno"))) &
  theme(axis.title = element_blank(),
        axis.text = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        legend.key.height = unit(1, "cm"),
        legend.key.width = unit(0.3, "cm")
  )
ggsave(filename = file.path(dir, "top_cor_genes.png"),
       dpi = 400, bg = "transparent",
       width = 4, height = 8)