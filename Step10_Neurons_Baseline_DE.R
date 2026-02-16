setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(dplyr)
library(Seurat)
library(ggplot2)

set.seed(22)

e <- new.env()
source("local_paths.R", local = e)

# Prep ----

ct <- "neuro_filt3_ctrl"

## dirs
plots_dir <- file.path(e$step7_plots_dir, ct)
dir_de <- file.path(plots_dir, "DE")
dir.create(dir_de)

dir_ct <- e$step7_dir_ct

## data
data <- readRDS(file.path(e$step7_dir_data,
                          sprintf("%s.rds", ct)))

## add metadata
new_ident <- readRDS(file.path(dir_ct, "anno_broad.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno_broad")
new_ident <- readRDS(file.path(dir_ct, "anno.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno")

data$GABA_Glut <- case_when( 
  grepl("GABA", data$anno) ~ "GABA",
  grepl("VGLUT", data$anno) ~ "Glut",
  TRUE ~ "Unassigned"
)

# DE ----

## GABA/Glut neurons (strain) ----

dir_de_i <- file.path(dir_de, "GABA_Glut_strain")
dir.create(dir_de_i)

data$strain_GABA_Glut <- paste0(data$strain,
                                "_",
                                data$GABA_Glut)
table(data$strain_GABA_Glut)

markers_all <- data.frame()
for (cl in c("GABA", "Glut")) {
  
  markers <- FindMarkers(data,
                         assay = "SCT",
                         test.use = "MAST",
                         group.by = "strain_GABA_Glut",
                         ident.1 = paste0("BTBR_", cl),
                         ident.2 = paste0("C57Bl_", cl),
                         logfc.threshold = 0.25,
                         min.pct = 0.25,
                         only.pos = F) %>% 
    tibble::rownames_to_column("gene") %>% 
    mutate(cluster = ifelse(avg_log2FC > 0, "BTBR", "C57Bl"),
           anno = cl)
  
  markers_sign <- markers %>% 
    dplyr::filter(p_val_adj < 0.05) 
  
  markers_gatom <- markers %>% 
    dplyr::rename(ID = gene,
                  pval = p_val,
                  log2FC = avg_log2FC) %>% 
    dplyr::select(ID, pval, log2FC) %>% 
    merge(.,
          GetAssayData(subset(data, GABA_Glut == cl), 
                       assay = "SCT", slot = "data") %>% 
            as.data.frame() %>% 
            rowMeans()
          %>% as.data.frame() %>% dplyr::rename(baseMean = ".") %>% 
            tibble::rownames_to_column("ID"),
          by = "ID")
  
  write.csv(markers,
            file = file.path(dir_de_i, sprintf("markers_%s.csv",
                                               cl)),
            quote = F, row.names = F)
  write.csv(markers_sign,
            file = file.path(dir_de_i, sprintf("markers_sign_%s.csv",
                                               cl)),
            quote = F, row.names = F)
  write.csv(markers_gatom,
            file = file.path(dir_de_i, sprintf("markers_%s_gatom.csv",
                                               cl)),
            quote = F, row.names = F)
  
  markers_all <- rbind(markers_all, markers)
  
}

markers_all_sign <- markers_all %>% 
  dplyr::filter(p_val_adj < 0.05) 

write.csv(markers_all,
          file = file.path(dir_de_i, "markers_all.csv"),
          quote = F, row.names = F)
write.csv(markers_all_sign,
          file = file.path(dir_de_i, "markers_all_sign.csv"),
          quote = F, row.names = F)


## Region ----

dir_de_i <- file.path(dir_de, "anno_broad_strain")
dir.create(dir_de_i)

data$strain_anno_broad <- paste0(data$strain,
                                 "_",
                                 data$anno_broad)
table(data$strain_anno_broad)

markers_all <- data.frame()
for (cl in setdiff(unique(data$anno_broad),
                   "Unassigned")) {

  markers <- FindMarkers(data,
                         assay = "SCT",
                         test.use = "MAST",
                         group.by = "strain_anno_broad",
                         ident.1 = paste0("BTBR_", cl),
                         ident.2 = paste0("C57Bl_", cl),
                         logfc.threshold = 0.25,
                         min.pct = 0.3,
                         only.pos = F) %>% 
    tibble::rownames_to_column("gene") %>% 
    mutate(cluster = ifelse(avg_log2FC > 0, "BTBR", "C57Bl"),
           anno = cl)
  
  markers_sign <- markers %>% 
    dplyr::filter(p_val_adj < 0.05) 
  
  write.csv(markers,
            file = file.path(dir_de_i, sprintf("markers_%s.csv",
                                               cl)),
            quote = F, row.names = F)
  write.csv(markers_sign,
            file = file.path(dir_de_i, sprintf("markers_sign_%s.csv",
                                               cl)),
            quote = F, row.names = F)
  
  markers_all <- rbind(markers_all, markers)
  
}

markers_all_sign <- markers_all %>% 
  dplyr::filter(p_val_adj < 0.05) 

write.csv(markers_all,
          file = file.path(dir_de_i, "markers_all.csv"),
          quote = F, row.names = F)
write.csv(markers_all_sign,
          file = file.path(dir_de_i, "markers_all_sign.csv"),
          quote = F, row.names = F)


# GO (DE by Region) ----
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)

dir_de_i <- file.path(dir_de, "anno_broad_strain")
markers <- read.csv(file.path(dir_de_i, "markers_all_sign.csv"))

mydf <- markers %>%  
  dplyr::select(gene, avg_log2FC, anno, cluster) %>% 
  mutate(anno = gsub("CEAc\\.l", "CEAcl", anno))

# formula
formula_res <- compareCluster(gene ~ anno+cluster, data = mydf, 
                              fun=enrichGO, OrgDb = org.Mm.eg.db, ont="BP", 
                              universe = universe_genes, pvalueCutoff = 0.05,
                              keyType = "SYMBOL", readable = TRUE)
formula_res <- gsfilter(formula_res, by = "Count", min = 5)

p <- dotplot(formula_res, x="cluster", showCat = 15) + facet_grid(~anno) + 
  theme(axis.text.y = element_text(size = 10, hjust = 1),
        axis.text.x = element_text(angle = 45, hjust = 1),
        # panel.grid = element_blank(),
        strip.background = element_rect(fill = "white"),
        strip.text = element_text(size = 15, face = "bold"),
        axis.title = element_blank(),
        plot.margin = margin(10,5,5,5)) + 
  scale_y_discrete(labels=function(x) stringr::str_wrap(x, width=70)); p
ggsave(filename = file.path(dir_de_i, paste0("GO_BP1", ".jpeg")),
       dpi = 300, bg = "white",
       width = 10, height = 8) 

# main fig
formula_res_f <- formula_res
unique((formula_res_f@compareClusterResult %>% 
          slice_min(order_by = p.adjust, by = c(anno, cluster), n = 10))$Description)
dotplot(formula_res, x="cluster", showCat = c(
  "oxidative phosphorylation", 
  "regulation of membrane potential",
  "regulation of synapse structure or activity",
  "synapse assembly",
  "cell junction assembly",
  "neurotransmitter secretion",
  "signal release from synapse",
  "cytoplasmic translation",
  "translation at synapse",
  "axo-dendritic transport",
  "protein localization to postsynaptic specialization membrane" 
)) + facet_grid(~anno) + 
  theme(axis.text.y = element_text(size = 12, hjust = 1),
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "white"),
        strip.text = element_text(size = 15, face = "bold"),
        axis.title = element_blank(),
        plot.margin = margin(10,5,5,5)) + 
  scale_y_discrete(labels=function(x) stringr::str_wrap(x, width=40))
ggsave(filename = file.path(dir_de_i, paste0("GO_BP1_main", ".jpeg")),
       dpi = 600, bg = "white",
       width = 6, height = 4.5) 

