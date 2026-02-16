# This pipeline was used for integration of the whole dataset
# After integration and manual inspection of markers, DEGs and quality metrics
# outlying or low quality groups of cells were filtered out and the same pipeline 
# was applied. After neuronal data processing cells not included in the analysos were
# also filtered out.

setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(Seurat)
library(ggplot2)
library(dplyr)

set.seed(22)

print(Sys.time())

# Prep ----

## colors 
colors <- c(RColorBrewer::brewer.pal(n = 8, "Set2")[-7],
            RColorBrewer::brewer.pal(n = 8, "Accent")[-4],
            RColorBrewer::brewer.pal(n = 8, "Set1")[-6], rainbow(31))[-c(16,19)]

## dirs
e <- new.env()
source("local_paths.R", local = e)

## folder to save results (from console)
args <- commandArgs(trailingOnly = TRUE)
print(args[1])
int_folder <- args[1]

dir <- e$step3_dir
dir.create(dir, recursive = T)

dir_int <- file.path(dir, int_folder)
dir.create(dir_int, recursive = T)

use_folders <- c(
  'BTBR_ctrl_11', 'BTBR_ctrl_9', 'BTBR_exp_10', 'BTBR_exp_12', 
  'C57Bl_ctrl_5', 'C57Bl_ctrl_6', 
  'C57Bl_exp_13', 'C57Bl_exp_7', 'C57Bl_exp_8', 
  'CA_aggr_CR7_default', 'E1A_aggr_CR7_default'
)

# doublets:
dbl_consensus <- e$step2_dbl_consensus

### CelBender
params <- c(
  `BTBR_ctrl_11` = "default",
  `BTBR_ctrl_9` = "default",
  `BTBR_exp_10` = "default",
  `BTBR_exp_12` = "default_lr.0.5", 
  `C57Bl_ctrl_5` = "default", 
  `C57Bl_ctrl_6` = "default",
  `C57Bl_exp_13` = "default_lr.0.0625",
  `C57Bl_exp_7` = "default", 
  `C57Bl_exp_8` = "default",
  `CA_aggr_CR7_default` = "default_lr.0.25",
  `E1A_aggr_CR7_default` = "default",
  `E2A_exc7k_incintr` = "default"
)

### sex genes
sexX.genes <- c("Xist", "Tsix")
sexY.genes <- c("Eif2s3y", "Ddx3y", "Uty", "Kdm5d")
sex.genes <- c(sexX.genes, sexY.genes)


# Individual processing ----

print("Start!")
print(Sys.time())

obj_list <- list()
for (folder in use_folders) {
  
  sample_name <- gsub("_aggr.*", "", folder)
  if (sample_name %in% c("CA", "E1A")) {
    sample_name <- paste0("C57Bl_", sample_name)
  }
  print(sprintf("Sample: %s", sample_name))
  
  data_path <- sprintf("%s/%s", dbl_consensus, sample_name)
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
  
  # females
  sexX.genes_here <- sexX.genes[which(sexX.genes %in% rownames(GetAssayData(object = data, layer = "counts")))]
  sexX.genes_here
  data[["percent.X"]] <- PercentageFeatureSet(data, features = sexX.genes_here)
  # males
  sexY.genes_here <- sexY.genes[which(sexY.genes %in% rownames(GetAssayData(object = data, layer = "counts")))]
  sexY.genes
  data[["percent.Y"]] <- PercentageFeatureSet(data, features = sexY.genes_here)
  
  data[["sex_predicted"]] <- ifelse(data$percent.Y > 0, "male",
                                    ifelse(data$percent.X > 0, "female", "undefined"))
  print(table(data$sex_predicted))
  
  # top 20 genes (QC)
  top20genes <- (GetAssayData(data, assay = "RNA", layer = "counts") %>%
                   rowSums() %>% sort(decreasing = T))[1:20] %>% names()
  data <- PercentageFeatureSet(data, features = top20genes,
                               col.name = "top20genes_ind")
  
  # add meta
  data[["strain"]] <- ifelse(grepl("BTBR", sample_name), "BTBR", "C57Bl")
  print(unique(data$strain))
  data[["run"]] <- ifelse(grepl("CA|E1A", sample_name), "run1", "run2")
  print(unique(data$run))
  data[["condition"]] <- ifelse(grepl("exp|E1A", sample_name), "exp", "ctrl")
  print(unique(data$condition))
  data$sample <- data$orig.ident
  data$strain_condition <- paste0(data$strain, "_", data$condition)
  print(unique(data$strain_condition))
  data$project <- "Amygdala"
  
  obj_list[[sample_name]] <- data
  
  rm(data); gc()
  cat("\n\n")
}

print("Individual processing DONE")
print(Sys.time())



# Merge ----

obj <- merge(obj_list[[1]],
             y = obj_list[-1],
             add.cell.ids = names(obj_list),
             project = "Amygdala")
obj

# Default analysis ----
obj <- SCTransform(obj,
                   method = "glmGamPoi",
                   vst.flavor = "v2",
                   vars.to.regress = c("percent.mt", "chor.pl"),
                   variable.features.n = 4000,
                   verbose = TRUE)
obj <- RunPCA(obj, npcs = 50)
ElbowPlot(obj, ndims = 50)
obj <- FindNeighbors(obj, dims = 1:20, reduction = "pca")
obj <- FindClusters(obj, resolution = 2, cluster.name = "unintegrated_clusters")
obj <- RunUMAP(obj, dims = 1:20, reduction = "pca", reduction.name = "umap.unintegrated")
p_unint <- DimPlot(obj, reduction = "umap.unintegrated",
                   group.by = c("strain_condition"), cols = colors); p_unint
p_unint_s <- DimPlot(obj, reduction = "umap.unintegrated",
                     group.by = c("strain_condition"), cols = colors,
                     split.by = "strain_condition", ncol = 2) | p_unint + NoLegend(); p_unint_s
ggsave(p_unint_s, filename = file.path(dir_int, "unint.jpeg"),
       dpi = 400, width = 18, height = 8)

print("Unintegrated analysis DONE..saving object..")
print(Sys.time())
saveRDS(obj, file = file.path(dir_int, "obj_unint.rds"))
print("Unintegrated analysis done!")
print(Sys.time())


# Integration ----

print("[*] CCA...")
print(Sys.time())
## CCA ----
obj <- IntegrateLayers(
  object = obj, method = CCAIntegration,
  normalization.method = "SCT", assay = "SCT",
  orig.reduction = "pca", new.reduction = "integrated.cca",
  verbose = TRUE
)

# Plots ----
print("PLOTS!")
print(Sys.time())
method <- "cca"
obj <- FindNeighbors(obj, reduction = sprintf("integrated.%s", method), 
                     graph.name = paste0(c("SCT_nn_", "SCT_snn_"), method),
                     dims = 1:20)
obj <- FindClusters(obj, resolution = 0.2, 
                    graph.name = paste0("SCT_snn_", method),
                    cluster.name = sprintf("%s_clusters", method))
obj <- RunUMAP(obj, 
               reduction = sprintf("integrated.%s", method), 
               dims = 1:20, 
               reduction.name = sprintf("umap.%s", method))


# Save object ----
print("...save object")
print(Sys.time())
saveRDS(obj, file = file.path(dir_int, "obj.rds"))

print("Prepare for saving and save final object...")
print(Sys.time())

obj <- JoinLayers(obj, assay = "RNA")
obj <- PrepSCTFindMarkers(obj)
obj <- NormalizeData(obj, assay = "RNA")
obj <- ScaleData(obj, assay = "RNA")
saveRDS(obj, file = file.path(dir_int, "obj_norm_PREP.rds"))