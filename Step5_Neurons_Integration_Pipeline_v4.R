setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(Seurat)
library(ggplot2)
library(dplyr)

set.seed(22)

print(Sys.time())

# Prep ----

## dirs
e <- new.env()
source("local_paths.R", local = e)

dir <- e$step5_v4_dir
dir_plots <- e$step5_v4_dir_plots
dir_ct <- e$step5_v4_dir_ct

## object
ct <- "neuro_ft_filt3"
data <- readRDS(file.path(dir, sprintf("%s.rds", ct)))

## add metadata
new_ident <- readRDS(file.path(dir_ct, "anno_broad.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno_broad")
new_ident <- readRDS(file.path(dir_ct, "anno.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno")

## add umap
umap <- read.csv(file.path(dir_ct, "umaps_redo",
                           "umap.cca_15_pc.15_md.0.4.csv"),
                 row.names = 1) %>% as.matrix()
colnames(umap) <- c("UMAP_1", "UMAP_2")
data@reductions$umap <- CreateDimReducObject(embeddings = umap, global = T,
                                             assay = "SCT", key = "umap_")

## cts to reintegrate
cell_types <- list(
  neuro_filt3_v4 = "Neurons"
)
i <- 1


# Integration ----

ct <- names(cell_types)[i]
print(sprintf("..... %s .....", ct))
print(Sys.time())

DefaultAssay(data) <- "RNA"

# keep original umaps
print("Keep original umaps")
data$umap.cca_orig <- data$umap.cca
data$umap_orig <- data$umap
data <- DietSeurat(data, assays = "RNA", layers = "counts",
                   dimreducs = c("umap.cca_orig", 
                                 "umap_orig"), 
                   graphs = NULL)
data@meta.data[, grep(".*clusters.*", colnames(data@meta.data), value = T)] <- NULL

data[["RNA"]] <- CreateAssay5Object(counts = GetAssayData(data, 
                                                          assay = "RNA", 
                                                          layer = "counts"))

data[["RNA"]] <- split(data[["RNA"]], data$orig.ident)

data <- SCTransform(data,
                    method = "glmGamPoi",
                    vst.flavor = "v2",
                    vars.to.regress = c("percent.mt", "chor.pl"),
                    variable.features.n = 10000,
                    verbose = TRUE)

print(sprintf("[*] Select %sk features for integration...", 5))
print(Sys.time())

int_ft <- SelectIntegrationFeatures(object.list = SplitObject(data, 
                                                              split.by = "sample"),
                                    nfeatures = 5000)

ieg <- c('Btg2', 'Jun', 'Egr4', 'Fosb', 'Junb', 'Gadd45g', 'Fos', 'Arc', 
         'Nr4a1', 'Npas4', 'Coq10b', 'Tns1', 'Per2', 'Ptgs2', 'Rnd3', 
         'Tnfaip6', 'Srxn1', 'Tiparp', 'Ccnl1', 'Mcl1', 'Dnajb5', 'Nr4a3', 
         'Fosl2', 'Nptx2', 'Rasl11a', 'Mest', 'Sertad1', 'Egr2', 'Midn', 
         'Gadd45b', 'Dusp6', 'Irs2', 'Plat', 'Ier2', 'Rrad', 'Tpbg', 'Csrnp1', 
         'Peli1', 'Per1', 'Kdm6b', 'Inhba', 'Plk2', 'Ifrd1', 'Baz1a', 'Trib1', 
         'Pim3', 'Lrrk2', 'Dusp1', 'Cdkn1a', 'Pim1', 'Sik1', 'Frat2', 'Dusp5')
ct_markers <- c(
  # Immune
  'C1qc','C1qa','C1qb','Cx3cr1',
  "Tmem119", "Mrc1", "Cd74",
  # astro
  'Gja1','Mfge8','Aqp4',"Agt",
  # olig
  'Plp1', "Bmp4", "Vcan",
  'Pdgfra', 'Olig1','Olig2','Sox10',
  # venc
  'Ly6c1', "Pecam1",
  'Flt1', 'Cldn5','Slc1a3',
  # mural
  'Acta2',
  'Vtn','Pdgfrb','Foxj1',
  # lepto
  "Slc6a13",
  # choroid
  "Ttr", "Folr1", "Ecrg4"
)

sexX.genes <- c("Xist", "Tsix")
sexY.genes <- c("Eif2s3y", "Ddx3y", "Uty", "Kdm5d")
sex_genes <- c(sexX.genes, sexY.genes)

print(paste0("List of genes to be removed: ",
             paste(c(ieg, ct_markers, sex_genes), collapse = ", ")))

print(paste0("Actual list of genes removed from int.features: ",
             paste(intersect(c(ieg, ct_markers, sex_genes),
                             int_ft),
                   collapse = ", ")))
print("..remove ieg/ct_markers+chor.pl/sex genes from list of features to integrate")
length(int_ft)
features <- setdiff(int_ft, 
                    c(ieg, ct_markers, sex_genes))
length(features)
gc()

data <- RunPCA(data, npcs = 50, features = setdiff(VariableFeatures(data),
                                                   c(ieg, ct_markers, sex_genes)))

min.cells <- min(100, min(table(data$orig.ident)))
print(min.cells)

## CCA ----
obj_list <- SplitObject(data, split.by = "orig.ident")
obj_list <- PrepSCTIntegration(object.list = obj_list, 
                               anchor.features = features,
                               verbose = TRUE)

whole.anchors <- FindIntegrationAnchors(object.list = obj_list,
                                        normalization.method = "SCT",
                                        dims = 1:30, 
                                        reduction = "cca",
                                        anchor.features = features)
whole.integrated <- IntegrateData(anchorset = whole.anchors,
                                  dims = 1:30,
                                  k.weight = min.cells,
                                  normalization.method = "SCT")

gdata::mv("whole.integrated", "data")

print("CCA done!")
print(Sys.time()) 


DefaultAssay(data) <- "integrated"
method <- "pca"
method_name <- "cca"

data <- RunPCA(data, npcs = 50)
data <- FindNeighbors(data, reduction = method,
                      graph.name = paste0(c("SCT_nn_", "SCT_snn_"), method_name),
                      dims = 1:20)
data <- FindClusters(data, resolution = c(seq(0.1, 1.5, 0.1), seq(2, 7, 1)),
                     graph.name = paste0("SCT_snn_", method_name),
                     cluster.name = sprintf("%s_clusters_%s", method_name,
                                            c(seq(0.1, 1.5, 0.1), seq(2, 7, 1))))
data <- RunUMAP(data,
                reduction = method,
                dims = 1:20,
                reduction.name = sprintf("umap.%s", method_name),
                return.model = TRUE)
data <- RunUMAP(data,
                reduction = method,
                dims = 1:15, n.neighbors = 15, min.dist = 0.4,
                reduction.name = sprintf("umap_params.%s", method_name),
                return.model = TRUE)
data <- RunTSNE(data, dims = 1:20, reduction = method, 
                reduction.name = sprintf("tsne.%s", method_name))

print("saving object...")
print(Sys.time())
saveRDS(data, file.path(dir, sprintf("%s.rds", ct)))

data <- PrepSCTFindMarkers(data)
data <- NormalizeData(data, assay = "RNA")
data <- ScaleData(data, assay = "RNA")

print("saving PREP object...")
print(Sys.time())
saveRDS(data, file.path(dir, sprintf("%s_PREP.rds", ct)))

print("DONE!")
print(Sys.time())