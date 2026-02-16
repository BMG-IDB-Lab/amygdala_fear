# Neurons were integrated following this pipeline.
# Neurons were filtered based on QC metrics and expression of marker genes. Here we assume all round of filtering were performed and final set of barcodes is used.
# GABAergic neurons and subset of control neurons was reintegrated with the same pipeline
# but with less integration features (3000)
# Glutamatergic neurons were reintegrated based on the very same
# pipeline although with less variable features (3000) in SCTransform and
# less dims used in RunUMAP (15).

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

dir <- e$step5_dir
dir_plots <- e$step5_dir_plots
dir_obj <- e$step5_dir_obj

## object
obj <- readRDS(file.path(dir_obj, "obj_norm_PREP.rds"))
cell_types <- readRDS(file.path(dir_obj, "data/cell_types.rds"))
obj <- AddMetaData(obj, metadata = cell_types, col.name = "Cell_type")
Idents(obj) <- "Cell_type"

## cts to reintegrate
cell_types <- list(
  neuro_ft_filt3 = c("Neurons")
)


# Reintegration ----

i <- 1
ct <- names(cell_types)[i]
print(sprintf("..... %s .....", ct))
print(Sys.time())

data <- subset(obj, subset = Cell_type %in% cell_types[[ct]])
DefaultAssay(data) <- "RNA"

# Neurons were filtered based on QC metrics and expression of
# known marker genes
if (ct == "neuro_ft_filt3") {
  print(dim(data))
  cells_keep <- readRDS("neurons_final_barcodes.rds")
  data <- subset(data, cells = cells_keep)
  print(dim(data))
}

data <- DietSeurat(data, assays = "RNA", layers = "counts",
                   dimreducs = NULL, graphs = NULL)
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
data <- IntegrateLayers(
  object = data, method = CCAIntegration,
  features = features,
  normalization.method = "SCT", assay = "SCT",
  orig.reduction = "pca", new.reduction = "integrated.cca",
  k.weight = min.cells,
  verbose = TRUE
)

print("CCA done!")
print(Sys.time())

# Glutamatergic:
# ## Harmony ----
# data <- IntegrateLayers(
#   object = data, method = HarmonyIntegration,
#   normalization.method = "SCT", assay = "SCT",
#   orig.reduction = "pca", new.reduction = "integrated.harmony",
#   # k.weight = min.cells,
#   verbose = TRUE
# )
# 
# print("Harmony done!")
# print(Sys.time())

method <- "cca"
data <- FindNeighbors(data, reduction = sprintf("integrated.%s", method), 
                      graph.name = paste0(c("SCT_nn_", "SCT_snn_"), method),
                      dims = 1:20)
data <- FindClusters(data, resolution = c(seq(0.05, 1.5, 0.05), seq(1.6, 7, 0.1)), 
                     graph.name = paste0("SCT_snn_", method), 
                     cluster.name = sprintf("%s_clusters_%s", method, 
                                            c(seq(0.05, 1.5, 0.05), seq(1.6, 7, 0.1))))
data <- RunUMAP(data, 
                reduction = sprintf("integrated.%s", method), 
                dims = 1:20, 
                reduction.name = sprintf("umap.%s", method))

data <- JoinLayers(data, assay = "RNA")
data <- PrepSCTFindMarkers(data)
data <- NormalizeData(data, assay = "RNA")
data <- ScaleData(data, assay = "RNA")

print("saving object...")
print(Sys.time())
saveRDS(data, file.path(dir, sprintf("%s.rds", ct)))
