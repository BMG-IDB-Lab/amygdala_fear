setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(dplyr)
library(Seurat)
library(ggplot2)
options(future.globals.maxSize = 8 * 1e9) 
set.seed(22)

e <- new.env()
source("local_paths.R", local = e)

ct <- "neuro"

dir <- e$step8_dir
dir.create(dir, recursive = T)

dir_data <- file.path(dir, "data")
dir.create(dir_data, recursive = T)

dir_raw_data <- file.path(dir, "raw_data")
dir.create(dir_raw_data, recursive = T)

dir_cr <- file.path(dir, "CR")
dir.create(dir_raw_data, recursive = T)

dir_plots <- file.path(dir, "neuro")
dir.create(dir_raw_data, recursive = T)

# Download Cell Ranger output
# Download umi counts with metadata

# Meta data

data <- data.table::fread(sprintf("%s/umi_counts.txt", dir_raw_data), header = F) %>%
  as.data.frame()
colnames(data) <- c("param", data[1, -1])
meta.df <- data[c(1:5),] %>%
  tibble::column_to_rownames("param") %>%
  t() %>% as.data.frame()
# clean sample names and cell IDs
meta.df <- meta.df %>%
  mutate(sample_clean = gsub("-", "_", sample),
         cellID_clean = gsub("_\\d+-\\d+$", "", cellID))
write.csv(meta.df,
          file = file.path(dir, "meta.csv"),
          quote = F, row.names = T)

# Integration ----

obj_list <- list()
for (sample in unique(meta.df$sample_clean)) {
  
  sample_name <- sample
  print(sprintf("Sample: %s", sample_name))
  
  data_path <- file.path(dir_cr, sample_name)
  data <- Read10X(data_path)
  
  print(sprintf("Cells in matrix: %s", ncol(data)))
  # keep only cells from original object
  meta <- meta.df %>% 
    filter(sample_clean == sample_name)
  print(sprintf("Cells in meta: %s", nrow(meta)))
  # keep only neurons
  meta <- meta[grepl("GABA|VGLUT", meta$celltype), ]
  print(sprintf("Cells in meta (neurons): %s", nrow(meta)))
  # cell ids as rownanes
  rownames(meta) <- meta$cellID_clean
  # filter object
  data <- data[, meta$cellID_clean]
  print(sprintf("Cells in matrix (filtered): %s", ncol(data)))
  before_cr_obj <- ncol(data)
  
  data <- CreateSeuratObject(
    counts = data,
    project = sample_name, 
    meta.data = meta,
    min.cells = 5,
    min.features = 0
  )
  print(data)
  print(sprintf("!!! Lost cells: %s", ncol(data) - before_cr_obj))
  
  # mito
  data <- PercentageFeatureSet(data, pattern = "^mt-",
                               col.name = "percent.mt")
  
  # blood
  blood <- grep("Hb[abgeqz]", rownames(data), value = T)
  blood <- setdiff(blood, "Hbegf")
  data <- PercentageFeatureSet(data,
                               features = blood,
                               col.name = "percent.hb")
  
  obj_list[[sample_name]] <- data
  
  rm(data); gc()
  cat("\n\n")
}

obj <- merge(obj_list[[1]],
             y = obj_list[-1],
             add.cell.ids = names(obj_list),
             project = "Zeisel")

obj <- SCTransform(obj,
                   method = "glmGamPoi",
                   vst.flavor = "v2",
                   vars.to.regress = c("percent.mt"),
                   variable.features.n = 10000,
                   verbose = TRUE)


print(sprintf("[*] Select %sk features for integration...", 5))
print(Sys.time())

int_ft <- SelectIntegrationFeatures(object.list = SplitObject(obj, 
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
  "Slc6a13"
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
print("..remove ieg/ct_markers/sex genes from list of features to integrate")
length(int_ft)
features <- setdiff(int_ft, 
                    c(ieg, ct_markers, sex_genes))
length(features)
gc()

VariableFeatures(obj) <- features

obj <- RunPCA(obj, npcs = 50, features = setdiff(VariableFeatures(obj),
                                                 c(ieg, ct_markers, sex_genes)))
obj <- obj %>% harmony::RunHarmony("orig.ident", plot_convergence = T)

print("Harmony done!")
print(Sys.time())

# rpca

obj_list <- SplitObject(obj, split.by = "orig.ident")

obj_list <- PrepSCTIntegration(object.list = obj_list, 
                               anchor.features = features, 
                               verbose = TRUE)

obj_list <- lapply(X = obj_list, FUN = function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x <- RunPCA(x, features = features, verbose = FALSE)
})

whole.anchors <- FindIntegrationAnchors(object.list = obj_list,
                                        normalization.method = "SCT",
                                        dims = 1:20,
                                        reduction = "rpca",
                                        anchor.features = features)

whole.integrated <- IntegrateData(anchorset = whole.anchors,
                                  dims = 1:20,
                                  normalization.method = "SCT")

whole.integrated@reductions$harmony <- obj@reductions$harmony
gdata::mv("whole.integrated", "obj")

DefaultAssay(obj) <- "integrated"
obj <- RunPCA(obj, assay = "integrated")

method <- "harmony"

obj <- FindNeighbors(obj, reduction = method,
                     graph.name = paste0(c("SCT_nn_", "SCT_snn_"), method),
                     dims = 1:20)
obj <- FindClusters(obj, resolution = 1,
                    graph.name = paste0("SCT_snn_", method),
                    cluster.name = sprintf("%s_clusters_%s", method, 1))
obj <- RunUMAP(obj,
               reduction = method,
               dims = 1:20,
               reduction.name = sprintf("umap.%s", method))
obj <- RunTSNE(obj, dims = 1:20, reduction = method, 
               reduction.name = sprintf("tsne.%s", method))

obj <- JoinLayers(obj, assay = "RNA")
obj <- PrepSCTFindMarkers(obj)
obj <- NormalizeData(obj, assay = "RNA")
obj <- ScaleData(obj, assay = "RNA")

print("saving object...")
print(Sys.time())
saveRDS(obj, file.path(dir_data, sprintf("%s.rds", ct)))