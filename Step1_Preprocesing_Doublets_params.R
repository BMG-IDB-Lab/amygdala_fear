setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(DoubletFinder)
library(dplyr)
library(Seurat)
library(ggplot2)
library(parallel)
library(doParallel)
library(tidyr)
library(pheatmap)

set.seed(22)

# Prep ----

## colors ----
ggplotColours <- function(n = 6, h = c(0, 360) + 15){
  if ((diff(h) %% 360) < 1) h[2] <- h[2] - 360/n
  hcl(h = (seq(h[1], h[2], length = n)), c = 100, l = 65)
}
color_list <- ggplotColours(n=3)

## dirs ---- 
e <- new.env()
source("local_paths.R", local = e)

plots_dir_all <- e$step1_plots_dir_all
dir.create(plots_dir_all, recursive = T)

dir_cb <- e$step1_dir_cb
dirs <- c(
  'BTBR_ctrl_11', 'BTBR_ctrl_9', 'BTBR_exp_10', 'BTBR_exp_12',
  'C57Bl_ctrl_5', 'C57Bl_ctrl_6',
  'C57Bl_exp_13', 'C57Bl_exp_7', 'C57Bl_exp_8',
  'CA_aggr_CR7_default', 'E1A_aggr_CR7_default',
  'E2A_exc7k_incintr'
)

## Params ----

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


### Multiplet rate
multiplet_rate <- c(0.4, 0.8, 1.6, 2.4,
                    3.2, 4.0, 4.8, 5.6,
                    6.4, 7.2, 8.0)
cells_recovered <- c(500, seq(1000, 10000, 1000))
model <- lm(multiplet_rate ~ cells_recovered)


### Clustering resolution 
res_list <- list(
  `BTBR_ctrl_11` = 0.2,
  `BTBR_ctrl_9` = 0.2,
  `BTBR_exp_10` = 0.2,
  `BTBR_exp_12` = 0.1,
  `C57Bl_ctrl_5` = 0.1,
  `C57Bl_ctrl_6` = 0.2,
  `C57Bl_exp_13` = 0.2,
  `C57Bl_exp_7` = 0.1,
  `C57Bl_exp_8` = 0.1,
  `CA_aggr_CR7_default` = 0.2,
  `E1A_aggr_CR7_default` = 0.1,
  `E2A_exc7k_incintr` = 0.1
)

# # Resolution was selected based on manual inspetion of clustering results and 
# # expression of main marker genes:
# 
# ncores <- min(length(dirs), 32)
# cl <- makeCluster(ncores)
# registerDoParallel(cl)
# 
# data_list <- foreach(i = 1:length(dirs), .combine = c,
#                      .packages = c("dplyr", "Seurat", "ggplot2", "scCustomize")) %dopar% {
#                        
#                        # basic processing and clusteing
#                        data <- get_data_RNA(
#                          sprintf("%s/%s/cellbender/%s",
#                                  dir_cb,
#                                  dirs[i],
#                                  params[dirs[i]]),
#                          nCount_filt = Inf,
#                          mt_filt = 10,
#                          hb_filt = 1,
#                          min.genes = 200,
#                          nFeature_filt = 200,
#                          npcs = 20)
#                        
#                        setNames(list(
#                          list(data)),
#                          dirs[i])
#                        
#                      }
# stopCluster(cl)
# 
# data_list <- lapply(data_list, `[[`, 1)
# 
# # select res
# for (i in seq_along(data_list)) {
#   data <- data_list[[i]]
#   p1 <- cowplot::plot_grid(DimPlot(data, group.by = "RNA_snn_res.0.1", label = T) + NoLegend(),
#                            DimPlot(data, group.by = "RNA_snn_res.0.2", label = T) + NoLegend(),
#                            DimPlot(data, group.by = "RNA_snn_res.0.3", label = T) + NoLegend(),
#                            DimPlot(data, group.by = "RNA_snn_res.0.4", label = T) + NoLegend(),
#                            ncol = 1)
#   p2 <- myFeaturePlot(data,
#                       c("Tmem130", "Plp1", "Bmp4", "Vcan", "Agt",
#                         "Dnah3", "Crym", "Pecam1", "Acta2", "Pdgfrb",
#                         "Tmem119", "Mrc1", "Slc6a13", "Cga",
#                         "Ttr", "Ecrg4"),
#                       ncol = 4, assay = "RNA", slot = "data",
#                       cols = c("grey85", "firebrick2"),
#                       pt.size = 0.01, order = T,
#                       keep.axis.titles = F, keep.axis.numbers = F,
#                       keep.scale.bar = F)
#   cowplot::plot_grid(p1, p2, nrow = 1,
#                      rel_widths = c(1.2, 4))
#   ggsave(filename = file.path(plots_dir_all, paste0(names(data_list)[i], "_select_res.jpeg")),
#          width = 28, height = 14)
# }


# Iterative doublets identification ----

ncores <- min(length(dirs), 32)
cl <- makeCluster(ncores)
registerDoParallel(cl)

results <- foreach(i = 1:length(dirs), .combine = c,
                   .packages = c("dplyr", "Seurat", "ggplot2", "scCustomize",
                                 "DoubletFinder")) %dopar% {
             
             folder <- dirs[i]
             print(paste0("Processing sample ", folder))
             print(Sys.time())
             
             # Basic data processing
             
             sample_name <- gsub("_aggr.*", "", folder)
             sample_name <- gsub("_exc.*", "", folder)
             if (sample_name %in% c("CA", "E1A", "E2A")) {
               sample_name <- paste0("C57Bl_", sample_name)
             }
             print(sprintf("Sample: %s", sample_name))
             
             plots_dir <- file.path(plots_dir_all, sample_name)
             dir.create(plots_dir, recursive = T)
             
             data_path <- sprintf("%s/%s/cellbender/%s", dir_cb, folder, params[[folder]])
             data <- Read_CellBender_h5_Mat(file_name =
                                              file.path(data_path, "output_file_filtered.h5"))
             
             # SO
             data <- CreateSeuratObject(
               counts = data,
               project = sample_name,
               min.cells = 3,
               min.features = 200
             )
             
             # mito
             data <- PercentageFeatureSet(data, pattern = "^mt-",
                                          col.name = "percent.mt")
             
             # Hb
             blood <- grep("Hb[abgeqz]", rownames(data), value = T)
             blood <- setdiff(blood, "Hbegf")
             data <- PercentageFeatureSet(data,
                                          features = blood,
                                          col.name = "percent.hb")
             
             # subset by mt
             data <- subset(data, percent.mt < 10 & percent.hb < 1)
             
             data <- NormalizeData(data, assay = "RNA")
             data <- ScaleData(data, assay = "RNA")
             data <- FindVariableFeatures(data, assay = "RNA", nfeatures = 3000)
             
             data <- RunPCA(data, npcs = 50); ElbowPlot(data, ndims = 50)
             data <- RunUMAP(data, dims = 1:20)
             data <- FindNeighbors(object = data, dims = 1:20)
             data <- FindClusters(object = data, resolution = res_list[[folder]])
             
             DefaultAssay(data) <- "RNA"
             
             res_select <- paste0("RNA_snn_res.", res_list[[folder]])
             print(res_select)
             
             # plot markers
             DimPlot(data, group.by = res_select, label = T) + NoLegend()
             ggsave(filename = file.path(plots_dir, "_umap.jpeg"),
                    width = 8, height = 6)
             myFeaturePlot(data,
                           c("Tmem130", "Plp1", "Bmp4", "Vcan", "Agt",
                             "Dnah3", "Crym", "Pecam1", "Acta2", "Pdgfrb",
                             "Tmem119", "Mrc1", "Slc6a13", "Cga",
                             "Ttr", "Ecrg4"),
                           ncol = 4, assay = "RNA", slot = "data",
                           cols = c("grey85", "firebrick2"),
                           pt.size = 0.01, order = T,
                           keep.axis.titles = F, keep.axis.numbers = F,
                           keep.scale.bar = F)
             ggsave(filename = file.path(plots_dir, "_markers_res.jpeg"),
                    width = 20, height = 14)
             
             
             #########################
             #     DOUBLET FINDER    #
             #########################
             
             print("Start DoubletFinder")
             
             # iterative process:
             
             for (k in 1:100) {
               
               print(paste0("Processing sample ", folder, " run ", k))
               print(Sys.time())
               
               ## pK Identification (no ground-truth) ---------
               
               # options(future.globals.maxSize = 800*1024^2)
               
               sweep.res.list <- paramSweep(data,
                                            num.cores = 6,
                                            PCs = 1:20,
                                            sct = F)
               
               sweep.stats <- summarizeSweep(sweep.res.list,
                                             GT = FALSE)
               
               bcmvn <- find.pK(sweep.stats)
               jpeg(file.path(plots_dir, paste0("pK_", k,".jpeg")),
                    width = 2500, height = 1300, quality = 100, res = 200)
               x <- plot(x = bcmvn$ParamID, y = bcmvn$BCmetric, pch = 16,
                         col = "#41b6c4", cex = 0.75)
               text(bcmvn$ParamID, bcmvn$BCmetric, labels=bcmvn$pK)
               x <- lines(x = bcmvn$ParamID, y = bcmvn$BCmetric, col = "#41b6c4")
               dev.off()
               
               pK <- bcmvn[which(max(bcmvn$BCmetric) == bcmvn$BCmetric), 2] %>%
                 as.character %>%
                 as.numeric; pK
               
               annotations <- data@meta.data[, res_select]
               homotypic.prop <- modelHomotypic(annotations)
               
               multi_rate <- predict(model,
                                     data.frame(cells_recovered = length(Cells(data))))
               
               mr <- round(multi_rate,2) / 100; mr
               nExp_poi <- round( mr * nrow(data@meta.data) )
               nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
               
               data <- doubletFinder(data,
                                     PCs = 1:20,
                                     pN = 0.25, 
                                     pK = pK,
                                     nExp = nExp_poi,
                                     # reuse.pANN = FALSE, 
                                     sct = F)
               
               pANN_name <- grep("pANN", names(data@meta.data), value = T); pANN_name
               data <- doubletFinder(data,
                                     PCs = 1:20,
                                     pN = 0.25,
                                     pK = pK,
                                     nExp = nExp_poi.adj,
                                     reuse.pANN = pANN_name,
                                     sct = F)
               
               DF_name1 <- grep("DF.classifications",
                                names(data@meta.data),
                                value = T)[1]; DF_name1
               DF_name2 <- grep("DF.classifications",
                                names(data@meta.data),
                                value = T)[2]; DF_name2
               
               high_of_low <- (data@meta.data[, grep("^DF\\.classifications",
                                                     names(data@meta.data),
                                                     value = T)] == "Singlet")+0
               
               data@meta.data[high_of_low[, 1] + high_of_low[, 2] == 2,
                              "DF_hi.lo"] <- "Singlet"
               
               data@meta.data[high_of_low[, 1] + high_of_low[, 2] == 1,
                              "DF_hi.lo"] <- "Doublet_lo"
               
               data@meta.data[high_of_low[, 1] + high_of_low[, 2] == 0,
                              "DF_hi.lo"] <- "Doublet_hi"
               
               data$DF_hi.lo <- factor(data$DF_hi.lo,
                                       levels = rev(c("Doublet_hi", "Doublet_lo", "Singlet")))
               txt <- paste0(gsub("Doublet_", "Dbl_", names(table(data@meta.data$DF_hi.lo))), ": ",
                             table(data@meta.data$DF_hi.lo), collapse = " / ")
               
               DimPlot(data,
                       label = F, pt.size = 0.5,
                       order = T,
                       cols = rev(color_list),
                       reduction = "umap",
                       group.by = "DF_hi.lo") +
                 ggtitle(paste0("[",pK, "] ", txt)) | FeaturePlot(data, "Tmem130",
                                                                  cols = c("grey85", "firebrick2"),
                                                                  pt.size = 0.1, order = T)
               ggsave(filename = file.path(plots_dir, paste0("umap_doublets_", k, ".jpeg")),
                      dpi = 600, bg = "white",
                      width = 15, height = 6)
               
               
               df_meta <- FetchData(data, "DF_hi.lo") %>%
                 tibble::rownames_to_column("cell") %>%
                 mutate(is_doublet = ifelse(DF_hi.lo == "Doublet_hi", TRUE, FALSE),
                        sample = sample_name,
                        run = paste0("run", k, "_", pK))
               
               dir.create(file.path(plots_dir, "umap_plots_df"))
               df <- FetchData(data, c("umap_1", "umap_2", "DF_hi.lo"))
               write.csv(df,
                         file = file.path(plots_dir, "umap_plots_df", paste0("tmp_df_", k, ".csv")))
               rm(df); gc()
               
               saveRDS(df_meta %>% select(cell, sample, run, is_doublet),
                       file = file.path(plots_dir, "umap_plots_df", paste0("df_", k, ".rds")))
               saveRDS(pK, file = file.path(plots_dir, "umap_plots_df", paste0("k_", k, ".rds")))
               
               print("Done!")
               print(Sys.time())
               
               data@meta.data[, grep("pANN|DF\\.class|DF_hi", names(data@meta.data), value = T)] <- NULL
               
             }
             
             rm(data); gc()
             
             # save plots
             
             for (k in 1:100) {
               
               df <- read.csv(file = file.path(plots_dir, "umap_plots_df", paste0("tmp_df_", k, ".csv")),
                              row.names = 1)
               df$DF_hi.lo <- factor(df$DF_hi.lo,
                                     levels = rev(c("Doublet_hi", "Doublet_lo", "Singlet")))
               
               p <- ggplot(df %>% arrange(DF_hi.lo),
                           aes(x = umap_1, y = umap_2, color = DF_hi.lo)) +
                 geom_point(size = 1) +
                 scale_color_manual(values = rev(color_list)) +
                 ggtitle(paste0("[", readRDS(file.path(plots_dir, "umap_plots_df", paste0("k_", k, ".rds"))), "] ", gsub(".* (Dbl_hi:.*)", "\\1", txt))) +
                 theme_bw() +
                 theme(panel.border = element_blank(), axis.line = element_line(),
                       panel.grid = element_blank(),
                       legend.position = "none",
                       plot.title = element_text(size = 12))
               attr(p, "env") <- NULL
               system(paste0("rm ",
                             file.path(plots_dir, "umap_plots_df", paste0("tmp_df_", k, ".csv"))))
               
               saveRDS(p, file = file.path(plots_dir, "umap_plots_df", paste0("umap_", k, ".rds")))
               
             }
             
             sample_name
}
stopCluster(cl)

print("DONE with main cycle")
print(Sys.time())


print("Plot!!!")
print(Sys.time())

results <- list.dirs(plots_dir_all, full.names = F, recursive = F)

ncores <- min(length(results), 32)
cl <- makeCluster(ncores)
registerDoParallel(cl)

results_plot <- foreach(i = 1:length(results), .combine = c,
                        .packages = c("dplyr", "ggplot2", "tidyr", 
                                      "pheatmap")) %dopar% {
                                        
              print(i)
              sample_name <- results[i]
              plots_dir <- file.path(plots_dir_all, sample_name)
              dir.create(plots_dir, recursive = TRUE)
              
              print(paste0("Processing sample ", sample_name))
              print(Sys.time())
              
              # read all k / p / df
              df <- data.frame()
              k_plot_list <- list()
              k_list <- list()
              pb = txtProgressBar(min = 0, max = 100, initial = 0) 
              for (k in 1:100) {
                # df
                if (nrow(df) == 0) {
                  df <- readRDS(
                    file.path(plots_dir_all, sample_name, "umap_plots_df", 
                              paste0("df_", k, ".rds")))
                } else {
                  df <- rbind(df, readRDS(
                    file.path(plots_dir_all, sample_name, "umap_plots_df", 
                              paste0("df_", k, ".rds"))))
                }
                # plots list
                k_plot_list[[paste0("k_", k)]] <- readRDS(
                  file.path(plots_dir_all, sample_name, "umap_plots_df", 
                            paste0("umap_", k, ".rds")))
                # k list
                k_list[[paste0("k_", k)]] <- readRDS(
                  file.path(plots_dir_all, sample_name, "umap_plots_df", 
                            paste0("k_", k, ".rds")))
                
                setTxtProgressBar(pb,k)
              }
              
              saveRDS(k_list, file.path(plots_dir, "k_list.rds"))
              write.csv(table(unlist(k_list)) %>% as.data.frame() %>% 
                          arrange(-Freq), 
                        file = file.path(plots_dir, "k_list.csv"),
                        quote = F, row.names = F)
              
              ggplot(data.frame(k = unlist(k_list)), aes(x = k)) +
                geom_histogram(bins = 30, fill = "dodgerblue", color = "white") +
                theme_bw()
              ggsave(file.path(plots_dir, "k_hist.jpeg"),
                     width = 8, height = 5,
                     dpi = 200)
              
              k_order <- names(unlist(k_list) %>% table() %>% sort(decreasing = T)) %>% 
                as.numeric()
              list_values <- unlist(k_list)
              ordered_names <- character(0)
              for (v in k_order) {
                matches <- names(list_values)[list_values == v]
                new_matches <- setdiff(matches, ordered_names)
                ordered_names <- c(ordered_names, new_matches)
              }
              cowplot::plot_grid(plotlist = k_plot_list[ordered_names],
                                 ncol = 15)
              ggsave(filename = file.path(plots_dir, "k_umaps.jpeg"),
                     bg = "white",
                     width = 65, height = 30,
                     dpi = 120,
                     limitsize = F)
              
              cat("\n")
              print("DF manipulations")
              print(colnames(df))
              binary_df_cl <- df %>%
                select(-sample) %>%
                pivot_wider(names_from = run, values_from = is_doublet)
              
              binary_df_cl <- binary_df_cl %>% select(-cell)
              n_runs <- ncol(binary_df_cl)
              intersection_mat <- matrix(NA, nrow = n_runs, ncol = n_runs)
              colnames(intersection_mat) <- rownames(intersection_mat) <- colnames(binary_df_cl)
              for (n in 1:n_runs) {
                for (j in 1:n_runs) {
                  intersection_mat[n, j] <- sum(binary_df_cl[, n] & binary_df_cl[, j])
                }
              }
              min_val <- min(intersection_mat[lower.tri(intersection_mat) | upper.tri(intersection_mat)])
              max_val <- max(intersection_mat[lower.tri(intersection_mat) | upper.tri(intersection_mat)])
              
              print("..plot heatmap")
              print(Sys.time())
              
              tryCatch({
                pheatmap(intersection_mat,
                         main = sprintf("Shared Doublets [%s] | dbls: %s–%s | dbl range %s - %s\ntop pK = %s", 
                                        sample_name,
                                        min_val, max_val,
                                        min(colSums(binary_df_cl)), max(colSums(binary_df_cl)),
                                        paste(names((unlist(k_list) %>% table() %>% sort(decreasing = T)))[c(1,2)],
                                              collapse = "/")
                         ),
                         display_numbers = intersection_mat,
                         cluster_rows = T,
                         cluster_cols = T,
                         # scale = "row",
                         fontsize = 20,
                         fontsize_row = 7,
                         fontsize_col = 7,
                         fontsize_number = 6,
                         number_format = "%.f",
                         number_color = "black",
                         color = colorRampPalette(c("white", "red"))(100),
                         filename = file.path(plots_dir, "DF_consistency.jpeg"),
                         width = 30,
                         height = 25)},
                error=function(e) {message(sprintf("Failed to generate pheatmap for sample %s: %s", sample_name, e$message))}
              )
              
              print("DONE!")
              print(Sys.time())
                                        
                                        
}
stopCluster(cl)


print("DONE!")
print(Sys.time())
