setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(DoubletFinder)
library(scDblFinder)
library(dplyr)
library(Seurat)
library(ggplot2)
library(scCustomize)
library(parallel)
library(doParallel)
library(tidyr)
library(pheatmap)

set.seed(22)

print(Sys.time())

# Prep ----

## colors ----
ggplotColours <- function(n = 6, h = c(0, 360) + 15){
  if ((diff(h) %% 360) < 1) h[2] <- h[2] - 360/n
  hcl(h = (seq(h[1], h[2], length = n)), c = 100, l = 65)
}
color_list <- ggplotColours(n=3)
colors <- c(RColorBrewer::brewer.pal(n = 8, "Set2")[-7],
            RColorBrewer::brewer.pal(n = 8, "Accent")[-4],
            RColorBrewer::brewer.pal(n = 8, "Set1")[-6], rainbow(31))[-c(16,19)]

## dirs ---- 
e <- new.env()
source("local_paths.R", local = e)

plots_dir_all <- e$step2_plots_dir_all
dir.create(plots_dir_all, recursive = T)
plots_dir_all_scdbl <- e$step2_plots_dir_all_scdbl
dir.create(plots_dir_all_scdbl, recursive = T)
dbl_consensus <- e$step2_dbl_consensus
dir.create(dbl_consensus, recursive = T)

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

### DoubletFinder pk values (from Step1)
pKs <- c(
  `BTBR_ctrl_11` = 0.005,
  `BTBR_ctrl_9` = 0.005,
  `BTBR_exp_10` = 0.005,
  `BTBR_exp_12` = 0.005, 
  `C57Bl_ctrl_5` = 0.005, 
  `C57Bl_ctrl_6` = 0.005,
  `C57Bl_exp_13` = 0.01,
  `C57Bl_exp_7` = 0.005,
  `C57Bl_exp_8` = 0.005,
  `CA_aggr_CR7_default` = 0.005,
  `E1A_aggr_CR7_default` = 0.005,
  `E2A_exc7k_incintr` = 0.01
)

### sex genes
sexX.genes <- c("Xist", "Tsix")
sexY.genes <- c("Eif2s3y", "Ddx3y", "Uty", "Kdm5d")
sex.genes <- c(sexX.genes, sexY.genes)


# Doublets identification ----

ncores <- min(length(dirs), 32)
cl <- makeCluster(ncores)
registerDoParallel(cl)

result <- foreach(i = 1:length(dirs), .combine = c,
                  .packages = c("dplyr", "Seurat", "ggplot2", "scCustomize", "DoubletFinder", "scDblFinder")) %dopar% {
                    
        folder <- dirs[i]
        print(paste0("Processing sample ", folder))
        print(Sys.time())
        
        sample_name <- gsub("_aggr.*", "", folder)
        sample_name <- gsub("_exc.*", "", folder)
        if (sample_name %in% c("CA", "E1A", "E2A")) {
          sample_name <- paste0("C57Bl_", sample_name)
        }
        print(sprintf("Sample: %s", sample_name))
        
        plots_dir <- file.path(plots_dir_all, sample_name)
        dir.create(plots_dir, recursive = T)
        
        plots_dir_scdbl <- file.path(plots_dir_all_scdbl, sample_name)
        dir.create(plots_dir_scdbl, recursive = T)
        
        data_path <- sprintf("%s/%s/cellbender/%s", dir_cb, folder, params[folder])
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
        VlnPlot(data, c("percent.hb", "percent.mt"),
                group.by = "orig.ident", alpha = 0.2)
        ggsave(filename = file.path(plots_dir, "vln_mt_hb_before.jpeg"),
               width = 7, height = 4.5)
        
        # ---------
        # scDblFinder
        sce_cl <- scDblFinder(GetAssayData(data, 
                                           assay = "RNA",
                                           layer = "counts"),
                              cluster = TRUE)
        data <- AddMetaData(data, metadata = setNames(sce_cl@colData@listData[["scDblFinder.cluster"]],
                                                      sce_cl@colData@rownames),
                            col.name = "sce_cl")
        scdbl_cl <- data.frame(
          cell = sce_cl@colData@rownames,
          score_cl = sce_cl$scDblFinder.score,
          class_cl = sce_cl$scDblFinder.class
        )
        
        # ---------
        
        # subset by mt and hb
        data <- subset(data, percent.mt < 10 & percent.hb < 1)
        
        VlnPlot(data, c("percent.hb", "percent.mt"),
                group.by = "orig.ident", alpha = 0.2)
        ggsave(filename = file.path(plots_dir, "vln_mt_hb_after.jpeg"),
               width = 7, height = 4.5)
        
        data <- NormalizeData(data, assay = "RNA")
        data <- ScaleData(data, assay = "RNA")
        data <- FindVariableFeatures(data, assay = "RNA", nfeatures = 3000)
        
        data <- RunPCA(data, npcs = 50); ElbowPlot(data, ndims = 50)
        data <- RunUMAP(data, dims = 1:20)
        data <- FindNeighbors(object = data, dims = 1:20)
        data <- FindClusters(object = data, resolution = res_list[[folder]])
        
        DefaultAssay(data) <- "RNA"
        genes <- c(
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
          "Cga",
          "Ttr", "Ecrg4"
        )
        
        FeaturePlot(data, features = genes,
                    cols = c("grey90", "firebrick2"),
                    ncol = 5, order = T, pt.size = 0.1)
        ggsave(filename = file.path(plots_dir, sprintf("markers_%s.jpeg", sample_name)),
               dpi = 400, width = 22, height = 12)
        
        
        res_select <- paste0("RNA_snn_res.", res_list[[folder]])
        print(res_select)
        
        DimPlot(object = data,
                group.by = res_select,
                reduction = "umap",
                cols = colors[-c(8,10)],
                label = T, label.size = 5,
                pt.size = 0.5)
        ggsave(filename = file.path(plots_dir, paste0(sample_name, "_umap", ".jpeg")),
               dpi = 600, bg = "white",
               width = 7, height = 5)
        
        FeaturePlot(data, features = c("percent.mt", "nFeature_RNA", "nCount_RNA"),
                    cols = c("grey90", "firebrick2"),
                    ncol = 3, order = T, pt.size = 0.1)
        ggsave(filename = file.path(plots_dir, sprintf("qc_%s.jpeg", sample_name)),
               dpi = 400, width = 14, height = 4)
        
        #########################
        #     DOUBLET FINDER    #
        #########################
        
        print("Start DoubletFinder")
        
        ## pK Identification (no ground-truth) ---------
        
        options(future.globals.maxSize = 800*1024^2)
        
        sweep.res.list <- paramSweep(data,
                                     num.cores = 6,
                                     PCs = 1:20,
                                     sct = F)
        
        sweep.stats <- summarizeSweep(sweep.res.list,
                                      GT = FALSE)
        
        bcmvn <- find.pK(sweep.stats)
        jpeg(file.path(plots_dir, paste0("pK", ".jpeg")),
             width = 2500, height = 1300, quality = 100, res = 200)
        x <- plot(x = bcmvn$ParamID, y = bcmvn$BCmetric, pch = 16,
                  col = "#41b6c4", cex = 0.75)
        text(bcmvn$ParamID, bcmvn$BCmetric, labels=bcmvn$pK)
        x <- lines(x = bcmvn$ParamID, y = bcmvn$BCmetric, col = "#41b6c4")
        dev.off()
        
        pK <- bcmvn[which(max(bcmvn$BCmetric) == bcmvn$BCmetric), 2] %>%
          as.character %>%
          as.numeric; pK
        
        print(paste0("In this run estimated pK is ", pK))
        pK <- pKs[[folder]]
        print(paste0("Manually selected pk is ", pK))
        print("Proceeding with manuall selection...")
        
        ## Homotypic Doublet Proportion Estimate ---------
        
        annotations <- data@meta.data[, res_select]
        homotypic.prop <- modelHomotypic(annotations)
        
        multi_rate <- predict(model,
                              data.frame(cells_recovered = length(Cells(data))))
        
        jpeg(file.path(plots_dir, paste0("multi_rate", ".jpeg")),
             width = 2500, height = 1300, quality = 100, res = 200)
        plot(x = cells_recovered, y = multiplet_rate,
             pch = 16,
             col = "#41b6c4", cex = 0.75)
        lines(x = cells_recovered, y = multiplet_rate, col = "#41b6c4")
        points(x = length(Cells(data)), y = multi_rate,
               cex = 1, pch = 16, col = "red")
        text(cells_recovered, multiplet_rate - 0.2, labels=multiplet_rate)
        text(length(Cells(data)), multi_rate + 0.3, labels = round(multi_rate,2), col = "red")
        dev.off()
        
        mr <- round(multi_rate,2) / 100; mr
        nExp_poi <- round( mr * nrow(data@meta.data) )
        nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
        
        ## Run DoubletFinder with varying classification stringencies ---------
        
        data <- doubletFinder(data,
                              PCs = 1:20,
                              pN = 0.25, 
                              pK = pK,
                              nExp = nExp_poi,
                              sct = F)
        
        pANN_name <- grep("pANN", names(data@meta.data), value = T); pANN_name
        data <- doubletFinder(data,
                              PCs = 1:20,
                              pN = 0.25,
                              pK = pK,
                              nExp = nExp_poi.adj,
                              reuse.pANN = pANN_name,
                              sct = F)
        
        
        ###################################
        # Save results
        
        DF_name1 <- grep("DF.classifications",
                         names(data@meta.data),
                         value = T)[1]; DF_name1
        DF_name2 <- grep("DF.classifications",
                         names(data@meta.data),
                         value = T)[2]; DF_name2
        
        DimPlot(data,
                label = F,
                reduction = "umap",
                group.by = DF_name1)
        
        DimPlot(data,
                label = F,
                reduction = "umap",
                group.by = DF_name2)
        
        high_of_low <- (data@meta.data[, grep("^DF\\.classifications",
                                              names(data@meta.data),
                                              value = T)] == "Singlet")+0
        
        data@meta.data[high_of_low[, 1] + high_of_low[, 2] == 2,
                       "DF_hi.lo"] <- "Singlet"
        
        data@meta.data[high_of_low[, 1] + high_of_low[, 2] == 1,
                       "DF_hi.lo"] <- "Doublet_lo"
        
        data@meta.data[high_of_low[, 1] + high_of_low[, 2] == 0,
                       "DF_hi.lo"] <- "Doublet_hi"
        
        
        DimPlot(data,
                label = F, pt.size = 0.5,
                reduction = "umap",
                group.by = "DF_hi.lo")
        
        singlet_cells <- rownames(data@meta.data)[
          grepl(data$DF_hi.lo, pattern = "Singlet")]
        doublets_hi_cells <- rownames(data@meta.data)[
          grepl(data$DF_hi.lo, pattern = "Doublet_hi")]
        doublets_cells <- rownames(data@meta.data)[
          grepl(data$DF_hi.lo, pattern = "Doublet")]
        singlets_doublets_lo_cells <- rownames(data@meta.data)[
          grepl(data$DF_hi.lo, pattern = "Singlet|Doublet_lo")]
        
        length(singlet_cells)
        
        print(table(data@meta.data$DF_hi.lo))
        
        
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
          ggtitle(txt)
        ggsave(filename = file.path(plots_dir, paste0("umap_doublets", ".jpeg")),
               dpi = 600, bg = "white",
               width = 8, height = 6)
        
        
        
        # Filter out Choroid plexus based on expression of marker genes
        # sample specific thresholds
        
        print("Filter out Choroid plexus")
        res <- paste0("RNA_snn_res.", res_list[[folder]])
        Idents(data) <- res
        
        ttr <- AverageExpression(data, assays = "RNA",
                                 group.by = res)[[1]]["Ttr", ] %>%
          sort(decreasing = T)
        folr <- AverageExpression(data, assays = "RNA",
                                  group.by = res)[[1]]["Folr1", ] %>%
          sort(decreasing = T)
        cluster_rm <- union(names(which.max(ttr)),
                            names(folr)[c(1:2)])
        
        if (folder == "CA_aggr_CR7_default") {
          cluster_rm <- union(names(ttr)[1:2],
                              names(folr)[c(1:3)])
        }
        
        cells_rm <- rownames(
          FetchData(data, res) %>%
            filter(!!as.symbol(res) %in% cluster_rm))
        
        p1 <- DimPlot(data, group.by = res,
                      pt.size = 0.1,
                      label = T) + NoLegend()
        p2 <- FeaturePlot(data,
                          features = c("Ttr", "Folr1", "Clic6", "Kl", "Ecrg4"),
                          cols = c("grey85", "firebrick2"),
                          pt.size = 0.1, order = T, ncol = 3)
        p3 <- DimPlot(data, cells.highlight = WhichCells(data, idents = cluster_rm)) +
          ggtitle(paste0("Remove cluster ", paste0(cluster_rm, collapse = "/"))) + NoLegend()
        
        if (folder == "C57Bl_exp_7" | folder == "E1A_aggr_CR7_default") {
          ttr <- GetAssayData(data, assay = "RNA", layer = "data")["Ttr", ,drop = F] %>%
            as.data.frame() %>% t() %>% as.data.frame() %>%
            tibble::rownames_to_column("cell") %>%
            filter(Ttr > quantile(Ttr, 0.995) & Ttr > 1)
          
          folr_cl_rm <- ifelse(folder == "C57Bl_exp_7", 
                               names(folr)[2],
                               names(folr)[1])
          folr_cl <- FetchData(data, res)
          colnames(folr_cl) <- "res"
          folr_cl <- folr_cl %>% 
            tibble::rownames_to_column("cell") %>% 
            filter(res %in% folr_cl_rm)
          cells_rm <- union(ttr$cell, folr_cl$cell)
          p3 <- DimPlot(data, cells.highlight = cells_rm,
                        pt.size = 0.1, sizes.highlight = 0.1) + NoLegend() +
            ggtitle(paste0("Ttr > q0.995 [Ttr>1] & cl= ", folr_cl_rm))
        }
        
        cowplot::plot_grid(p1, p2, p3,
                           nrow = 1,
                           rel_widths = c(1, 1.7, 1))
        ggsave(filename = file.path(plots_dir, paste0("remove_cells", ".jpeg")),
               dpi = 600, bg = "white",
               width = 20, height = 6)
        
        # subset data
        if (sample_name != "C57Bl_E2A") {
          print(sprintf("... %s cells", length(cells_rm)))
          data <- subset(data, cells = cells_rm, invert = T)
          txt <- paste0(gsub("Doublet_", "Dbl_", names(table(data@meta.data$DF_hi.lo))), ": ",
                        table(data@meta.data$DF_hi.lo), collapse = " / ")
          DimPlot(data,
                  label = F, pt.size = 0.7,
                  order = T,
                  cols = rev(color_list),
                  reduction = "umap",
                  group.by = "DF_hi.lo") +
            ggtitle(txt)
          ggsave(filename = file.path(plots_dir, paste0("umap_doublets_filtered", ".jpeg")),
                 dpi = 600, bg = "white",
                 width = 8, height = 6)
        }
        
        data.table::fwrite(GetAssayData(subset(data, DF_hi.lo != "Doublet_hi"),
                                        assay = "RNA", layer = "counts") %>%
                             as.data.frame(),
                           quote = F, row.names = T,
                           file = file.path(plots_dir, "corrected_filt_counts.tsv"))
        
        write.table(data@meta.data,
                    row.names = T,
                    file = file.path(plots_dir, "meta.tsv"))
        
        write.table(singlet_cells,
                    row.names = F,
                    file = file.path(plots_dir, "singlets.tsv"))
        
        write.table(doublets_hi_cells,
                    row.names = F,
                    file = file.path(plots_dir, "doublets_hi.tsv"))
        
        write.table(doublets_cells,
                    row.names = F,
                    file = file.path(plots_dir, "doublets.tsv"))
        
        write.table(singlets_doublets_lo_cells,
                    row.names = F,
                    file = file.path(plots_dir, "singlets_doublets_lo.tsv"))
        
        high_of_low <- as.data.frame(high_of_low)
        high_of_low$d_to_s <- ifelse(high_of_low[, which(colnames(high_of_low) == DF_name1)] == 0 & high_of_low[,  which(colnames(high_of_low) == DF_name2)] == 1, 1, 0)
        high_of_low$s_to_d <- ifelse(high_of_low[,  which(colnames(high_of_low) == DF_name1)] == 1 & high_of_low[,  which(colnames(high_of_low) == DF_name2)] == 0, 1, 0)
        print(colSums(high_of_low))
        
        
        # ---------
        # scDbl results (plot and save)
        
        data_scdbl <- AddMetaData(data, scdbl_cl %>% 
                                    filter(cell %in% Cells(data)) %>% 
                                    merge(data@meta.data %>% tibble::rownames_to_column("cell"),
                                          by = "cell", all = T) %>% 
                                    tibble::column_to_rownames("cell"))
        
        # scdbl internal clusters
        cluster_name <- "class_cl"
        score_name <- "score_cl"
        title <- "internal clustering"
        
        p <- scdbl_viz(data_scdbl = data_scdbl,
                       cluster_name = cluster_name,
                       score_name = score_name,
                       title = title); p
        ggsave(filename = file.path(plots_dir_scdbl, 
                                    paste0("internalClusters", ".jpeg")),
               dpi = 400, bg = "white",
               width = 10, height = 12)
        
        p1 <- DimPlot(data,
                      label = F, pt.size = 0.4,
                      order = T,
                      cols = rev(color_list),
                      reduction = "umap",
                      group.by = "DF_hi.lo") +
          ggtitle(paste0("[DF] ", txt))
        
        txt2 <- paste0(names(table(data_scdbl@meta.data$class_cl)), ": ",
                       table(data_scdbl@meta.data$class_cl), collapse = " / ")
        p2 <- DimPlot(data_scdbl,
                      label = F, pt.size = 0.4,
                      order = T,
                      cols = rev(color_list)[c(1,3)],
                      reduction = "umap",
                      group.by = "class_cl") +
          ggtitle(paste0("[scDbl] ", txt2)); p2
        
        p3 <- FeaturePlot(data, "Tmem130",
                          cols = c("grey85", "firebrick2"),
                          pt.size = 0.1, order = T)
        
        # -----
        # Both 
        
        data_scdbl$doublet_intersect <- factor(ifelse(data_scdbl$DF_hi.lo == "Doublet_hi" &
                                                        data_scdbl$class_cl == "doublet",
                                                      "doublet",
                                                      "singlet"),
                                               levels = c("singlet", "doublet"))
        
        txt3 <- paste0(names(table(data_scdbl@meta.data$doublet_intersect)), ": ",
                       table(data_scdbl@meta.data$doublet_intersect), collapse = " / ")
        p4 <- DimPlot(data_scdbl,
                      label = F, pt.size = 0.4,
                      order = T,
                      cols = rev(color_list)[c(1,3)],
                      reduction = "umap",
                      group.by = "doublet_intersect") +
          ggtitle(paste0("[Both] ", txt3)); p4
        
        cowplot::plot_grid(p3, p1, p2, p4, nrow = 1, rel_widths = c(0.9, 1.1, 1, 1))
        ggsave(filename = file.path(plots_dir_scdbl, 
                                    paste0("compare_methods", ".jpeg")),
               dpi = 400, bg = "white",
               width = 23, height = 4.7)
        
        ggsave(filename = file.path(, 
                                    paste0(sample_name, ".jpeg")),
               dpi = 300, bg = "white",
               width = 23, height = 4.7)
        
        data.table::fwrite(GetAssayData(subset(data_scdbl, class_cl != "doublet"),
                                        assay = "RNA", layer = "counts") %>%
                             as.data.frame(),
                           quote = F, row.names = T,
                           file = file.path(plots_dir_scdbl, "corrected_filt_counts.tsv"))
        
        dir.create(file.path(dbl_consensus,
                             sample_name))
        data.table::fwrite(GetAssayData(subset(data_scdbl, class_cl != "doublet" & DF_hi.lo != "Doublet_hi"),
                                        assay = "RNA", layer = "counts") %>%
                             as.data.frame(),
                           quote = F, row.names = T,
                           file = file.path(plots_dir_scdbl, "DF_scDbl_corrected_filt_counts.tsv"))
        data.table::fwrite(GetAssayData(subset(data_scdbl, class_cl != "doublet" & DF_hi.lo != "Doublet_hi"),
                                        assay = "RNA", layer = "counts") %>%
                             as.data.frame(),
                           quote = F, row.names = T,
                           file = file.path(file.path(dbl_consensus,
                                                      sample_name), "DF_scDbl_corrected_filt_counts.tsv"))
        
        
        
        # ---------
        
        print("Done!")
        print(Sys.time())
        print("-------------------------")
        cat("\n\n")
                    
}

print("END")
print(Sys.time())