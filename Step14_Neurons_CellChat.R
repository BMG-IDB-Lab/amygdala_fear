# Pipeline for cell communication analysis
# Same pipeline was used to determine sex-specififc differences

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
plots_dir <- file.path(e$step14_plots_dir, ct)
dir_cc <- file.path(plots_dir, "cellchat_broad_subset")
dir_ct <- e$step7_dir_ct

## data
data <- readRDS(file.path(e$step7_dir_data,
                          sprintf("%s.rds", ct)))

## add metadata
new_ident <- readRDS(file.path(dir_ct, "anno_broad.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno_broad")
new_ident <- readRDS(file.path(dir_ct, "anno.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno")

## subset
id <- c("CGE-derived", "MGE-derived", "CEAm", "CEAc.l","CEAc.l_act",
        "IA",
        "LA", "BA")
data <- subset(data, anno_broad %in% id)


# CellChat ----

db <- c("whole")

colors <- colors[1:length(levels(data$anno_broad))]
names(colors) <- levels(data$anno_broad)

# for sex specific interactions
# data$strain_condition_sex <- 
#   paste0(data$strain_condition, "_",
#          data$sex_predicted)
# data_list <- SplitObject(data, split.by = "strain_condition_sex")
# data_list <- data_list[!grepl("undefined", names(data_list))]

data_list <- SplitObject(data, split.by = "strain_condition") 
res <- res_select
for (i in 1:length(data_list)) {
  data_list[[i]] <- NormalizeData(data_list[[i]], assay = "RNA")
  Idents(data_list[[i]]) <- res
  print(DimPlot(data_list[[i]], label = T) + ggtitle(names(data_list[i])))
}

# "Secreted Signaling" "ECM-Receptor" "Cell-Cell Contact" "Non-protein Signaling"
CellChatDB <- CellChatDB.mouse
if (db == "whole") {
  CellChatDB.use <- CellChatDB
} else {
  CellChatDB.use <- subsetDB(CellChatDB, search = db)
}

ncores <- 8
cl <- makeCluster(ncores)
registerDoParallel(cl)
cellchat_list <- foreach(i = 1:length(data_list), .combine = c,
                         .packages = c("dplyr", "Seurat", "CellChat", "tidyr")) %dopar% {

               data.input <- GetAssayData(data_list[[i]], assay = "RNA", slot = "data")
               meta <- data_list[[i]]@meta.data[, c(res, "sample"), drop = F]
               colnames(meta) <- c("labels", "samples")
               meta$samples <- factor(meta$samples, levels = unique(meta$sample))

               meta$labels = droplevels(meta$labels, exclude = setdiff(levels(meta$labels),
                                                                       unique(meta$labels)))

               cellchat_i <- createCellChat(object = data.input, meta = meta, group.by = "labels")

               cellchat_i <- addMeta(cellchat_i, meta = meta)
               cellchat_i <- setIdent(cellchat_i, ident.use = "labels") 
               groupSize <- as.numeric(table(cellchat_i@idents))

               cellchat_i@DB <- CellChatDB.use

               cellchat_i <- subsetData(cellchat_i) 

               cellchat_i <- identifyOverExpressedGenes(cellchat_i,
                                                        thresh.pc = 0.1,
                                                        thresh.fc = 0.1,
                                                        min.cells = 5)
               cellchat_i <- identifyOverExpressedInteractions(cellchat_i)

               cellchat_i <- computeCommunProb(cellchat_i)
               cellchat_i <- filterCommunication(cellchat_i,
                                                 min.cells = 5)

               cellchat_i <- computeCommunProbPathway(cellchat_i)

               cellchat_i <- aggregateNet(cellchat_i)

               cellchat_i <- netAnalysis_computeCentrality(cellchat_i, slot.name = "netP")

               setNames(list(cellchat_i),
                        names(data_list)[i])

}
stopCluster(cl)

saveRDS(cellchat_list, file = file.path(dir_cc, "cellchat_list_subset.rds"))

# Merge ----
cellchat_list <- readRDS(file.path(file.path(plots_dir, "cellchat_broad_subset"), 
                                   "cellchat_list_subset.rds"))
cellchat <- mergeCellChat(cellchat_list, add.names = names(cellchat_list))


# Heatmaps ----

i <- 1
pathway.union <- Reduce(union,list(cellchat_list[[i]]@LR[["LRsig"]][["pathway_name"]],
                                   cellchat_list[[i+1]]@LR[["LRsig"]][["pathway_name"]],
                                   cellchat_list[[i+2]]@LR[["LRsig"]][["pathway_name"]],
                                   cellchat_list[[i+3]]@LR[["LRsig"]][["pathway_name"]]))
pathway_groups <- list(
  "Growth Factors" = c(
    "TGFb", "BMP", 
    "GDNF", "ACTIVIN", "WNT", "ncWNT",
    "EGF", "NRG", "FGF", "IGF", "PTN", "KIT", "NT", "MIF", "GPR", "GAS", "GRN"
  ),
  "Neuropeptides" = c(
    "CCK", "NPY", "OPIOID", "SOMATOSTATIN", "TAC", "PACAP", "VIP", "CRH", "NTS",
    "UCN" # new
  ),
  "Adhesion" = c(
    "CADM", "CDH", "CNTN", "EPHA", "EPHB", "JAM", "L1CAM", "NCAM",
    "NECTIN", "NEGR", "NGL", "NRXN", "PTPR", "PTPRM", "THY1", "PCDH",
    "ADGRB", "ADGRG", "ADGRL", "APP", "MPZ",
    "CX3C" # new
  ),
  "Axon Guidance" = c(
    "SEMA3", "SEMA4", "SEMA5", "SEMA6", "SEMA7", "SLIT", "SLITRK",
    "Netrin", "FLRT", "UNC5", "RELN"
  ),
  "Neurotransmitters" = c(
    "5-HT", "Ach", "GABA-A", "GABA-B", "Glycine", "Adenosine",
    "Adrenaline", "Noradrenaline", "Glutamate"
  ),
  "Monoamines/EC" = c(
    "Dopamine", "SerotoninDopamin", "2-AG"
  ),
  "Lipids" = c(
    "Cholesterol", "CypA", 
    "DHEA"
  ),
  "ECM" = c(
    "TENASCIN", "NPNT", "COLLAGEN", "LAMININ", "THBS"
  ),
  "Metabolic" = c(
    "Testosterone", "IFN-I", "RESISTIN", "NPR2", "ENHO", "TULP", # "FN1", 
    "CD39", "CD6",
    "MHC-II", "ANGPT", 
    "VISFATIN", "PTH",
    "AGRN" 
  )
)

pathways_df <- Reduce(rbind, lapply(names(pathway_groups), function(x) {
  data.frame(pathway_name = pathway_groups[[x]],
             pathway_name_upd = x)
}))


## Outgoing ----

i = 1
pathway.union <- Reduce(union,list(cellchat_list[[i]]@netP$pathways, cellchat_list[[i+1]]@netP$pathways,
                                   cellchat_list[[i+2]]@netP$pathways, cellchat_list[[i+3]]@netP$pathways))
ht1 = netAnalysis_signalingRole_heatmap_my(cellchat_list[[i]], pattern = "outgoing", signaling = pathway.union, 
                                           cluster.rows = T, cluster.cols = F,
                                           color.heatmap = "YlGnBu",
                                           title = names(cellchat_list)[i], width = 6, height = 16)
ht2 = netAnalysis_signalingRole_heatmap_my(cellchat_list[[i+1]], pattern = "outgoing", signaling = pathway.union,
                                           cluster.rows = T, cluster.cols = F,
                                           color.heatmap = "YlGnBu",
                                           title = names(cellchat_list)[i+1], width = 6, height = 16)
ht3 = netAnalysis_signalingRole_heatmap_my(cellchat_list[[i+2]], pattern = "outgoing", signaling = pathway.union, 
                                           cluster.rows = T, cluster.cols = F,
                                           color.heatmap = "YlGnBu",
                                           title = names(cellchat_list)[i+2], width = 6, height = 16)
ht4 = netAnalysis_signalingRole_heatmap_my(cellchat_list[[i+3]], pattern = "outgoing", signaling = pathway.union,
                                           cluster.rows = T, cluster.cols = F,
                                           color.heatmap = "YlGnBu",
                                           title = names(cellchat_list)[i+3], width = 6, height = 16)


scale_max <- Reduce(cbind,
                    list(
                      data.frame(var = apply(ht1$mat.ori, 1, max)) %>% 
                        `colnames<-`(names(cellchat_list)[1]),
                      data.frame(var = apply(ht2$mat.ori, 1, max)) %>% 
                        `colnames<-`(names(cellchat_list)[2]),
                      data.frame(var = apply(ht3$mat.ori, 1, max)) %>% 
                        `colnames<-`(names(cellchat_list)[3]),
                      data.frame(var = apply(ht4$mat.ori, 1, max)) %>% 
                        `colnames<-`(names(cellchat_list)[4])
                    )) %>% 
  apply(., 1, max)

i = 1
pathway.union <- Reduce(union,list(cellchat_list[[i]]@netP$pathways, cellchat_list[[i+1]]@netP$pathways,
                                   cellchat_list[[i+2]]@netP$pathways, cellchat_list[[i+3]]@netP$pathways))
ht1 = netAnalysis_signalingRole_heatmap_myScale(cellchat_list[[i]], pattern = "outgoing", signaling = pathway.union, 
                                                cluster.rows = T, cluster.cols = F,
                                                scale.max = scale_max,
                                                color.heatmap = "YlGnBu",
                                                title = names(cellchat_list)[i], width = 6, height = 10)
ht2 = netAnalysis_signalingRole_heatmap_myScale(cellchat_list[[i+1]], pattern = "outgoing", signaling = pathway.union,
                                                cluster.rows = T, cluster.cols = F,
                                                scale.max = scale_max,
                                                color.heatmap = "YlGnBu",
                                                title = names(cellchat_list)[i+1], width = 6, height = 10)
ht3 = netAnalysis_signalingRole_heatmap_myScale(cellchat_list[[i+2]], pattern = "outgoing", signaling = pathway.union, 
                                                cluster.rows = T, cluster.cols = F,
                                                scale.max = scale_max,
                                                color.heatmap = "YlGnBu",
                                                title = names(cellchat_list)[i+2], width = 6, height = 10)
ht4 = netAnalysis_signalingRole_heatmap_myScale(cellchat_list[[i+3]], pattern = "outgoing", signaling = pathway.union,
                                                cluster.rows = T, cluster.cols = F,
                                                scale.max = scale_max,
                                                color.heatmap = "YlGnBu",
                                                title = names(cellchat_list)[i+3], width = 6, height = 10)
ht3$ht + ht4$ht + ht1$ht + ht2$ht

mats <- list(
  ht1 = ht1$mat,
  ht2 = ht2$mat,
  ht3 = ht3$mat,
  ht4 = ht4$mat
)

# pathway list
pathways_df <- bind_rows(lapply(names(pathway_groups), function(g)
  data.frame(p = pathway_groups[[g]], group = g)
))
pathways_df <- pathways_df %>% filter(p %in% rownames(mats[[1]]))
pathways_df$group <- factor(pathways_df$group,
                            levels = c(
                              "Neurotransmitters", "Neuropeptides", "Monoamines/EC",
                              "Adhesion", "Axon Guidance", "Growth Factors",
                              "ECM", "Lipids", "Metabolic"
                            ))
row_groups <- setNames(pathways_df$group, pathways_df$p)

mat4 <- mats$ht4[pathways_df$p, ]
ht_ref <- Heatmap(
  mat4,
  row_split = row_groups,
  cluster_rows = TRUE, cluster_columns = FALSE,
  cluster_row_slices = FALSE
)
ht_ref <- draw(ht_ref)
row_ord <- unlist(row_order(ht_ref))
row_ord <- rownames(mat4)[row_ord]

row_groups_ord <- row_groups[row_ord]
group_cols <- setNames(
  RColorBrewer::brewer.pal(length(unique(row_groups_ord)), "Set3"),
  unique(row_groups_ord)
)
row_ha <- rowAnnotation(
  Group = row_groups_ord,
  col = list(Group = group_cols),
  show_annotation_name = FALSE,
  simple_anno_size = grid::unit(0.1, "cm")
)

split_df <- row_groups_ord %>% as.data.frame()
colnames(split_df) <- "Group"

color.use <- c(
  "CGE-derived" = wesanderson::wes_palette("Rushmore1")[c(1)],
  "MGE-derived" = wesanderson::wes_palette("Royal2")[3],
  "CEAm" = wesanderson::wes_palette("Royal2")[2],
  "CEAc.l" = wesanderson::wes_palette("AsteroidCity1", 13, type = "continuous")[2],
  "CEAc.l_act" = wesanderson::wes_palette("AsteroidCity1", 5, type = "continuous")[3],
  "IA" = wesanderson::wes_palette("AsteroidCity1", 20, type = "continuous")[8],
  "LA" = wesanderson::wes_palette("GrandBudapest1")[2],
  "BA" = wesanderson::wes_palette("GrandBudapest2")[2]
)

bot <- data.frame(group = colnames(mat4)); rownames(bot) <- colnames(mat4)
bottom_anno <- HeatmapAnnotation(df = bot, col = list(group = color.use),
                                 which = "column",
                                 show_legend = TRUE, show_annotation_name = FALSE,
                                 simple_anno_size = grid::unit(0.2, "cm"),
                                 annotation_legend_param = list(
                                   group = list(
                                     at = colnames(mat4),
                                     title = "Cell type", 
                                     ncol = 4
                                   )))


plot_ht_simple <- function(mat, title = "plot_title") {
  Heatmap(
    mat[row_ord,],
    width = unit(width, "cm"), height = unit(height, "cm"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_names_side = "left",
    bottom_annotation = bottom_anno,
    column_names_rot = 35, 
    column_names_gp = gpar(fontsize = 4.5, fontface = "bold"),
    split = split_df, 
    column_title = title, column_title_gp = gpar(fontsize = 9, fontface = "bold"),
    col = grDevices::colorRampPalette((RColorBrewer::brewer.pal(n = 9, name = "YlGnBu")))(100),
    na_col = "white"
  )
}

width = 1.8
height = 17

jpeg(filename = file.path(dir_cc, "sign_patterns_out_diff_all4_scale.jpeg"),
     width = 27, height = 21, units = "cm", res = 600)
draw(
  plot_ht(mats$ht3, "C57Bl (ctrl)") +
    plot_ht_simple(mats$ht4, "C57Bl (exp)") +
    plot_ht_simple(mats$ht1, "BTBR (ctrl)") +
    plot_ht_simple(mats$ht2, "BTBR (exp)")
)
dev.off()


## Incoming ----

i = 1
pathway.union <- Reduce(union,list(cellchat_list[[i]]@netP$pathways, cellchat_list[[i+1]]@netP$pathways,
                                   cellchat_list[[i+2]]@netP$pathways, cellchat_list[[i+3]]@netP$pathways))
ht1 = netAnalysis_signalingRole_heatmap_my(cellchat_list[[i]], pattern = "incoming", signaling = pathway.union, 
                                           cluster.rows = T, cluster.cols = F,
                                           color.heatmap = "OrRd",
                                           title = names(cellchat_list)[i], width = 6, height = 16)
ht2 = netAnalysis_signalingRole_heatmap_my(cellchat_list[[i+1]], pattern = "incoming", signaling = pathway.union,
                                           cluster.rows = T, cluster.cols = F,
                                           color.heatmap = "OrRd",
                                           title = names(cellchat_list)[i+1], width = 6, height = 16)
ht3 = netAnalysis_signalingRole_heatmap_my(cellchat_list[[i+2]], pattern = "incoming", signaling = pathway.union, 
                                           cluster.rows = T, cluster.cols = F,
                                           color.heatmap = "OrRd",
                                           title = names(cellchat_list)[i+2], width = 6, height = 16)
ht4 = netAnalysis_signalingRole_heatmap_my(cellchat_list[[i+3]], pattern = "incoming", signaling = pathway.union,
                                           cluster.rows = T, cluster.cols = F,
                                           color.heatmap = "OrRd",
                                           title = names(cellchat_list)[i+3], width = 6, height = 16)


scale_max <- Reduce(cbind,
                    list(
                      data.frame(var = apply(ht1$mat.ori, 1, max)) %>% 
                        `colnames<-`(names(cellchat_list)[1]),
                      data.frame(var = apply(ht2$mat.ori, 1, max)) %>% 
                        `colnames<-`(names(cellchat_list)[2]),
                      data.frame(var = apply(ht3$mat.ori, 1, max)) %>% 
                        `colnames<-`(names(cellchat_list)[3]),
                      data.frame(var = apply(ht4$mat.ori, 1, max)) %>% 
                        `colnames<-`(names(cellchat_list)[4])
                    )) %>% 
  apply(., 1, max)

i = 1
pathway.union <- Reduce(union,list(cellchat_list[[i]]@netP$pathways, cellchat_list[[i+1]]@netP$pathways,
                                   cellchat_list[[i+2]]@netP$pathways, cellchat_list[[i+3]]@netP$pathways))
ht1 = netAnalysis_signalingRole_heatmap_myScale(cellchat_list[[i]], pattern = "incoming", signaling = pathway.union, 
                                                cluster.rows = T, cluster.cols = F,
                                                scale.max = scale_max,
                                                color.heatmap = "OrRd",
                                                title = names(cellchat_list)[i], width = 6, height = 10)
ht2 = netAnalysis_signalingRole_heatmap_myScale(cellchat_list[[i+1]], pattern = "incoming", signaling = pathway.union,
                                                cluster.rows = T, cluster.cols = F,
                                                scale.max = scale_max,
                                                color.heatmap = "OrRd",
                                                title = names(cellchat_list)[i+1], width = 6, height = 10)
ht3 = netAnalysis_signalingRole_heatmap_myScale(cellchat_list[[i+2]], pattern = "incoming", signaling = pathway.union, 
                                                cluster.rows = T, cluster.cols = F,
                                                scale.max = scale_max,
                                                color.heatmap = "OrRd",
                                                title = names(cellchat_list)[i+2], width = 6, height = 10)
ht4 = netAnalysis_signalingRole_heatmap_myScale(cellchat_list[[i+3]], pattern = "incoming", signaling = pathway.union,
                                                cluster.rows = T, cluster.cols = F,
                                                scale.max = scale_max,
                                                color.heatmap = "OrRd",
                                                title = names(cellchat_list)[i+3], width = 6, height = 10)
ht3$ht + ht4$ht + ht1$ht + ht2$ht

mats <- list(
  ht1 = ht1$mat,
  ht2 = ht2$mat,
  ht3 = ht3$mat,
  ht4 = ht4$mat
)

# pathway list
pathways_df <- bind_rows(lapply(names(pathway_groups), function(g)
  data.frame(p = pathway_groups[[g]], group = g)
))
pathways_df <- pathways_df %>% filter(p %in% rownames(mats[[1]]))
pathways_df$group <- factor(pathways_df$group,
                            levels = c(
                              "Neurotransmitters", "Neuropeptides", "Monoamines/EC",
                              "Adhesion", "Axon Guidance", "Growth Factors",
                              "ECM", "Lipids", "Metabolic"
                            ))
row_groups <- setNames(pathways_df$group, pathways_df$p)

mat4 <- mats$ht4[pathways_df$p, ]
ht_ref <- Heatmap(
  mat4,
  row_split = row_groups,
  cluster_rows = TRUE, cluster_columns = FALSE,
  cluster_row_slices = FALSE
)
ht_ref <- draw(ht_ref)
row_ord <- unlist(row_order(ht_ref))
row_ord <- rownames(mat4)[row_ord]

row_groups_ord <- row_groups[row_ord]
group_cols <- setNames(
  RColorBrewer::brewer.pal(length(unique(row_groups_ord)), "Set3"),
  unique(row_groups_ord)
)
row_ha <- rowAnnotation(
  Group = row_groups_ord,
  col = list(Group = group_cols),
  show_annotation_name = FALSE,
  simple_anno_size = grid::unit(0.1, "cm")
)

split_df <- row_groups_ord %>% as.data.frame()
colnames(split_df) <- "Group"

color.use <- c(
  "CGE-derived" = wesanderson::wes_palette("Rushmore1")[c(1)],
  "MGE-derived" = wesanderson::wes_palette("Royal2")[3],
  "CEAm" = wesanderson::wes_palette("Royal2")[2],
  "CEAc.l" = wesanderson::wes_palette("AsteroidCity1", 13, type = "continuous")[2],
  "CEAc.l_act" = wesanderson::wes_palette("AsteroidCity1", 5, type = "continuous")[3],
  "IA" = wesanderson::wes_palette("AsteroidCity1", 20, type = "continuous")[8],
  "LA" = wesanderson::wes_palette("GrandBudapest1")[2],
  "BA" = wesanderson::wes_palette("GrandBudapest2")[2]
)
bot <- data.frame(group = colnames(mat4)); rownames(bot) <- colnames(mat4)
bottom_anno <- HeatmapAnnotation(df = bot, col = list(group = color.use),
                                 which = "column",
                                 show_legend = TRUE, show_annotation_name = FALSE,
                                 simple_anno_size = grid::unit(0.2, "cm"),
                                 annotation_legend_param = list(
                                   group = list(
                                     at = colnames(mat4),
                                     title = "Cell type", 
                                     ncol = 4
                                   )))

plot_ht_simple <- function(mat, title = "plot_title") {
  Heatmap(
    mat[row_ord,],
    width = unit(width, "cm"), height = unit(height, "cm"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_names_side = "left",
    bottom_annotation = bottom_anno,
    column_names_rot = 35, 
    column_names_gp = gpar(fontsize = 4.5, fontface = "bold"),
    split = split_df, 
    column_title = title, column_title_gp = gpar(fontsize = 9, fontface = "bold"),
    # col = col_fun,
    col = grDevices::colorRampPalette((RColorBrewer::brewer.pal(n = 9, name = "OrRd")))(100),
    na_col = "white"
  )
}

width = 1.8
height = 17

jpeg(filename = file.path(dir_cc, "sign_patterns_in_diff_all4_scale.jpeg"),
     width = 27, height = 21, units = "cm", res = 600)
draw(
  plot_ht(mats$ht3, "C57Bl (ctrl)") +
    plot_ht_simple(mats$ht4, "C57Bl (exp)") +
    plot_ht_simple(mats$ht1, "BTBR (ctrl)") +
    plot_ht_simple(mats$ht2, "BTBR (exp)")
)
dev.off()


# just save legend
bottom_anno <- HeatmapAnnotation(df = bot, col = list(group = color.use),
                                 which = "column",
                                 show_legend = TRUE, show_annotation_name = FALSE,
                                 simple_anno_size = grid::unit(0.2, "cm"),
                                 annotation_legend_param = list(
                                   group = list(
                                     at = colnames(mat4),
                                     title = "Cell type", 
                                     ncol = 1
                                   )))
jpeg(filename = file.path(dir_cc, "sign_patterns_ct_legend.jpeg"),
     width = 12, height = 21, units = "cm", res = 600)
Heatmap(
  mat4[row_ord,],
  width = unit(width, "cm"), height = unit(height, "cm"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  left_annotation = row_ha, row_names_side = "left",
  bottom_annotation = bottom_anno,
  column_names_rot = 35,
  column_names_gp = gpar(fontsize = 6, fontface = "bold"),
  split = split_df,
  row_names_gp = gpar(fontsize = 8),
  col = grDevices::colorRampPalette((RColorBrewer::brewer.pal(n = 9, name = "OrRd")))(100),
  na_col = "white"
)
dev.off()



# Pathways ----

color.use <- c(alpha(wes_palette("Rushmore1")[c(1)], 0.8), # cge
               wes_palette("Royal2")[3], # mge
               alpha(wes_palette("Royal2")[2], 0.7), # cea m
               alpha(wes_palette("AsteroidCity1", 13, type = "continuous")[2], 0.7), # cea c/l
               "grey80", # act
               alpha(wes_palette("AsteroidCity1", 20, type = "continuous")[8], 0.7), # ia
               alpha(wes_palette("GrandBudapest1")[2], 0.8), # la
               alpha(wes_palette("GrandBudapest2")[2], 0.8) # ba
)

signaling <- "VIP" # change here

all_from <- character()
all_to   <- character()

for (obj in cellchat_list) {
  prob <- slot(obj, "netP")$prob
  if (is.null(prob) || length(dim(prob)) < 2) next
  dn <- dimnames(prob)
  if (!is.null(dn[[1]])) all_from <- union(all_from, dn[[1]])
  if (!is.null(dn[[2]])) all_to   <- union(all_to,   dn[[2]])
}

mats_all <- data.frame(group=character(), from=character(), to=character(), prob=numeric())

for (i in seq_along(cellchat_list)) {
  name <- names(cellchat_list)[i]
  obj  <- cellchat_list[[i]]
  prob <- slot(obj, "netP")$prob
  dn3  <- if (!is.null(prob) && length(dim(prob)) >= 3) dimnames(prob)[[3]] else NULL
  mat0 <- matrix(0, nrow = length(all_from), ncol = length(all_to),
                 dimnames = list(all_from, all_to))
  if (!is.null(dn3) && signaling %in% dn3) {
    mat <- prob[,,signaling, drop = FALSE]
    mat[is.na(mat)] <- 0
    mat0[rownames(mat), colnames(mat)] <- mat
  }
  mats_all <- rbind(
    mats_all,
    mat0 %>% as.data.frame() %>%
      tibble::rownames_to_column("from") %>%
      tidyr::pivot_longer(-from, names_to = "to", values_to = "prob") %>%
      mutate(group = name) %>%
      select(group, from, to, prob)
  )
}

mats_all$from <- factor(mats_all$from, levels = levels(cellchat@idents[[1]]) %>% rev())
mats_all$to <- factor(mats_all$to, levels(cellchat@idents[[1]]))
mats_all$group <- factor(mats_all$group, levels = c("C57Bl_ctrl", "C57Bl_exp",
                                                    "BTBR_ctrl", "BTBR_exp"))
mats_all_clean <- mats_all %>%
  filter(
    from %in% (mats_all %>% dplyr::group_by(from) %>% 
                 dplyr::filter(any(prob != 0)) %>% pull(from)),
    to %in% (mats_all %>% dplyr::group_by(to) %>% 
               dplyr::filter(any(prob != 0)) %>% pull(to))
  )
View(mats_all_clean)
ggplot(mats_all_clean, aes(x = to, y = from, fill = prob)) +
  geom_tile(color = "grey") +
  facet_grid(group ~ .) +
  scale_fill_gradient(low = "white", high = "steelblue") +
  theme_minimal() +
  labs(x = "To", y = "From", fill = "Probability") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(size = 6), 
        panel.grid = element_blank(),
        axis.text = element_text(color = "black"))

# NPY
ggsave(filename = file.path(dir_cc, "NPY.png"),
       dpi = 1000, width = 4, height = 2.5)
# CCK
ggsave(filename = file.path(dir_cc, "CCK.png"),
       dpi = 1000, width = 3, height = 3)
# SST
ggsave(filename = file.path(dir_cc, "SST.png"),
       dpi = 1000, width = 3.5, height = 2.5)
# TAC
ggsave(filename = file.path(dir_cc, "TAC.png"),
       dpi = 1000, width = 2.5, height = 3)
# VIP
ggsave(filename = file.path(dir_cc, "VIP.png"),
       dpi = 1000, width = 3, height = 2)


# Subset communication  ----
# Recalculate netP (filter)

cellchat_list <- readRDS(file.path(file.path(plots_dir, "cellchat_broad_subset"), 
                                   "cellchat_list_subset.rds"))
cellchat <- mergeCellChat(cellchat_list, add.names = names(cellchat_list))

pairs.use <- data.frame(
  source = c(
    "LA", "LA", "LA", "LA", "LA",
    "BA", "BA", "BA", "BA", "BA",
    "IA", "IA", "IA",
    "CGE-derived", "CGE-derived",
    "MGE-derived", "MGE-derived",
    "CGE-derived", "MGE-derived",
    "CEAc.l", "CEAc.l",
    "CEAm",
    "CEAc.l_act", "CEAc.l_act", "CEAc.l_act",
    "CEAc.l"
  ),
  target = c(
    "BA", "LA", "IA", "CEAc.l", "CEAc.l_act",
    "BA", "IA", "CEAc.l", "CEAc.l_act", "CEAm",
    "CEAc.l", "CEAm", "IA",
    "CGE-derived", "BA",
    "MGE-derived", "BA",
    "MGE-derived", "CGE-derived",
    "CEAm", "CEAc.l",
    "CEAm",
    "CEAm", "CEAc.l_act", "CEAc.l",
    "CEAc.l_act"
  ),
  stringsAsFactors = FALSE
)

for (i in seq_along(cellchat_list)) {
  cellchat_list[[i]] <- computeCommunProbPathway_subset(object = cellchat_list[[i]],
                                                        pairs.use = pairs.use)
  
  cellchat_list[[i]] <- aggregateNet(cellchat_list[[i]])
  
  cellchat_list[[i]] <- netAnalysis_computeCentrality(cellchat_list[[i]], 
                                                      slot.name = "netP")
}
cellchat <- mergeCellChat(cellchat_list, add.names = names(cellchat_list))


## Number of interactions ----

gg1 <- compareInteractions(cellchat, show.legend = F, group = c(3,4,1,2), 
                           color.use = c("#56B1F7", "#fb7669", "purple", "orange2"))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(3,4,1,2), measure = "weight", 
                           color.use = c("#56B1F7", "#fb7669", "purple", "orange2"))
gg1 + gg2

df <- data.frame(
  strain = factor(c("C57Bl", "C57Bl", "BTBR", "BTBR"),
                  levels = c("C57Bl", "BTBR")),
  group = c("ctrl_b", "exp_b", "ctrl", "exp"),
  value = c(1795,2982,2559,2331),
  type = "Number of connections"
) %>% rbind(
  data.frame(
    strain = factor(c("C57Bl", "C57Bl", "BTBR", "BTBR"),
                    levels = c("C57Bl", "BTBR")),
    group = c("ctrl_b", "exp_b", "ctrl", "exp"),
    value = c(89.434,172.023,144.322,128.876),
    type = "Connection weights"
  ))
df$type <- factor(df$type,
                  levels = c("Number of connections",
                             "Connection weights"))

ggplot(df, aes(x = strain, y = value, fill = group)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.68) +
  scale_fill_manual(values = c("purple", "orange",
                               "purple4", "orange3")) +
  facet_wrap(. ~ type, scales = "free", ncol = 2) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_text(size = 16, color = "black", face = "bold"),
        # axis.line = element_line(color = "grey60"),
        axis.line = element_blank(),
        axis.title = element_blank(),
        axis.text.y = element_text(size = 15), 
        strip.background = element_blank(),
        strip.text = element_text(size = 20))
ggsave(filename = file.path(dir_cc, "FiltNetP_n_w_connections.png"),
       dpi = 800, width = 9, height = 3)


## Heatmaps ----

# same as for full dataset


## Graphs -----

cl <- c(
  "CGE-derived" = wesanderson::wes_palette("Rushmore1")[c(1)],
  "MGE-derived" = wesanderson::wes_palette("Royal2")[3],
  "CEAm" = wesanderson::wes_palette("Royal2")[2],
  "CEAc.l" = wesanderson::wes_palette("AsteroidCity1", 13, type = "continuous")[2],
  "CEAc.l_act" = wesanderson::wes_palette("AsteroidCity1", 5, type = "continuous")[3],
  "IA" = wesanderson::wes_palette("AsteroidCity1", 20, type = "continuous")[8],
  "LA" = wesanderson::wes_palette("GrandBudapest1")[2],
  "BA" = wesanderson::wes_palette("GrandBudapest2")[2]
)
colors_df <- data.frame(from = names(cl), color = cl)
weight.max <- getMaxWeight(cellchat_list, attribute = c("idents","count"))
for (n in names(cellchat_list)) {
  g <-   netVisual_circle_graph(cellchat_list[[n]]@net$count, weight.scale = T, 
                                label.edge= F, edge.weight.max = weight.max[2], 
                                edge.width.max = 12, arrow.size = 0.01,
                                title.name = paste0("Number of interactions - ", 
                                                    n))
  g <- igraph::as_data_frame(g, 
                             what = "edges") %>% 
    mutate(from = ifelse(from == "BLA", "BA", from),
           to = ifelse(to == "BLA", "BA", to),
           from = gsub("\\.BLA", "", from),
           to = gsub("\\.BLA", "", to)) %>% 
    filter((from == "LA" & to == "BA") |
             (from == "LA" & to == "LA") |
             (from == "LA" & to == "IA") |
             (from == "LA" & to == "CEAc.l") |
             (from == "LA" & to == "CEAc.l_act") |
             (from == "BA" & to == "BA") |
             (from == "BA" & to == "IA") |
             (from == "BA" & to == "CEAc.l") |
             (from == "BA" & to == "CEAc.l_act") |
             (from == "BA" & to == "CEAm") |
             (from == "IA" & to == "CEAc.l") |
             (from == "IA" & to == "CEAm") |
             (from == "IA" & to == "IA") |
             (from == "CGE-derived" & to == "CGE-derived") |
             (from == "CGE-derived" & to == "BA") |
             (from == "MGE-derived" & to == "MGE-derived") |
             (from == "MGE-derived" & to == "BA") |
             (from == "CGE-derived" & to == "MGE-derived") |
             (from == "MGE-derived" & to == "CGE-derived") |
             (from == "CEAc.l" & to == "CEAm")  |
             (from == "CEAc.l" & to == "CEAc.l")  |
             (from == "CEAm" & to == "CEAm")  |
             (from == "CEAc.l_act" & to == "CEAm") |
             (from == "CEAc.l_act" & to == "CEAc.l_act")  |
             (from == "CEAc.l_act" & to == "CEAc.l")  |
             (from == "CEAc.l" & to == "CEAc.l_act") 
    )
  write.csv(g,
            file.path(dir_cc, paste0("FiltNetP_n_int_graph_", n, ".csv")),
            quote = F, row.names = F)
  
  gg <- igraph::graph_from_data_frame(g %>% 
                                        dplyr::select(-color) %>% 
                                        mutate(arrow.size = 0.4,
                                               label.cex = 2,
                                               loop.angle = -1) %>% 
                                        merge(., colors_df, by = "from", all.x = T), 
                                      directed = T)
  loc <- (data.frame(
    vertex = c("CGE-derived", "MGE-derived", "CEAm", "CEAc.l", "CEAc.l_act", "IA", "LA", "BA"),
    x = c(0.72, 0.98, 0.25, 0.4, 0.22,   0.5, 0.65, 0.75),
    y = c(0.2,  0.27, 0.25, 0.4,  0.36,  0.32, 0.4,  0.25)
  ) %>% tibble::column_to_rownames("vertex"))[V(gg)$name,]
  V(gg)$colour <- sapply(V(gg)$name, 
                         function(x, colors_df){
                           return(colors_df[which(colors_df$from == x)[1], "color"])
                         }, colors_df)
  igraph::E(gg)$color<- grDevices::adjustcolor(igraph::E(gg)$color, alpha.f = 0.7)
  plot(gg,
       edge.curved=0.1,
       vertex.shape='circle',
       layout=loc[, c("x","y")] %>% as.matrix(),
       margin=0.2, loop.size = 0.6,
       # vertex.label.dist=label.dist,
       # vertex.label.degree=label.locs, 
       vertex.color=V(gg)$colour,
       vertex.size = 25,
       vertex.frame.color = "grey50",
       vertex.label.color = "grey10",
       vertex.label.family="Helvetica", 
       edge.label.family="Helvetica")
  
  png(filename = file.path(dir_cc, paste0("FiltNetP_n_int_plot_", n, ".png")),
      width = 2000, height = 1400, bg = "transparent", res = 300)
  plot(gg,
       edge.curved=0.1,
       vertex.shape='circle',
       layout=loc[, c("x","y")] %>% as.matrix(),
       margin=0.2, loop.size = 0.6,
       # vertex.label.dist=label.dist,
       # vertex.label.degree=label.locs, 
       vertex.color=V(gg)$colour,
       vertex.size = 25, alpha = 0.6,
       vertex.frame.color = "grey50",
       vertex.label.color = "grey10",
       vertex.label.cex = 1.3,
       vertex.label.family="Helvetica", 
       edge.label.family="Helvetica")
  dev.off()
  
}