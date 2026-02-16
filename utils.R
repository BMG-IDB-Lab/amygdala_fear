myFeaturePlot <- function(object, features, 
                          assay = DefaultAssay(object), slot = "data", 
                          ncol = NULL, 
                          title.size = 10,
                          keep.scale.all = F,
                          title.face = "bold",
                          keep.axis.titles = F,
                          keep.scale.bar = T,
                          keep.axis.numbers = T,
                          keep.axis.ticks = T,
                          keep.axis.lines = T,
                          custom.cols = NULL,
                          legend.key.size = NULL,
                          legend.text.size = NULL,
                          ...) {
  
  if (is.null(ncol)) {ncol <- max(1, length(features) %/% 2)}
  DefaultAssay(object) <- assay
  p <- FeaturePlot(object, slot = slot, 
                   features = features, 
                   combine = FALSE,
                   ...)
  
  for(i in 1:length(p)) {
    p[[i]] <- p[[i]] + theme(title = element_text(size = title.size),
                             panel.border = element_blank())
  }
  
  if (!keep.axis.titles) {
    for(i in 1:length(p)) {
      p[[i]] <- p[[i]] + theme(axis.title.x = element_blank(),
                               axis.title.y = element_blank(),
                               legend.key.size = unit(0.5, 'cm'))
    }
  }
  if (keep.scale.all) {
    for(i in 1:length(p)) {
      p[[i]] <- p[[i]] + # theme(legend.key.size = unit(0.5, 'cm')) +
        scale_color_gradient(low = "lightgrey", high = "blue", 
                             limits = c(0,max(GetAssayData(object, 
                                                           assay = assay, 
                                                           slot = slot)[features, ])))
    }
  }
  if (!keep.scale.bar) {
    for (i in 1:length(p)) {
      p[[i]] <- p[[i]] + guides(color = "none")
    }
  }
  if (!keep.axis.numbers) {
    for (i in 1:length(p)) {
      p[[i]] <- p[[i]] + theme(axis.text.x = element_blank(),
                               axis.text.y = element_blank())
    }
  }
  if (!keep.axis.ticks) {
    for (i in 1:length(p)) {
      p[[i]] <- p[[i]] + theme(axis.ticks = element_blank())
    }
  }
  if (!keep.axis.lines) {
    for (i in 1:length(p)) {
      p[[i]] <- p[[i]] + theme(axis.line = element_blank())
    }
  }
  for (i in 1:length(p)) {
    p[[i]] <- p[[i]] + theme(plot.title = element_text(face = title.face))
  }
  if (length(custom.cols) > 0) {
    for (i in 1:length(p)) {
      p[[i]] <- p[[i]] + scale_colour_gradientn(colors = custom.cols)
    }
  }
  if(!is.null(legend.key.size)) {
    for (i in 1:length(p)) {
      p[[i]] <- p[[i]] + theme(legend.key.size = legend.key.size)
    }
  }
  if(!is.null(legend.text.size)) {
    for (i in 1:length(p)) {
      p[[i]] <- p[[i]] + theme(legend.text = element_text(size = legend.text.size))
    }
  }
  
  # cowplot::plot_grid(plotlist = p, ncol = ifelse(length(p) > length(features),
  #                                                length(features), ncol))
  cowplot::plot_grid(plotlist = p, ncol = ncol)
  
}

# Basic processing:
get_data_RNA <- function(data_path,
                         nCount_filt=Inf,
                         mt_filt=Inf,
                         hb_filt=Inf,
                         nFeature_filt=0,
                         min.genes = 200,
                         npcs=20) {
  
  
  data <- Read_CellBender_h5_Mat(file_name =
                                   file.path(data_path, "output_file_filtered.h5"))
  data <- CreateSeuratObject(
    counts = data,
    min.cells = 3,
    min.features = min.genes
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
  data <- subset(data, subset =
                   nCount_RNA < nCount_filt  &
                   percent.mt < mt_filt &
                   percent.hb < hb_filt &
                   nFeature_RNA > nFeature_filt); gc()
  data <- NormalizeData(data, assay = "RNA")
  data <- ScaleData(data, assay = "RNA")
  data <- FindVariableFeatures(data, assay = "RNA", nfeatures = 3000)
  gc()
  
  data <- RunPCA(data, npcs = 50)
  data <- RunUMAP(data, dims = 1:npcs)
  data <- FindNeighbors(data, dims = 1:npcs)
  data <- FindClusters(data, resolution = c(0.1, 0.2, 0.3, 0.4))
  return(data)
  
}

# plot scDblFinder results
scdbl_viz <- function(data_scdbl, 
                      cluster_name,
                      score_name,
                      title) {
  p1 <- DimPlot(data_scdbl, group.by = cluster_name, pt.size = 0.5, order = T,
                cols = c("#00A9FF", "#F8766D"))
  p2 <- FeaturePlot(data_scdbl, features = score_name, 
                    cols = c("grey90", "firebrick2"),
                    order = T,
                    pt.size = 0.5)
  txt <- paste0(names(table(data_scdbl@meta.data[, cluster_name])), ": ",
                table(data_scdbl@meta.data[, cluster_name]), collapse = " / ")
  p3 <- cowplot::plot_grid(p1, p2, nrow = 1, rel_widths = c(1, 0.8)) +
    patchwork::plot_annotation(title = paste0("scDbl - ", title),
                               subtitle = txt,
                               theme = theme(plot.title = 
                                               element_text(size = 20, 
                                                            hjust = 0.5, 
                                                            face = "bold"),
                                             plot.subtitle = 
                                               element_text(size = 15,
                                                            hjust = 0.5))); p3
  
  genes <- c("Oxt", "Avp", "Hcrt", "Sst", "Qrfp", "Npvf", "Grp", "Pmch")
  
  p4 <- cowplot::plot_grid(FeaturePlot(data_scdbl,
                                       genes[1:4], 
                                       cols = c("grey90", "firebrick2"),
                                       split.by = cluster_name, 
                                       pt.size = 0.1, order = T,
                                       reduction = "umap"), FeaturePlot(data_scdbl,
                                                                        genes[5:8], 
                                                                        cols = c("grey90", "firebrick2"),
                                                                        split.by = cluster_name, 
                                                                        pt.size = 0.1, order = T,
                                                                        reduction = "umap")); p4
  p_final <- cowplot::plot_grid(p3, p4, ncol = 1,
                                rel_heights = c(1, 1.5))
  return(p_final)
}


netAnalysis_signalingRole_heatmap_my <- function(object, signaling = NULL, pattern = c("outgoing", "incoming","all"), slot.name = "netP",
                                                 color.use = NULL, color.heatmap = "BuGn",
                                                 title = NULL, width = 10, height = 8, font.size = 8, font.size.title = 10, cluster.rows = FALSE, cluster.cols = FALSE){
  pattern <- match.arg(pattern)
  if (length(slot(object, slot.name)$centr) == 0) {
    stop("Please run `netAnalysis_computeCentrality` to compute the network centrality scores! ")
  }
  centr <- slot(object, slot.name)$centr
  outgoing <- matrix(0, nrow = nlevels(object@idents), ncol = length(centr))
  incoming <- matrix(0, nrow = nlevels(object@idents), ncol = length(centr))
  dimnames(outgoing) <- list(levels(object@idents), names(centr))
  dimnames(incoming) <- dimnames(outgoing)
  for (i in 1:length(centr)) {
    outgoing[,i] <- centr[[i]]$outdeg
    incoming[,i] <- centr[[i]]$indeg
  }
  if (pattern == "outgoing") {
    mat <- t(outgoing)
    legend.name <- "Outgoing"
  } else if (pattern == "incoming") {
    mat <- t(incoming)
    legend.name <- "Incoming"
  } else if (pattern == "all") {
    mat <- t(outgoing+ incoming)
    legend.name <- "Overall"
  }
  if (is.null(title)) {
    title <- paste0(legend.name, " signaling patterns")
  } else {
    title <- paste0(paste0(legend.name, " signaling patterns"), " - ",title)
  }
  
  if (!is.null(signaling)) {
    mat1 <- mat[rownames(mat) %in% signaling, , drop = FALSE]
    mat <- matrix(0, nrow = length(signaling), ncol = ncol(mat))
    idx <- match(rownames(mat1), signaling)
    mat[idx[!is.na(idx)], ] <- mat1
    dimnames(mat) <- list(signaling, colnames(mat1))
  }
  mat.ori <- mat
  mat <- sweep(mat, 1L, apply(mat, 1, max), '/', check.margin = FALSE)
  mat[mat == 0] <- NA
  
  
  if (is.null(color.use)) {
    color.use <- scPalette(length(colnames(mat)))
  }
  color.heatmap.use = grDevices::colorRampPalette((RColorBrewer::brewer.pal(n = 9, name = color.heatmap)))(100)
  
  df<- data.frame(group = colnames(mat)); rownames(df) <- colnames(mat)
  names(color.use) <- colnames(mat)
  col_annotation <- HeatmapAnnotation(df = df, col = list(group = color.use),which = "column",
                                      show_legend = FALSE, show_annotation_name = FALSE,
                                      simple_anno_size = grid::unit(0.2, "cm"))
  ha2 = HeatmapAnnotation(Strength = anno_barplot(colSums(mat.ori), border = FALSE,gp = gpar(fill = color.use, col=color.use)), show_annotation_name = FALSE)
  
  pSum <- rowSums(mat.ori)
  pSum.original <- pSum
  pSum <- -1/log(pSum)
  pSum[is.na(pSum)] <- 0
  idx1 <- which(is.infinite(pSum) | pSum < 0)
  if (length(idx1) > 0) {
    values.assign <- seq(max(pSum)*1.1, max(pSum)*1.5, length.out = length(idx1))
    position <- sort(pSum.original[idx1], index.return = TRUE)$ix
    pSum[idx1] <- values.assign[match(1:length(idx1), position)]
  }
  
  ha1 = rowAnnotation(Strength = anno_barplot(pSum, border = FALSE), show_annotation_name = FALSE)
  
  if (min(mat, na.rm = T) == max(mat, na.rm = T)) {
    legend.break <- max(mat, na.rm = T)
  } else {
    legend.break <- c(round(min(mat, na.rm = T), digits = 1), round(max(mat, na.rm = T), digits = 1))
  }
  mat <- mat %>% replace(is.na(.), 0)
  # View(mat)
  ht1 = Heatmap(mat, col = color.heatmap.use, na_col = "white", name = "Relative strength",
                bottom_annotation = col_annotation, top_annotation = ha2, right_annotation = ha1,
                cluster_rows = cluster.rows, cluster_columns = cluster.cols,
                row_names_side = "left",row_names_rot = 0,row_names_gp = gpar(fontsize = font.size),column_names_gp = gpar(fontsize = font.size),
                width = unit(width, "cm"), height = unit(height, "cm"),
                column_title = title,column_title_gp = gpar(fontsize = font.size.title),column_names_rot = 90,
                heatmap_legend_param = list(title_gp = gpar(fontsize = 8, fontface = "plain"),title_position = "leftcenter-rot",
                                            border = NA, at = legend.break,
                                            legend_height = unit(20, "mm"),labels_gp = gpar(fontsize = 8),grid_width = unit(2, "mm"))
  )
  #  draw(ht1)
  return(list(ht = ht1,
              mat = mat,
              mat.ori = mat.ori))
}


netAnalysis_signalingRole_heatmap_myScale <- function(object, signaling = NULL, pattern = c("outgoing", "incoming","all"), slot.name = "netP",
                                                      color.use = NULL, color.heatmap = "BuGn",
                                                      scale.max = 1,
                                                      title = NULL, width = 10, height = 8, font.size = 8, 
                                                      font.size.title = 10, cluster.rows = FALSE, cluster.cols = FALSE){
  pattern <- match.arg(pattern)
  if (length(slot(object, slot.name)$centr) == 0) {
    stop("Please run `netAnalysis_computeCentrality` to compute the network centrality scores! ")
  }
  centr <- slot(object, slot.name)$centr
  outgoing <- matrix(0, nrow = nlevels(object@idents), ncol = length(centr))
  incoming <- matrix(0, nrow = nlevels(object@idents), ncol = length(centr))
  dimnames(outgoing) <- list(levels(object@idents), names(centr))
  dimnames(incoming) <- dimnames(outgoing)
  for (i in 1:length(centr)) {
    outgoing[,i] <- centr[[i]]$outdeg
    incoming[,i] <- centr[[i]]$indeg
  }
  if (pattern == "outgoing") {
    mat <- t(outgoing)
    legend.name <- "Outgoing"
  } else if (pattern == "incoming") {
    mat <- t(incoming)
    legend.name <- "Incoming"
  } else if (pattern == "all") {
    mat <- t(outgoing+ incoming)
    legend.name <- "Overall"
  }
  if (is.null(title)) {
    title <- paste0(legend.name, " signaling patterns")
  } else {
    title <- paste0(paste0(legend.name, " signaling patterns"), " - ",title)
  }
  
  if (!is.null(signaling)) {
    mat1 <- mat[rownames(mat) %in% signaling, , drop = FALSE]
    mat <- matrix(0, nrow = length(signaling), ncol = ncol(mat))
    idx <- match(rownames(mat1), signaling)
    mat[idx[!is.na(idx)], ] <- mat1
    dimnames(mat) <- list(signaling, colnames(mat1))
  }
  mat.ori <- mat
  # mat <- sweep(mat, 1L, apply(mat, 1, max), '/', check.margin = FALSE)
  scale.max <- scale.max[rownames(mat)]
  mat <- sweep(mat, 1L, scale.max, '/', check.margin = FALSE)
  mat[mat == 0] <- NA
  
  
  if (is.null(color.use)) {
    color.use <- scPalette(length(colnames(mat)))
  }
  color.heatmap.use = grDevices::colorRampPalette(
    (RColorBrewer::brewer.pal(n = 9, name = color.heatmap)))(100)
  
  df<- data.frame(group = colnames(mat)); rownames(df) <- colnames(mat)
  names(color.use) <- colnames(mat)
  col_annotation <- HeatmapAnnotation(df = df, col = list(group = color.use),which = "column",
                                      show_legend = FALSE, show_annotation_name = FALSE,
                                      simple_anno_size = grid::unit(0.2, "cm"))
  ha2 = HeatmapAnnotation(Strength = anno_barplot(colSums(mat.ori), border = FALSE,gp = gpar(fill = color.use, col=color.use)), show_annotation_name = FALSE)
  
  pSum <- rowSums(mat.ori)
  pSum.original <- pSum
  pSum <- -1/log(pSum)
  pSum[is.na(pSum)] <- 0
  idx1 <- which(is.infinite(pSum) | pSum < 0)
  if (length(idx1) > 0) {
    values.assign <- seq(max(pSum)*1.1, max(pSum)*1.5, length.out = length(idx1))
    position <- sort(pSum.original[idx1], index.return = TRUE)$ix
    pSum[idx1] <- values.assign[match(1:length(idx1), position)]
  }
  
  ha1 = rowAnnotation(Strength = anno_barplot(pSum, border = FALSE), show_annotation_name = FALSE)
  
  if (min(mat, na.rm = T) == max(mat, na.rm = T)) {
    legend.break <- max(mat, na.rm = T)
  } else {
    legend.break <- c(round(min(mat, na.rm = T), digits = 1), round(max(mat, na.rm = T), digits = 1))
  }
  mat <- mat %>% replace(is.na(.), 0)
  # View(mat)
  ht1 = Heatmap(mat, col = color.heatmap.use, na_col = "white", name = "Relative strength",
                bottom_annotation = col_annotation, 
                # top_annotation = ha2, right_annotation = ha1,
                cluster_rows = cluster.rows, cluster_columns = cluster.cols,
                row_names_side = "left",row_names_rot = 0,row_names_gp = gpar(fontsize = font.size),column_names_gp = gpar(fontsize = font.size),
                width = unit(width, "cm"), height = unit(height, "cm"),
                column_title = title,column_title_gp = gpar(fontsize = font.size.title),column_names_rot = 90,
                heatmap_legend_param = list(title_gp = gpar(fontsize = 8, fontface = "plain"),title_position = "leftcenter-rot",
                                            border = NA, at = legend.break,
                                            legend_height = unit(20, "mm"),labels_gp = gpar(fontsize = 8),grid_width = unit(2, "mm"))
  )
  #  draw(ht1)
  return(list(ht = ht1,
              mat = mat,
              mat.ori = mat.ori))
}