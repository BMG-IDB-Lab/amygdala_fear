setwd(file.path(rprojroot::find_rstudio_root_file() , "/R-scripts/_R-scripts-paper"))
source("utils.R")
library(dplyr)
library(Seurat)
library(ggplot2)
library(purrr)
library(tidyr)
library(wesanderson)
library(stringr)
library(purrr)
library(tibble)
set.seed(22)

e <- new.env()
source("local_paths.R", local = e)

# Prep ----

ct <- "neuro_ft_filt3"

## dirs
plots_dir <- file.path(e$step7_plots_dir, ct)
dir_act <- file.path(plots_dir, "activated")
dir.create(dir_act)

dir_ct <- e$step7_dir_ct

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

## add metadata
new_ident <- readRDS(file.path(dir_ct, "anno_broad.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno_broad")
new_ident <- readRDS(file.path(dir_ct, "anno.rds"))
data <- AddMetaData(data, metadata = new_ident, col.name = "anno")


# Activated neurons ----
genes <- c("Arc", "Bdnf", "Btg2", "Fos", "Fosl2", "Homer1", "Npas4", "Nr4a1")

DefaultAssay(data) <- "RNA"
active_cells <- c()
for (gene in genes) {
  e <- GetAssayData(data, assay = "RNA", layer = "data")[gene, ]
  q <- quantile(e, probs = .9, na.rm = TRUE)
  active_cells <- union(active_cells, names(e)[e > q])
}

data$CellID <- Cells(data)
data$IEG <- ifelse(data$CellID %in% active_cells, "Activated", "not_Activated")

saveRDS(data$IEG, file = file.path(plots_dir, "IEG.rds"))


## UMAP ----

df <- FetchData(data, c("umap_1", "umap_2", "strain_condition", "IEG"))
df$strain_condition <- factor(df$strain_condition,
                              levels = c("C57Bl_ctrl", "C57Bl_exp",
                                         "BTBR_ctrl", "BTBR_exp"))

ggplot(df, 
       aes(x = umap_1, y = umap_2, color = Activation)) +
  geom_point(size = 1) +
  facet_wrap(. ~ strain_condition, scale = "free") +
  scale_color_manual(values = c("tomato", "dodgerblue")) +
  guides(color = guide_legend(override.aes = list(size = 4))) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    strip.background = element_rect(fill = "transparent"),
    strip.text = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 15)
  )
ggsave(filename = file.path(plots_dir, "figure", "act_umap_nolbl_noline.png"),
       dpi = 800, width = 5.5, height = 4.5)


## Barplots ----

### params ----
strainA <- "C57Bl"
strainB <- "BTBR"
anno_col <- "anno_broad" # anno

if (anno_col != "anno") {
  meta <- data@meta.data %>% tibble::rownames_to_column("cell_id") %>% 
    filter(anno_broad != "Unassigned")
} else {
  meta <- data@meta.data %>% tibble::rownames_to_column("cell_id")
}
meta[[anno_col]] <- as.character(meta[[anno_col]])
meta$strain <- factor(meta$strain, levels = c(strainA, strainB))

### ==== 1. Summary per cluster ====
summary_table <- meta %>%
  group_by(!!sym(anno_col), strain, condition) %>%  
  summarise(
    n_total = n(),
    n_active = sum(IEG == "Activated"),
    frac_active = ifelse(n_total > 0, n_active / n_total, NA_real_),
    .groups = "drop"
  )

### ==== 2-1. Baseline Fisher test (Ctrl only) ====
baseline_stats <- summary_table %>%
  filter(condition == "ctrl") %>%
  group_by(!!sym(anno_col)) %>%
  summarise(
    p_value = {
      vals <- cur_data()
      if (length(unique(vals$strain)) < 2) { NA } else {
        mat <- matrix(c(
          sum(vals$n_active[vals$strain == strainA]),
          sum(vals$n_total[vals$strain == strainA]) - sum(vals$n_active[vals$strain == strainA]),
          sum(vals$n_active[vals$strain == strainB]),
          sum(vals$n_total[vals$strain == strainB]) - sum(vals$n_active[vals$strain == strainB])
        ), nrow = 2, byrow = TRUE)
        if (all(dim(mat) == c(2,2)) && all(rowSums(mat) > 0) && all(colSums(mat) > 0)) {
          fisher.test(mat)$p.value
        } else NA
      }
    },
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         test = "Baseline_Fisher")
baseline_stats$anno <- baseline_stats[[anno_col]]

### ==== 2-2. Baseline Fisher test (Exp only) ====
baseline_stats2 <- summary_table %>%
  filter(condition == "exp") %>%
  group_by(!!sym(anno_col)) %>%
  summarise(
    p_value = {
      vals <- cur_data()
      if (length(unique(vals$strain)) < 2) { NA } else {
        mat <- matrix(c(
          sum(vals$n_active[vals$strain == strainA]),
          sum(vals$n_total[vals$strain == strainA]) - sum(vals$n_active[vals$strain == strainA]),
          sum(vals$n_active[vals$strain == strainB]),
          sum(vals$n_total[vals$strain == strainB]) - sum(vals$n_active[vals$strain == strainB])
        ), nrow = 2, byrow = TRUE)
        if (all(dim(mat) == c(2,2)) && all(rowSums(mat) > 0) && all(colSums(mat) > 0)) {
          fisher.test(mat)$p.value
        } else NA
      }
    },
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         test = "Baseline_Fisher_2")
baseline_stats2$anno <- baseline_stats[[anno_col]]

### ==== Combine all results ====
all_tests <- bind_rows(baseline_stats,
                       baseline_stats2) %>% 
  select(anno, test, p_value, p_adj) %>% 
  distinct()

### ==== Final significance table ====
sig_table <- all_tests %>%
  mutate(signif = !is.na(p_adj) & p_adj < 0.05) %>%
  select(anno, test, p_value, p_adj, signif) %>%
  arrange(anno, test)


### Viz ----
summary_table$anno <- summary_table[[anno_col]]

summary_plot_both <- summary_table %>%
  merge(
    sig_table %>% 
      select(-c("p_value", "p_adj")) %>% 
      mutate(signif_label = ifelse(signif, "*", "")) %>%
      select(-signif) %>% 
      tidyr::pivot_wider(names_from=test, values_from=signif_label, values_fill=""),
    by="anno"
  ) %>% 
  mutate(anno = factor(anno, levels = 
                         FetchData(data, anno_col) %>% pull(!!sym(anno_col)) %>% levels()))

summary_plot_both <- summary_plot_both %>%
  mutate(frac_active_signed = ifelse(strain==strainA, -frac_active, frac_active)) %>% 
  arrange(desc(anno))
summary_plot_both$strain <- factor(summary_plot_both$strain,
                                   levels = c("C57Bl", "BTBR"))

#### 1. Baseline ----
baseline_plot <- summary_plot_both %>%
  filter(condition=="ctrl") %>%
  mutate(anno = factor(anno, 
                       levels = summary_plot_both %>% select(anno) %>% 
                         distinct() %>% mutate(lvl = paste0(anno)) %>% 
                         pull(lvl))) %>% 
  ggplot(aes(x=frac_active_signed, y=anno, fill=strain)) +
  geom_col(width=0.6) +
  geom_vline(xintercept = 0) +
  scale_x_continuous(labels = abs) +
  labs(x="Fraction of activated cells", y="Cluster", fill="Strain") +
  theme_bw() +
  scale_fill_manual(values = c("orange", "purple2")) +
  ggtitle("Activated cells in control")  &
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  ); baseline_plot
baseline_plot + theme(
  axis.text.y = element_text(size = 15, color = "black"),
  axis.text.x = element_text(size = 15),
  panel.grid.major.x = element_blank(),
  panel.grid.minor.x = element_blank(),
  panel.grid.major.y = element_blank(),
  axis.ticks.x = element_line(color = "grey70")
) +
  xlim(-1,1) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 2) +
  geom_vline(xintercept = 0, color = "black", linewidth = 1) +
  scale_x_continuous(breaks = c(-1,-0.5,0,0.5,1), 
                     labels = c(1,0.5,0,0.5,1),
                     limits = c(-1,1))
ggsave(filename = file.path(dir_act, paste0(anno_col, "_baseline", ".png")),
       dpi = 800, bg = "transparent", 
       width = 5.2, height = 5) 

# horizontal
summary_plot_both %>%
  filter(condition=="ctrl") %>%
  mutate(anno = factor(paste0(anno, Baseline_Fisher),
                       levels = summary_plot_both %>% select(anno, Baseline_Fisher) %>% 
                         distinct() %>% mutate(lvl = paste0(anno, Baseline_Fisher)) %>% 
                         pull(lvl) %>% rev())) %>% 
  mutate(frac_active_signed = ifelse(frac_active_signed == 0,
                                     ifelse(strain == "C57Bl", -0.02, 0.02),
                                     frac_active_signed)) %>% 
  ggplot(aes(x=-frac_active_signed, y=anno, fill=strain)) +
  geom_col(width=0.6) +
  # geom_vline(xintercept = 0) +
  scale_x_continuous(labels = abs) +
  labs(x="Fraction of activated cells", y="Cluster", fill="Strain") +
  theme_bw() +
  scale_fill_manual(values = c("orange", "purple2")) +
  ggtitle("Activated cells in control") +
  labs(title = NULL) +
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  ) + theme(
    axis.text.y = element_text(size = 15, color = "black"),
    axis.text.x = element_text(size = 15),
    axis.line = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.x = element_line(color = "grey70")
  ) +
  xlim(-1,1) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 2) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.1) +
  scale_x_continuous(breaks = c(-1,-0.5,0,0.5,1), 
                     labels = c(1,0.5,0,0.5,1),
                     limits = c(-1,1)) +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid = element_blank())
ggsave(filename = file.path(dir_act, paste0(anno_col, "_baseline_hor", ".png")),
       dpi = 800, bg = "transparent", 
       width = 7.5, height = 4.5) 


#### 1-2. Exp ----
exp_plot <- summary_plot_both %>%
  filter(condition=="exp") %>%
  mutate(anno = factor(anno, 
                       levels = summary_plot_both %>% select(anno) %>% 
                         distinct() %>% mutate(lvl = paste0(anno)) %>% 
                         pull(lvl))) %>% 
  ggplot(aes(x=frac_active_signed, y=anno, fill=strain)) +
  geom_col(width=0.6) +
  geom_vline(xintercept = 0) +
  scale_x_continuous(labels = abs) +
  labs(x="Fraction of activated cells", y="Cluster", fill="Strain") +
  theme_bw() +
  scale_fill_manual(values = c("orange", "purple2")) +
  ggtitle("Activated cells in experiment")  &
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  ); exp_plot

exp_plot + theme(
  axis.text.y = element_text(size = 15, color = "black"),
  axis.text.x = element_text(size = 15),
  panel.grid.major.x = element_blank(),
  panel.grid.minor.x = element_blank(),
  panel.grid.major.y = element_blank(),
  axis.ticks.x = element_line(color = "grey70")
) +
  xlim(-1,1) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 2) +
  geom_vline(xintercept = 0, color = "black", linewidth = 1) +
  scale_x_continuous(breaks = c(-1,-0.5,0,0.5,1), 
                     labels = c(1,0.5,0,0.5,1),
                     limits = c(-1,1))
ggsave(filename = file.path(dir_act, paste0(anno_col, "_exp_large", ".png")),
       dpi = 800, bg = "transparent", 
       width = 5.2, height = 5) 

# horizontal
summary_plot_both %>%
  filter(condition=="exp") %>%
  mutate(anno = factor(paste0(anno, Baseline_Fisher_2),
                       levels = summary_plot_both %>% select(anno, Baseline_Fisher_2) %>% 
                         distinct() %>% mutate(lvl = paste0(anno, Baseline_Fisher_2)) %>% 
                         pull(lvl) %>% rev())) %>% 
  mutate(frac_active_signed = ifelse(frac_active_signed == 0,
                                     ifelse(strain == "C57Bl", -0.02, 0.02),
                                     frac_active_signed)) %>% 
  ggplot(aes(x=-frac_active_signed, y=anno, fill=strain)) +
  geom_col(width=0.6) +
  # geom_vline(xintercept = 0) +
  scale_x_continuous(labels = abs) +
  labs(x="Fraction of activated cells", y="Cluster", fill="Strain") +
  theme_bw() +
  scale_fill_manual(values = c("orange", "purple2")) +
  ggtitle("Activated cells in experiment")  +
  labs(title = NULL) +
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  ) + theme(
    axis.text.y = element_text(size = 15, color = "black"),
    axis.text.x = element_text(size = 15),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.x = element_line(color = "grey70")
  ) +
  xlim(-1,1) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 2) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.1) +
  scale_x_continuous(breaks = c(-1,-0.5,0,0.5,1), 
                     labels = c(1,0.5,0,0.5,1),
                     limits = c(-1,1)) +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid = element_blank())
ggsave(filename = file.path(dir_act, paste0(anno_col, "_exp_hor", ".png")),
       dpi = 800, bg = "transparent", 
       width = 7.5, height = 4.5) 


## Split by sex -----

### anno broad ----
strainA <- "C57Bl"
strainB <- "BTBR"
anno_col <- "anno_broad"

meta <- data@meta.data %>% tibble::rownames_to_column("cell_id")
meta[[anno_col]] <- as.character(meta[[anno_col]])
meta$strain <- factor(meta$strain, levels = c(strainA, strainB))

meta <- meta %>% filter(sex_predicted != "undefined")

#### ==== 1. Summary per cluster / sex ====
summary_table <- meta %>%
  group_by(!!sym(anno_col), strain, condition, sex_predicted) %>%  
  summarise(
    n_total = n(),
    n_active = sum(IEG == "Activated"),
    frac_active = ifelse(n_total > 0, n_active / n_total, NA_real_),
    .groups = "drop"
  )

c57bl_plot <- summary_table %>%
  filter(strain=="C57Bl") %>%
  mutate(frac_active = ifelse(condition == "exp", frac_active * -1, frac_active)) %>% 
  mutate(anno = factor(anno_broad,
                       levels(data$anno_broad)),
         sex_predicted = factor(sex_predicted,
                                levels = c("male", "female"))) %>% 
  ggplot(aes(x=frac_active, y=anno, fill=sex_predicted)) +
  geom_col(width=0.7, position = position_dodge()) +
  geom_vline(xintercept = 0) +
  scale_x_continuous(labels = abs) +
  labs(x="Fraction of activated cells", y="Cluster", fill="Strain") +
  theme_bw() +
  scale_fill_manual(values = c("pink", "dodgerblue") %>% rev()) +
  ggtitle("Activated cells in C57Bl") + theme(
    axis.text.y = element_text(size = 15, color = "black"),
    axis.text.x = element_text(size = 15),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.x = element_line(color = "grey70")
  ) +
  xlim(-1,1) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 2) +
  geom_vline(xintercept = 0, color = "black", linewidth = 1) +
  scale_x_continuous(breaks = c(-1,-0.5,0,0.5,1), 
                     labels = c(1,0.5,0,0.5,1),
                     limits = c(-1,1)) +
  coord_flip()  +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()) &
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    plot.margin = margin(2,2,2,50)
  ); c57bl_plot
ggsave(filename = file.path(dir_act, paste0("anno_broad", "_c57bl_sex", ".png")),
       dpi = 800, bg = "transparent", 
       width = 8, height = 3.5) 


btbr_plot <- summary_table %>%
  filter(strain=="BTBR") %>%
  mutate(frac_active = ifelse(condition == "exp", frac_active * -1, frac_active)) %>% 
  mutate(anno = factor(anno_broad,
                       levels(data$anno_broad)),
         sex_predicted = factor(sex_predicted,
                                levels = c("male", "female"))) %>% 
  ggplot(aes(x=frac_active, y=anno, fill=sex_predicted)) +
  geom_col(width=0.7, position = position_dodge()) +
  geom_vline(xintercept = 0) +
  scale_x_continuous(labels = abs) +
  labs(x="Fraction of activated cells", y="Cluster", fill="Strain") +
  theme_bw() +
  scale_fill_manual(values = c("pink", "dodgerblue") %>% rev()) +
  ggtitle("Activated cells in BTBR") + theme(
    axis.text.y = element_text(size = 15, color = "black"),
    axis.text.x = element_text(size = 15),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.x = element_line(color = "grey70")
  ) +
  xlim(-1,1) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 2) +
  geom_vline(xintercept = 0, color = "black", linewidth = 1) +
  scale_x_continuous(breaks = c(-1,-0.5,0,0.5,1), 
                     labels = c(1,0.5,0,0.5,1),
                     limits = c(-1,1)) +
  coord_flip()  +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()) &
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    plot.margin = margin(2,2,2,50)
  ); btbr_plot
ggsave(filename = file.path(dir_act, paste0("anno_broad", "_btbr_sex", ".png")),
       dpi = 800, bg = "transparent", 
       width = 8, height = 3.5) 

### anno ----
strainA <- "C57Bl"
strainB <- "BTBR"
anno_col <- "anno"

meta <- data@meta.data %>% tibble::rownames_to_column("cell_id")
meta[[anno_col]] <- as.character(meta[[anno_col]])
meta$strain <- factor(meta$strain, levels = c(strainA, strainB))

meta <- meta %>% filter(sex_predicted != "undefined")

#### ==== 1. Summary per cluster / sex ====
summary_table <- meta %>%
  group_by(!!sym(anno_col), strain, condition, sex_predicted) %>%  
  summarise(
    n_total = n(),
    n_active = sum(IEG == "Activated"),
    frac_active = ifelse(n_total > 0, n_active / n_total, NA_real_),
    .groups = "drop"
  )

c57bl_plot <- summary_table %>%
  filter(strain=="C57Bl") %>%
  mutate(frac_active = ifelse(condition == "exp", frac_active * -1, frac_active)) %>% 
  mutate(anno = factor(anno,
                       levels(data$anno)),
         sex_predicted = factor(sex_predicted,
                                levels = c("male", "female"))) %>% 
  mutate(frac_active = ifelse(frac_active == 0,
                              ifelse(condition == "exp", -0.02, 0.02),
                              frac_active)) %>% 
  ggplot(aes(x=frac_active, y=anno, fill=sex_predicted)) +
  geom_col(width=0.7, position = position_dodge()) +
  scale_x_continuous(labels = abs) +
  labs(x="Fraction of activated cells", y="Cluster", fill="Strain") +
  theme_bw() +
  scale_fill_manual(values = c("pink", "dodgerblue") %>% rev()) +
  ggtitle("Activated cells in C57Bl") + theme(
    axis.text.y = element_text(size = 15, color = "black"),
    axis.text.x = element_text(size = 15),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.x = element_line(color = "grey70")
  ) +
  xlim(-1,1) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 2) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.1) +
  scale_x_continuous(breaks = c(-1,-0.5,0,0.5,1), 
                     labels = c(1,0.5,0,0.5,1),
                     limits = c(-1,1)) +
  coord_flip()  +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid = element_blank()) &
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  ); c57bl_plot
ggsave(filename = file.path(dir_act, paste0("anno", "_c57bl_sex", ".png")),
       dpi = 800, bg = "transparent", 
       width = 7.5, height = 4.5) 


btbr_plot <- summary_table %>%
  filter(strain=="BTBR") %>%
  mutate(frac_active = ifelse(condition == "exp", frac_active * -1, frac_active)) %>% 
  mutate(anno = factor(anno,
                       levels(data$anno)),
         sex_predicted = factor(sex_predicted,
                                levels = c("male", "female"))) %>% 
  mutate(frac_active = ifelse(frac_active == 0,
                              ifelse(condition == "exp", -0.02, 0.02),
                              frac_active)) %>% 
  ggplot(aes(x=frac_active, y=anno, fill=sex_predicted)) +
  geom_col(width=0.7, position = position_dodge()) +
  scale_x_continuous(labels = abs) +
  labs(x="Fraction of activated cells", y="Cluster", fill="Strain") +
  theme_bw() +
  scale_fill_manual(values = c("pink", "dodgerblue") %>% rev()) +
  ggtitle("Activated cells in BTBR") + theme(
    axis.text.y = element_text(size = 15, color = "black"),
    axis.text.x = element_text(size = 15),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.x = element_line(color = "grey70")
  ) +
  xlim(-1,1) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 2) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.1) +
  scale_x_continuous(breaks = c(-1,-0.5,0,0.5,1), 
                     labels = c(1,0.5,0,0.5,1),
                     limits = c(-1,1)) +
  coord_flip()  +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid = element_blank()) &
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  ); btbr_plot
ggsave(filename = file.path(dir_act, paste0("anno", "_btbr_sex", ".png")),
       dpi = 800, bg = "transparent", 
       width = 7.5, height = 4.5) 



# IEG score ----

ieg_genes <- c("Arc", "Bdnf", "Btg2", "Fos", "Fosl2", "Homer1", "Npas4", "Nr4a1")
expr <- GetAssayData(data, assay = "RNA", layer = "data")[ieg_genes, ]
thresh <- apply(expr, 1, quantile, 0.9)
binary <- sweep(expr, 1, thresh, ">") + 0

meta <- data@meta.data[,c("strain", "condition", "anno_broad", "anno")]

sum_frac <- function(cells) sum(rowMeans(binary[, cells, drop = FALSE]))

# anno broad
for (strain in c("C57Bl", "BTBR")) {
  cells_strain <- rownames(meta)[meta$strain == strain]
  clusters <- unique(meta[cells_strain, "anno_broad"])
  
  scores <- sapply(clusters, function(cl) {
    ctrl_cells <- rownames(meta)[meta$strain == strain & 
                                   meta$anno_broad == cl & 
                                   meta$condition == "ctrl"]
    exp_cells  <- rownames(meta)[meta$strain == strain & 
                                   meta$anno_broad == cl & 
                                   meta$condition == "exp"]
    
    # Drop cluster only if <3 cells in either condition
    if (length(ctrl_cells) < 3 || length(exp_cells) < 3) return(NA)
    
    sum_frac(exp_cells) - sum_frac(ctrl_cells)
  })
  
  df <- data.frame(cluster = clusters, score = scores, row.names = NULL)
  df <- df[!is.na(df$score), ]
  
  write.csv(df, 
            file.path(dir_act, paste0(strain, "_anno_broad_IEG_scores.csv")), 
            row.names = FALSE, quote = F)
}

# anno
for (strain in c("C57Bl", "BTBR")) {
  cells_strain <- rownames(meta)[meta$strain == strain]
  clusters <- unique(meta[cells_strain, "anno"])
  
  scores <- sapply(clusters, function(cl) {
    ctrl_cells <- rownames(meta)[meta$strain == strain & meta$anno == cl & meta$condition == "ctrl"]
    exp_cells  <- rownames(meta)[meta$strain == strain & meta$anno == cl & meta$condition == "exp"]
    
    # Drop cluster only if <3 cells in either condition
    if (length(ctrl_cells) < 3 || length(exp_cells) < 3) return(NA)
    
    sum_frac(exp_cells) - sum_frac(ctrl_cells)
  })
  
  df <- data.frame(cluster = clusters, score = scores, row.names = NULL)
  df <- df[!is.na(df$score), ]
  
  write.csv(df, 
            file.path(dir_act, paste0(strain, "_anno_IEG_scores.csv")), 
            row.names = FALSE, quote = F)
}


## Both anno and anno_broad ----

dir <- dir_act

# anno broad
df <- data.frame()
for (strain in c("C57Bl", "BTBR")) {
  df_i <- read.csv(file.path(dir, paste0(strain, "_anno_broad_IEG_scores.csv")))
  df_i$strain <- strain
  df <- rbind(df, df_i)
  rm(df_i); gc()
}
df <- df %>% 
  tidyr::spread(key = "strain", value = "score") %>% 
  tidyr::gather(key = "strain", value = "score", -cluster) %>% 
  filter(cluster != "Unassigned")
df$cluster <- factor(df$cluster,
                     levels = setdiff(levels(data$anno_broad),
                                      "Unassigned") %>% rev())
df$strain <- factor(df$strain, levels = c("C57Bl", "BTBR"))
gdata::mv("df", "broad_df")


# anno
df <- data.frame()
for (strain in c("C57Bl", "BTBR")) {
  df_i <- read.csv(file.path(dir, paste0(strain, "_anno_IEG_scores.csv")))
  df_i$strain <- strain
  df <- rbind(df, df_i)
  rm(df_i); gc()
}
df <- df %>% 
  tidyr::spread(key = "strain", value = "score") %>% 
  tidyr::gather(key = "strain", value = "score", -cluster) %>% 
  filter(cluster != "Unassigned")
df$cluster <- factor(df$cluster,
                     levels = setdiff(levels(data$anno),
                                      "Unassigned") %>% rev())
df$strain <- factor(df$strain, levels = c("C57Bl", "BTBR"))
gdata::mv("df", "fine_df")

### before plotting ----
# Pivot to wide
broad_wide <- broad_df %>%
  tidyr::pivot_wider(names_from = strain, values_from = score)
fine_wide  <- fine_df %>%
  tidyr::pivot_wider(names_from = strain, values_from = score)

# Define cluster orders (bottom-to-top in plot)
broad_order <- setdiff(levels(data$anno_broad),
                       "Unassigned")
broad_order <- broad_order[broad_order %in% broad_wide$cluster]

fine_base <- setdiff(levels(data$anno),
                     "Unassigned")
fine_base <- fine_base[fine_base %in% fine_wide$cluster]

# Build mapping
broad_clusters <- (subset(data, anno_broad != "Unassigned"))$anno_broad
fine_clusters <- (subset(data, anno != "Unassigned"))$anno
common_cells <- intersect(names(broad_clusters), names(fine_clusters))

mapping_df <- data.frame(
  cell  = common_cells,
  broad = broad_clusters[common_cells],
  fine  = fine_clusters[common_cells],
  stringsAsFactors = FALSE
) %>% distinct()

broad_to_fine <- mapping_df %>%
  group_by(broad) %>%
  summarise(fine_clusters = list(unique(fine)), .groups = "drop") %>%
  tibble::deframe()

# Arrange fine_order grouped by broad
grouped_fine <- c()
for (b in broad_order) {
  if (b %in% names(broad_to_fine)) {
    grouped_fine <- c(grouped_fine, sort(broad_to_fine[[b]], 
                                         decreasing = F) %>% as.character())
  }
}
fine_order <- grouped_fine[grouped_fine %in% fine_base]

# Set levels (first = bottom, last = top)
broad_wide <- broad_wide %>% mutate(cluster = factor(cluster, levels = broad_order %>% rev()))
fine_wide  <- fine_wide  %>% mutate(cluster = factor(cluster,  levels = fine_order %>% rev()))


# fix 'fine' order

broad_order <- rev(broad_order)
fine_order  <- rev(fine_order)

broad_wide <- broad_wide %>%
  mutate(cluster = factor(cluster, levels = broad_order))

fine_wide <- fine_wide %>%
  mutate(cluster = factor(cluster, levels = fine_order))

# long format

broad_long <- broad_wide %>%
  pivot_longer(-cluster, names_to = "strain", values_to = "score")

fine_long <- fine_wide %>%
  pivot_longer(-cluster, names_to = "strain", values_to = "score")

strain_levels <- c("C57Bl", "BTBR")

broad_long <- broad_long %>%
  mutate(strain = factor(strain, levels = strain_levels))

fine_long <- fine_long %>%
  mutate(strain = factor(strain, levels = strain_levels))


# params for rectangles 

n_strain <- length(strain_levels)

tile_w   <- 0.95
pad_x    <- 0.1
gap_y    <- 0.8
spacer_w <- 5


# x positions

x_broad <- seq_len(n_strain)

x_spacer_left  <- max(x_broad) + 0.5
x_spacer_right <- x_spacer_left + spacer_w

x_fine <- seq_len(n_strain) + x_spacer_right

broad_long <- broad_long %>%
  mutate(x = as.numeric(strain))

fine_long <- fine_long %>%
  mutate(x = as.numeric(strain) + x_spacer_right)


# y positions fine

fine_to_broad <- mapping_df %>%
  distinct(fine, broad)

fine_layout <- data.frame(fine = fine_order) %>%
  left_join(fine_to_broad, by = "fine") %>%
  mutate(
    group_change = broad != lag(broad, default = first(broad)),
    gap = cumsum(group_change) * gap_y,
    y_fine = row_number() + gap
  )

fine_y <- fine_layout %>% select(fine, y_fine)

fine_long <- fine_long %>%
  left_join(fine_y, by = c("cluster" = "fine"))

# y positions broad

broad_y_raw <- data.frame(
  broad = levels(broad_wide$cluster),
  y_raw = seq_along(levels(broad_wide$cluster))
) %>%
  mutate(y_broad = y_raw * 2)

offset <- mean(fine_y$y_fine) - mean(broad_y_raw$y_broad)

broad_y <- broad_y_raw %>%
  mutate(y_broad = y_broad + offset)

broad_long <- broad_long %>%
  left_join(broad_y, by = c("cluster" = "broad"))


# polygons

connector_df <- mapping_df %>%
  left_join(broad_y, by = "broad") %>%
  left_join(fine_y,  by = "fine") %>%
  group_by(broad) %>%
  summarise(
    yb_min = min(y_broad) - 1,
    yb_max = max(y_broad) + 1,
    yf_min = min(y_fine)  - 0.5,
    yf_max = max(y_fine)  + 0.5,
    .groups = "drop"
  ) %>%
  mutate(
    x_left  = x_spacer_left  + pad_x + 0.4,
    x_right = x_spacer_right - pad_x + 0.2
  )

poly_df <- connector_df %>%
  pmap_dfr(function(broad, yb_min, yb_max, yf_min, yf_max, x_left, x_right) {
    data.frame(
      broad = broad,
      x = c(x_left, x_right, x_right, x_left),
      y = c(yb_min, yf_min, yf_max, yb_max)
    )
  })

# frames

fine_frame_df <- connector_df %>%
  transmute(
    broad = broad,
    xmin  = min(x_fine) - tile_w / 2,
    xmax  = max(x_fine) + tile_w / 2,
    ymin  = yf_min + 0.05,
    ymax  = yf_max - 0.05
  )

broad_frame_df <- data.frame(
  xmin = min(x_broad) - tile_w / 2,
  xmax = max(x_broad) + tile_w / 2,
  ymin = min(broad_y$y_broad) - 0.95,  # half tile height
  ymax = max(broad_y$y_broad) + 0.95
)


# labels

broad_labels <- broad_y %>%
  mutate(
    x = min(x_broad) - 1,
    label = broad
  )

fine_labels <- fine_y %>%
  mutate(
    x = max(x_fine) + 1,
    label = fine
  )


### plot ----

broad_colors <- c(
  "CGE-derived" = wes_palette("Rushmore1")[c(1)],
  "MGE-derived" = wes_palette("Royal2")[3],
  "CEAm" = wes_palette("Royal2")[2],
  "CEAc.l" = wes_palette("AsteroidCity1", 13, type = "continuous")[2],
  "CEAc.l_act" = wes_palette("AsteroidCity1", 5, type = "continuous")[3],
  "IA" = wes_palette("AsteroidCity1", 20, type = "continuous")[8],
  "LA" = wes_palette("GrandBudapest1")[2],
  "BA" = wes_palette("GrandBudapest2")[2]
)

ggplot() +
  
  geom_polygon(
    data = poly_df,
    aes(x = x, y = y, group = broad, fill = broad),
    alpha = 0.6
  )  +
  scale_fill_manual(values = broad_colors, guide = 'none') +
  
  ggnewscale::new_scale_fill() +
  
  geom_tile(
    data = broad_long,
    aes(x = x, y = y_broad, fill = score),
    width = tile_w,
    height = 1.9,
    color = "white",
    linewidth = 0.2
  ) +
  
  geom_tile(
    data = fine_long,
    aes(x = x, y = y_fine, fill = score),
    width = tile_w,
    height = 0.95,
    color = "white",
    linewidth = 0.2
  ) +
  
  geom_text(
    data = broad_labels,
    aes(x = x, y = y_broad, label = label),
    hjust = 1,
    size = 3
  ) +
  
  geom_text(
    data = fine_labels,
    aes(x = x, y = y_fine, label = label),
    hjust = 0,
    size = 3
  ) +
  
  scale_x_continuous(
    breaks = c(x_broad, x_fine),
    labels = c(strain_levels, strain_levels),
    expand = c(0, 0)
  ) +
  
  scale_y_continuous(expand = c(0, 0)) +
  
  scale_fill_viridis_c() +
  
  guides(
    fill = guide_colorbar(
      direction = "horizontal",
      title.position = "top"
    )
  ) +
  
  coord_fixed(ratio = 1, clip = "off") +
  theme_minimal(base_size = 11) +
  
  scale_fill_gradient2(low="blue", high="red", mid="white", midpoint=0, na.value = "grey85") +
  geom_rect(
    data = fine_frame_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = NA,
    color = "black",
    linewidth = 0.1
  ) +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 5),
    axis.title = element_blank(),
    legend.position = "bottom",
    plot.margin = margin(5.5, 120, 5.5, 60),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent", colour = NA),
    panel.background = element_rect(fill = "transparent", colour = NA),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    panel.grid = element_blank()
  )
ggsave(filename = file.path(dir, paste0("both_anno", "_ht_colors", ".png")),
       dpi = 800, bg = "transparent", 
       width = 5.5, height = 7)



## Hochgerner ----

### IEG score ----

obj <- readRDS(file.path(e$step9_ref_dir, "neuro.rds"))
obj$celltype <- factor(obj$celltype,
                       levels = stringr::str_sort(obj$celltype %>% unique(), numeric = T))
obj$CellID <- Cells(obj)

data <- NormalizeData(obj, assay = "RNA") # normalization.method = "RC", scale.factor = 20000

counts <- GetAssayData(data, assay = "RNA", layer = "counts")  # or slot = "counts" in older Seurat
lib_sizes <- colSums(counts)
max_lib <- 30000
lib_sizes_capped <- pmin(lib_sizes, max_lib)
target <- 20000
normalized_matrix <- counts / lib_sizes_capped * target
normalized_matrix <- round(normalized_matrix)
data[["RNA"]] <- CreateAssay5Object(counts = counts, data = normalized_matrix)

# Define IEG genes
ieg_genes <- c("Arc", "Bdnf", "Btg2", "Fos", "Fosl2", "Homer1", "Npas4", "Nr4a1")

# Extract expression
expr <- GetAssayData(data, assay = "RNA", layer = "data")[ieg_genes, ]
thresh <- apply(expr, 1, quantile, 0.9)
binary <- sweep(expr, 1, thresh, ">") + 0

# Add metadata
meta <- data@meta.data[, c("FC.time", "celltype")]
meta$condition <- ifelse(meta$FC.time == 0, "ctrl", as.character(meta$FC.time))

sum_frac <- function(cells) sum(rowMeans(binary[, cells, drop = FALSE]))

clusters <- unique(meta$celltype)
timepoints <- sort(unique(meta$FC.time))
ctrl_cells_all <- rownames(meta)[meta$FC.time == 0]

scores <- sapply(clusters, function(cl) {
  
  # Cells in cluster
  cl_cells <- rownames(meta)[meta$celltype == cl]
  
  # Drop cluster if too few cells in control (<3)
  if (length(ctrl_cells_all[ctrl_cells_all %in% cl_cells]) < 3) return(NA)
  
  # Compute difference for each timepoint vs control
  diffs <- sapply(timepoints[timepoints != 0], function(tp) {
    tp_cells <- rownames(meta)[meta$celltype == cl & meta$FC.time == tp]
    if (length(tp_cells) < 3) return(NA)
    sum_frac(tp_cells) - sum_frac(ctrl_cells_all[ctrl_cells_all %in% cl_cells])
  })
  
  # Max difference across timepoints
  max(diffs, na.rm = TRUE)
})

df <- data.frame(cluster = clusters, score = scores, row.names = NULL) %>% 
  merge(
    table(obj$celltype) %>% as.data.frame() %>% 
      rename(cluster = Var1, N = Freq) %>% 
      mutate(less60 = N < 60) %>% select(cluster, less60),
    by = "cluster", all = TRUE
  ) %>% 
  mutate(score_less60 = ifelse(less60, NA, score))
write.csv(df, 
          file.path(dir, paste0("hochgerner_all_IEG_scores.csv")), 
          row.names = FALSE, quote = F)

### Plot ----
df <- read.csv(file.path(dir, "hochgerner_all_IEG_scores.csv"))
df$cluster <- as.character(df$cluster)

# manually select clusters 
spec <- tribble(
  ~row,~pattern,~times,
  1,"GABA.*-53-",1,
  2,"GABA.*-51-",1,
  3,"GABA.*-56-",1,
  3,"GABA.*-54-",1,
  4,"GABA.*-46-",1,
  5,"GABA.*-43-",1,
  5,"GABA.*-44-",1,
  6,"GABA.*-39-",1,
  7,"GABA.*-36-",1,
  7,"GABA.*-37-",1,
  8,"GABA.*-9-",1,
  8,"GABA.*-8-",1,
  9,"GABA.*-12-",4, 
  10,"GABA.*-12-",1,
  10,"GABA.*-3-",1,
  11,"GABA.*-3-",2, 
  12,"VGLUT.*(1-2-)",1,
  13,"VGLUT.*(1-28-)",1
)

# Resolve regex -> one actual cluster name
resolve_one <- function(clusters, pattern){
  hits <- clusters[str_which(clusters, pattern)]
  if (length(hits) == 0) { warning("No match: ", pattern); return(NA_character_) }
  if (length(hits) > 1) { warning("Multi match: ", pattern, " | using: ", hits[1]) }
  hits[1]
}

clusters_all <- unique(df$cluster)

spec_resolved <- spec %>%
  mutate(cluster = map_chr(pattern, ~ resolve_one(clusters_all, .x))) %>%
  filter(!is.na(cluster))

# Compute packed y-row starts for each block (row)
blocks <- spec_resolved %>%
  group_by(row) %>%
  summarise(block_height = max(times), .groups = "drop") %>%
  arrange(row) %>%
  mutate(block_start = 1L + lag(cumsum(block_height), default = 0L))

spec_packed <- spec_resolved %>%
  left_join(blocks, by = "row") %>%
  mutate(
    row_slot = map2(block_start, times, ~ .x:(.x + .y - 1L))
  ) %>%
  unnest(row_slot) %>%
  select(row, row_slot, cluster)

row_labels <- spec_packed %>%
  distinct(row_slot, cluster) %>%
  group_by(row_slot) %>%
  summarise(lab = paste(cluster, collapse = "/"), .groups = "drop")

gap <- 0.1

plot_data <- spec_packed %>%
  left_join(df %>% select(cluster, score_less60), by = "cluster") %>%
  left_join(row_labels, by = "row_slot") %>%
  group_by(row_slot) %>%
  mutate(
    x_pos  = if (n() == 1) 0 else seq(-gap, gap, length.out = n()),
    cl_num = str_extract(cluster, "(?<=-)\\d+(?=-)")
  ) %>%
  ungroup() %>%
  mutate(row_slot = factor(row_slot, levels = sort(unique(row_slot), decreasing = TRUE)))

# Plot
ggplot(plot_data, aes(x = x_pos, y = row_slot, fill = score_less60)) +
  geom_point(shape = 21, size = 10, color = "grey70", stroke = 0.4) +
  geom_text(aes(label = cl_num), size = 3.5, fontface = "bold", color = "grey40") +
  geom_text(aes(label = lab, x = -2), hjust = 1, size = 3) +
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = 0, na.value = "grey85",
    limits = range(df$score_less60, na.rm = TRUE)
  ) +
  scale_x_continuous(limits = c(-3, 1), expand = c(0, 0)) +
  theme_void() +
  theme(
    legend.position = "right",
    plot.margin = margin(5, 10, 5, 120),
    panel.background = element_rect(fill = "transparent"),
    plot.background  = element_rect(fill = "transparent", color = NA)
  ) +
  labs(fill = "Activation\nscore", title = "Activation score")

ggsave(filename = file.path(dir, paste0("hochgerner", "_point_filt_fig", "_all.png")),
       dpi = 600, bg = "transparent", 
       width = 7, height = 7)


# NEUROeSTIMator ----
library(neuroestimator)

dir.create(e$step11_neuroestim_dir)

# save counts
# counts <- GetAssayData(data, assay = "RNA", layer = "counts")

# # Run in terminal 
# remotes::install_git("https://research-git.uiowa.edu/michaelson-lab-public/neuroestimator")
# counts = read.csv("RNA_counts.csv", row.names = 1)
# colnames(counts) <- gsub("\\.", "-", colnames(counts))
# results = neuroestimator(counts, species = "mmusculus")
# dir.create(e$neuroestim_dir)
# write.csv(results, file = file.path(e$step11_neuroestim_dir, "results.csv"),
#           quote = F)


## Explore results ----

results <- read.csv(file.path(e$step11_neuroestim_dir, "results.csv"),
                    row.names = 1)
score <- setNames(results$predicted_activity, rownames(results))

data <- AddMetaData(data, score, "NE_score")

### UMAPS  ----
FeaturePlot(data, reduction = red, features = "NE_score", 
            split.by = "strain_condition", order = T,
            cols = c("grey85", "firebrick2")) &
  theme(
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA)
  )
ggsave(filename = file.path(
  e$step11_neuroestim_dir,
  "NE_score_umaps.png"
), dpi = 1000, width = 15, height = 3.5)


### Barplots ----
df_plot <- df %>% 
  group_by(strain, condition, anno) %>% 
  summarise(avg_score = mean(NE_score)) %>% 
  mutate(anno = factor(anno, levels = rev(levels(anno))))

ggplot(df_plot %>% 
         mutate(condition = factor(condition, levels = c("exp", "ctrl")),
                strain = factor(strain, levels = c("C57Bl", "BTBR"))), 
       aes(fill=condition, y=anno, x=avg_score)) +
  geom_col(position = position_dodge(preserve = "single"), width = 0.6, color = "grey") +
  facet_grid(. ~ strain) +
  labs(x="Mean activation score", y="Cluster", fill="Condition") +
  theme_bw() +
  scale_fill_manual(values = c("#EEDC82", "#B2DFEE")) &
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    panel.grid = element_blank(),
    axis.text.y = element_text(color = "black", size = 18),
    axis.text.x = element_text(color = "black", size = 9),
    axis.line.x = element_line(linewidth = 0.2),
    axis.ticks.x = element_line(linewidth = 0.2)
  )
ggsave(filename = file.path(
  e$step11_neuroestim_dir,
  "anno_c57bl_btbr_bar.png"
), dpi = 1000, width = 9, height = 8.5)


### Heatmap ----
df_plot2 <- df_plot %>% 
  tidyr::spread(key = "condition", value = "avg_score", drop = F) %>% 
  mutate(delta = exp - ctrl,
         strain = factor(strain, levels = c("C57Bl", "BTBR")))

ggplot(df_plot2, aes(x=strain, y=anno, fill=delta)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", na.value = "grey85") +
  theme_bw() +
  labs(x="Strain", y="Cluster", fill="Activation gain") +
  ggtitle("Activation gain (exp - ctrl)") &
  theme(
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(size = 15, color = "black"),
    panel.border = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    panel.background = element_rect(fill = "transparent"),
    plot.background = element_rect(fill = "transparent",
                                   color = NA),
    panel.grid = element_blank()
  )
ggsave(filename = file.path(
  e$step11_neuroestim_dir,
  "anno_delta_ht.png"
), dpi = 1000, width = 6, height = 7)
