# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

rm(list = ls())
library(dplyr)
library(tidyr)
library(ggplot2)


outdir <- "Z:/dengya/projects/tmt-integrator/Figures/TMT35"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)

sample_info_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD054559/experiment_annotation.tsv"

fp_r_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD054559/ratio_gene_MD.tsv"
fp_abn_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD054559/abundance_gene_MD.tsv"
dep_result_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD054559/TMT35_DE_results.csv"


# ----------
# Load data
# ----------
sample_info <- read.delim(sample_info_file) %>%
  dplyr::mutate(plex = ifelse(plex=="TMTD","TMTproD","TMTpro"))

ratio_data <- read.delim(fp_r_file,check.names = F) %>%
  dplyr::select(Index, all_of(sample_info$sample))

abn_data <- read.delim(fp_abn_file,check.names = F) %>%
  dplyr::select(Index, all_of(sample_info$sample))



# ----------
# Fig6d - Intensity Boxplot and protein count Barplot
# ----------
channel_orders <- c("127N","127C","128N","128ND","128C","128CD",
                    "129N","129ND","129C","129CD","130N","130ND","130C","130CD",
                    "131N","131ND","131C","131CD","132N","132ND","132C","132CD", 
                    "133N","133ND","133C","133CD","134N","134ND","134C","134CD",
                    "135ND","135CD")

expr_data_long <- ratio_data %>%
  tidyr::pivot_longer(cols = -Index, names_to = "sample", values_to = "intensity") %>%
  dplyr::filter(!is.na(intensity)) %>%
  dplyr::left_join(., sample_info[,c("sample","channel","plex","condition")], by="sample") %>%
  dplyr::filter(channel %in% channel_orders)
expr_data_long$channel <- factor(expr_data_long$channel,levels = channel_orders)


plex_colors <- c("TMTpro"="black","TMTproD"="#F8766D")
label_colors <- rep("black", length(channel_orders))
names(label_colors) <- channel_orders
label_colors[names(label_colors) %in% sample_info[sample_info$plex=="TMTproD","channel"]] <- plex_colors["TMTproD"]


# Create density using ggplot2
ggplot(expr_data_long, aes(x = intensity, color=sample)) +
  geom_density(linewidth = 0.25, show.legend = FALSE) +
  labs(x="log2(intensity)", y="Density",color="Plex") +
  xlim(-min(abs(range(expr_data_long$intensity))),min(abs(range(expr_data_long$intensity)))) +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25)
  )  

ggsave(filename = file.path(outdir, "channel_abundance_density.pdf"), 
       device = cairo_pdf, width = 3, height = 3, units = "in")


# ----------
# Fig6e - PCA
# ----------
get_pca_scores  <- function(d,
                            id_cols = c("Index"),
                            group_mapping = NULL,
                            group_colname = NULL,
                            topN = 500,
                            complete = TRUE, 
                            missPercentage = 0.99,
                            scale = TRUE,
                            max_pc = 10) {
  
  sample_cols <- setdiff(colnames(d), id_cols)
  data <- d[,sample_cols]
  rownames(data) <- d[,id_cols]
  if(complete==TRUE){
    data <- data[complete.cases(data),]
    print(paste0("the complete data dimension is ", nrow(data)))
    df <- data
    topN <- nrow(data)
  } else {
    if(missPercentage < 1.0){
      data <- data[rowSums(is.na(data)) < length(sample_cols)* missPercentage, ]
    }else{
      data <- data[complete.cases(data),]
    }
    print(paste0("the input data dimension is ", nrow(df)))
    
    var <- apply(data, 1, sd)
    # Check for valid 'topN' value
    if(topN > nrow(data)) {
      message(paste("'n' argument is larger than number of features availble(",
                    nrow(data), ").", nrow(data), "features will be used for PCA calculation."))
      df <- data
      topN <- nrow(data)
    } else {
      df <- data[order(var, decreasing = TRUE)[seq_len(topN)],]
      message(paste(nrow(df), "features will be used for PCA calculation."))
    }
  }
  
  
  # tdf <- t(df[,sample_cols])
  tdf <- t(df)
  pca_res <- prcomp(tdf, scale = scale)
  pca_scores <- as.data.frame(pca_res$x)[,1:max_pc]
  
  summary_res <- summary(pca_res)
  summary_res <- summary_res$importance[,1:max_pc]
  
  if(is.null(group_mapping)) {
    pca_score_df <- data.frame(sample = rownames(pca_scores),
                               pca_scores,
                               row.names = NULL)
    
  }else{
    pca_score_df <- data.frame(sample = rownames(pca_scores),
                               Group = group_mapping[, group_colname],
                               pca_scores,
                               row.names = NULL)
    
  }
  
  return(list("pca_res"=pca_res,
              "pca_scores"=pca_score_df,
              "importance"=summary_res,
              "topN"=topN))
  
}

sample_list <- intersect(colnames(abn_data),sample_info$sample)
pca_res <- get_pca_scores(d = abn_data,
                          id_cols = c("Index"),
                          group_mapping = sample_info[sample_info$sample %in% sample_list,],
                          group_colname = "condition",
                          complete = TRUE,
                          scale = TRUE,
                          max_pc = 2) 
pca_df <- pca_res$pca_scores %>%
  dplyr::left_join(sample_info[,c("sample","plex","channel")], by = "sample") %>%
  dplyr::rename(sample_name=sample) %>%
  dplyr::mutate(Category = paste(plex, Group)) 
pca_df$Category[pca_df$Category=="TMTpro aaa"] <- "TMTpro Bridge"
pca_df$Category[pca_df$Category=="TMTpro bbb"] <- "TMTpro Bridge"
pca_df$Category[pca_df$Category=="TMTproD ddd"] <- "TMTproD Bridge"
pca_df$Category <- factor(pca_df$Category, levels = c("TMTproD HCT", "TMTpro HCT",
                                                      "TMTproD HEK", "TMTpro HEK",
                                                      "TMTproD Bridge", "TMTpro Bridge"))
percent <- round(pca_res$importance[2,] * 100,1)
my_colors <- RColorBrewer::brewer.pal(12, "Paired")
ggplot(pca_df, aes(x=PC1, y=PC2, fill=Category)) +
  geom_point(shape=21, size=4, color="black", alpha=50, stroke=0.25) +
  scale_fill_manual(values = c("TMTproD HCT" = "#33A02C", "TMTpro HCT" = "#B2DF8A",
                               "TMTproD Bridge" = "#E31A1C", "TMTpro Bridge" = "#FB9A99",
                               "TMTproD HEK" = "#1F78B4", "TMTpro HEK" = "#A6CEE3")) +
  labs(x=paste0("PC1: ",percent[1],"%"),y=paste0("PC2: ",percent[2],"%")) +
  theme_classic() +
  guides(fill = guide_legend(override.aes = list(size = 1.5, linewidth=0.15),
                             nrow = 3)) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(1,1),
    legend.justification = c(1, 1),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6), 
    legend.key.size = unit(0.03, "cm"),    
    legend.spacing.y = unit(0.005, "cm"),
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color="white")
  )

ggsave(filename = file.path(outdir, "PCA.pdf"), width = 3, height = 3, units = "in")



# ----------
# Fig6f - Correlation analysis of DEPs between IHCF0 and MCF7 derived from both DIA and TMT
# rho, Spearman correlation coefficient; R, Pearson correlation coefficient
# ----------
de_results <- read.csv(dep_result_file) %>%
  dplyr::select(Protein.ID, Gene.Name, all_of(starts_with("HEK_vs_HCT_")), all_of(starts_with("HEK.D_vs_HCT.D_"))) %>%
  dplyr::filter(!is.na(HEK_vs_HCT_log2.fold.change) & !is.na(HEK.D_vs_HCT.D_log2.fold.change)) %>%
  dplyr::mutate(Dataset="TMT35")

max_log2fc <- max(max(de_results$HEK_vs_HCT_log2.fold.change), 
                  max(de_results$HEK.D_vs_HCT.D_log2.fold.change)) + 0.1
min_log2fc <- min(min(de_results$HEK_vs_HCT_log2.fold.change), 
                  min(de_results$HEK.D_vs_HCT.D_log2.fold.change)) - 0.1
ggplot(de_results, aes(x=`HEK_vs_HCT_log2.fold.change`,y=`HEK.D_vs_HCT.D_log2.fold.change`)) +
  geom_point(shape = 21, fill = NA, color="#6A3D9A", size = 1, stroke = 0.5, alpha=0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color="black", fill = NA, linetype="dashed", linewidth=0.5) +
  ggpubr::stat_cor(
    aes(label = after_stat(..rr.label..)),
    label.x = min_log2fc, label.y = max_log2fc
  ) +
  labs(x="TMTpro: log2(HEK/HCT)", y="TMTproD: log2(HEK/HCT)") +
  xlim(min_log2fc,max_log2fc) +
  ylim(min_log2fc,max_log2fc) +
  theme_classic() +
  theme(
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25)
  ) +
  coord_fixed(ratio = 1)

ggsave(filename = file.path(outdir, "TMT_TMTD_DE_correlation.pdf"), 
       device = cairo_pdf, width = 3, height = 3, units = "in")


















