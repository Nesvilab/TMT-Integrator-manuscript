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
library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(tidyverse)
library(scales)
library(corrplot)
library(ComplexHeatmap)
library(circlize)
library(tibble)
library(matrixStats)
library(ggpubr)


outdir <- "Z:/dengya/projects/tmt-integrator/Figures/TMT35" 
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)



calculate_CV <- function(data, type, groups) {
  samples <- colnames(data)[-1] 
  
  data_long <- data %>%
    dplyr::mutate(across(all_of(samples), ~ 2^.x)) %>%
    tidyr::pivot_longer(cols = all_of(samples), names_to = "sample", values_to = "intensity") %>%
    dplyr::mutate(group = purrr::map_chr(sample, ~ {
      matched_group <- groups[which(sapply(groups, function(g) grepl(g, .x)))]
      if (length(matched_group) > 0) matched_group[1] else NA_character_
    })) %>% 
    dplyr::filter(!is.na(group))  # keep only matched groups
  
  # calculate CV by gene and group
  data_cv <- data_long %>%
    dplyr::group_by(Index, group) %>%
    dplyr::filter(sum(!is.na(intensity)) >= 2) %>%
    dplyr::summarise(cv = sd(intensity, na.rm = TRUE) / mean(intensity, na.rm = TRUE),
                     .groups = "drop") %>% 
    dplyr::mutate(data = type)
  
  return(data_cv)
}



# =====================
# TMT 35plex
# =====================
quantfile <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD054559/abundance_gene_MD.tsv"
metafile <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD054559/experiment_annotation.tsv"


annot <- fread(metafile, check.names = F, data.table = F)
df <- fread(quantfile, check.names = F, data.table = F) %>%
  dplyr::mutate(across(where(is.numeric), ~ 2^.x))


cell_types <- c("HEK","HCT")

# CV boxplot
eval_cv_df <- data.frame()
for(ctype in cell_types) {
  cv_df <- df %>%                     
    dplyr::mutate(
      cv = {
        m <- dplyr::select(., matches(ctype)) %>% as.matrix()
        mu <- rowMeans(m, na.rm = TRUE)
        sd <- matrixStats::rowSds(m, na.rm = TRUE)
        cvp <- sd / mu * 100
        round(replace(cvp, !is.finite(cvp), NA_real_), 2)         
      },
      type = ctype
    ) %>%
    dplyr::select(Index, cv, type)
  
  eval_cv_df <- rbind(eval_cv_df, cv_df)
}

medians <- eval_cv_df %>% 
  dplyr::group_by(type) %>%
  dplyr::summarise(median_cv=median(cv),
                   nfeature=length(cv))

p <- ggplot(eval_cv_df, aes(x=type, y=cv, color=type)) +
  geom_boxplot(linewidth=0.25, outlier.size = 0.5, show.legend = F) +
  geom_text(data=medians, 
            aes(x = type,
                y = median_cv,
                label = paste0("median:",median_cv,"%")), 
            color = "black") +
  ylim(0,30) +
  labs(x="Cell line",y="CV (%)") +
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    panel.grid = element_blank(),
    axis.text = element_text(color="black"),
    axis.ticks = element_line(linewidth = 0.25),
    axis.line = element_line(linewidth = 0.25)
  )
p
ggsave(filename = file.path(outdir, "TMT35_techreplicate_CV.png"), width = 4, height = 4, dpi = 300, units = "in")



# Hierarchical clustering heatmap using log2 data
exp_data <- fread(quantfile, check.names = F, data.table = F) %>%
  tibble::column_to_rownames(var = "Index") %>%
  dplyr::select(dplyr::matches("_HEK|_HCT")) 

mapping <- annot[annot$sample %in% colnames(exp_data), c("sample","plex","condition")] %>%
  dplyr::mutate(Category=ifelse(plex=="TMTD", paste0("TMTproD ",condition), paste0("TMTpro ",condition)))
match_idx <- match(colnames(exp_data), mapping$sample)
mapping$sample_name <- sapply(gsub("_HEK|_HCT", "", mapping$sample), function(x){
  if(!grepl("D$",x)) {
    gsub("(.*)$","non-deuterated \\1",x)
  } else {
    gsub("(.*)D$","deuterated \\1",x)
  }
})


color_plans <- c(
  "TMTproD HCT" = "#33A02C",
  "TMTpro HCT" = "#B2DF8A",
  "TMTproD Bridge" = "#E31A1C",
  "TMTpro Bridge" = "#FB9A99",
  "TMTproD HEK" = "#1F78B4",
  "TMTpro HEK" = "#A6CEE3"
)

ha = HeatmapAnnotation(
  Category = mapping$Category,
  col = list(Category = color_plans),
  annotation_name_gp = gpar(fontsize = 10),
  annotation_legend_param = list(
    title_gp = gpar(fontsize = 8),
    labels_gp = gpar(fontsize = 6)
  ),
  gp = gpar(col = "white", lwd = 0.25, height = unit(0.5, "mm"))
)

cell_col_fun = circlize::colorRamp2(c(-4, 0, 4), rev(RColorBrewer::brewer.pal(3, "RdBu")))
ht1 <- Heatmap(t(scale(t(exp_data))), 
               top_annotation = ha, 
               name = "z-score", 
               show_row_names = FALSE,
               use_raster = FALSE,
               column_names_gp = grid::gpar(fontsize = 6),
               heatmap_legend_param = list(
                 title_gp = gpar(fontsize = 8),
                 labels_gp = gpar(fontsize = 6)
               ),
               col = cell_col_fun
)

png(filename = file.path(outdir, "TMT35_sample_hclust_heatmap.png"), width = 8, height = 8, res = 300, units = "in")
draw(ht1, heatmap_legend_side = "right", merge_legend = TRUE)
dev.off()

ht_grob <- grid::grid.grabExpr(draw(ht1, heatmap_legend_side = "right", merge_legend = TRUE))

ggpubr::ggarrange(ht_grob, p, ncol = 2, widths = c(1.8, 1))
ggsave(filename = file.path(outdir, "TMT35_combined_plots.png"), width = 7.8, height = 5, dpi = 300, units = "in")
ggsave(filename = file.path(outdir, "TMT35_combined_plots.pdf"), width = 7.8, height = 5, dpi = 300)





































