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
library(data.table)
library(dplyr)
library(stringr)
library(tibble)
library(tidyr)
library(purrr)
library(ggplot2)
library(ggpattern)
library(ggpointdensity)
library(ggpubr)


outdir <- "Z:/dengya/projects/tmt-integrator/Figures/Astral_TMT_DIA"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)

sample_info_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD058918/Astral_DIA/fragpipe-files.fp-manifest"
fp_tmt_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD058918/Astral_TMT/abundance_gene_MD.tsv"
fp_dia_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD058918/Astral_DIA/report.gg_matrix.tsv"


sample_info <- tibble("cell_line"=rep(c("IHCF0","IHCF20","IHCF40","HCT116","HeLa","MCF7"),each=3),
                      "replicate"=rep(c("1","2","3"),6),
                      "sample"=paste0(cell_line,"_",replicate))


# ----------
# Load data
# ----------
tmt_data <- fread(fp_tmt_file, data.table = FALSE) %>%
  dplyr::rename_with(~ str_replace_all(., c(
    "sample1_IHCF0" = "IHCF0_1",
    "sample2_IHCF0" = "IHCF0_2",
    "sample3_IHCF0" = "IHCF0_3",
    "sample4_IHCF20" = "IHCF20_1",
    "sample5_IHCF20" = "IHCF20_2",
    "sample6_IHCF20" = "IHCF20_3",
    "sample7_IHCF40" = "IHCF40_1",
    "sample8_IHCF40" = "IHCF40_2",
    "sample9_IHCF40" = "IHCF40_3",
    "sample10_HCT116" = "HCT116_1",
    "sample11_HCT116" = "HCT116_2",
    "sample12_HCT116" = "HCT116_3",
    "sample13_HeLa" = "HeLa_1",
    "sample14_HeLa" = "HeLa_2",
    "sample15_HeLa" = "HeLa_3",
    "sample16_MCF7" = "MCF7_1",
    "sample17_MCF7" = "MCF7_2",
    "sample18_MCF7" = "MCF7_3"
  ))) %>%
  dplyr::select(Index,matches("^IHCF|^HCT116|^HeLa|^MCF7"))

meta_data <- fread(sample_info_file, data.table = FALSE) %>%
  dplyr::rename(File=V1,cell_line=V2,replicate=V3,data_type=V4) %>%
  dplyr::mutate(sample = paste0(cell_line, "_", replicate))

dia_data <- fread(fp_dia_file, data.table = FALSE) %>%
  dplyr::rename(Index=Genes) %>%
  dplyr::rename_with(~ meta_data$sample[match(., meta_data$File)], starts_with("E:")) %>%
  dplyr::mutate(across(where(is.numeric), log2))


# ----------
# Fig6a - Barplot/Upset plot for protein identification 
# ----------
tmt_summary <- tmt_data %>%
  dplyr::select(-Index) %>%
  dplyr::mutate(
    non_na_count = rowSums(!is.na(.)), 
    total_samples = ncol(.),
    Category = dplyr::case_when(
      non_na_count == total_samples ~ "quantified in all samples",
      non_na_count > total_samples / 2 ~ "quantified in > half",
      TRUE ~ "quantified in ≤ half"
    )
  ) %>%
  dplyr::count(Category) %>%
  dplyr::mutate(Dataset="TMT") 

dia_summary <- dia_data %>%
  dplyr::select(-Index) %>%
  dplyr::mutate(
    non_na_count = rowSums(!is.na(.)), 
    total_samples = ncol(.),
    Category = dplyr::case_when(
      non_na_count == total_samples ~ "quantified in all samples",
      non_na_count > total_samples / 2 ~ "quantified in > half",
      TRUE ~ "quantified in ≤ half"
    )
  ) %>%
  dplyr::count(Category) %>%
  dplyr::mutate(Dataset="DIA")


color_plan <- c("quantified in ≤ half" = "#C6DBEF",
                "quantified in > half" = "#6BABD9", 
                "quantified in all samples" = "#1F78B4")
cnt_df <- rbind(tmt_summary, dia_summary) %>%
  dplyr::mutate(Category = factor(Category, levels = rev(names(color_plan)))) %>%
  dplyr::arrange(Dataset, Category) %>%
  dplyr::group_by(Dataset) %>%
  dplyr::mutate(Cumulative_n = cumsum(n)) %>%
  dplyr::mutate(Position = (Cumulative_n - n) + n/2) %>%
  dplyr::mutate(Label = ifelse(grepl("all samples",Category),paste0(n, " quantified in\nall samples"), paste0(n, " ", Category))) %>%
  dplyr::ungroup()
cnt_df$Category <- factor(cnt_df$Category, levels = names(color_plan))

ggplot(cnt_df, aes(x=Dataset, y=n, fill=Category)) +
  geom_bar(stat = "identity", position = "stack", show.legend = TRUE) +
  geom_text(aes(x=Dataset, y=Position, label=Label), size=2) +
  scale_fill_manual(values = color_plan) +
  scale_y_continuous(expand = c(0,2)) +
  labs(x="Astral dataset",y="Number of quantified proteins",fill="Category") +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25)
  )

ggsave(filename = file.path(outdir, "TMT_DIA_count_barplot.pdf"), 
       device = cairo_pdf, width = 3, height = 3, units = "in") 



# ----------
# Fig6b - Correlation analysis of DIA and TMT 
# rho, Spearman correlation coefficient; R, Pearson correlation coefficient
# ----------
common_samples <- sample_info$sample
common_proteins <- intersect(dia_data$Index, tmt_data$Index)

# Convert data from wide to long format
dia_expr_long <- dia_data %>%
  dplyr::filter(Index %in% common_proteins) %>%
  dplyr::mutate(Index = factor(Index, levels = common_proteins)) %>%  
  dplyr::arrange(Index) %>%
  dplyr::select(Index, all_of(common_samples)) %>%
  tidyr::pivot_longer(cols=-Index, names_to = "sample", values_to = "log2abn")

tmt_expr_long <- tmt_data %>%
  dplyr::filter(Index %in% common_proteins) %>%
  dplyr::mutate(Index = factor(Index, levels = common_proteins)) %>% 
  dplyr::arrange(Index) %>%
  dplyr::select(Index, all_of(common_samples)) %>%
  tidyr::pivot_longer(cols=-Index, names_to = "sample", values_to = "log2abn")

data <- tibble(Index = tmt_expr_long$Index,
               sample = tmt_expr_long$sample,
               tmt = tmt_expr_long$log2abn,
               dia = dia_expr_long$log2abn)
data <- data[complete.cases(data),]

# Compute Spearman correlation
spearman_cor <- cor(data$tmt, data$dia, method = "spearman")
pearson_cor <- cor(data$tmt, data$dia, method = "pearson")

ggplot(data = data, mapping = aes(x = tmt, y = dia)) +
  geom_pointdensity(show.legend = TRUE, size=0.25, shape = 16) +
  annotate(
    "text",
    x = min(data$tmt)-1,
    y = max(data$dia)+2,
    label = paste0("Spearman \u03C1 = ", round(spearman_cor, 2)),
    hjust = 0,
    vjust = 1,
    size = 3,
    color = "black"
  ) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color="black", fill = NA, linetype="dashed", linewidth=0.5) +
  ggpubr::stat_cor(
    aes(label = after_stat(..rr.label..)),
    size = 3,
    color = "black",
    label.x = min(data$tmt)-1,
    label.y = max(data$dia)-0.2
  ) +
  scale_color_gradientn(colors = c("grey70", "yellow", "orange", "red"),
                        labels = scales::label_number(big.mark = ",")) +
  scale_x_continuous(limits = c(min(data$tmt)-1,max(data$tmt)+2.5), 
                     breaks = c(15,25,35),
                     labels = c(15,25,35)) +
  scale_y_continuous(limits = c(min(data$dia)-2,max(data$dia)+2), 
                     breaks = c(10,20,30),
                     labels = c(10,20,30)) +
  guides(color = guide_colorbar(barheight = 2, barwidth = 0.5)) +
  labs(x="TMT: log2(intensity)",y="DIA: log2(intensity)",color="Count") +
  theme_classic() +
  theme(
    legend.title = element_text(size = 6),       
    legend.text = element_text(size = 5),        
    legend.position = "inside", 
    legend.position.inside = c(1,0.3),
    legend.justification = c(1, 1), 
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25),
    panel.grid = element_blank()
  ) +
  coord_fixed(ratio = 1)

ggsave(filename = file.path(outdir, "TMT_DIA_correlation.pdf"), 
       device = cairo_pdf, width = 3, height = 3, units = "in")



# ----------
# Fig6c - CV boxplots for TMT and DIA, calculated from triplicates for each cell line
# ----------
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

cv_df <- rbind(
  calculate_CV(
    data = tmt_data,
    type = "TMT",
    groups = c("IHCF0", "IHCF20", "IHCF40", "HCT116", "HeLa", "MCF7")
  ),
  calculate_CV(
    data = dia_data,
    type = "DIA",
    groups = c("IHCF0", "IHCF20", "IHCF40", "HCT116", "HeLa", "MCF7")
  )
)
cv_df$group[cv_df$group=="IHCF0"] <- "IHCF"
cv_df$group <- factor(cv_df$group, levels = c("IHCF", "IHCF20", "IHCF40", "HCT116", "HeLa", "MCF7"))


my_colors <- RColorBrewer::brewer.pal(12, "Paired")
cv_median <- cv_df %>%
  dplyr::group_by(data) %>%
  dplyr::summarise(median_cv=median(cv, na.rm = TRUE)*100,
                   max_cv=max(cv, na.rm = TRUE)*100, 
                   min_cv=min(cv, na.rm = TRUE)*100, 
                   .groups = "drop") 
ggplot(cv_df, aes(x=data, y=100*cv, color=data)) +
  geom_boxplot(width = 0.95, linewidth=0.25, outlier.size = 0.25, show.legend = FALSE) +
  geom_text(data = cv_median,
            aes(x = data,
                y = median_cv+0.3,
                label = paste0(sprintf("Median: %.2f", median_cv),"%"),
                color = data),
            position = position_dodge(width = 0.8),
            size = 3, vjust = 0.25, color = "black") +
  scale_color_manual(values = my_colors[c(2,8)]) +
  ylim(0,30) +
  labs(x="Astral dataset", y="CV (%)", color="Dataset") +
  theme_classic() +
  theme(
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25)
  )

ggsave(filename = file.path(outdir, "TMT_DIA_CV.pdf"), 
       device = cairo_pdf, width = 3, height = 3, units = "in")



# ----------
# Supplementary Figure5a - separated CV boxplots for each cell line for TMT and DIA
# ----------
cv_median2 <- cv_df %>%
  dplyr::group_by(data, group) %>%
  dplyr::summarise(median_cv=median(cv, na.rm = TRUE)*100,
                   max_cv=max(cv, na.rm = TRUE)*100, 
                   min_cv=min(cv, na.rm = TRUE)*100, 
                   .groups = "drop") 


ggplot(cv_df, aes(x=group, y=100*cv, color=data)) +
  geom_boxplot(width = 0.99, linewidth=0.25, outlier.size = 0.25, show.legend = T) +
  geom_text(data = cv_median2,
            aes(x = group,
                y = median_cv + 0.5,
                # y = median_cv+0.4,
                label = paste0(sprintf("Median:\n%.2f", median_cv),"%"),
                group = data, 
                color = data),
            position = position_dodge(width = 0.95),
            size = 2, vjust = 0.25, color = "black") +
  ylim(0,30) +
  scale_color_manual(values = c("DIA"="#1F78B4", "TMT"="#FF7F00")) +
  labs(x="Astral datasets", y="CV (%)", color="Dataset") +
  facet_wrap(~group, ncol = 6, nrow=1, scales = "free_x") +
  theme_classic() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 6),
    legend.text  = element_text(size = 6),
    legend.key.size = unit(4, "mm"),
    legend.spacing.y = unit(0, "cm"),
    strip.background = element_blank(),
    strip.text = element_blank(),
    axis.text = element_text(color="black"),
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25)
  )

ggsave(filename = file.path(outdir, "Astral_combined_CV_per_celltype.png"), 
       width = 7, height = 3, units = "in", dpi = 300)
ggsave(filename = file.path(outdir, "Astral_combined_CV_per_celltype.pdf"), 
       device = cairo_pdf, width = 7, height = 3, units = "in")












