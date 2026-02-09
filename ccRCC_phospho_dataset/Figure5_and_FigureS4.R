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
library(data.table)
library(ggplot2)
library(GGally)
library(RColorBrewer)
library(ggpubr)
library(VennDiagram)


outdir <- "Z:/dengya/projects/tmt-integrator/Figures/ccRCC_phosphos"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)


sample_info_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_phospho/ccRcc_phospho_TMT_channel_sample_info.tsv"
mq_file <- paste0("Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_phospho/maxquant/maxquant_site_reports/maxquant_phospho_single-site_MD.tsv")
fp_abundance_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_phospho/fragpipe/tmt-report/abundance_single-site_MD.tsv"
fp_ratio_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_phospho/fragpipe/tmt-report/ratio_single-site_MD.tsv"

sl_common <- read.delim(sample_info_file, check.names = FALSE) %>%
  dplyr::filter(!grepl("^CPT00|^pool", caseID)) %>%
  dplyr::mutate(
    type = dplyr::if_else(is.na(type), caseID, type),  
    type = gsub("[-0-9]*", "", type)           
  )


mq <- read.delim(mq_file, check.names = FALSE) %>%
  dplyr::select(Index, all_of(sl_common$caseID)) %>%
  dplyr::mutate(
    Index = sapply(Index, function(x) paste0(unlist(strsplit(x, split = "~"))[c(1, 3)], collapse = "_"))
  ) %>%
  dplyr::mutate(across(2:ncol(.), ~ if_else(. > 0, log2(.), NA_real_))) %>% # apply log2 transformation
  dplyr::filter(rowSums(is.na(select(., 2:ncol(.)))) < (ncol(.) - 3)) 

fp_abn <- read.delim(fp_abundance_file, check.names = FALSE) %>%
  dplyr::select(Index, all_of(sl_common$prot_aliquot)) %>%
  dplyr::rename_with(~ sl_common$caseID[match(., sl_common$prot_aliquot)], starts_with("CPT00"))

fp_ratio <- read.delim(fp_ratio_file, check.names = FALSE) %>%
  dplyr::select(Index, all_of(sl_common$prot_aliquot)) %>%
  dplyr::rename_with(~ sl_common$caseID[match(., sl_common$prot_aliquot)], starts_with("CPT00"))

colors <- scales::hue_pal()(10)
color_plan <- c("FP-abundance"=colors[1], "FP-ratio"=colors[2],"MQ"=colors[6])



# ------
# Figure 5a: FragPipe multi-level identification
# ------
dlist <- list()
mis_pct_list <- list()
layers <- c("gene","protein","peptide","multi-site","single-site")
for(level in layers) {
  d <- read.delim(paste0("Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_phospho/fragpipe/tmt-report/abundance_",level,"_MD.tsv"), check.names = F)
  rownames(d) <- d$Index
  d <- d %>%
    dplyr::select(all_of(sl_common$prot_aliquot)) %>%
    dplyr::rename_with(~ sl_common$caseID[match(., sl_common$prot_aliquot)], starts_with("CPT00"))
  mis_pct <- rowSums(is.na(d))/ncol(d)
  mis_pct_df <- data.frame("Index"=rownames(d), "mis_pct"=mis_pct, row.names = NULL)
  
  mis_pct_df$class <- sapply(mis_pct_df$mis_pct, function(x) {
    if (x==0) {
      class <- "100%"
    } else if ((x>0) & (x<=0.25)) {
      class <- ">75%"
    } else if ((x>0.25) & (x<=0.5)) {
      class <- "50%~75%"
    } else if ((x>0.5) & (x<=0.75)) {
      class <- "25%~50%"
    } else if ((x>0.75) & (x<=1)) {
      class <- "<25%"
    } 
    return(class)
  })
  mis_pct_list[[level]] <- mis_pct_df
  stat_df <- data.frame(level=level, table(mis_pct_df$class))
  print(paste0(level,": ", nrow(d)))
  print(sum(stat_df$Freq))
  print(stat_df)
  dlist[[level]] <- stat_df
}
id_cnt_df <- do.call(rbind, dlist)
id_cnt_df$level <- factor(id_cnt_df$level, levels = layers)
id_cnt_df$Var1 <- factor(id_cnt_df$Var1, levels = c("<25%","25%~50%","50%~75%",">75%","100%"))

cnt_acc_df1 <- id_cnt_df %>% 
  filter(Var1 %in% c("100%")) %>% 
  group_by(level) %>% 
  summarise(count=sum(Freq)) %>%
  mutate(label="100%")

cnt_acc_df2 <- id_cnt_df %>% 
  filter(Var1 %in% c(">75%","100%")) %>% 
  group_by(level) %>% 
  summarise(count=sum(Freq)) %>%
  mutate(label=">75%")

cnt_acc_df3 <- id_cnt_df %>% 
  filter(Var1 %in% c("50%~75%",">75%","100%")) %>% 
  group_by(level) %>% 
  summarise(count=sum(Freq)) %>%
  mutate(label="50%~75%")

cnt_acc_df4 <- id_cnt_df %>% 
  filter(Var1 %in% c("25%~50%","50%~75%",">75%","100%")) %>% 
  group_by(level) %>% 
  summarise(count=sum(Freq)) %>%
  mutate(label="25%~50%")

cnt_acc_df5 <- id_cnt_df %>% 
  filter(Var1 %in% c("<25%","25%~50%","50%~75%",">75%","100%")) %>% 
  group_by(level) %>% 
  summarise(count=sum(Freq)) %>%
  mutate(label="<25%")

cnt_acc_df <- Reduce(rbind,list(cnt_acc_df1, cnt_acc_df2,cnt_acc_df3,cnt_acc_df4, cnt_acc_df5))
library(reshape2)
cnt_acc <- dcast(cnt_acc_df, level ~ label, value.var = "count")
cnt_acc <- cnt_acc[,c("level","100%",">75%","50%~75%","25%~50%","<25%")]
colnames(cnt_acc) <- c("level","100%","75%~100%","50%~75%","25%~50%","0~25%")
write.table(cnt_acc, file = file.path(outdir, "phos_ID_number.tsv"), sep = "\t", quote = F, row.names = F)

gradient_colors <- brewer.pal(5, "Blues")
names(gradient_colors) <- c("<25%","25%~50%","50%~75%",">75%","100%")


p1 <- ggplot(id_cnt_df[id_cnt_df$level %in% c("gene","protein"),], aes(x=level, y=Freq, fill=Var1)) +
  geom_bar(stat = "identity", position = "stack", color="white", linewidth = 0.2) +
  scale_fill_manual(values = gradient_colors) +
  labs(x="", y="Number of quantified features") +
  guides(fill=guide_legend(title="Data completeness")) +
  theme_bw() +
  theme(legend.position = "right",
        plot.margin = unit(c(0, 0.05, 0, 0.5), "cm"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.35),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.35),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.35),
        text = element_text(size = 12),
        axis.text = element_text(size=11),
        axis.title = element_text(size=14))

p2 <- ggplot(id_cnt_df[id_cnt_df$level %in% c("peptide","single-site","multi-site"),], aes(x=level, y=Freq, fill=Var1)) +
  geom_bar(stat = "identity", position = "stack", color="white", linewidth = 0.2) +
  scale_fill_manual(values = gradient_colors) +
  labs(x="", y="") +
  guides(fill=guide_legend(title="Data completeness")) +
  theme_bw() +
  theme(legend.position = "right",
        plot.margin = unit(c(0, 0.5, 0, 0.05), "cm"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.35),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.35),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.35),
        text = element_text(size = 12),
        axis.text = element_text(size=11),
        axis.title = element_text(size=14))

ggarrange(plotlist = list(p1,p2), 
          common.legend = TRUE,
          nrow = 1,  
          widths = c(2.15/5,2.85/5), align = "h") +
  theme(plot.background = element_rect(fill = "white", color="white"))
ggsave(filename = file.path(outdir, "FP_id_count_separated_barplot.pdf"), width = 6, height = 4, units = "in")
ggsave(filename = file.path(outdir, "FP_id_count_separated_barplot.png"), width = 6, height = 4, units = "in", dpi = 300)



# ------
# Figure 5b: PCA - use all abundance reports here, but using the ratio table will yield exactly identical results
# ------
plot_PCA <- function(d,
                     id_col = "Index",
                     group_mapping = data.frame(),
                     group_colname = "tissue_level",
                     sample_colname = "sampleName",
                     use_scale = FALSE,
                     add_ellipse = FALSE,
                     labels = NULL,
                     legend_position = "top",
                     plot_title = "") {
  
  group_mapping <- as.data.frame(group_mapping)
  samples <- group_mapping[,sample_colname]
  d <- as.data.frame(d)
  df <- na.omit(d[,samples])
  
  print(paste0("the complete data dimension for plot_PCA is ", nrow(df)))
  
  tdf <- t(df)
  pca_res <- prcomp(tdf, center = TRUE, scale = use_scale)
  summary_res <- summary(pca_res)
  pca_scores <- as.data.frame(pca_res$x)
  
  x_pc_lab <- summary_res$importance[2, 1] * 100
  y_pc_lab <- summary_res$importance[2, 2] * 100
  
  plotdf <- data.frame(x = pca_scores[, 1],
                       y = pca_scores[, 2],
                       sample = samples,
                       Group = group_mapping[, group_colname])
  p <- ggplot(plotdf, aes(x = x, y = y, color = Group)) +
    geom_hline(
      yintercept = 0,
      colour = "grey",
      linewidth = 0.35
    ) +
    geom_vline(
      xintercept = 0,
      colour = "grey",
      linewidth = 0.35
    ) +
    geom_point(size=0.5) +
    scale_color_brewer(palette="Set1") +
    xlab(paste("PC1 (", sprintf("%.2f%%", x_pc_lab), ") ", sep = "")) +
    ylab(paste("PC2 (", sprintf("%.2f%%", y_pc_lab), ") ", sep = "")) +
    ggtitle(plot_title) +
    guides(color = guide_legend(order = 1)) +
    coord_fixed() 
  
  if (add_ellipse) {
    p <- p + stat_ellipse(aes(color = Group),
                          alpha = 0.5, linewidth = 0.35, show.legend = FALSE)
  }
  p <- p +
    theme_bw() +
    theme(
      legend.position = legend_position,
      legend.margin = margin(t = 0),  
      legend.spacing.y = unit(0, "cm"),
      axis.line = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.35),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white"),
      title = element_text(size = 12),
      text = element_text(size = 12),
      axis.ticks = element_line(linewidth = 0.35),
      plot.margin = unit(c(0.1,0.1,0.1,0.1), "lines"),
      plot.background = element_rect(fill = "white", colour = NA),
      aspect.ratio=1
    )
  return(p)
}

ss_pca <- plot_PCA(
  d = fp_abn,
  id_col = "Index",
  group_mapping = sl_common[sl_common$type %in% c("Normal","Tumor"),],
  group_colname = "type",
  sample_colname = "caseID",
  use_scale = FALSE,
  add_ellipse = TRUE,
  labels = NULL,
  legend_position = "top",
  plot_title = ""
) 
ss_pca
ggsave(filename = file.path(outdir, paste0("FP_single-site_pca.pdf")), width = 3.8, height = 4, units = "in")
ggsave(filename = file.path(outdir, paste0("FP_single-site_pca.png")), width = 3.8, height = 4, dpi = 300, units = "in")  


# ------
# Supplementary figure 4a and 4b: PCA - use all abundance reports here, but using the ratio table will yield exactly identical results
# ------
layers <- c("gene","protein","peptide","multi-site")
plt <- list()
for(level in layers) {
  d <- read.delim(paste0("Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_phospho/fragpipe/tmt-report/abundance_",level,"_MD.tsv"), check.names = F)
  rownames(d) <- d$Index
  d <- d %>%
    dplyr::select(all_of(sl_common$prot_aliquot)) %>%
    dplyr::rename_with(~ sl_common$caseID[match(., sl_common$prot_aliquot)], starts_with("CPT00"))
  d$Index <- rownames(d)
  
  pca <- plot_PCA(
    d = d,
    id_col = "Index",
    group_mapping = sl_common[sl_common$type %in% c("Normal","Tumor"),],
    group_colname = "type",
    sample_colname = "caseID",
    use_scale = FALSE,
    add_ellipse = TRUE,
    labels = NULL,
    legend_position = "right",
    plot_title = level
  ) 
  plt[[level]] <- pca
}
ggarrange(plotlist = plt, 
          common.legend = TRUE,
          nrow = 1,
          align = "h") +
  theme(plot.background = element_rect(fill = "white", color="white"))
ggsave(filename = file.path(outdir, "FP_combined_pca.pdf"), width = 10, height = 3, units = "in")
ggsave(filename = file.path(outdir, "FP_combined_pca.png"), width = 10, height = 3, units = "in", dpi = 300)


mq_ss_pca <- plot_PCA(
  d = mq,
  id_col = "Index",
  group_mapping = sl_common[sl_common$type %in% c("Normal","Tumor"),],
  group_colname = "type",
  sample_colname = "caseID",
  use_scale = FALSE,
  add_ellipse = TRUE,
  labels = NULL,
  legend_position = "right",
  plot_title = "MaxQuant single-site"
) 
mq_ss_pca
ggsave(filename = file.path(outdir, paste0("MQ_single-site_pca.pdf")), width = 4, height = 3.8, units = "in")
ggsave(filename = file.path(outdir, paste0("MQ_single-site_pca.png")), width = 4, height = 3.8, dpi = 300, units = "in")  



# ------
# Figure 5c: Plot venndiagram for overall single-site overlap
# ------
dlist <- list("FragPipe"=fp_abn$Index, "MaxQuant"=mq$Index)

colors <- scales::hue_pal()(10)
color_plan <- c("FragPipe"=colors[1],"MaxQuant"=colors[6])

T <- venn.diagram(
  x = dlist,
  category.names = c(sprintf(paste0("FragPipe\n(", length(unique(dlist[["FragPipe"]])), ")")), 
                     sprintf(paste0("MaxQuant\n(", length(unique(dlist[["MaxQuant"]])), ")"))),
  filename = NULL,
  lwd = 2,
  lty = 1,
  cex = 1.2,
  euler.d = TRUE,
  reverse = TRUE,
  col = color_plan,
  cat.pos = c(-45,45),
  cat.dist = c(0.075,0.075),
  cat.col = c("black","black"),
  cat.cex = 1.2,
  ext.pos = 90,
  ext.length = 0.5,
  ext.dist = -0.14,
  inverted = length(dlist[[1]]) < length(dlist[[2]]),
  disable.logging = TRUE,
  margin = 0.1
)

png(filename = file.path(outdir, "single-site_venn.png"), height = 4, width = 4, res = 300, units = "in")
grid.draw(T)
dev.off()

pdf(file = file.path(outdir, "single-site_venn.pdf"), height = 4, width = 4)
grid.draw(T)
dev.off()



# ------
# Figure 5d: FragPipe -vs- MaxQuant single-site data completeness comparison
# ------
common_sites <- intersect(fp_abn$Index, mq$Index)
fp_uniq_sites <- setdiff(fp_abn$Index, mq$Index)
mq_uniq_sites <- setdiff(mq$Index, fp_abn$Index)

dlist <- list("FragPipe"=fp_abn[fp_abn$Index %in% common_sites, ], 
              "MaxQuant"=mq[mq$Index %in% common_sites, ])

id_cnt_df <- do.call(rbind, lapply(names(dlist), function(tool) {
  d <- dlist[[tool]]
  rownames(d) <- d$Index
  d <- d[,sl_common$caseID]
  mis_pct <- rowSums(is.na(d))/ncol(d)
  mis_pct_df <- data.frame("Index"=rownames(d), "mis_pct"=mis_pct, row.names = NULL)
  mis_pct_df$class <- sapply(mis_pct_df$mis_pct, function(x) {
    if (x==0) {
      class <- "100%"
    } else if ((x>0) & (x<=0.25)) {
      class <- ">75%"
    } else if ((x>0.25) & (x<=0.5)) {
      class <- "50%~75%"
    } else if ((x>0.5) & (x<=0.75)) {
      class <- "25%~50%"
    } else if ((x>0.75) & (x<=1)) {
      class <- "<25%"
    } 
    return(class)
  })
  stat_df <- data.frame(tool=tool, table(mis_pct_df$class))
  print(sum(stat_df$Freq))
  return(stat_df)
}))

id_cnt_df$tool <- factor(id_cnt_df$tool, levels = names(dlist))
id_cnt_df$Var1 <- factor(id_cnt_df$Var1, levels = c("<25%","25%~50%","50%~75%",">75%","100%"))

gradient_colors <- brewer.pal(5, "Blues")
names(gradient_colors) <- c("<25%","25%~50%","50%~75%",">75%","100%")

p1 <- ggplot(id_cnt_df, aes(x=tool, y=Freq, fill=Var1)) +
  geom_bar(stat = "identity", position = "stack", color="white", linewidth = 0.2) +
  scale_fill_manual(values = gradient_colors) +
  labs(x="", y="Number of commonly quantified\nsingle-sites") +
  guides(fill=guide_legend(title="Data completeness")) +
  theme_bw() +
  theme(legend.position = "right",
        plot.margin = unit(c(0, 0.05, 0, 0.5), "cm"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.35),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.35),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.35),
        text = element_text(size = 12),
        axis.text = element_text(size=11),
        axis.title = element_text(size=14))
p1


dlist <- list("FragPipe"=fp_abn[fp_abn$Index %in% fp_uniq_sites, ], 
              "MaxQuant"=mq[mq$Index %in% mq_uniq_sites, ])
id_cnt_df <- do.call(rbind, lapply(names(dlist), function(tool) {
  d <- dlist[[tool]]
  rownames(d) <- d$Index
  d <- d[,sl_common$caseID]
  mis_pct <- rowSums(is.na(d))/ncol(d)
  mis_pct_df <- data.frame("Index"=rownames(d), "mis_pct"=mis_pct, row.names = NULL)
  mis_pct_df$class <- sapply(mis_pct_df$mis_pct, function(x) {
    if (x==0) {
      class <- "100%"
    } else if ((x>0) & (x<=0.25)) {
      class <- ">75%"
    } else if ((x>0.25) & (x<=0.5)) {
      class <- "50%~75%"
    } else if ((x>0.5) & (x<=0.75)) {
      class <- "25%~50%"
    } else if ((x>0.75) & (x<=1)) {
      class <- "<25%"
    } 
    return(class)
  })
  stat_df <- data.frame(tool=tool, table(mis_pct_df$class))
  print(sum(stat_df$Freq))
  return(stat_df)
}))

id_cnt_df$tool <- factor(id_cnt_df$tool, levels = names(dlist))
id_cnt_df$Var1 <- factor(id_cnt_df$Var1, levels = c("<25%","25%~50%","50%~75%",">75%","100%"))

p2 <- ggplot(id_cnt_df, aes(x=tool, y=Freq, fill=Var1)) +
  geom_bar(stat = "identity", position = "stack", color="white", linewidth = 0.2) +
  scale_fill_manual(values = gradient_colors) +
  labs(x="", y="Number of uniquely quantified\nsingle-sites") +
  guides(fill=guide_legend(title="Data completeness")) +
  theme_bw() +
  theme(legend.position = "right",
        plot.margin = unit(c(0, 0.05, 0, 0.5), "cm"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.35),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.35),
        axis.line = element_blank(),
        axis.ticks = element_line(linewidth = 0.35),
        text = element_text(size = 12),
        axis.text = element_text(size=11),
        axis.title = element_text(size=14))
p2

ggarrange(plotlist = list(p1,p2), 
          common.legend = TRUE,
          nrow = 1,  
          widths = c(1,1), align = "h")
ggsave(filename = file.path(outdir, "FP_MQ_single-site_count_barplot.pdf"), width = 6, height = 4, units = "in")
ggsave(filename = file.path(outdir, "FP_MQ_single-site_count_barplot.png"), width = 6, height = 4, units = "in", dpi = 300)



# ------
# Figure 5e and Supplementary figure 4c: FragPipe -vs- MaxQuant single-site data variation - cv barplot, using non-log2 MD data
# ------
plot_cv_bar <- function(df, type="NCI") {
  df <- cv_df
  df$CV_grouped <- ifelse(df$CV > 100, 100, df$CV)
  df$group <- cut(df$CV_grouped, 
                  breaks = seq(0, 100, by = 20),  
                  labels = c("<20%","20%~40%","40%~60%","60%~80%",">80%"), 
                  right = TRUE, # include the right endpoint 
                  include.lowest = TRUE)  # include the lowest value 
  bar_counts <- df %>% 
    dplyr::group_by(tool, group) %>% 
    dplyr::summarise(count=n(), .groups = "drop") %>%
    dplyr::mutate(type = type)
  
  gradient_colors <- colorRampPalette(c("white", "#00B0F6"))(100)
  gradient_colors <- rev(gradient_colors[c(1, c(1:5) * 15)])
  names(gradient_colors) <- c("<20%","20%~40%","40%~60%","60%~80%",">80%")
  
  bar_plot <- ggplot(bar_counts, aes(x=tool, y=count, fill=group)) +
    geom_bar(stat = "identity", position = position_dodge(width=0.9), color="white") +
    scale_fill_manual(values = gradient_colors) +
    scale_y_continuous(expand = c(0,0), limits = c(0, max(bar_counts$count)+500)) +
    labs(x="", y="Number of single-sites") +
    guides(fill = guide_legend(title="CV (%)", override.aes = list(size = 0.5))) +
    facet_grid(~type) +
    theme_classic() +
    theme(
      legend.position = c(0.85,0.75),
      legend.title = element_text(size = 8), 
      legend.text  = element_text(size = 8),
      legend.key.size = unit(0.5, "lines"),
      strip.background = element_rect(fill = "grey80", color="grey80"),
      text = element_text(size = 12, color = "black"),
      axis.ticks.y = element_line(linewidth = 0.35),
      axis.ticks.x  = element_blank(),    
      axis.text.x  = element_blank(),
      axis.title.x  = element_blank(),
      axis.line.y = element_line(linewidth = 0.35),
      axis.line.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color="grey90", linewidth = 0.35),  
      plot.margin = unit(c(0.2,0.2,0,0.2), 'lines')
    )
  bar_plot
  
  table_plot <- ggplot(data=bar_counts, aes(y=group, x=tool, label=count)) +
    geom_tile(fill="grey96", color="white") +
    geom_text(size=3, hjust=0.5, vjust=0.5, show.legend = FALSE) +
    scale_y_discrete(limits=rev, expand = c(0,0)) +
    scale_x_discrete(expand = c(0,0)) +
    labs(y="",x="") +
    theme_classic() +
    theme(
      text = element_text(size = 12, color = "black"),
      axis.ticks.y = element_line(linewidth = 0.35),
      axis.ticks.x  = element_line(linewidth = 0.35),    
      axis.line = element_line(linewidth = 0.35),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.35),
      plot.margin = unit(c(0.1,0.2,0.2,0.2), 'lines')
    )
  table_plot
  
  p <- ggarrange(plotlist = list("barplot"=bar_plot, "table"=table_plot), 
                 nrow = 2, 
                 align = "v", 
                 heights = c(2,1)) 
  
  return(p)
}

sample_groups <- sl_common[,c("type","caseID")]
sample_groups <- lapply(split(sample_groups$caseID, sample_groups$type), c)

rownames(mq) <- mq$Index
rownames(fp_abn) <- fp_abn$Index
rownames(fp_ratio) <- fp_ratio$Index

mq_revlog2 <- mq %>%
  dplyr::mutate(across(2:ncol(.), ~ 2^.)) 

fp_ratio_revlog2 <- fp_ratio %>%
  dplyr::mutate(across(2:ncol(.), ~ 2^.)) 

for (type in c("NCI","QC")) {
  print(paste0("working on ", type))
  print(sample_groups[[type]])
  
  fp_fea_data <- fp_ratio_revlog2 %>%
    dplyr::select(sample_groups[[type]]) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.)) 
  fp_fea_cv <- na.omit(apply(fp_fea_data, 1, function(x){
    mean_x <- mean(x, na.rm=TRUE)
    sd_x <- sd(x, na.rm=TRUE)
    return((sd_x / mean_x) * 100) 
  }))
  
  mq_fea_data <- mq_revlog2 %>%
    dplyr::select(sample_groups[[type]]) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.)) 
  mq_fea_cv <- na.omit(apply(mq_fea_data, 1, function(x){
    mean_x <- mean(x, na.rm=TRUE)
    sd_x <- sd(x, na.rm=TRUE)
    return((sd_x / mean_x) * 100) 
  }))
  
  cv_df <- rbind(data.frame("tool" = "FragPipe",
                            "group" = type,
                            "Index" = names(fp_fea_cv),
                            "CV" = fp_fea_cv),
                 data.frame("tool" = "MaxQuant",
                            "group" = type,
                            "Index" = names(mq_fea_cv),
                            "CV" = mq_fea_cv))
  cv_df <- na.omit(cv_df)
  plot_cv_bar(df=cv_df, type = type)
  
  ggsave(filename = file.path(outdir, paste0(type,"_cv_histogram.pdf")), width = 4.6, height = 3.2, units = "in")
  ggsave(filename = file.path(outdir, paste0(type,"_cv_histogram.png")), dpi = 300, width = 4.6, height = 3.2, units = "in")
}



# ------
# Figure 5f: NCI and QC pairwise correlation - R2, using log2 MD data
# ------
get_combined_R2_data <- function(dlist,
                                 max_mis_pct = 1,
                                 qc_col_prefix = c("NCI", "QC")) {
  calc_r_squared <- function(d) {
    comb_plans <- combn(1:ncol(d), 2)
    r2_df <- do.call(rbind, lapply(1:ncol(comb_plans), function(i) {
      pair <- paste0(colnames(d)[comb_plans[1,i]],":",colnames(d)[comb_plans[2,i]])
      x <- as.numeric(d[,comb_plans[1,i]])
      y <- as.numeric(d[,comb_plans[2,i]])
      model <- lm(y ~ x)
      r_squared <- summary(model)$r.squared
      return(data.frame("pair"=pair,"R2"=r_squared))
    }))
    return(r2_df)
  }
  
  r2_combined <- NULL
  for(prefix in qc_col_prefix) {
    r2_all <- do.call(rbind, lapply(1:length(dlist), function(i){
      ctg <- names(dlist)[i]
      d <- dlist[[ctg]]
      print(paste0(ctg, "  ", nrow(d)))
      d_valid <- d[,colnames(d)[grepl(prefix, colnames(d))]]
      d_valid <- d_valid[rowSums(is.na(d_valid))/ncol(d_valid) <= max_mis_pct,]
      print(paste0("working on ", prefix, " and ", ctg, " ", nrow(d_valid), " single-sites used"))
      r2_df <- calc_r_squared(d_valid)
      r2_df$Category <- ctg
      r2_df$feature_count <- paste0("# ss: ",nrow(d_valid))
      return(r2_df)
    }))
    r2_all$Type <- prefix
    if(is.null(r2_combined)) {
      r2_combined <- r2_all
    } else {
      r2_combined <- rbind(r2_combined, r2_all)
    }
  }
  
  return(r2_combined)
}


dlist <- list()
for(type in c("NCI","QC")) {
  print(paste0("working on ", type))
  sample_list <- sample_groups[[type]]
  
  mq_sub <- mq %>%
    dplyr::select(all_of(sample_list)) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.))  
  dlist[[paste0("MQ_", type)]] <- mq_sub
  print(nrow(na.omit(mq_sub)))
  
  fp_abn_sub <- fp_abn %>%
    dplyr::select(all_of(sample_list)) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.))  
  dlist[[paste0("FP-abundance_", type)]] <- fp_abn_sub
  print(nrow(na.omit(fp_abn_sub)))
  
  fp_ratio_sub <- fp_ratio %>%
    dplyr::select(all_of(sample_list)) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.))   
  dlist[[paste0("FP-ratio_", type)]] <- fp_ratio_sub
  print(nrow(na.omit(fp_ratio_sub)))
  
}


res_NCI <- get_combined_R2_data(dlist = dlist[names(dlist)[grepl("_NCI", names(dlist))]],
                                max_mis_pct = 1,
                                qc_col_prefix = c("NCI")) 

res_QC <- get_combined_R2_data(dlist = dlist[names(dlist)[grepl("_QC", names(dlist))]],
                               max_mis_pct = 1,
                               qc_col_prefix = c("QC")) 

r2_combined <- rbind(res_NCI, res_QC)
r2_combined$Category <- gsub("_QC|_NCI","",r2_combined$Category)
r2_combined$Type <- factor(r2_combined$Type, levels = c("NCI","QC"))

r2_medians <- r2_combined %>%
  dplyr::group_by(Category, Type) %>%
  dplyr::summarise(median_r2=median(R2, na.rm = TRUE),
                   max_r2=max(R2, na.rm = TRUE), 
                   min_r2=min(R2, na.rm = TRUE), 
                   .groups = "drop") %>%
  dplyr::left_join(
    unique(r2_combined[, c("Category", "Type", "feature_count")]), 
    by = c("Category", "Type")
  ) %>%
  dplyr::mutate(feature_count=gsub("# ss: ","",feature_count))

colors <- scales::hue_pal()(10)
color_plan <- c("FP-abundance"=colors[1], "FP-ratio"=colors[2],"MQ"=colors[6])

ggplot(r2_combined, aes(x=Category, y=R2, color=Category)) +
  geom_boxplot(position = position_dodge(width = 0.8), width=0.7, outlier.shape = NA, linewidth = 0.35) +
  geom_jitter(aes(color=Category, fill=Category),
              position = position_jitterdodge(jitter.width = 0.5), size = 1, alpha = 0.7) +
  geom_text(data = r2_medians[!grepl("abundance",r2_medians$Category),], 
            aes(x = Category, 
                y = max_r2+0.01, 
                label = paste0("pSites: ",feature_count,"\n",sprintf("Median: %.2f", median_r2)), 
                color = Category),
            position = position_dodge(width = 0.8),
            size = 2, vjust = 0.25, color = "black") +
  geom_text(data = r2_medians[grepl("abundance",r2_medians$Category),], 
            aes(x = Category, 
                y = min_r2-0.02, 
                label = paste0("pSites: ",feature_count,"\n",sprintf("Median: %.2f", median_r2)), 
                color = Category),
            position = position_dodge(width = 0.8),
            size = 2, vjust = 0.25, color = "black") +
  scale_color_manual(values = color_plan) +
  scale_x_discrete(labels = c("FP-abundance"="FragPipe\nabundance","FP-ratio"="FragPipe\nratio","MQ"="MaxQuant\nratio")) +
  labs(x = "", y = expression("R"^2)) +
  facet_grid(~Type) +
  theme_classic() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey80", color="grey80"),
        axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        panel.grid.major = element_line(color="grey90", linewidth = 0.3),  
        text = element_text(color="black")) 

ggsave(filename = file.path(outdir, "R2_boxplot.pdf"), width = 4.4, height = 3, units = "in")
ggsave(filename = file.path(outdir, "R2_boxplot.png"), dpi = 300, width = 4.4, height = 3, units = "in")



# ------
# Supplementary figure 4d: NCI and QC paired correlation and regression using log2 MD data
# ------
type_list <- names(dlist)[grepl("NCI|QC",names(dlist))]
for(type in type_list) {
  data <- dlist[[type]]
  category <- gsub("MQ_NCI|MQ_QC","MaxQuant",type)
  category <- gsub("FP-abundance_NCI|FP-abundance_QC","FragPipe-abundance",category)
  category <- gsub("FP-ratio_NCI|FP-ratio_QC","FragPipe-ratio",category)
  print(paste0("working on ", type, " ", nrow(data)))
  
  p <- GGally::ggpairs(data,
                       diag = list(continuous = "densityDiag"),
                       upper = list(continuous = wrap("cor", size = 4, color = "black")),
                       lower = list(continuous = wrap("smooth",
                                                      method = "lm",
                                                      se = FALSE,
                                                      size = 1,
                                                      color = "#00B0F6",
                                                      shape = 1)),
                       title = category) +
    theme(
      text = element_text(size=12),
      axis.line = element_line(colour = "grey90"),
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5) 
    ) 
  ggsave(plot = p, filename = file.path(outdir, paste0(type,"_paired_corr.pdf")), width = ncol(data), height = ncol(data), units = "in")
  ggsave(plot = p, filename = file.path(outdir, paste0(type,"_paired_corr.png")), dpi = 500, width = ncol(data), height = ncol(data), units = "in")
}



































