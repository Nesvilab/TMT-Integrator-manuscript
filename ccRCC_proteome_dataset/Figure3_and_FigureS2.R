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

rm(list=ls())
library(tidyverse)
library(data.table)
library(VennDiagram)
library(ggplot2)
library(ggpubr)


outdir <- "Z:/dengya/projects/tmt-integrator/Figures/ccRcc_proteome"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)

sample_info_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/ccRcc_proteome_TMT_sample_annotation.tsv"
mq_nonorm_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/maxquant/maxquant-normalization-none/txt/proteinGroups.txt"
mq_refRatio_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/maxquant/maxquant-reference-channel-ratio/txt/proteinGroups.txt"
fp_abn_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/fragpipe/tmt-report-default/abundance_gene_MD.tsv"
fp_ratio_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/fragpipe/tmt-report-default/ratio_gene_MD.tsv"



sl_common <- read.delim(sample_info_file, check.names = FALSE, sep = "\t") %>%
  dplyr::filter(!grepl("^CPT00|^pool", caseID)) %>%
  dplyr::mutate(
    type = dplyr::if_else(is.na(type), caseID, type),  
    type = gsub("[-0-9]*", "", type)           
  )

# ------
# Process MaxQuant result
# ------
median_normalization <- function(data, 
                                 sample_cols = NULL,
                                 log2 = TRUE,
                                 rev_log2 = FALSE) {
  if (log2) {
    data[,sample_cols] <- apply(data[,sample_cols], c(1,2), function(x) ifelse(x>0, log2(x), NA))  
  }
  
  # calculate each TMT channel median 
  channel_medians <- apply(data[,sample_cols], 2, function(x) median(x, na.rm = TRUE))
  
  # apply median centering for each channel
  data[,sample_cols] <- do.call(cbind, lapply(1:length(sample_cols), function(i) {
    channel_i <- sample_cols[i]
    med_i <- channel_medians[i]
    return(data[,channel_i] - med_i)
  }))
  
  # data[,sample_cols] <- sweep(data[,sample_cols], 2, apply(data[,sample_cols], 2, median, na.rm = TRUE), FUN = "-")
  
  if (rev_log2) {
    data[,sample_cols] <- apply(data[,sample_cols], c(1,2), function(x) ifelse(is.na(x), NA, 2^x))  
  }
  
  return(data)
}

# MaxQuant default: non-norm, non-MD
mq_nonorm <- data.table::fread(mq_nonorm_file, stringsAsFactors = FALSE, data.table = FALSE) %>%
  dplyr::filter(`Gene names` != "",
                `Only identified by site` != "+" | is.na(`Only identified by site`),
                `Reverse` != "+" | is.na(`Reverse`),
                `Potential contaminant` != "+" | is.na(`Potential contaminant`)) %>%
  dplyr::mutate(ID = sapply(`Gene names`, function(x) strsplit(x, ";")[[1]][1])) %>%
  dplyr::group_by(ID) %>%
  dplyr::slice_max(`Peptide counts (razor+unique)`) %>%
  dplyr::ungroup() %>%
  dplyr::select(ID, all_of(sl_common$maxquant_sample)) %>%
  dplyr::rename_with(~ sl_common$caseID[match(., sl_common$maxquant_sample)], starts_with("Reporter intensity corrected")) %>%
  dplyr::mutate(across(-ID, ~ replace(., . == 0, NA))) %>%
  as.data.frame()

# MaxQuant : non-norm, MD
mq_nonorm_MD <- median_normalization(data = mq_nonorm,
                                     sample_cols = sl_common$caseID,
                                     log2 = TRUE,
                                     rev_log2 = FALSE)

# MaxQuant : RefRatio, non-MD
mq_refRatio <- data.table::fread(mq_refRatio_file, stringsAsFactors = FALSE, data.table = FALSE) %>%
  dplyr::filter(`Gene names` != "",
                `Only identified by site` != "+" | is.na(`Only identified by site`),
                `Reverse` != "+" | is.na(`Reverse`),
                `Potential contaminant` != "+" | is.na(`Potential contaminant`)) %>%
  dplyr::mutate(ID = sapply(`Gene names`, function(x) strsplit(x, ";")[[1]][1])) %>%
  dplyr::group_by(ID) %>%
  dplyr::slice_max(`Peptide counts (razor+unique)`) %>%
  dplyr::ungroup() %>%
  dplyr::select(ID, all_of(sl_common$maxquant_sample)) %>%
  dplyr::rename_with(~ sl_common$caseID[match(., sl_common$maxquant_sample)], starts_with("Reporter intensity corrected")) %>%
  dplyr::mutate(across(-ID, ~ replace(., . == 0, NA))) %>%
  as.data.frame()

# MaxQuant : RefRatio, MD
mq_refRatio_MD <- median_normalization(data = mq_refRatio,
                                       sample_cols = sl_common$caseID,
                                       log2 = TRUE,
                                       rev_log2 = FALSE)



# ------
# Process FragPipe TMT-I result
# ------
fp_abn <- data.table::fread(fp_abn_file, stringsAsFactors = FALSE, data.table = FALSE) %>%
  dplyr::select(ID = Index, all_of(sl_common$prot_aliquot)) %>%
  dplyr::rename_with(~ sl_common$caseID[match(., sl_common$prot_aliquot)], starts_with("CPT00"))

fp_ratio <- data.table::fread(fp_ratio_file, stringsAsFactors = FALSE, data.table = FALSE) %>%
  dplyr::select(ID = Index, all_of(sl_common$prot_aliquot)) %>%
  dplyr::rename_with(~ sl_common$caseID[match(., sl_common$prot_aliquot)], starts_with("CPT00"))


# Write formatted data for revision analysis
write.table(mq_nonorm , file = file.path(outdir, "mq_nonorm.tsv"), quote = F, sep = "\t", row.names = F)
write.table(mq_nonorm_MD, file = file.path(outdir, "mq_nonorm_MD.tsv"), quote = F, sep = "\t", row.names = F)
write.table(fp_abn, file = file.path(outdir, "fp_abn_MD.tsv"), quote = F, sep = "\t", row.names = F)


# ------
# Figure 3a: Plot venndiagram for protein overlap
# ------
colors <- scales::hue_pal()(10)
color_plan <- c("FragPipe"=colors[1],"MaxQuant"=colors[6])

dlist <- list("FragPipe"=fp_ratio$ID, "MaxQuant"=mq_refRatio$ID)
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

png(filename = file.path(outdir, "gene_venn.png"), height = 4, width = 4, res = 300, units = "in")
grid.draw(T)
dev.off()

pdf(file = file.path(outdir, "gene_venn.pdf"), height = 4, width = 4)
grid.draw(T)
dev.off()




# ------
# Figure 3b and Supplementary figure 2b: PCA, requiring OmicsEV results
# ------
group_mapping <- sl_common[(sl_common$type %in% c("Normal","Tumor")),]
fp_pca_res <- readRDS("Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/OmicsEV_files/FP-RefRatio-MD/data/FP-RefRatio-MD-noqc-nobatch-pca.rds")
mq_pca_res <- readRDS("Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/OmicsEV_files/MQ-RefRatio-MD/data/MQ-RefRatio-MD-noqc-nobatch-pca.rds")

plot_PCA <- function(pca_res, group_mapping=NULL) {
  pca_scores <- pca_res@scores
  rownames(group_mapping) <- group_mapping$caseID
  plotdf <- data.frame(x = pca_scores[, 1],
                       y = pca_scores[, 2],
                       sample = rownames(pca_scores),
                       Group = group_mapping[rownames(pca_scores), 'type'])
  x_pc_lab <- fp_pca_res@R2[1] * 100
  y_pc_lab <- fp_pca_res@R2[2] * 100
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
    geom_point(size=1) +
    scale_color_brewer(palette="Set1") +
    xlab(paste("PC1 (", sprintf("%.2f%%", x_pc_lab), ") ", sep = "")) +
    ylab(paste("PC2 (", sprintf("%.2f%%", y_pc_lab), ") ", sep = "")) +
    theme_classic() +
    theme(
      legend.position = "right",
      axis.ticks = element_line(linewidth = 0.35),
      axis.line = element_blank(),
      panel.border = element_rect(
        fill = NA,
        color = "black",
        linewidth = 0.35
      ),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white"),
      plot.margin = unit(c(0,0,0,0), "lines"),
      plot.background = element_rect(fill = "white", colour = NA),
      aspect.ratio=1
    ) +
    guides(color = guide_legend(order = 1)) +
    coord_fixed() +
    stat_ellipse(aes(color = Group),
                 alpha = 0.5, linewidth = 0.5)
  return(p)
}

fp_pca <- plot_PCA(
  pca_res = fp_pca_res,
  group_mapping = group_mapping
) 
fp_pca
ggsave(filename = file.path(outdir, "FP_pca.pdf"), width = 4.6, height = 4, units = "in")
ggsave(filename = file.path(outdir, "FP_pca.png"), width = 4.6, height = 4, dpi = 300, units = "in")

mq_pca <- plot_PCA(
  pca_res = mq_pca_res,
  group_mapping = group_mapping
) 
mq_pca
ggsave(filename = file.path(outdir, "MQ_pca.pdf"), width = 4.6, height = 4, units = "in")
ggsave(filename = file.path(outdir, "MQ_pca.png"), width = 4.6, height = 4, dpi = 300, units = "in")



# ------
# Figure 3c - NCI and QC pairwise correlation - R2, using log2 MD data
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
      print(paste0("working on ", prefix, " and ", ctg, " ", nrow(d_valid), " genes used"))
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

sample_groups <- sl_common[,c("type","caseID")]
sample_groups <- lapply(split(sample_groups$caseID, sample_groups$type), c)

rownames(mq_nonorm) <- mq_nonorm$ID
rownames(mq_nonorm_MD) <- mq_nonorm_MD$ID
rownames(mq_refRatio_MD) <- mq_refRatio_MD$ID
rownames(fp_ratio) <- fp_ratio$ID
rownames(fp_abn) <- fp_abn$ID

dlist <- list()
for(type in c("NCI","QC")) {
  print(paste0("working on ", type))
  sample_list <- sample_groups[[type]]
  
  mq_refRatio_MD_sub <- mq_refRatio_MD %>%
    dplyr::select(all_of(sample_list)) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.))
  dlist[[paste0("MQ_RefRatio_", type)]] <- mq_refRatio_MD_sub
  print(nrow(na.omit(mq_refRatio_MD_sub)))
  
  mq_nonorm_MD_sub <- mq_nonorm_MD %>%
    dplyr::select(all_of(sample_list)) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.))  
  dlist[[paste0("MQ_NonNorm_", type)]] <- mq_nonorm_MD_sub
  print(nrow(na.omit(mq_nonorm_MD_sub)))
  
  mq_nonorm_sub <- mq_nonorm %>%
    dplyr::select(all_of(sample_list)) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.))  
  dlist[[paste0("MQ_NonNorm_None_", type)]] <- mq_nonorm_sub
  print(nrow(na.omit(mq_nonorm_sub)))
  
  fp_abn_sub <- fp_abn %>%
    dplyr::select(all_of(sample_list)) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.))  
  dlist[[paste0("FP_abundance_", type)]] <- fp_abn_sub
  print(nrow(na.omit(fp_abn_sub)))
  
  fp_ratio_sub <- fp_ratio %>%
    dplyr::select(all_of(sample_list)) %>%
    dplyr::filter(rowSums(is.na(.)) < ncol(.))  
  dlist[[paste0("FP_ratio_", type)]] <- fp_ratio_sub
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

r2_median_abn <- r2_combined %>%
  # dplyr::filter(Category %in% c("MQ_NonNorm","MQ_NonNorm_None","FP_abundance")) %>%
  dplyr::filter(Category %in% c("MQ_NonNorm_None","FP_abundance")) %>%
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

r2_median_ratio <- r2_combined %>%
  dplyr::filter(Category %in% c("MQ_RefRatio","FP_ratio")) %>%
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


color_plan <- c("FP_abundance"="#F8766D", "FP_ratio"="#D89000", "MQ_NonNorm"="#00BF7D", "MQ_NonNorm_None"="#00BF7D", "MQ_RefRatio"="#00B0F6")
# ggplot(r2_combined[r2_combined$Category %in% c("MQ_NonNorm","MQ_NonNorm_None","FP_abundance"),], aes(x=Category, y=R2, color=Category)) +
ggplot(r2_combined[r2_combined$Category %in% c("MQ_NonNorm_None","FP_abundance"),], aes(x=Category, y=R2, color=Category)) +
  geom_boxplot(position = position_dodge(width = 0.8), width=0.7, outlier.shape = NA, linewidth = 0.35) +
  geom_jitter(aes(color=Category),
              shape = 16, 
              position = position_jitterdodge(jitter.width = 0.5), size = 1.5, alpha = 0.5) +
  geom_text(data = r2_median_abn[!grepl("FP_abundance",r2_median_abn$Category),],
            aes(x = Category,
                y = median_r2-0.04,
                label = paste0(sprintf("Median: %.2f", median_r2)),
                color = Category),
            position = position_dodge(width = 0.8),
            size = 2.5, vjust = 0.25, color = "black") +
  geom_text(data = r2_median_abn[grepl("FP_abundance",r2_median_abn$Category),],
            aes(x = Category,
                y = min_r2-0.02,
                label = paste0(sprintf("Median: %.2f", median_r2)),
                color = Category),
            position = position_dodge(width = 0.8),
            size = 2.5, vjust = 0.25, color = "black") +
  scale_color_manual(values = color_plan) +
  # scale_x_discrete(labels = c("FP_abundance"='FP (default)\nRefRatio\nMD',
  #                             "MQ_NonNorm"='MQ\nnon-norm\nMD',
  #                             "MQ_NonNorm_None"='MQ (default)\nnon-norm\n')) +
  scale_x_discrete(labels = c("FP_abundance"='FP\nRefRatio\nMD',
                              "MQ_NonNorm_None"='MQ\nNoNorm')) +
  labs(x = "", y = expression("R"^2)) +
  facet_grid(~Type) +
  theme_classic() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey80", color="grey80"),
        axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        panel.grid.major = element_line(color="grey90", linewidth = 0.3),  
        text = element_text(color="black")) 
ggsave(filename = file.path(outdir, "abundance_R2_boxplot.pdf"), width = 4, height = 3.2, units = "in")
ggsave(filename = file.path(outdir, "abundance_R2_boxplot.png"), dpi = 300, width = 4, height = 3.2, units = "in")


ggplot(r2_combined[r2_combined$Category %in% c("MQ_RefRatio","FP_ratio"),], aes(x=Category, y=R2, color=Category)) +
  geom_boxplot(position = position_dodge(width = 0.8), width=0.7, outlier.shape = NA, linewidth = 0.35) +
  geom_jitter(aes(color=Category),
              shape = 16, 
              position = position_jitterdodge(jitter.width = 0.5), size = 1.5, alpha = 0.5) +
  geom_text(data = r2_median_ratio[grepl("QC",r2_median_ratio$Type),],
            aes(x = Category,
                y = max_r2+0.01,
                label = sprintf("Median: %.2f", median_r2),
                color = Category),
            position = position_dodge(width = 0.8),
            size = 2.5, vjust = 0.25, color = "black") +
  geom_text(data = r2_median_ratio[grepl("NCI",r2_median_ratio$Type),],
            aes(x = Category,
                y = min_r2-0.02,
                label = sprintf("Median: %.2f", median_r2),
                color = Category),
            position = position_dodge(width = 0.8),
            size = 2.5, vjust = 0.25, color = "black") +
  scale_color_manual(values = color_plan) +
  scale_x_discrete(labels = c("FP_ratio"="FP\nRefRatio\nMD\n(ratio report)","MQ_RefRatio"="MQ\nRefRatio\nMD")) +
  ylim(min(r2_median_ratio$min_r2)-0.03, max(r2_median_ratio$max_r2)+0.03) +
  labs(x = "", y = expression("R"^2)) +
  facet_grid(~Type) +
  theme_classic() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey80", color="grey80"),
        axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        panel.grid.major = element_line(color="grey90", linewidth = 0.3),  
        text = element_text(color="black")) 
ggsave(filename = file.path(outdir, "ratio_R2_boxplot.pdf"), width = 4, height = 3.2, units = "in")
ggsave(filename = file.path(outdir, "ratio_R2_boxplot.png"), dpi = 300, width = 4, height = 3.2, units = "in")



# ------
# Figure 3d and Supplementary figure 2c: violin plots for protein-RNA correlation 
# ------
rds_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/OmicsEV_files/protein_rna_res.rds"
rna_prot_cor <- readRDS(rds_file)
selected_methods <- names(rna_prot_cor$data)

feature_cor_summary <- rna_prot_cor$feature_wise_cor_table %>% 
  dplyr::select(dataSet, median_cor) %>%
  mutate(type="Gene-wise protein-RNA correlation")
sample_cor_summary <- rna_prot_cor$sample_wise_cor_table %>% 
  dplyr::select(dataSet, median_cor) %>%
  mutate(type="Sample-wise protein-RNA correlation")
cor_median_df <- rbind(feature_cor_summary, sample_cor_summary)


combined_rna_prot_g_cor <- do.call(rbind, lapply(rna_prot_cor$data[selected_methods], function(dlist) dlist[["sample_wise"]])) %>%
  dplyr::select(sample, cor, dataSet) %>%
  dplyr::rename(ID = sample) %>%
  dplyr::mutate(type="Sample-wise protein-RNA correlation") %>%
  dplyr::mutate(norm_to_reference = sapply(dataSet, function(d) ifelse(grepl("-RefRatio",d), "+", "-"))) %>%
  dplyr::mutate(norm_to_virtual = sapply(dataSet, function(d) ifelse(grepl("-VirtualRatio",d), "+", "-"))) %>%
  dplyr::mutate(median_centered = sapply(dataSet, function(d) ifelse(grepl("-MD",d), "+", "-"))) 

combined_rna_prot_f_cor <- do.call(rbind, lapply(rna_prot_cor$data[selected_methods], function(dlist) dlist[["feature_wise_cor_data"]])) %>%
  dplyr::select(ID, cor, dataSet) %>% 
  dplyr::mutate(type = "Gene-wise protein-RNA correlation") %>%
  dplyr::mutate(norm_to_reference = sapply(dataSet, function(d) ifelse(grepl("-RefRatio",d), "+", "-"))) %>%
  dplyr::mutate(norm_to_virtual = sapply(dataSet, function(d) ifelse(grepl("-VirtualRatio",d), "+", "-"))) %>%
  dplyr::mutate(median_centered = sapply(dataSet, function(d) ifelse(grepl("-MD",d), "+", "-"))) 

combined_cor <- rbind(combined_rna_prot_g_cor, combined_rna_prot_f_cor)
combined_cor$dataSet <- factor(combined_cor$dataSet, levels = selected_methods)

# for main figure 
main_methods <- c("FP-RefRatio-MD","FP-VirtualRatio-MD",'MQ-NoNorm-MD','MQ-RefRatio-MD','MQ-VirtualRatio-MD')

rest_methods <- setdiff(selected_methods, main_methods)
combined_cor_main <- combined_cor %>% dplyr::filter(dataSet %in% main_methods)
combined_cor_rest <- combined_cor %>% dplyr::filter(dataSet %in% c("FP-RefRatio-MD",rest_methods))
cor_list <- list("main"=combined_cor_main, "rest"=combined_cor_rest)
for(i in 1:length(cor_list)){
  type <- names(cor_list)[i]
  if (type=="main") {
    custom_labels <- c(
      'FP-RefRatio-MD' = 'FP\nRefRatio\nMD',
      'FP-VirtualRatio-MD' = 'FP\nVirtualRatio\nMD',
      'MQ-NoNorm-MD' = 'MQ\nNoNorm\nMD',
      'MQ-RefRatio-MD' = 'MQ\nRefRatio\nMD',
      'MQ-VirtualRatio-MD' = 'MQ\nVirtualRatio\nMD')
  } else {
    custom_labels <- c("FP-RefRatio" = "FP\nRefRatio",
                       'MQ-NoNorm' = 'MQ\nNoNorm\n\n(default)',
                       'MQ-RefRatio-Weighted-MD' = 'MQ\nRefRatio-Weighted\nMD',
                       'MQ-RefRatio' = 'MQ\nRefRatio',
                       'MQ-VirtualRatio' = 'MQ\nVirtualRatio',
                       "FP-RefRatio-Weighted-MD" = 'FP\nRefRatio-Weighted\nMD')
  }
  cor_df <- cor_list[[i]] %>%
    dplyr::filter(dataSet %in% names(custom_labels))
  
  combined_cor_medians <- cor_df %>%
    dplyr::select(dataSet, type) %>%
    unique() %>%
    dplyr::left_join(cor_median_df, by=c("dataSet","type"))
  
  ggplot(cor_df, aes(x=factor(dataSet, levels = names(custom_labels)), y=cor, color=dataSet)) +
    geom_violin(linewidth = 0.35)+
    geom_boxplot(width=0.1)+ 
    geom_text(data = combined_cor_medians, 
              aes(x = factor(dataSet, levels = names(custom_labels)), y = median_cor, label = sprintf("%.2f",median_cor)),
              size = 4, vjust = -0.2, color = "black") +
    scale_x_discrete(labels = custom_labels) +
    labs(x="",y="Correlation")+
    theme_classic() +
    theme(legend.position = "none",
          strip.background = element_rect(fill = "grey80", color="grey80"),
          axis.line = element_line(linewidth = 0.35),
          axis.ticks = element_line(linewidth = 0.35),
          panel.grid.major = element_line(color="grey90", linewidth = 0.3),  
          text = element_text(color="black")) +
    facet_wrap(~type, ncol = 1, scales = "free_y") 
  h <- ifelse(type=="main", 5.8, 5.8)
  ggsave(filename = file.path(outdir, paste0("RNA-prot_correlation_",type,".pdf")), width = 5.2, height = h, units = "in")
  ggsave(filename = file.path(outdir, paste0("RNA-prot_correlation_",type,".png")), dpi = 300, width = 5.2, height = h, units = "in")
}



#-----
# Figure 3e - NSR boxplot, protein -vs peptide in terms of noise-to-signal-ratio NSR
#-----
calc_NSR <- function(df, qc_prefix="NCI") {
  qc_data <- df[, grep(qc_prefix, colnames(df))]
  sample_data <- df[, grep("^C3", colnames(df))]
  valid_qc_index <- which(rowSums(is.na(qc_data)) <= (ncol(qc_data)/2))
  valid_sample_index <- which(rowSums(is.na(sample_data)) <= (ncol(sample_data)/2))
  valid_common_index <- intersect(valid_qc_index, valid_sample_index)
  df <- df[valid_common_index,]
  NSR_values <- apply(df[, grep(qc_prefix, colnames(df))], 1, sd, na.rm=TRUE) / 
    apply(df[, grep("^C3", colnames(df))], 1, sd, na.rm=TRUE)
  return(NSR_values)
}

flist <- list("protein" = "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/fragpipe/tmt-report-default/abundance_protein_MD.tsv",
              "peptide" = "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/fragpipe/tmt-report-default/abundance_peptide_MD.tsv")

dlist <- list()
layers <- c("protein","peptide")
for(level in layers) {
  d <- read.delim(flist[[level]], check.names = F)
  rownames(d) <- d$Index
  d <- d %>%
    dplyr::select(all_of(sl_common$prot_aliquot)) 
  colnames(d) <- sl_common[match(colnames(d), sl_common$prot_aliquot), "caseID"]
  
  # reverse log2 transform to keep consistency with maxquant matrix for CV and R2 calculation
  d <- apply(d, c(1,2), function(x) 2^x)
  combined_NSR_df <- do.call(rbind, lapply(c("NCI","QC"), function(type) {
    NSR_values <- calc_NSR(d, qc_prefix=type)
    NSR_df <- data.frame(
      "level" = level,
      "type" = type,
      "NSR" = NSR_values,
      row.names = NULL
    )
    NSR_df <- na.omit(NSR_df)
    return(NSR_df)
  }))
  print(paste0(level,": ", nrow(d)))
  dlist[[level]] <- combined_NSR_df
}

all_NSR_df <- do.call(rbind, dlist)
all_NSR_df$level <- factor(all_NSR_df$level, levels = names(flist))
all_NSR_df$type <- factor(all_NSR_df$type, levels = c("NCI","QC"))

# Calculate whiskers for each group
whiskers <- all_NSR_df %>%
  dplyr::group_by(type, level) %>%
  dplyr::summarise(
    Q1 = quantile(NSR, 0.25),
    Q3 = quantile(NSR, 0.75),
    IQR = Q3 - Q1,
    lower_whisker = max(min(NSR), Q1 - 1.5 * IQR),
    upper_whisker = min(max(NSR), Q3 + 1.5 * IQR),
    .groups = "drop"
  )
print(whiskers)

# Calculate summary statistics with p-values
summary_stats <- all_NSR_df %>%
  dplyr::group_by(type) %>%
  dplyr::summarise(
    p_value = t.test(
      NSR[level == "protein"], 
      NSR[level == "peptide"]       
    )$p.value,
    mean_prot = mean(NSR[level == "protein"]),
    mean_pept = mean(NSR[level == "peptide"]),
    .groups = "drop"
  )
summary_stats <- summary_stats[match(summary_stats$type, c("NCI", "QC")),]
print(summary_stats)


brackets <- data.frame(
  type = c("NCI", "QC"),               
  xmin = c(1 - 0.2, 2 - 0.2),       
  xmax = c(1 + 0.2, 2 + 0.2),     
  y.position = c(max(whiskers[whiskers$type=="NCI",]$upper_whisker), 
                 max(whiskers[whiskers$type=="QC",]$upper_whisker)),         
  label = sprintf("p = %.2e", summary_stats$p_value), 
  group1 = c("NCI","QC"),
  group2 = c("NCI","QC")
)
print(brackets)


colors <- scales::hue_pal()(10)
color_plan <- c("protein"=colors[10],"peptide"=colors[7])

ggplot(all_NSR_df, aes(x = level, y = NSR, color = level)) +
  geom_errorbar(
    data = whiskers,
    aes(
      x = level,
      ymin = lower_whisker,
      ymax = upper_whisker,
      group = level,
      color = level
    ),
    position = position_dodge(0.8),
    width = 0.35,
    inherit.aes = FALSE
  ) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    width = 0.7,
    outlier.shape = NA,
    linewidth = 0.35
  ) +
  labs(x="", y="Noise to signal ratio (NSR)") +
  scale_y_continuous(limits = c(0, max(whiskers$upper_whisker))) +
  scale_color_manual(values = color_plan) +
  facet_grid(~type) +
  theme_classic() +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey80", color="grey80"),
        axis.line = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        panel.grid.major = element_line(color="grey90", linewidth = 0.3),  
        text = element_text(color="black", size = 13)) 

ggsave(filename = file.path(outdir, "NSR_boxplot.pdf"), width = 4, height = 3, units = "in")
ggsave(filename = file.path(outdir, "NSR_boxplot.png"), width = 4, height = 3, units = "in", dpi = 300)












