rm(list = ls())
library(tidyverse)
library(data.table)
library(ggplot2)


outdir <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)




rds <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/scripts/R_scripts/OmicsEV/files/protein_rna_res.rds"
rna_prot_cor <- readRDS(rds)


# Variables invesitigated here: norm to reference and median-centering
# combinations: 
# 1) no norm
# 2) no norm + MD
# 3) ref norm
# 4) ref norm + MD

selected_methods <- c("FP","FP_NoNorm","FP-VirtualRef",
                      # "FP-WeightedRatio",
                      "MQ_NoNorm","MQ_NoNorm-normalized",
                      "MQ-RefRatio","MQ-RefRatio-normalized",
                      # "MQ-RefWeightedRatio", "MQ-RefWeightedRatio-normalized",
                      "MQ-VirtualRatio","MQ-VirtualRatio-normalized")

combined_rna_prot_g_cor <-
  do.call(rbind, lapply(rna_prot_cor$data[selected_methods], function(dlist)
    dlist[["sample_wise"]])) %>%
  select(sample, cor, dataSet) %>%
  rename(ID = sample) %>%
  mutate(type="Sample-wise") %>%
  mutate(norm_to_reference = sapply(dataSet, function(d)
    ifelse(
      d %in% c("FP", "MQ-RefRatio", "MQ-RefRatio-normalized"),
      "+",
      "-"
    ))) %>%
  mutate(norm_to_virtual = sapply(dataSet, function(d)
    ifelse(
      d %in% c(
        "FP-VirtualRef",
        "MQ-VirtualRatio",
        "MQ-VirtualRatio-normalized"
      ),
      "+",
      "-"
    ))) %>%
  mutate(median_centered = sapply(dataSet, function(d)
    ifelse(
      d %in% c(
        "FP",
        "FP_NoNorm",
        "MQ_NoNorm-normalized",
        "MQ-RefRatio-normalized",
        "MQ-VirtualRatio-normalized"
      ),
      "+",
      "-"
    ))) 


combined_rna_prot_f_cor <-
  do.call(rbind, lapply(rna_prot_cor$data[selected_methods], function(dlist)
    dlist[["feature_wise_cor_data"]])) %>%
  select(ID, cor, dataSet) %>%
  mutate(type = "Gene-wise") %>%
  mutate(norm_to_reference = sapply(dataSet, function(d)
    ifelse(
      d %in% c("FP", "MQ-RefRatio", "MQ-RefRatio-normalized"),
      "+",
      "-"
    ))) %>%
  mutate(norm_to_virtual = sapply(dataSet, function(d)
    ifelse(
      d %in% c(
        "FP-VirtualRef",
        "MQ-VirtualRatio",
        "MQ-VirtualRatio-normalized"
      ),
      "+",
      "-"
    ))) %>%
  mutate(median_centered = sapply(dataSet, function(d)
    ifelse(
      d %in% c(
        "FP",
        "FP_NoNorm",
        "MQ_NoNorm-normalized",
        "MQ-RefRatio-normalized",
        "MQ-VirtualRatio-normalized"
      ),
      "+",
      "-"
    ))) 


combined_cor <- rbind(combined_rna_prot_g_cor, combined_rna_prot_f_cor)
combined_cor$dataSet <- factor(combined_cor$dataSet, levels = selected_methods)

combined_cor_medians <- combined_cor %>%
  dplyr::group_by(dataSet, type) %>%
  dplyr::summarise(median_cor=median(cor, na.rm = TRUE), .groups = "drop")


ggplot(combined_cor, aes(x=dataSet,y=cor,color=dataSet)) +
  geom_violin()+
  geom_boxplot(width=0.1)+ 
  geom_text(data = combined_cor_medians, aes(x = dataSet, y = median_cor, label = sprintf("%.4f",median_cor)),
            size = 4, vjust = -0.2, color = "black") +
  scale_x_discrete(labels = c('FP' = 'FP (default)\nRefRatio\nMD',
                              'FP_NoNorm' = 'FP\nnon-norm\nMD',
                              'FP-VirtualRef' = 'FP\nVirtualRatio\nMD',
                              'MQ_NoNorm' = 'MQ (default)\nnon-norm\nnon-MD',
                              'MQ_NoNorm-normalized' = 'MQ\nnon-norm\nMD',
                              'MQ-RefRatio' = 'MQ\nRefRatio\nnon-MD',
                              'MQ-RefRatio-normalized' = 'MQ\nRefRatio\nMD',
                              'MQ-VirtualRatio' = 'MQ\nVirtualRatio\nnon-MD',
                              'MQ-VirtualRatio-normalized' = 'MQ\nVirtualRatio\nMD')) +
  xlab("")+
  ylab("RNA-protein correlations")+
  # ggtitle("Tumor samples") +
  facet_wrap(~type, ncol = 1, scales = "free_y") +
  theme_bw() +
  theme(legend.position="none",
        strip.text = element_text(size = 12)
        # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1)
        # axis.text.x = element_blank(),
        # axis.ticks.x = element_blank()
        )

ggsave(filename = file.path(outdir, "ccRcc_RNA-prot_correlation.pdf"), width = 7, height = 7, units = "in")
ggsave(filename = file.path(outdir, "ccRcc_RNA-prot_correlation.png"), dpi = 300, width = 7, height = 7, units = "in")
















# -------
# MaxQuant
# -------
# sample-wise RNA-protein concordance 
mq <- rna_prot_cor$data$MQ_NoNorm$sample_wise
mq_norm <- rna_prot_cor$data$`MQ_NoNorm-normalized`$sample_wise
mq_ref <- rna_prot_cor$data$`MQ-RefRatio`$sample_wise
mq_ref_norm <- rna_prot_cor$data$`MQ-RefRatio-normalized`$sample_wise
mq_combined_df <- Reduce(rbind, list(mq,mq_norm,mq_ref,mq_ref_norm))


# gene-wise RNA-protein concordance
mq_f <- rna_prot_cor$data$MQ_NoNorm$feature_wise_cor_data
mq_f_norm <- rna_prot_cor$data$`MQ_NoNorm-normalized`$feature_wise_cor_data
mq_f_ref <- rna_prot_cor$data$`MQ-RefRatio`$feature_wise_cor_data
mq_f_ref_norm <- rna_prot_cor$data$`MQ-RefRatio-normalized`$feature_wise_cor_data
mq_f_combined_df <- Reduce(rbind, list(mq_f,mq_f_norm,mq_f_ref,mq_f_ref_norm))


f_df <- mq_f_combined_df %>%
  select(ID, cor, dataSet) %>%
  mutate(type="Gene-wise")

s_df <- mq_combined_df %>%
  select(sample, cor, dataSet) %>%
  rename(ID = sample) %>%
  mutate(type="Sample-wise")

fs_df <- rbind(f_df, s_df)
fs_cor_medians <- fs_df %>%
  group_by(dataSet, type) %>%
  summarise(median_cor=median(cor, na.rm = TRUE), .groups = "drop")

fs_df$dataSet <- factor(fs_df$dataSet, levels = c("MQ_NoNorm","MQ_NoNorm-normalized","MQ-RefRatio","MQ-RefRatio-normalized"))
ggplot(fs_df,aes(x=dataSet,y=cor,color=dataSet)) +
  geom_violin()+
  geom_boxplot(width=0.1)+ 
  geom_text(data = fs_cor_medians, aes(x = dataSet, y = median_cor, label = sprintf("%.4f",median_cor)),
            size = 4, vjust = -0.2, color = "black",)+
  scale_x_discrete(labels = c('MQ_NoNorm' = 'MaxQuant', 
                              'MQ_NoNorm-normalized' = 'MaxQuant-MD',
                              'MQ-RefRatio' = 'MaxQuant_RefRatio',
                              'MQ-RefRatio-normalized' = 'MaxQuant_RefRatio-MD')) +
  xlab("")+
  ylab("RNA-protein correlations")+
  # ggtitle("Tumor samples") +
  facet_wrap(~type, ncol = 1, scales = "free_y") +
  theme_bw() +
  theme(legend.position="none",
        strip.text = element_text(size = 10),
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))

# ggsave(filename = file.path(outdir, "MaxQuant_ccRcc_RNA-prot_samplewise_correlation.pdf"), width = 5, height = 5, units = "in")
# ggsave(filename = file.path(outdir, "MaxQuant_ccRcc_RNA-prot_samplewise_correlation.png"), dpi = 300, width = 5, height = 5, units = "in")



# -------
# FragPipe
# -------
# sample-wise RNA-protein concordance 
fp <- rna_prot_cor$data$FP$sample_wise
fp_no_norm <- rna_prot_cor$data$FP_NoNorm$sample_wise
fp_vir <- rna_prot_cor$data$`FP-VirtualRef`$sample_wise
fp_refintms2 <- rna_prot_cor$data$`FP-RefIntMS2`$sample_wise
fp_combined_df <- Reduce(rbind, list(fp,fp_no_norm,fp_vir,fp_refintms2))


# gene-wise RNA-protein concordance
fp_f <- rna_prot_cor$data$FP$feature_wise_cor_data
fp_f_no_norm <- rna_prot_cor$data$FP_NoNorm$feature_wise_cor_data
fp_f_vir <- rna_prot_cor$data$`FP-VirtualRef`$feature_wise_cor_data
fp_f_refintms2 <- rna_prot_cor$data$`FP-RefIntMS2`$feature_wise_cor_data
fp_f_combined_df <- Reduce(rbind, list(fp_f,fp_f_no_norm,fp_f_vir,fp_f_refintms2))


fp_f_df <- fp_f_combined_df %>%
  select(ID, cor, dataSet) %>%
  mutate(type="Gene-wise")

fp_s_df <- fp_combined_df %>%
  select(sample, cor, dataSet) %>%
  rename(ID = sample) %>%
  mutate(type="Sample-wise")

fp_fs_df <- rbind(fp_f_df, fp_s_df)
fp_fs_cor_medians <- fp_fs_df %>%
  group_by(dataSet, type) %>%
  summarise(median_cor=median(cor, na.rm = TRUE), .groups = "drop")

fp_fs_df$dataSet <- factor(fp_fs_df$dataSet, levels = c("FP","FP_NoNorm","FP-RefIntMS2","FP-VirtualRef"))
ggplot(fp_fs_df,aes(x=dataSet,y=cor,color=dataSet)) +
  geom_violin()+
  geom_boxplot(width=0.1)+ 
  geom_text(data = fp_fs_cor_medians, aes(x = dataSet, y = median_cor, label = sprintf("%.4f",median_cor)),
            size = 4, vjust = -0.2, color = "black",)+
  scale_x_discrete(labels = c('FP' = 'FragPipe', 
                              'FP_NoNorm' = 'FragPipe-NoNorm',
                              'FP-RefIntMS2' = 'FragPipe-RefIntMS2',
                              'FP-VirtualRef' = 'FragPipe-Virtual')) +
  xlab("")+
  ylab("RNA-protein correlations")+
  # ggtitle("Tumor samples") +
  facet_wrap(~type, ncol = 1, scales = "free_y") +
  theme_bw() +
  theme(legend.position="none",
        strip.text = element_text(size = 10),
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))

# ggsave(filename = file.path(outdir, "FragPipe_ccRcc_RNA-prot_samplewise_correlation.pdf"), width = 5, height = 5, units = "in")
# ggsave(filename = file.path(outdir, "FragPipe_ccRcc_RNA-prot_samplewise_correlation.png"), dpi = 300, width = 5, height = 5, units = "in")
























# fp_s_cor <- rna_prot_cor$data$FP$sample_wise
# mq_s_cor <- rna_prot_cor$data$`MQ-RefRatio-normalized`$sample_wise
# 
# smp_cor <- rbind(fp_s_cor, mq_s_cor) 
# smp_cor_medians <- smp_cor %>% 
#   group_by(dataSet) %>% 
#   summarise(median_cor=median(cor, na.rm = TRUE)) 
# 
# 
# 
# ggplot(smp_cor,aes(x=dataSet,y=cor,color=dataSet)) +
#   geom_violin()+
#   geom_boxplot(width=0.1)+ 
#   geom_text(data = smp_cor_medians, aes(x = dataSet, y = median_cor, label = sprintf("%.4f",median_cor)),
#             size = 5, vjust = -0.2, color = "black",)+
#   scale_x_discrete(labels = c('FP' = 'FragPipe', 'MQ-RefRatio-normalized' = 'MaxQuant')) +
#   xlab("")+
#   ylab("Sample-wise RNA-protein correlations")+
#   ggtitle("Tumor samples") +
#   theme_bw() +
#   theme(legend.position="none",
#         title = element_text(size=8))
# 
# ggsave(filename = file.path(outdir, "ccRcc_RNA-prot_samplewise_correlation.pdf"), width = 3, height =3, units = "in")
# ggsave(filename = file.path(outdir, "ccRcc_RNA-prot_samplewise_correlation.png"), dpi = 300, width =3, height = 3, units = "in")































