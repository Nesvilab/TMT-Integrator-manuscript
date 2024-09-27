rm(list=ls())
library(tidyverse)
library(data.table)
library(VennDiagram)
library(ggplot2)
library(ggpubr)



outdir <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)

mq_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/w/maxquant-reference-channel-ratio/txt/proteinGroups.txt"
tmti_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/FragPipe_Results/FP.tsv"



# ------
# Process MaxQuant result
# ------
median_normalization <- function(data, 
                                 sample_cols = NULL,
                                 log2 = TRUE) {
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
  
  if (log2) {
    data[,sample_cols] <- apply(data[,sample_cols], c(1,2), function(x) ifelse(is.na(x), NA, 2^x))  
  }
  
  return(data)
}


combined_annot <- data.frame()
for (plex in list.files("Z:/data/CPTAC3/CCRCC/Proteome/")) {
  annot_file <- file.path("Z:/data/CPTAC3/CCRCC/Proteome/", plex, "annotation.txt")
  annot <- data.table::fread(annot_file, header = F, data.table = F, col.names = c("channel", "prot_aliquot"))
  annot <- annot %>% dplyr::mutate(maxquant_sample = paste0("Reporter intensity corrected ", 1:10, " ", plex))
  combined_annot <- rbind(combined_annot, annot)
}
sl <- fread("Z:/yufe/share/for_Alexey/TMT-Integrator_paper/scripts/R_scripts/OmicsEV/files/col_annot.tsv", stringsAsFactors = F, data.table = F) %>% dplyr::left_join(combined_annot, by = "prot_aliquot")

mq_d <- data.table::fread(mq_file, stringsAsFactors = F, data.table = F)
sample_cols <- colnames(mq_d)[grepl("^Reporter intensity corrected [0-9]* .*CPTAC_CCRCC_W_JHU*", colnames(mq_d))]

mq_d_flt <- mq_d %>%
  dplyr::filter(`Gene names` != "") %>%
  dplyr::filter(`Only identified by site` != "+" | is.na(`Only identified by site`)) %>%
  dplyr::filter(`Reverse` != "+" | is.na(`Reverse`)) %>%
  dplyr::filter(`Potential contaminant` != "+" | is.na(`Potential contaminant`)) %>%
  dplyr::group_by(`Gene names`) %>%
  dplyr::slice_max(`Peptide counts (razor+unique)`) %>%
  dplyr::select(`Gene names`, all_of(sample_cols)) %>%
  dplyr::rename(ID = "Gene names") %>%
  as.data.frame() %>%
  dplyr::select(ID, all_of(sl$maxquant_sample))

colnames(mq_d_flt)[2:ncol(mq_d_flt)] <- sl$caseID
mq_d_flt[mq_d_flt == 0] <- NA

mq_d_flt_MD <- median_normalization(data = mq_d_flt,
                                    sample_cols = sl$caseID,
                                    log2 = TRUE)

# ------
# Process TMT-I result
# ------
tmti_d <- fread(tmti_file, stringsAsFactors = F, data.table = F) 
tmti_d_flt <- tmti_d %>%
  dplyr::rename(ID = Index) %>%
  dplyr::select(ID, all_of(sl$prot_aliquot))

colnames(tmti_d_flt)[2:ncol(tmti_d_flt)] <- sl$caseID
tmti_d_flt[, -1] <- 2^(tmti_d_flt[, -1])

# ------
# Plot venndiagram for protein overlap
# ------
dlist <- list("FragPipe"=tmti_d_flt$ID, "MaxQuant"=mq_d_flt$ID)
# pdf(file = file.path(outdir, "ccRcc_prot_venn.pdf"), height = 4, width = 4)
T <- venn.diagram(
  x = dlist,
  category.names = c(sprintf(paste0("FragPipe\n(", length(unique(dlist[["FragPipe"]])), ")")), 
                     sprintf(paste0("MaxQuant\n(", length(unique(dlist[["MaxQuant"]])), ")"))),
  filename = NULL,
  lwd = 3,
  lty = 1,
  cex = 1.2,
  euler.d = TRUE,
  reverse = TRUE,
  col = c("red","darkblue"),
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
grid.draw(T)
# dev.off()

png(filename = file.path(outdir, "ccRcc_prot_venn.png"), height = 4, width = 4, res = 300, units = "in")
grid.draw(T)
dev.off()


# ------
# Plot sample correlation of NCI7 and QC runs
# ------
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

nci7_runs <- colnames(tmti_d)[grepl("NCI7",colnames(tmti_d))]
qc_runs <- colnames(tmti_d)[grepl("QC",colnames(tmti_d))]


nci_qc_annot <- combined_annot[!grepl("CPT|pool",combined_annot$prot_aliquot),]
mq_nci_qc_d <- mq_d %>% 
  dplyr::select(all_of(nci_qc_annot$maxquant_sample)) %>%
  dplyr::filter(rowSums(is.na(.)) < nrow(nci_qc_annot))
colnames(mq_nci_qc_d) <- nci_qc_annot$prot_aliquot
mq_nci_qc_d[mq_nci_qc_d==0] <- NA
mq_nci_qc_d_MD <- median_normalization(data = mq_nci_qc_d,
                                       sample_cols = nci_qc_annot$prot_aliquot,
                                       log2 = TRUE)


# R2 boxplot for NCI7 runs
mq_nci_r2 <- calc_r_squared(mq_nci_qc_d_MD[, nci7_runs])
tmti_nci_r2 <- calc_r_squared(tmti_d[, nci7_runs])

nci7_r2 <- rbind(cbind("Category" = "MaxQuant", mq_nci_r2),
                 cbind("Category" = "FragPipe", tmti_nci_r2)) 
annot_df <- data.frame("Category"=c("MaxQuant","FragPipe"),
                       "median_r2"=c(round(median(mq_nci_r2$R2),2), round(median(tmti_nci_r2$R2),2)))

p1 <- ggplot(nci7_r2, aes(x = Category, y = R2, color = Category)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, height = 0) +
  annotate(
    "text",
    x = annot_df$Category[1],
    y = annot_df$median_r2[1],
    label = paste0("R2 = ", annot_df$median_r2[1], "\nn = ", length(unique(nci7_r2$pair)))
  ) +
  annotate(
    "text",
    x = annot_df$Category[2],
    y = annot_df$median_r2[2],
    label = paste0("R2 = ", annot_df$median_r2[2], "\nn = ", length(unique(nci7_r2$pair)))
  ) +
  labs(x = "NCI") +
  coord_cartesian(ylim = c(NA, 1)) +
  theme(legend.position = "none",
        text = element_text(size = 10))


# R2 boxplot for QC runs
mq_qc_r2 <- calc_r_squared(mq_nci_qc_d_MD[, qc_runs])
tmti_qc_r2 <- calc_r_squared(tmti_d[, qc_runs])
qc_r2 <- rbind(cbind("Category" = "MaxQuant", mq_qc_r2), 
               cbind("Category" = "FragPipe", tmti_qc_r2)) 
annot_df <- data.frame("Category"=c("MaxQuant","FragPipe"),
                       "median_r2"=c(round(median(mq_qc_r2$R2),2), round(median(tmti_qc_r2$R2),2)))

p2 <- ggplot(qc_r2, aes(x = Category, y = R2, color = Category)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, height = 0) +
  annotate(
    "text",
    x = annot_df$Category[1],
    y = annot_df$median_r2[1],
    # label = paste0(sprintf("R^2 = "), annot_df$median_r2[1], "\nn = ", length(unique(qc_r2$pair)))
    label = expression(paste("R^2 = ", annot_df$median_r2[1], "\nn = ", length(unique(qc_r2$pair))))
  ) +
  annotate(
    "text",
    x = annot_df$Category[2],
    y = annot_df$median_r2[2],
    label = paste0("R^2 = ", annot_df$median_r2[2], "\nn = ", length(unique(qc_r2$pair)))
  ) +
  labs(x = "QC") +
  coord_cartesian(ylim = c(NA, 1)) +
  theme(legend.position = "none",
        text = element_text(size = 10))


ggpubr::ggarrange(plotlist = list("NCI" = p1, "QC" = p2), nrow = 1, align = "h")
ggsave(filename = file.path(outdir, "ccRcc_r2_boxplot.pdf"), height = 4, width = 5, units = "in")
ggsave(filename = file.path(outdir, "ccRcc_r2_boxplot.png"), height = 3, width = 4, units = "in", dpi = 300)








