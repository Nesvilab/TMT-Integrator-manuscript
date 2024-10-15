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
sl <- merge(combined_annot, sl[,c("caseID","prot_aliquot")], by="prot_aliquot", all.x = TRUE)
sl <- sl[!grepl("pool",sl$prot_aliquot), ]
sl$caseID <- sapply(1:nrow(sl), function(x) ifelse(is.na(sl$caseID[x]),sl$prot_aliquot[x],sl$caseID[x]))
write.table(sl, file = file.path(outdir, "ccRcc_proteome_sample_annotation.tsv"), row.names = F, quote = F, sep = "\t")

# MaxQuant default: non-norm, non-MD
mq_d_0 <- data.table::fread("Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/w/maxquant-normalization-none/txt/proteinGroups.txt", stringsAsFactors = F, data.table = F)
sample_cols <- colnames(mq_d_0)[grepl("^Reporter intensity corrected [0-9]* .*CPTAC_CCRCC_W_JHU*", colnames(mq_d_0))]

mq_d_0_flt <- mq_d_0 %>%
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

colnames(mq_d_0_flt)[2:ncol(mq_d_0_flt)] <- sl$caseID
mq_d_0_flt[mq_d_0_flt == 0] <- NA

# MaxQuant : non-norm, MD
mq_d_0_flt_MD <- median_normalization(data = mq_d_0_flt,
                                      sample_cols = sl$caseID,
                                      log2 = TRUE)

# MaxQuant : RefRatio, non-MD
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

# MaxQuant : RefRatio, MD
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
colors <- scales::hue_pal()(10)
color_plan <- c("FragPipe"=colors[1],"MaxQuant"=colors[6])

dlist <- list("FragPipe"=tmti_d_flt$ID, "MaxQuant"=mq_d_flt$ID)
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

png(filename = file.path(outdir, "ccRcc_prot_venn.png"), height = 4, width = 4, res = 300, units = "in")
grid.draw(T)
dev.off()

pdf(file = file.path(outdir, "ccRcc_prot_venn.pdf"), height = 4, width = 4)
grid.draw(T)
dev.off()


# ------
# Plot sample correlation of NCI7 and QC runs
# ------
plot_r2_boxplot <- function(dlist, 
                            color_plan = NULL,
                            max_mis_pct = 0.5,
                            qc_col_prefix = c("NCI","QC")) {
  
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
      # d_valid <- na.omit(d[,colnames(d)[grepl(prefix, colnames(d))]])
      d_valid <- d[,colnames(d)[grepl(prefix, colnames(d))]]
      d_valid <- d_valid[rowSums(is.na(d_valid))/ncol(d_valid) <= max_mis_pct,]
      print(paste0("working on ", prefix, " and ", ctg, " ", nrow(d_valid), " single-sites used"))
      r2_df <- calc_r_squared(d_valid)
      r2_df$Category <- ctg
      r2_df$complete_feature_count <- paste0("# Proteins: ",nrow(d_valid))
      return(r2_df)
    }))
    r2_all$Type <- prefix
    if(is.null(r2_combined)) {
      r2_combined <- r2_all
    } else {
      r2_combined <- rbind(r2_combined, r2_all)
    }
  }
  r2_medians <- r2_combined %>%
    dplyr::group_by(Category, Type) %>%
    dplyr::summarise(median_r2=median(R2, na.rm = TRUE), .groups = "drop")
  
  fea_cnt_df <- unique(r2_combined[,c("Category","Type","complete_feature_count")])
  fea_cnt_df <- merge(r2_medians, fea_cnt_df, by=c("Category","Type"))
  
  p <- ggplot(r2_combined, aes(x = Category, y = R2, color = Category)) +
    stat_boxplot(geom = "errorbar", width = 0.2) + 
    geom_boxplot() +
    geom_jitter(width = 0.2, height = 0) +
    geom_text(data = r2_medians, aes(x = Category, y = median_r2, label = sprintf("%.3f",median_r2)),
              size = 4, vjust = -0.2, color = "black")+
    # geom_text(data = fea_cnt_df, aes(x = Category, y = median_r2-0.01, label = complete_feature_count),
    #           size = 4, vjust = 2, color = "black")+
    scale_color_manual(values = color_plan) +
    labs(x = "", y = expression("R"^2)) +
    # scale_x_discrete(labels = names(dlist)) +
    theme_bw() +
    theme(legend.position = "none",
          strip.text = element_text(size = 14),
          text = element_text(size = 12)) +
    facet_wrap(~Type, nrow = 1)
  
  return(list("r2_combined"=r2_combined,
              "plot"=p))
  
}

dlist <- list("FP (default)\nRefRatio\nMD" = tmti_d_flt, 
              "MQ (default)\nnon-norm\nnon-MD" = mq_d_0_flt,
              "MQ\nnon-norm\nMD" = mq_d_0_flt_MD,
              "MQ\nRefRatio\nMD" = mq_d_flt_MD)
color_plan <- c("#F8766D", "#00BF7D","#00B0F6", "#39B600")
# color_plan <- c("#F8766D", "#00BF7D", "#39B600")
names(color_plan) <- names(dlist)
res <- plot_r2_boxplot(dlist = dlist, 
                       color_plan = color_plan,
                       max_mis_pct = 1,
                       qc_col_prefix = c("NCI", "QC")) 
res$plot
ggsave(filename = file.path(outdir, paste0("ccRcc_r2_boxplot_MD.pdf")), width = 6, height = 5, units = "in")
ggsave(filename = file.path(outdir, paste0("ccRcc_r2_boxplot_MD.png")), dpi = 300, width = 6, height = 5, units = "in")



# ------
# Plot SNR boxplot
# ------
calc_SNR <- function(df, qc_prefix="NCI") {
  apply(t(scale(t(df[, grep(qc_prefix, colnames(df))]), scale = FALSE)), 1, sd, na.rm=TRUE) / 
    apply(t(scale(t(df[, grep("^C3", colnames(df))]), scale = FALSE)), 1, sd, na.rm=TRUE)
}

flist <- list("protein" = "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/FragPipe_Results/FP.tsv",
              "peptide" = "E:/Projects/tmt-integrator/scripts/FragPipe_default_ccRcc_proteome/abundance_peptide_MD.tsv")

dlist <- list()
layers <- c("protein","peptide")
# layers <- c("protein")
for(level in layers) {
  d <- read.delim(flist[[level]], check.names = F)
  sl <- read.delim("Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc/ccRcc_proteome_sample_annotation.tsv", check.names = F)
  sl_common <- sl[(sl$prot_aliquot %in% colnames(d)),]
  rownames(d) <- d$Index
  d <- d %>%
    dplyr::select(all_of(sl_common$prot_aliquot)) 
  colnames(d) <- sl_common[match(colnames(d), sl_common$prot_aliquot), "caseID"]
  
  # reverse log2 transform to keep consistency with maxquant matrix for CV and R2 calculation
  d <- apply(d, c(1,2), function(x) 2^x)
  combined_snr_df <- do.call(rbind, lapply(c("NCI","QC"), function(type) {
    snr_values <- calc_SNR(d, qc_prefix=type)
    snr_df <- data.frame(
      "level" = level,
      "type" = type,
      "SNR" = snr_values,
      row.names = NULL
    )
    snr_df <- na.omit(snr_df)
    return(snr_df)
  }))
  print(paste0(level,": ", nrow(d)))
  dlist[[level]] <- combined_snr_df
}

all_snr_df <- do.call(rbind, dlist)
all_snr_df$level <- factor(all_snr_df$level, levels = layers)


ggplot(all_snr_df, aes(x=level, y=SNR, fill=level)) +
  stat_boxplot(geom = "errorbar", width = 0.2, color = "black") +  
  geom_boxplot(position = "dodge", width=0.8, outlier.shape = NA, linewidth = 0.5) +
  ylim(0,1) +
  labs(x="", y="SNR") +
  theme_bw() +
  theme(legend.position = "none",
        text = element_text(size = 12),
        strip.text = element_text(size = 14),
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1)) +
  facet_wrap(~type, nrow = 1)

ggsave(filename = file.path(outdir, "ccRcc_proteome_snr_boxplot.pdf"), width = 6, height = 3.2, units = "in")  
ggsave(filename = file.path(outdir, "ccRcc_proteome_snr_boxplot.png"), width = 6, height = 3.2, units = "in", dpi = 300) 









