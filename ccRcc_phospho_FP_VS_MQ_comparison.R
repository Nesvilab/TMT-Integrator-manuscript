library(dplyr)
library(data.table)
library(ggplot2)
library(gghalves)


outdir <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc_phospho"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)


use_log2 <- FALSE
norm_method <- "MD"

mq_file <- paste0("Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc_phospho/maxquant_phospho_single-site_",norm_method,".tsv")
fp_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/Results_ccRCC_Discovery_Phospho_forTMTIpaper/tmt-report/ratio_single-site_MD.tsv"
sample_info_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc_phospho/ccRcc_TMT_channel_sample_info.tsv"


mq <- read.delim(mq_file, check.names = F)
mq <- mq[,!grepl("pool",colnames(mq))]
mq$Index <- sapply(mq$Index, function(x) paste0(unlist(strsplit(x, split="~"))[c(1,3)], collapse="_"))
mq <- mq[rowSums(is.na(mq[4:ncol(mq)]))<(ncol(mq)-3),]
fp <- read.delim(fp_file, check.names = F)
sl <- read.delim(sample_info_file, check.names = F)
sl_common <- sl[(sl$prot_aliquot %in% colnames(fp)) & (sl$caseID %in% colnames(mq)),]
fp <- fp %>%
  dplyr::select(Index,Gene,all_of(sl_common$prot_aliquot)) 
colnames(fp)[3:ncol(fp)] <- sl_common[match(colnames(fp)[3:ncol(fp)], sl_common$prot_aliquot), "caseID"]


if(use_log2) {
  tag <- paste0("log2int_",norm_method)
  print(paste0("apply log2 transfromation to MaxQuant matrix"))
  mq[4:ncol(mq)] <- apply(mq[4:ncol(mq)], c(1,2), function(x) ifelse(x>0, log2(x), NA))
} else {
  tag <- paste0("int_",norm_method)
  print(paste0("back log2 transfromation over FragPipe matrix"))
  fp[3:ncol(fp)] <- apply(fp[3:ncol(fp)], c(1,2), function(x) 2^x)
}



colors <- scales::hue_pal()(10)
color_plan <- c("FragPipe"=colors[1],"MaxQuant"=colors[6])


# ------
# Plot venndiagram for overall single-site overlap
# ------
dlist <- list("FragPipe"=fp$Index, "MaxQuant"=mq$Index)

colors <- scales::hue_pal()(10)
color_plan <- c("FragPipe"=colors[1],"MaxQuant"=colors[6])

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

png(filename = file.path(outdir, "ccRcc_phos_single-site_venn.png"), height = 4, width = 4, res = 300, units = "in")
grid.draw(T)
dev.off()

pdf(file = file.path(outdir, "ccRcc_phos_single-site_venn.pdf"), height = 4, width = 4)
grid.draw(T)
dev.off()



dlist <- list("FragPipe"=na.omit(fp)$Index, "MaxQuant"=na.omit(mq)$Index)

colors <- scales::hue_pal()(10)
color_plan <- c("FragPipe"=colors[1],"MaxQuant"=colors[6])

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

png(filename = file.path(outdir, "ccRcc_phos_single-site_complete_venn.png"), height = 4, width = 4, res = 300, units = "in")
grid.draw(T)
dev.off()

pdf(file = file.path(outdir, "ccRcc_phos_single-site_complete_venn.pdf"), height = 4, width = 4)
grid.draw(T)
dev.off()



# ------
# group-based sample-wise single-site count comparison
# ------
cnt_df <- rbind(
  data.frame(
    "caseID" = sl_common$caseID,
    "count" = colSums(is.na(fp[, sl_common$caseID])),
    "Category" = "FragPipe",
    row.names = NULL
  ),
  data.frame(
    "caseID" = sl_common$caseID,
    "count" = colSums(is.na(mq[, sl_common$caseID])),
    "Category" = "MaxQuant",
    row.names = NULL
  )
)
cnt_df$Type <- sapply(cnt_df$caseID,
                      function(x)
                        ifelse(grepl("NCI", x), 
                               "NCI", 
                               ifelse(grepl("QC", x), 
                                      "QC", 
                                      sl_common[sl_common$caseID == x, "type"])))
cnt_df$Type <- factor(cnt_df$Type, levels = c("NCI","QC","Normal","Tumor"))


ggplot(cnt_df,aes(x = Category, y = count, fill = Category)) +
  
  gghalves::geom_half_violin(data = cnt_df[cnt_df$Category=="FragPipe",],
                             side = "l", color=NA) +
  gghalves::geom_half_violin(data = cnt_df[cnt_df$Category=="MaxQuant",],
                             side = "r", color=NA) +
  geom_line(aes(group = caseID), color="grey", linewidth=0.2) +
  # gghalves::geom_half_boxplot(data = cnt_df[cnt_df$Category=="FragPipe",],
  #                             outlier.colour = "red", side = "l") +
  # gghalves::geom_half_boxplot(data = cnt_df[cnt_df$Category=="MaxQuant",],
  #                             outlier.colour = "red", side = "r") +
  geom_point(color="black", size=0.25) +
  labs(x="", y="Number of single-sites") +
  scale_fill_manual(values = color_plan) +
  theme_bw() +
  theme(legend.position = "none",
        strip.text = element_text(size = 14),
        text = element_text(size = 12)) +
  facet_wrap(~Type, nrow = 1)

ggsave(filename = file.path(outdir, paste0("ccRcc_ss_cnt_",tag,".pdf")), width = 8, height = 4, units = "in")
ggsave(filename = file.path(outdir, paste0("ccRcc_ss_cnt_",tag,".png")), dpi = 300, width = 8, height = 4, units = "in")



# ------
# feature level missing rate
# ------
plot_missing_rate <- function(dlist,
                              color_plan = NULL) {
  
  combined_idx_cnt_df <- NULL
  for(dtype in names(dlist)){
    print(paste0("working on ",dtype))
    d <- dlist[[dtype]]
    idx_cnt_df <- data.frame(
      "Category" = dtype,
      "Index" = d$Index,
      "count" = rowSums(!is.na(d[,-1])),
      row.names = NULL) %>%
      dplyr::mutate(mis_count=sapply(count, function(x) ncol(d[,-1])-x)) %>%
      dplyr::mutate(mis_pct=sapply(mis_count, function(x) x/ncol(d[,-1]))) %>%
      dplyr::arrange(mis_pct) %>%
      dplyr::mutate(rank=1:nrow(d))
    combined_idx_cnt_df <- rbind(combined_idx_cnt_df, idx_cnt_df)
  }
  return(combined_idx_cnt_df)
  
}

dlist <- list("FragPipe"=fp[,c("Index",sl_common$caseID)],
              "MaxQuant"=mq[,c("Index",sl_common$caseID)])

f_mis_df <- plot_missing_rate(dlist = dlist, color_plan = color_plan)
f_mis_df$type <- "common"
f_mis_df[f_mis_df$Index %in% setdiff(fp$Index, mq$Index), "type"] <- "unique"
f_mis_df[f_mis_df$Index %in% setdiff(mq$Index, fp$Index), "type"] <- "unique"
f_mis_df$group <- paste0(f_mis_df$Category, "_", f_mis_df$type)

f_mis_df <- f_mis_df %>%
  dplyr::group_by(Category, type) %>%
  dplyr::arrange(mis_pct) %>%
  dplyr::mutate(rank2=1:n())


ggplot(f_mis_df, aes(x=mis_pct, y=rank, color=Category)) +
  geom_line(linewidth=1) +
  labs(x="Missing value percentage", y="Number of single-sites") +
  scale_color_manual(values = color_plan) +
  theme_bw() +
  theme(legend.position = c(.2, .8),
        text = element_text(size = 12))
ggsave(filename = file.path(outdir, paste0("ccRcc_ss_mis_pct_",tag,".pdf")), width = 5, height = 4, units = "in")
ggsave(filename = file.path(outdir, paste0("ccRcc_ss_mis_pct_",tag,".png")), dpi = 300, width = 5, height = 4, units = "in")



ggplot(f_mis_df, aes(x=mis_pct, y=rank2, color=group)) +
  geom_line(linewidth=1) +
  labs(x="Missing value percentage", y="Number of single-sites") +
  # scale_color_manual(values = color_plan) +
  theme_bw() +
  theme(legend.position = c(.3, .8),
        text = element_text(size = 12))
ggsave(filename = file.path(outdir, paste0("ccRcc_ss_grp_mis_pct_",tag,".pdf")), width = 5, height = 4, units = "in")
ggsave(filename = file.path(outdir, paste0("ccRcc_ss_grp_mis_pct_",tag,".png")), dpi = 300, width = 5, height = 4, units = "in")




# ------
# NCI and QC pairwise correlation - R2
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
      r2_df$complete_feature_count <- paste0("# ss: ",nrow(d_valid))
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
    geom_text(data = r2_medians, aes(x = Category, y = median_r2, label = sprintf("%.2f",median_r2)),
              size = 4, vjust = -0.2, color = "black")+
    geom_text(data = fea_cnt_df, aes(x = Category, y = median_r2-0.01, label = complete_feature_count),
              size = 4, vjust = 2, color = "black")+
    scale_color_manual(values = color_plan) +
    labs(x = "", y = expression("R"^2)) +
    theme_bw() +
    theme(legend.position = "none",
          strip.text = element_text(size = 14),
          text = element_text(size = 12)) +
    facet_wrap(~Type, nrow = 1)
  
  return(list("r2_combined"=r2_combined,
              "plot"=p))
  
}

res <- plot_r2_boxplot(dlist = list("FragPipe" = fp, "MaxQuant" = mq),
                       color_plan = color_plan,
                       max_mis_pct = 0,
                       qc_col_prefix = c("NCI", "QC")) 
res$plot
ggsave(filename = file.path(outdir, paste0("ccRcc_r2_boxplot_",tag,".pdf")), width = 4, height = 4, units = "in")
ggsave(filename = file.path(outdir, paste0("ccRcc_r2_boxplot_",tag,".png")), dpi = 300, width = 4, height = 4, units = "in")




# ------
# NCI and QC pairwise pearson correlation 
# ------
corr_df <- NULL
for(qc_type in c("NCI","QC")) {
  fp_sub <- fp[,grepl(qc_type,colnames(fp))]
  fp_sub <- fp_sub[rowSums(is.na(fp_sub))<ncol(fp_sub), ]
  mq_sub <- mq[,grepl(qc_type,colnames(mq))]
  mq_sub <- mq_sub[rowSums(is.na(mq_sub))<ncol(mq_sub), ]

  # fp_cor_mat <- cor(fp_sub, method = "pearson", use = "pairwise.complete.obs")
  # mq_cor_mat <- cor(mq_sub, method = "pearson", use = "pairwise.complete.obs")
  fp_cor_mat <- cor(fp_sub, method = "pearson", use = "complete.obs")
  mq_cor_mat <- cor(mq_sub, method = "pearson", use = "complete.obs")
  temp_df <- rbind(
    data.frame(
      "Category" = "FragPipe",
      "corr" = fp_cor_mat[lower.tri(fp_cor_mat)],
      "Type" = qc_type,
      "complete_feature_count" = paste0("# ss: ",nrow(na.omit(fp_sub)))
    ),
    data.frame(
      "Category" = "MaxQuant",
      "corr" = mq_cor_mat[lower.tri(mq_cor_mat)],
      "Type" = qc_type,
      "complete_feature_count" = paste0("# ss: ",nrow(na.omit(mq_sub)))
    )
  )
  corr_df <- rbind(corr_df, temp_df)
}
corr_medians <- corr_df %>%
  dplyr::group_by(Category, Type, complete_feature_count) %>%
  dplyr::summarise(median_corr=median(corr, na.rm = TRUE), .groups = "drop")

ggplot(corr_df, aes(x=Category, y=corr, color=Category)) +
  stat_boxplot(geom = "errorbar", width = 0.2) + 
  geom_boxplot() +
  geom_jitter(width = 0.2, height = 0) +
  geom_text(data = corr_medians, aes(x = Category, y = median_corr, label = sprintf("%.2f",median_corr)),
            size = 4, vjust = -0.2, color = "black")+
  geom_text(data = corr_medians, aes(x = Category, y = median_corr-0.01, label = complete_feature_count),
            size = 4, vjust = 2, color = "black")+
  scale_color_manual(values = color_plan) +
  labs(x = "", y = "Pearson correlation") +
  theme_bw() +
  theme(legend.position = "none",
        strip.text = element_text(size = 14),
        text = element_text(size = 12)) +
  facet_wrap(~Type, nrow = 1)
ggsave(filename = file.path(outdir, paste0("ccRcc_pearson_corr_boxplot_",tag,".pdf")), width = 4, height = 4, units = "in")
ggsave(filename = file.path(outdir, paste0("ccRcc_pearson_corr_boxplot_",tag,".png")), dpi = 300, width = 4, height = 4, units = "in")


# ------
# PCA
# ------
plot_PCA <- function(d,
                     id_col = "Index",
                     group_mapping = data.frame(),
                     group_colname = "tissue_level",
                     sample_colname = "sampleName",
                     use_scale = FALSE,
                     add_ellipse = FALSE,
                     labels = NULL,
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
      linewidth = 0.5
    ) +
    geom_vline(
      xintercept = 0,
      colour = "grey",
      linewidth = 0.5
    ) +
    geom_point(size=0.5) +
    scale_color_brewer(palette="Set1") +
    xlab(paste("PC1 (", sprintf("%.2f%%", x_pc_lab), ") ", sep = "")) +
    ylab(paste("PC2 (", sprintf("%.2f%%", y_pc_lab), ") ", sep = "")) +
    ggtitle(paste0(plot_title, " (n=", nrow(df), ")")) +
    theme_classic() +
    theme(
      legend.position = "right",
      panel.border = element_rect(
        fill = NA,
        color = "black",
        size = 0.5
      ),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white"),
      title = element_text(size = 12),
      text = element_text(size = 12),
      axis.ticks = element_line(linewidth = 0.5),
      plot.margin = unit(c(0,0,0,0), "lines"),
      plot.background = element_rect(fill = "white", colour = NA),
      aspect.ratio=1
    ) +
    guides(color = guide_legend(order = 1)) +
    coord_fixed() 
  
  if (add_ellipse) {
    p <- p + stat_ellipse(aes(color = Group),
                          alpha = 0.5, linewidth = 0.5)
  }
  return(p)
}

fp_pca <- plot_PCA(
  d = fp,
  id_col = c("Index","Gene"),
  group_mapping = sl_common[sl_common$type %in% c("Normal","Tumor"),],
  group_colname = "type",
  sample_colname = "caseID",
  use_scale = FALSE,
  add_ellipse = TRUE,
  labels = NULL,
  plot_title = "FragPipe"
) 
fp_pca

mq_pca <- plot_PCA(
  d = mq,
  id_col = c("Index","Gene"),
  group_mapping = sl_common[sl_common$type %in% c("Normal","Tumor"),],
  group_colname = "type",
  sample_colname = "caseID",
  use_scale = FALSE,
  add_ellipse = TRUE,
  labels = NULL,
  plot_title = "MaxQuant"
) 
mq_pca

ggpubr::ggarrange(plotlist = list("FragPipe"=fp_pca,"MaxQuant"=mq_pca), 
                        nrow = 1, 
                        common.legend = TRUE) + 
  theme(plot.background = element_rect(fill = "white",color="white"))

ggsave(filename = file.path(outdir, "ccRcc_pca.pdf"), width = 8, height = 4, units = "in")
ggsave(filename = file.path(outdir, "ccRcc_pca.png"), width = 8, height = 4, dpi = 300, units = "in")



# ------
# multi-level identification
# ------
dlist <- list()
mis_pct_list <- list()
layers <- c("gene","protein","peptide","multi-site","single-site")
for(level in layers) {
  d <- read.delim(paste0("Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/Results_ccRCC_Discovery_Phospho_forTMTIpaper/tmt-report/ratio_",level,"_MD.tsv"), check.names = F)
  sl <- read.delim("Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc_phospho/ccRcc_TMT_channel_sample_info.tsv", check.names = F)
  sl_common <- sl[(sl$prot_aliquot %in% colnames(d)),]
  rownames(d) <- d$Index
  d <- d %>%
    dplyr::select(all_of(sl_common$prot_aliquot)) 
  colnames(d) <- sl_common[match(colnames(d), sl_common$prot_aliquot), "caseID"]
  mis_pct <- rowSums(is.na(d))/ncol(d)
  mis_pct_df <- data.frame("Index"=rownames(d), "mis_pct"=mis_pct, row.names = NULL)
  
  mis_pct_df$class <- sapply(mis_pct_df$mis_pct, function(x) {
    if (x==0) {
      class <- "complete"
    } else if ((x>0) & (x<=0.25)) {
      class <- "<=25%"
    } else if ((x>0.25) & (x<=0.5)) {
      class <- "25%~50%"
    } else if ((x>0.5) & (x<=0.75)) {
      class <- "50%~75%"
    } else if ((x>0.75) & (x<=1)) {
      class <- "75%~100%"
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
id_cnt_df$Var1 <- factor(id_cnt_df$Var1, levels = c("75%~100%","50%~75%","25%~50%","<=25%","complete"))

gredient_colors <- c(
  rgb(1, 0, 0, alpha = 0.2),  
  rgb(1, 0, 0, alpha = 0.4),  
  rgb(1, 0, 0, alpha = 0.6),  
  rgb(1, 0, 0, alpha = 0.8),  
  rgb(1, 0, 0, alpha = 1.0)   
)
names(gredient_colors) <- c("75%~100%","50%~75%","25%~50%","<=25%","complete")


p1 <- ggplot(id_cnt_df[id_cnt_df$level %in% c("gene","protein"),], aes(x=level, y=Freq, fill=Var1)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = gredient_colors) +
  labs(x="", y="Number of identified features") +
  theme_bw() +
  theme(legend.position = "none",
        plot.margin = unit(c(0, 0, 0, 0), "cm"), 
        text = element_text(size = 12),
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))
p2 <- ggplot(id_cnt_df[id_cnt_df$level %in% c("peptide","multi-site","single-site"),], aes(x=level, y=Freq, fill=Var1)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = gredient_colors) +
  labs(x="", y="") +
  theme_bw() +
  theme(legend.position = "none",
        plot.margin = unit(c(0, 0, 0, 0), "cm"), 
        text = element_text(size = 12),
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))
ggarrange(plotlist = list(p1,p2), 
          nrow = 1,  
          widths = c(2.15/5,2.85/5), align = "h")
ggsave(filename = file.path(outdir, "id_count_separated_barplot.pdf"), width = 4, height = 3.2, units = "in")  
ggsave(filename = file.path(outdir, "id_count_separated_barplot.png"), width = 4, height = 3.2, units = "in", dpi = 300) 




# ------
# multi-level SNR
# ------
calc_SNR <- function(df, qc_prefix="NCI") {
  df <- t(scale(t(df), scale = FALSE))
  apply(df[, grep(qc_prefix, colnames(df))], 1, sd, na.rm=TRUE) /
    apply(df[, grep("^C3", colnames(df))], 1, sd, na.rm=TRUE)
}

dlist <- list()
layers <- c("gene","protein","peptide","multi-site","single-site")
for(level in layers) {
  d <- read.delim(paste0("Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/Results_ccRCC_Discovery_Phospho_forTMTIpaper/tmt-report/ratio_",level,"_MD.tsv"), check.names = F)
  sl <- read.delim("Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc_phospho/ccRcc_TMT_channel_sample_info.tsv", check.names = F)
  sl_common <- sl[(sl$prot_aliquot %in% colnames(d)),]
  rownames(d) <- d$Index
  d <- d %>%
    dplyr::select(all_of(sl_common$prot_aliquot)) 
  colnames(d) <- sl_common[match(colnames(d), sl_common$prot_aliquot), "caseID"]
  
  # reverse log2 transform to keep consistency with maxquant matrix for CV and R2 calculation
  d <- apply(d, c(1,2), function(x) 2^x)
  # only consider valid features for SNR calculation
  valid_idxs <- mis_pct_list[[level]][mis_pct_list[[level]]$mis_pct <= 0.5,]$Index
  d <- d[rownames(d) %in% valid_idxs, ]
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
  geom_boxplot(position = "dodge", width=0.8, outlier.shape = NA, size = 0.25) +
  ylim(0,1) +
  labs(x="", y="SNR") +
  theme_bw() +
  theme(legend.position = "none",
        text = element_text(size = 12),
        strip.text = element_text(size = 14),
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1)) +
  facet_wrap(~type, nrow = 1)

ggsave(filename = file.path(outdir, "snr_boxplot.pdf"), width = 6, height = 3.2, units = "in")  
ggsave(filename = file.path(outdir, "snr_boxplot.png"), width = 6, height = 3.2, units = "in", dpi = 300) 





# # ------
# # Plot the increase of single-site number varying CVs
# # ------
# rownames(ss_MD_matrix) <- ss_MD_matrix$Index
# mq_qc <- ss_MD_matrix[(length(qc_runs) - rowSums(is.na(ss_MD_matrix[, qc_runs]))) > 1,qc_runs]
# mq_nci <- ss_MD_matrix[(length(nci7_runs) - rowSums(is.na(ss_MD_matrix[, nci7_runs]))) > 1,nci7_runs]
# 
# mq_qc_cvs <- do.call(rbind, lapply(1:nrow(mq_qc), function(i) {
#   data <- as.numeric(mq_qc[i,])
#   cv_value <- (sd(data, na.rm = TRUE) / mean(data, na.rm = TRUE)) 
#   return(data.frame("Index"=rownames(mq_qc)[i],
#                     "CV"=cv_value))
# }))
# mq_qc_cvs <- mq_qc_cvs %>%
#   dplyr::arrange(CV) %>%
#   dplyr::mutate(accum_number = 1:nrow(mq_qc_cvs)) %>%
#   dplyr::mutate(ratio = accum_number/nrow(mq_qc_cvs)) %>%
#   dplyr::mutate(tool = "MaxQuant") 
# 
# mq_nci_cvs <- do.call(rbind, lapply(1:nrow(mq_nci), function(i) {
#   data <- as.numeric(mq_nci[i,])
#   cv_value <- (sd(data, na.rm = TRUE) / mean(data, na.rm = TRUE)) 
#   return(data.frame("Index"=rownames(mq_nci)[i],
#                     "CV"=cv_value))
# }))
# mq_nci_cvs <- mq_nci_cvs %>%
#   dplyr::arrange(CV) %>%
#   dplyr::mutate(accum_number = 1:nrow(mq_nci_cvs)) %>%
#   dplyr::mutate(ratio = accum_number/nrow(mq_nci_cvs)) %>%
#   dplyr::mutate(tool = "MaxQuant")
# 
# 
# rownames(fp_d_flt) <- fp_d_flt$Index
# fp_qc <- fp_d_flt[(length(qc_runs) - rowSums(is.na(fp_d_flt[, qc_runs]))) > 1,qc_runs]
# fp_nci <- fp_d_flt[(length(nci7_runs) - rowSums(is.na(fp_d_flt[, nci7_runs]))) > 1,nci7_runs]
# 
# fp_qc_cvs <- do.call(rbind, lapply(1:nrow(fp_qc), function(i) {
#   data <- as.numeric(fp_qc[i,])
#   cv_value <- (sd(data, na.rm = TRUE) / mean(data, na.rm = TRUE)) 
#   return(data.frame("Index"=rownames(fp_qc)[i],
#                     "CV"=cv_value))
# }))
# fp_qc_cvs <- fp_qc_cvs %>%
#   dplyr::arrange(CV) %>%
#   dplyr::mutate(accum_number = 1:nrow(fp_qc_cvs)) %>%
#   dplyr::mutate(ratio = accum_number/nrow(fp_qc_cvs)) %>%
#   dplyr::mutate(tool = "FragPipe")
# 
# fp_nci_cvs <- do.call(rbind, lapply(1:nrow(fp_nci), function(i) {
#   data <- as.numeric(fp_nci[i,])
#   cv_value <- (sd(data, na.rm = TRUE) / mean(data, na.rm = TRUE)) 
#   return(data.frame("Index"=rownames(fp_nci)[i],
#                     "CV"=cv_value))
# }))
# fp_nci_cvs <- fp_nci_cvs %>%
#   dplyr::arrange(CV) %>%
#   dplyr::mutate(accum_number = 1:nrow(fp_nci_cvs)) %>%
#   dplyr::mutate(ratio = accum_number/nrow(fp_nci_cvs)) %>%
#   dplyr::mutate(tool = "FragPipe")
# 
# 
# 
# qc_cvs <- rbind(fp_qc_cvs, mq_qc_cvs)
# ggplot(qc_cvs, aes(x=CV, y=accum_number, color=tool)) +
#   geom_line(linewidth=1.5) +
#   labs(x="CV of QC", y="Number of single-sites") +
#   theme_bw() +
#   theme(
#     text = element_text(size = 10),
#     legend.position = c(0.85,0.3)
#   )
# ggsave(filename = file.path(outdir, "ccRcc_single-site_QC_CV_linechart.pdf"), height = 2, width = 4, units = "in")
# ggsave(filename = file.path(outdir, "ccRcc_single-site_QC_CV_linechart.png"), height = 2, width = 4, units = "in", dpi = 300)
# 
# 
# nci_cvs <- rbind(fp_nci_cvs, mq_nci_cvs)
# ggplot(nci_cvs, aes(x=CV, y=accum_number, color=tool)) +
#   geom_line(linewidth=1.5) +
#   labs(x="CV of NCI", y="Number of single-sites") +
#   theme_bw() +
#   theme(
#     text = element_text(size = 10),
#     legend.position = c(0.85,0.3)
#   )
# ggsave(filename = file.path(outdir, "ccRcc_single-site_NCI_CV_linechart.pdf"), height = 2, width = 4, units = "in")
# ggsave(filename = file.path(outdir, "ccRcc_single-site_NCI_CV_linechart.png"), height = 2, width = 4, units = "in", dpi = 300)






















