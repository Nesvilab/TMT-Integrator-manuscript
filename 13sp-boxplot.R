rm(list = ls())
library(tidyverse)
library(data.table)
library(scales)
library(ggplot2)


outdir <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/13sp"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)

# ------
# Input files
# ------
# mq_ratio_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/maxquant-ms2-ratio/txt/proteinGroups.txt"
# mq_weighted_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/maxquant-ms2-weighted/txt/proteinGroups.txt"
# pd_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/PD/tmti_manuscript_ecoli_ms2/Ecoli_12prot_spike_MS2_Proteins.txt"
# tmti_ratio_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/FragPipe/Results_MS2_mzML/tmt-report-default/ratio_gene_MD.tsv"
# tmti_weighted_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/FragPipe/Results_MS2_mzML/tmt-report-weighted/ratio_gene_MD.tsv"
# ms_level <- "ms2"

mq_ratio_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/maxquant-ms3-ratio/txt/proteinGroups.txt"
mq_weighted_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/maxquant-ms3-weighted/txt/proteinGroups.txt"
pd_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/PD/tmti_manuscript_ecoli_ms3/Ecoli_12prot_spike_MS3_Proteins.txt"
tmti_ratio_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/FragPipe/Results_MS3_mzML/tmt-report-default/ratio_gene_MD.tsv"
tmti_weighted_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/FragPipe/Results_MS3_mzML/tmt-report-weighted/ratio_gene_MD.tsv"
ms_level <- "ms3"


# ------
# Prepare the theoretical spike-in ratios between each paired channels
# ------
# Obtain from table 1 in the paper https://pubs.acs.org/doi/10.1021/acs.jproteome.6b01050
spikein_amounts <- t(data.frame(
  "ENO1" = c(0, 20, 2, 0, 2, 1, 4, 40, 1, 4),
  "ARG1" = c(2, 1, 40, 1, 4, 0, 20, 0, 4, 2),
  "FABP4" = c(4, 1, 1, 20, 2, 0, 0, 2, 40, 4),
  "PTGES3" = c(20, 0, 2, 2, 4, 1, 0, 4, 1, 40),
  "KPNA2" = c(4, 40, 0, 2, 20, 0, 1, 4, 1, 2),
  "LASP1" = c(2, 1, 20, 0, 4, 40, 0, 4, 1, 2),
  "HDAC3" = c(2, 2, 0, 1, 40, 1, 20, 4, 0, 4),
  "KCNIP3" = c(4, 0, 2, 40, 4, 2, 0, 1, 1, 20),
  "OTUB1" = c(2, 20, 0, 0, 4, 2, 1, 4, 40, 1),
  "GABARAPL1" = c(2, 0, 1, 20, 4, 0, 40, 2, 1, 4),
  "GAS7" = c(4, 1, 20, 1, 0, 40, 2, 2, 0, 4),
  "EZR" = c(40, 1, 4, 0, 2, 4, 2, 20, 1, 0)
  # "Albumin" = c(5, 0, 32, 85, 12, 21, 64, 1, 79, 81)
))
channels <- c("126","127N","127C","128N","128C","129N","129C","130N","130C","131N")
colnames(spikein_amounts) <- channels

true_sp_ratios <- do.call(rbind, lapply(1:nrow(spikein_amounts), function(i) {
  gi <- rownames(spikein_amounts)[i]
  ch_amnt <- as.numeric(spikein_amounts[i, ])
  names(ch_amnt) <- channels
  ch_amnt <- ch_amnt[order(ch_amnt, decreasing = T)]
  ch_amnt <- ch_amnt[ch_amnt != 0] # skip 0 amount
  ratio_df <- do.call(rbind, lapply(1:(length(ch_amnt) - 1), function(j) {
    rest_range <- (j + 1):length(ch_amnt)
    label_j <- paste0(gi, ":", names(ch_amnt)[j], "/", names(ch_amnt)[rest_range])
    true_ratios <- data.frame(
      "Label" = label_j,
      "Theoretical" = sapply(rest_range, function(x) ch_amnt[j] / ch_amnt[x]),
      row.names = NULL
    )
    return(true_ratios)
  }))
  return(ratio_df)
}))
write.table(true_sp_ratios, file = file.path(outdir, "spikein_theoretical_ratios.tsv"), row.names = F, quote = F, sep = "\t")

table(true_sp_ratios$Theoretical) %>%
  as.data.frame() %>%
  dplyr::rename(Theoretical = Var1, count = Freq) %>%
  ggplot(aes(
    x = Theoretical,
    y = count,
    label = count,
    fill = Theoretical
  )) +
  geom_bar(stat = "identity", show.legend = F) +
  geom_text(vjust = -1)



# ------
# Common functions
# ------
extract_gene_from_header <- function(h) {
  if (grepl("GN=",h)) {
    h2 <- unlist(strsplit(h, split = ";"))
    gene_names <- paste0(sapply(h2, function(s) gsub(".*GN=([^ ]+).*","\\1",s)), collapse = ";")
  } else {
    gene_names <- ""
  }
  return(gene_names)
}

median_normalization <- function(data, 
                                 sample_cols = NULL,
                                 log2 = TRUE) {
  if (log2) {
    data[,sample_cols] <- apply(data[,sample_cols], c(1,2), function(x) ifelse(x>0, log2(x), NA))  
  }
  
  # calculate each TMT channel median 
  channel_medians <- apply(data[,sample_cols], 2, function(x) median(x, na.rm = T))
  
  # apply median centering for each channel
  data[,sample_cols] <- do.call(cbind, lapply(1:length(sample_cols), function(i) {
    channel_i <- sample_cols[i]
    med_i <- channel_medians[i]
    return(data[,channel_i] - med_i)
  }))
  
  if (log2) {
    data[,sample_cols] <- apply(data[,sample_cols], c(1,2), function(x) 2^x)  
  }
  
  return(data)
}



# ------
# Process TMTi-ratio
# ------
tmti_r_MD <- fread(tmti_ratio_file, stringsAsFactors = F, data.table = F)
tmti_r_flt_MD <- tmti_r_MD %>%
  dplyr::rename(ID = "Index") %>%
  dplyr::select(ID, all_of(channels)) %>%
  as.data.frame()
# reverse log2
tmti_r_flt_MD[,channels] <- apply(tmti_r_flt_MD[,channels], c(1,2), function(x) 2^x)

# propagate TMT-I ratios to true_sp_ratios
temp_data <- tmti_r_flt_MD
true_sp_ratios$`TMT-I-r` <- sapply(1:nrow(true_sp_ratios), function(i) {
  label_i <- true_sp_ratios$Label[i]
  gene_i <- unlist(strsplit(label_i, split = ":"))[1]
  ratio_i <- unlist(strsplit(label_i, split = ":"))[2]
  channel_pair <- unlist(strsplit(ratio_i, split = "/"))
  calc_ratio <- NA
  if (gene_i %in% temp_data$ID) {
    calc_ratio <- temp_data[temp_data$ID==gene_i, channel_pair[1]] / temp_data[temp_data$ID==gene_i, channel_pair[2]]  
  } 
  return(calc_ratio)
})


# ------
# Process TMTi-weighted
# ------
tmti_wr_MD <- fread(tmti_weighted_file, stringsAsFactors = F, data.table = F)
tmti_wr_flt_MD <- tmti_wr_MD %>%
  dplyr::rename(ID = "Index") %>%
  dplyr::select(ID, all_of(channels)) %>%
  as.data.frame()
# reverse log2
tmti_wr_flt_MD[,channels] <- apply(tmti_wr_flt_MD[,channels], c(1,2), function(x) 2^x)

# propagate TMT-I weighted ratios to true_sp_ratios
temp_data <- tmti_wr_flt_MD
true_sp_ratios$`TMT-I-wr` <- sapply(1:nrow(true_sp_ratios), function(i) {
  label_i <- true_sp_ratios$Label[i]
  gene_i <- unlist(strsplit(label_i, split = ":"))[1]
  ratio_i <- unlist(strsplit(label_i, split = ":"))[2]
  channel_pair <- unlist(strsplit(ratio_i, split = "/"))
  calc_ratio <- NA
  if (gene_i %in% temp_data$ID) {
    calc_ratio <- temp_data[temp_data$ID==gene_i, channel_pair[1]] / temp_data[temp_data$ID==gene_i, channel_pair[2]]  
  } 
  return(calc_ratio)
})


# ------
# Process PD
# ------
pd_d <- fread(pd_file, stringsAsFactors = F, data.table = F)
sample_cols <- colnames(pd_d)[grepl("^Abundances \\(Scaled\\): *",colnames(pd_d))]

pd_d_flt <- pd_d %>%
  dplyr::filter(`Protein FDR Confidence: Combined` == "High") %>%
  dplyr::filter(`Exp. q-value: Combined` < 0.05) %>%
  dplyr::rename(ID = "Gene Symbol") %>%
  dplyr::select(ID, all_of(sample_cols)) %>%
  as.data.frame()

colnames(pd_d_flt)[2:ncol(pd_d_flt)] <- channels

pd_d_flt_MD <- median_normalization(data = pd_d_flt,
                                    sample_cols = channels,
                                    log2 = TRUE)
if(ms_level=="ms3") {
  write.table(pd_d_flt_MD, file = file.path(outdir, "pd_ms3_ratio.tsv"), sep = "\t", quote = F, row.names = F)  
} else {
  write.table(pd_d_flt_MD, file = file.path(outdir, "pd_ms2_ratio.tsv"), sep = "\t", quote = F, row.names = F)  
}


# propagate PD ratios to true_sp_ratios
temp_data <- pd_d_flt_MD
true_sp_ratios$`PD-r` <- sapply(1:nrow(true_sp_ratios), function(i) {
  label_i <- true_sp_ratios$Label[i]
  gene_i <- unlist(strsplit(label_i, split = ":"))[1]
  ratio_i <- unlist(strsplit(label_i, split = ":"))[2]
  channel_pair <- unlist(strsplit(ratio_i, split = "/"))
  calc_ratio <- NA
  if (gene_i %in% temp_data$ID) {
    calc_ratio <- temp_data[temp_data$ID==gene_i, channel_pair[1]] / temp_data[temp_data$ID==gene_i, channel_pair[2]]  
  }
  return(calc_ratio)
})


# ------
# Process maxquant-ratio 
# ------
mq_r <- fread(mq_ratio_file, stringsAsFactors = F, data.table = F)
sample_cols <- colnames(mq_r)[grepl("^Reporter intensity corrected [0-9]*",colnames(mq_r))]

mq_r_flt <- mq_r %>%
  dplyr::mutate(ID = sapply(`Fasta headers`, extract_gene_from_header)) %>%
  dplyr::filter(ID != "") %>%
  dplyr::filter(`Only identified by site` != "+") %>%
  dplyr::filter(`Reverse` != "+") %>%
  dplyr::filter(`Potential contaminant` != "+" | is.na(`Potential contaminant`)) %>%
  dplyr::group_by(ID) %>%
  dplyr::slice_max(`Peptide counts (razor+unique)`) %>%
  dplyr::select(ID, all_of(sample_cols)) %>%
  as.data.frame()

colnames(mq_r_flt)[2:ncol(mq_r_flt)] <- channels

mq_r_flt_MD <- median_normalization(data = mq_r_flt,
                                    sample_cols = channels,
                                    log2 = TRUE)
if(ms_level=="ms3") {
  write.table(mq_r_flt_MD, file = file.path(outdir, "maxquant_ms3_ratio.tsv"), sep = "\t", quote = F, row.names = F)  
} else {
  write.table(mq_r_flt_MD, file = file.path(outdir, "maxquant_ms2_ratio.tsv"), sep = "\t", quote = F, row.names = F)  
}

# propagate MaxQuant ratios to true_sp_ratios
temp_data <- mq_r_flt_MD
true_sp_ratios$`MaxQuant-r` <- sapply(1:nrow(true_sp_ratios), function(i) {
  label_i <- true_sp_ratios$Label[i]
  gene_i <- unlist(strsplit(label_i, split = ":"))[1]
  ratio_i <- unlist(strsplit(label_i, split = ":"))[2]
  channel_pair <- unlist(strsplit(ratio_i, split = "/"))
  calc_ratio <- NA
  if (gene_i %in% temp_data$ID) {
    calc_ratio <- temp_data[temp_data$ID==gene_i, channel_pair[1]] / temp_data[temp_data$ID==gene_i, channel_pair[2]]  
  }
  return(calc_ratio)
})


# ------
# Process maxquant-weighted
# ------
mq_wr <- fread(mq_weighted_file, stringsAsFactors = F, data.table = F)
sample_cols <- colnames(mq_wr)[grepl("^Reporter intensity corrected [0-9]*",colnames(mq_wr))]

mq_wr_flt <- mq_wr %>%
  dplyr::mutate(ID = sapply(`Fasta headers`, extract_gene_from_header)) %>%
  dplyr::filter(ID != "") %>%
  dplyr::filter(`Only identified by site` != "+") %>%
  dplyr::filter(`Reverse` != "+") %>%
  dplyr::filter(`Potential contaminant` != "+" | is.na(`Potential contaminant`)) %>%
  dplyr::group_by(ID) %>%
  dplyr::slice_max(`Peptide counts (razor+unique)`) %>%
  dplyr::select(ID, all_of(sample_cols)) %>%
  as.data.frame()

colnames(mq_wr_flt)[2:ncol(mq_wr_flt)] <- channels

mq_wr_flt_MD <- median_normalization(data = mq_wr_flt,
                                     sample_cols = channels,
                                     log2 = TRUE)
if(ms_level=="ms3") { # ignore maxquant MS3 weighted ratio
  write.table(mq_wr_flt_MD, file = file.path(outdir, "maxquant_ms3_weighted_ratio.tsv"), sep = "\t", quote = F, row.names = F)  
  
  write.table(true_sp_ratios, file = file.path(outdir, "13sp-ms3.tsv"), sep = "\t", quote = F, row.names = F)  
  
} else {
  write.table(mq_wr_flt_MD, file = file.path(outdir, "maxquant_ms2_weighted_ratio.tsv"), sep = "\t", quote = F, row.names = F)  
  
  # propagate MaxQuant weighted ratios to true_sp_ratios
  temp_data <- mq_wr_flt_MD
  true_sp_ratios$`MaxQuant-wr` <- sapply(1:nrow(true_sp_ratios), function(i) {
    label_i <- true_sp_ratios$Label[i]
    gene_i <- unlist(strsplit(label_i, split = ":"))[1]
    ratio_i <- unlist(strsplit(label_i, split = ":"))[2]
    channel_pair <- unlist(strsplit(ratio_i, split = "/"))
    calc_ratio <- NA
    if (gene_i %in% temp_data$ID) {
      calc_ratio <- temp_data[temp_data$ID==gene_i, channel_pair[1]] / temp_data[temp_data$ID==gene_i, channel_pair[2]]  
    }
    return(calc_ratio)
  })
  
  write.table(true_sp_ratios, file = file.path(outdir, "13sp-ms2.tsv"), sep = "\t", quote = F, row.names = F)  
  
}



# ------
# Plot figure 
# ------
df <- data.table::setDT(true_sp_ratios) %>%
  data.table::melt(id.vars = c("Label","Theoretical"), 
                   value.name = "Observed", 
                   variable.name = "Category") %>%
  dplyr::mutate(Observed = log2(Observed/Theoretical)) %>%
  as.data.frame()


# Rename the facet labels
value_counts <- table(df[df$Category=="TMT-I-r",]$Theoretical)
custom_labels <- c(
  '1' = paste0("1 (n=", value_counts["1"], ")"),
  '2' = paste0("2 (n=", value_counts["2"], ")"),
  '4' = paste0("4 (n=", value_counts["4"], ")"),
  '5' = paste0("5 (n=", value_counts["5"], ")"),
  '10' = paste0("10 (n=", value_counts["10"], ")"),
  '20' = paste0("20 (n=", value_counts["20"], ")"),
  '40' = paste0("40 (n=", value_counts["40"], ")")
)
df$Category <- factor(df$Category, levels = c("MaxQuant-r","MaxQuant-wr","PD-r","TMT-I-r","TMT-I-wr"))


colors <- hue_pal()(5)
color_plan <- c("MaxQuant-r"=colors[1],"MaxQuant-wr"=colors[2],"TMT-I-r"=colors[3],"TMT-I-wr"=colors[4],"PD-r"=colors[5])
new_labels <- c('MaxQuant-r' = 'MQ',"MaxQuant-wr" = 'MQ-wr', 'TMT-I-r' = 'FP', 'TMT-I-wr' = 'FP-wr', 'PD-r' = 'PD')  


theme_set(theme_bw(12))
ggplot() +
  geom_boxplot(data = df, aes(x=Category, y=Observed, fill=Category), show.legend = F, linewidth=0.2, outlier.size = 1) +
  geom_hline(yintercept = 0, linetype="dashed", color="red") +
  facet_wrap(~Theoretical, ncol=7, labeller = labeller(Theoretical = custom_labels)) +
  scale_x_discrete(labels = new_labels) +
  scale_fill_manual(values = color_plan) +
  labs(x="",y="log2(Observed/Theoretical)") +
  theme(
    # panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    # axis.text.x = element_text(angle = 0, hjust = 0.5),
    axis.ticks = element_line(linewidth = 0.2)
  )
if(ms_level=="ms3") {
  ggsave(filename = file.path(outdir, "13sp_ms3_boxplot.pdf"), width = 8, height = 3, units = "in")
  ggsave(filename = file.path(outdir, "13sp_ms3_boxplot.png"), width = 9, height = 3, units = "in", dpi = 300)
} else {
  ggsave(filename = file.path(outdir, "13sp_ms2_boxplot.pdf"), width = 8, height = 3, units = "in")
  ggsave(filename = file.path(outdir, "13sp_ms2_boxplot.png"), width = 9, height = 3, units = "in", dpi = 300)
}





# ------
# Original code plotting figure
# ------
# library(tidyverse)
# theme_set(theme_bw(16))
# 
# df <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-ms3.tsv"), header=T, sep="\t", fill = TRUE)
# rownames(df) <- df[,1]
# df <- df[,-1] 
# 
# 
# a <- subset(df, (Theoretical=='1'|Theoretical=='2'|Theoretical=='4'|Theoretical=='5'|Theoretical=='10'|Theoretical=='20'|Theoretical=='40'))
# 
# 
# # ProtNorm=MD
# b <- cbind(a[,1], log2(a[,2]/a[,1]), "Tr")
# b <- rbind(b, cbind(a[,1], log2(a[,3]/a[,1]), "Tw"))
# b <- rbind(b, cbind(a[,1], log2(a[,4]/a[,1]), "P"))
# b <- rbind(b, cbind(a[,1], log2(a[,5]/a[,1]), "Mr"))
# b <- rbind(b, cbind(a[,1], log2(a[,6]/a[,1]), "Mw"))
# 
# 
# 
# b <- as.data.frame(b)
# b[,1] <- as.character(b[,1])
# b[,2] <- as.numeric(b[,2])
# colnames(b) <- c("Theoretical","Observed","Category")
# b$Theoretical <- factor(b$Theoretical , levels=c("1", "2", "4", "5", "10", "20", "40"), 
#                         labels=c("1 [36]","2 [108]","4 [48]","5 [25]","10 [48]","20 [48]","40 [24]"))
# 
# 
# ggplot()+
#   geom_boxplot(data=b, aes(x=Category, y=Observed, fill=Category))+
#   #coord_cartesian(ylim=c(-2.5, 4))+
#   geom_hline(yintercept=0, linetype="dashed", color = "red")+
#   scale_fill_manual(values=c("lightblue","blue","green3","pink","red"))+
#   xlab('')+
#   ylab('')+
#   theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
#         text = element_text(size=10))+
#   #scale_x_discrete(labels=c("Mr","Mw","P","Tr","Tw"))+
#   facet_wrap(~Theoretical, ncol=7, labeller = label_value)



