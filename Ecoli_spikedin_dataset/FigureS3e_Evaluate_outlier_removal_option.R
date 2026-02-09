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
library(ggpubr)
library(dplyr)
library(tidyr)
library(data.table)


outdir <- "Z:/dengya/projects/tmt-integrator/Figures/Ecoli_spikedin/Ecoli_psm_filtering_outlier_removal"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)



write_TMT10_yml <- function(outdir, 
                            best_psm = "true", 
                            max_pep_prob_thres=0.9, 
                            min_resolution=45000, 
                            min_purity=0.5, 
                            min_snr=0, 
                            ms1_int="true",
                            outlier_removal="true",
                            prefix="sim") {
  if (!dir.exists(outdir)) dir.create(outdir, recursive = T)
  
  yaml_lines <- c(
    "tmtintegrator:",
    "  add_Ref: 1",
    "  aggregation_method: 0",
    "  allow_overlabel: true",
    "  allow_unlabeled: false",
    paste0("  best_psm: ", best_psm),
    "  channel_num: 10",
    "  glyco_qval: -1",
    "  groupby: -1",
    "  is_tmt_35: false",
    "  label_masses: 229.16293",
    "  log2transformed: true",
    paste0("  max_pep_prob_thres: ", max_pep_prob_thres),
    "  min_ntt: 0",
    "  min_pep_prob: 0.9",
    "  min_percent: 0.05",
    paste0("  min_purity: ", min_purity),
    paste0("  min_resolution: ", min_resolution),
    "  min_site_prob: -1",
    paste0("  min_snr: ", min_snr),
    "  mod_tag: none",
    paste0("  ms1_int: ", ms1_int),
    paste0("  outlier_removal: ", outlier_removal),
    paste0("  output: ", outdir),
    "  print_RefInt: false",
    "  prot_exclude: none",
    "  prot_norm: 1",
    "  psm_norm: false",
    "  ref_d_tag: ",
    "  ref_tag: ",
    "  unique_gene: 0",
    "  unique_pep: false",
    "  use_glycan_composition: false"
  )
  
  
  # Generate tmt-integrator-conf.yml file
  file_name <- file.path(outdir, paste0(prefix, "_tmt-integrator-conf.yml"))
  writeLines(yaml_lines, file_name)
  cat("Written:", file_name, "\n")
  
} 




# ------
# Ecoli Spikedin proteins
# ------
# Obtain from Table 1 and Table S2 in the paper https://pubs.acs.org/doi/10.1021/acs.jproteome.6b01050
spikedin_proteins <- c("ENO1","ARG1","FABP4","PTGES3","KPNA2",
                       "LASP1","HDAC3","KCNIP3","OTUB1","GABARAPL1",
                       "GAS7","EZR","ALB") 
channels <- c("126","127N","127C","128N","128C","129N","129C","130N","130C","131N")


# ------
# Calculate the theoretical spike-in ratios between each paired channels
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


# ------
# Process FragPipe 
# ------
process_FragPipe_report <- function(file) {
  data <- data.table::fread(file, stringsAsFactors = F, data.table = F) %>%
    dplyr::rename(ID = "Index") %>%
    dplyr::select(ID, all_of(channels)) %>%
    dplyr::mutate(across(all_of(channels), ~ 2^.x)) # reverse log2 for ratio values
  return(data)
}


# ------
# Calculate the observed spike-in ratios between each paired channels
# ------
# propagate FP ratios to true_sp_ratios
propagate_observed_ratios_to_theoretical_ratio_df <- function(temp_data, true_sp_ratios) {
  observed_ratios <- sapply(1:nrow(true_sp_ratios), function(i) {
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
  return(unlist(observed_ratios))
}




ratio_df_list <- list()
median_ratio_list <- list()



# ==============================
# MS2
# ==============================
prot_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS2_mzML/protein.tsv"
psm_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS2_mzML/psm.tsv"

psm_data <- fread(psm_file, check.names = FALSE, data.table = FALSE)
print(paste0(nrow(psm_data), " PSMs found"))

outlier_removals <- c("true","false")

test_dir_list <- list()

for (i in 1:length(outlier_removals)) {
  print(outlier_removals[i])
  
  outlier_removal <- outlier_removals[i]
  
  key <- paste0("MS2_outlierRemoval_", outlier_removal)
  print(file.path(outdir, key))
  
  workdir <- file.path(outdir, key)
  if(!dir.exists(workdir)) dir.create(workdir, recursive = T)
  
  write_TMT10_yml(outdir = workdir,
                  outlier_removal=outlier_removal,
                  prefix=key)
  
  test_dir_list[[key]] <- file.path(outdir, key)
  
}


# =======================
# Run TMT-Integrator over all simulated data
# =======================
fragpipe_jar <- "Z:/dengya/FragPipe/FragPipe-23.1-linux/fragpipe-23.1/tools/TMT-Integrator-6.1.1.jar"

psm <- psm_file

for (d in test_dir_list) {
  yml <- list.files(d, pattern = "tmt-integrator-conf\\.yml$", full.names = TRUE)
  
  cat("Directory:", d, "\n")
  cat("YML file:", yml, "\n")
  cat("PSM file:", psm, "\n")
  
  if (length(yml) > 0 && length(psm) > 0) {
    cmd <- sprintf("java -Xmx99G -jar %s %s %s", fragpipe_jar, yml, psm)
    cat("Running:", cmd, "\n")
    system(cmd)
  } else {
    warning(sprintf("Missing YML or PSM file in directory: %s", d))
  }
}



# ------
# calculate observed ratio
# ------
gene_report_list <- lapply(test_dir_list, function(plan) {
  return(file.path(plan, "abundance_gene_MD.tsv"))
})

sp_data_list <- lapply(gene_report_list, function(file) {
  data <- process_FragPipe_report(file) %>% dplyr::filter(ID %in% spikedin_proteins)
  return(data)
})
names(sp_data_list) <- names(gene_report_list)
obs_ratios <- do.call(cbind, lapply(1:length(sp_data_list), function(x) {
  cdata <- propagate_observed_ratios_to_theoretical_ratio_df(sp_data_list[[x]], true_sp_ratios)
  return(cdata)
})) %>% as.data.frame()
colnames(obs_ratios) <- names(sp_data_list)

combined_sp_ratios <- cbind(true_sp_ratios,obs_ratios)



ratio_df <- reshape2::melt(combined_sp_ratios, id.vars = c("Label","Theoretical"), variable.name = "Category", value.name = "Observed") %>%
  dplyr::mutate(Category=gsub("MS2_outlierRemoval_","",Category))
ratio_df$Theoretical <- factor(ratio_df$Theoretical, levels = c("1","2","4","5","10","20","40"))

colors <- scales::hue_pal()(5) 
color_plan <- c("true"=colors[1],"false"=colors[2])


median_df <- ratio_df %>%
  dplyr::group_by(Theoretical, Category) %>%
  dplyr::summarise(median = median(Observed, na.rm = TRUE), .groups = "drop")

ratio_df_list[["MS2"]] <- ratio_df
median_ratio_list[["MS2"]] <- median_df






# ==============================
# MS3
# ==============================
prot_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS3_mzML/protein.tsv"
psm_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS3_mzML/psm.tsv"

psm_data <- fread(psm_file, check.names = FALSE, data.table = FALSE)
print(paste0(nrow(psm_data), " PSMs found"))

outlier_removals <- c("true","false")

test_dir_list <- list()

for (i in 1:length(outlier_removals)) {
  print(outlier_removals[i])
  
  outlier_removal <- outlier_removals[i]
  
  key <- paste0("MS3_outlierRemoval_", outlier_removal)
  print(file.path(outdir, key))
  
  workdir <- file.path(outdir, key)
  if(!dir.exists(workdir)) dir.create(workdir, recursive = T)
  
  write_TMT10_yml(outdir = workdir,
                  outlier_removal=outlier_removal,
                  prefix=key)
  
  test_dir_list[[key]] <- file.path(outdir, key)
  
}


# =======================
# Run TMT-Integrator over all simulated data
# =======================
fragpipe_jar <- "Z:/dengya/FragPipe/FragPipe-23.1-linux/fragpipe-23.1/tools/TMT-Integrator-6.1.1.jar"

psm <- psm_file

for (d in test_dir_list) {
  yml <- list.files(d, pattern = "tmt-integrator-conf\\.yml$", full.names = TRUE)
  
  cat("Directory:", d, "\n")
  cat("YML file:", yml, "\n")
  cat("PSM file:", psm, "\n")
  
  if (length(yml) > 0 && length(psm) > 0) {
    cmd <- sprintf("java -Xmx99G -jar %s %s %s", fragpipe_jar, yml, psm)
    cat("Running:", cmd, "\n")
    system(cmd)
  } else {
    warning(sprintf("Missing YML or PSM file in directory: %s", d))
  }
}


# ------
# calculate observed ratio
# ------
gene_report_list <- lapply(test_dir_list, function(plan) {
  return(file.path(plan, "abundance_gene_MD.tsv"))
})

sp_data_list <- lapply(gene_report_list, function(file) {
  data <- process_FragPipe_report(file) %>% dplyr::filter(ID %in% spikedin_proteins)
  return(data)
})
names(sp_data_list) <- names(gene_report_list)
obs_ratios <- do.call(cbind, lapply(1:length(sp_data_list), function(x) {
  cdata <- propagate_observed_ratios_to_theoretical_ratio_df(sp_data_list[[x]], true_sp_ratios)
  return(cdata)
})) %>% as.data.frame()
colnames(obs_ratios) <- names(sp_data_list)

combined_sp_ratios <- cbind(true_sp_ratios,obs_ratios)



ratio_df <- reshape2::melt(combined_sp_ratios, id.vars = c("Label","Theoretical"), variable.name = "Category", value.name = "Observed") %>%
  dplyr::mutate(Category=gsub("MS3_outlierRemoval_","",Category))
ratio_df$Theoretical <- factor(ratio_df$Theoretical, levels = c("1","2","4","5","10","20","40"))

colors <- scales::hue_pal()(5) 
color_plan <- c("true"=colors[1],"false"=colors[2])

median_df <- ratio_df %>%
  dplyr::group_by(Theoretical, Category) %>%
  dplyr::summarise(median = median(Observed, na.rm = TRUE), .groups = "drop")

ratio_df_list[["MS3"]] <- ratio_df
median_ratio_list[["MS3"]] <- median_df




combined_ratio_df <- do.call(rbind, lapply(1:length(ratio_df_list), function(i) {
  print(i)
  type <- names(ratio_df_list)[i]
  data <- ratio_df_list[[i]] 
  data$Data <- type
  return(data)
}))
table(combined_ratio_df$Data)



#-----
# Supplementary Figure 3e: Theoretical -VS- Observed linechart for spiked-in protein ratio medians
#-----
summarySE <- function(data = NULL,
                      measurevar,
                      groupvars = NULL,
                      na.rm = FALSE,
                      conf.interval = .95,
                      .drop = TRUE) {
  library(plyr)
  
  length2 <- function (x, na.rm = FALSE) {
    if (na.rm)
      sum(!is.na(x))
    else
      length(x)
  }
  
  # This does the summary. For each group's data frame, return a vector with N, median, and sd
  datac <- ddply(
    data,
    groupvars,
    .drop = .drop,
    .fun = function(xx, col) {
      c(
        N    = length2(xx[[col]], na.rm = na.rm),
        median = median   (xx[[col]], na.rm = na.rm),
        sd   = sd     (xx[[col]], na.rm = na.rm)
      )
    },
    measurevar
  )
  
  datac <- rename(datac, c("median" = measurevar))
  
  datac$se <- datac$sd / sqrt(datac$N)  # Calculate standard error of the median
  
  # Confidence interval multiplier for standard error
  # Calculate t-statistic for confidence interval:
  # e.g., if conf.interval is .95, use .975 (above/below), and use df=N-1
  ciMult <- qt(conf.interval / 2 + .5, datac$N - 1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}

true_sp_ratios <- as.data.frame(true_sp_ratios)

# median obeserved ratio
mdf <- combined_ratio_df %>%
  dplyr::mutate(Category = paste0(Data, " ", Category))

mdf$Observed <- as.numeric(as.character(mdf$Observed))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Observed", groupvars=c("Theoretical","Category","Data"))
tgc <- subset(tgc, N>=5 & Theoretical>='1')

colors <- scales::hue_pal()(5)
color_plan <- c("MS2 true"=colors[1],"MS2 false"=colors[2], "MS3 true"=colors[3],"MS3 false"=colors[4])
new_labels <- c('MS2 true' = 'MS2 outlier_removal True',"MS2 false" = 'MS2 outlier_removal False',
                'MS3 true' = 'MS3 outlier_removal True',"MS3 false" = 'MS3 outlier_removal False')  

pd <- position_dodge(0.1) 
ggplot(tgc, aes(x=Theoretical, y=Observed, colour=Category)) + 
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", linewidth=0.5) +
  geom_line(position=pd, linewidth=0.5, aes(colour=Category)) +
  geom_point(position=pd, size=1, shape=21, fill="white")+
  scale_color_manual(values = color_plan, labels=new_labels) +
  xlab("Theoretical ratios") +
  ylab("Median observed ratio") + 
  annotate("text", 
           x = 5, y = 38, 
           label = "", 
           color = "black", size = 4) +
  xlim(0, 41) +
  ylim(0, 41) +
  theme_bw() +
  theme(
    legend.position = c(0.03, 0.99),
    legend.justification = c(0, 1),
    panel.background = element_rect(fill = "white"),
    text = element_text(size=12,color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    axis.line = element_line(linewidth = 0.35)
  ) +
  coord_fixed(ratio = 1) 

ggsave(filename = file.path(outdir, "outlier_removal_combined_13sp_linechart.pdf"), width = 4, height = 4, units = "in")
ggsave(filename = file.path(outdir, "outlier_removal_combined_13sp_linechart.png"), width = 4, height = 4, units = "in", dpi = 300)











































