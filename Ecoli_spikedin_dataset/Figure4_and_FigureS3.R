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
library(tidyverse)
library(data.table)
library(scales)
library(ggplot2)


outdir <- "Z:/dengya/projects/tmt-integrator/Figures/Ecoli_spikedin"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)


# ------
# Input files
# ------
ms2_PD_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/proteomediscoverer/PD-ms2-ouputs/Ecoli_12prot_spike_MS2_Proteins.txt"
ms2_MQ_ratio_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/maxquant/maxquant-ms2-ratio/txt/proteinGroups.txt"
ms2_MQ_weighted_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/maxquant/maxquant-ms2-weighted/txt/proteinGroups.txt"
ms2_FP_ratio_MD_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS2_mzML/tmt-report-default/abundance_gene_MD.tsv"
ms2_FP_weighted_MD_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS2_mzML/tmt-report-weighted/abundance_gene_MD.tsv"
ms2_FP_ratio_None_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS2_mzML/tmt-report-default/abundance_gene_None.tsv"
ms2_FP_weighted_None_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS2_mzML/tmt-report-weighted/abundance_gene_None.tsv"

ms3_PD_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/proteomediscoverer/PD-ms3-ouputs/Ecoli_12prot_spike_MS3_Proteins.txt"
ms3_MQ_ratio_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/maxquant/maxquant-ms3-ratio/txt/proteinGroups.txt"
ms3_MQ_weighted_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/maxquant/maxquant-ms3-weighted/txt/proteinGroups.txt"
ms3_FP_ratio_MD_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS3_mzML/tmt-report-default/abundance_gene_MD.tsv"
ms3_FP_weighted_MD_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS3_mzML/tmt-report-weighted/abundance_gene_MD.tsv"
ms3_FP_ratio_None_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS3_mzML/tmt-report-default/abundance_gene_None.tsv"
ms3_FP_weighted_None_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS3_mzML/tmt-report-weighted/abundance_gene_None.tsv"



# ------
# Spikedin proteins
# ------
# Obtain from Table 1 and Table S2 in the paper https://pubs.acs.org/doi/10.1021/acs.jproteome.6b01050
spikedin_proteins <- c("ENO1","ARG1","FABP4","PTGES3","KPNA2",
                       "LASP1","HDAC3","KCNIP3","OTUB1","GABARAPL1",
                       "GAS7","EZR","ALB") 
channels <- c("126","127N","127C","128N","128C","129N","129C","130N","130C","131N")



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

FP_ms2_None_data <- process_FragPipe_report(ms2_FP_ratio_None_file)
FP_ms2_weighted_None_data <- process_FragPipe_report(ms2_FP_weighted_None_file)
FP_ms2_MD_data <- process_FragPipe_report(ms2_FP_ratio_MD_file)
FP_ms2_weighted_MD_data <- process_FragPipe_report(ms2_FP_weighted_MD_file)

FP_ms3_None_data <- process_FragPipe_report(ms3_FP_ratio_None_file)
FP_ms3_weighted_None_data <- process_FragPipe_report(ms3_FP_weighted_None_file)
FP_ms3_MD_data <- process_FragPipe_report(ms3_FP_ratio_MD_file)
FP_ms3_weighted_MD_data <- process_FragPipe_report(ms3_FP_weighted_MD_file)



# ------
# Process MaxQuant 
# ------
median_normalization <- function(data, 
                                 sample_cols = NULL) {
  # calculate channel medians
  channel_medians <- apply(data[,sample_cols], 2, function(x) median(x, na.rm = T))
  # apply median centering to each channel
  data[,sample_cols] <- do.call(cbind, lapply(1:length(sample_cols), function(i) {
    channel_i <- sample_cols[i]
    med_i <- channel_medians[i]
    return(data[,channel_i] - med_i)
  }))
  return(data)
}

process_MaxQuant_report <- function(file) {
  
  # function to extract gene names from the header
  extract_gene_from_header <- function(h) {
    if (grepl("GN=", h)) {
      h2 <- strsplit(h, split = ";")[[1]]
      gene_names <- paste(sapply(h2, function(s) sub(".*GN=([^ ]+).*", "\\1", s)), collapse = ";")
    } else {
      gene_names <- ""
    }
    return(gene_names)
  }
  
  data <- data.table::fread(file, stringsAsFactors = FALSE, data.table = FALSE) %>% 
    dplyr::mutate(ID = sapply(`Fasta headers`, extract_gene_from_header)) %>%
    dplyr::filter(ID != "") %>%
    dplyr::filter(`Only identified by site` != "+",
                  `Reverse` != "+",
                  is.na(`Potential contaminant`) | `Potential contaminant` != "+") %>%
    dplyr::group_by(ID) %>%
    dplyr::slice_max(`Peptide counts (razor+unique)`) %>% # collapse to genes by retaining the one with max peptide count
    dplyr::select(ID, matches("^Reporter intensity corrected [0-9]*")) %>% # select sample columns alongwith gene ID
    dplyr::mutate(ID = sapply(ID, function(x) strsplit(x, ";")[[1]][1])) %>%
    dplyr::rename_with(~ channels, .cols = -ID) # rename sample columns
  return(data)
}

MQ_ms2_None_data <- process_MaxQuant_report(ms2_MQ_ratio_file)
MQ_ms2_weighted_None_data <- process_MaxQuant_report(ms2_MQ_weighted_file)
MQ_ms2_MD_data <- MQ_ms2_None_data %>% 
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% # apply log2 to ratio values prior to median centering
  { median_normalization(data = ., sample_cols = channels) } %>% # apply median normalization
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) # reverse log2 for ratio values post median centering
MQ_ms2_weighted_MD_data <- process_MaxQuant_report(ms2_MQ_weighted_file) %>% 
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% 
  { median_normalization(data = ., sample_cols = channels) } %>% 
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) 

MQ_ms3_None_data <- process_MaxQuant_report(ms3_MQ_ratio_file)
MQ_ms3_weighted_None_data <- process_MaxQuant_report(ms3_MQ_weighted_file)
MQ_ms3_MD_data <- MQ_ms3_None_data %>% 
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% 
  { median_normalization(data = ., sample_cols = channels) } %>% 
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) 
MQ_ms3_weighted_MD_data <- MQ_ms3_weighted_None_data %>% 
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% 
  { median_normalization(data = ., sample_cols = channels) } %>% 
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) 



# ------
# Process PD
# ------
process_PD_report <- function(file) {
  data <- data.table::fread(file, stringsAsFactors = F, data.table = F) %>%
    dplyr::filter(`Protein FDR Confidence: Combined` == "High",
                  `Exp. q-value: Combined` < 0.05) %>%
    dplyr::rename(ID = "Gene Symbol") %>%
    # dplyr::select(ID, matches("^Abundances \\(Scaled\\): *")) %>% 
    dplyr::select(ID, matches("^Abundances \\(Normalized\\): *")) %>%
    dplyr::mutate(across(2:ncol(.), ~ as.numeric(trimws(.)))) %>%   
    dplyr::rename_with(~ channels, .cols = -ID) 
  return(data)
}

PD_ms2_None_data <- process_PD_report(ms2_PD_file)
PD_ms2_MD_data <- PD_ms2_None_data %>% 
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% # apply log2 to ratio values prior to median centering
  { median_normalization(data = ., sample_cols = channels) } %>% # apply median normalization
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) # reverse log2 for ratio values post median centering

PD_ms3_None_data <- process_PD_report(ms3_PD_file)
PD_ms3_MD_data <- PD_ms3_None_data %>% 
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% 
  { median_normalization(data = ., sample_cols = channels) } %>% 
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) 



# ------
# E coli tables
# ------
FP_ms2_None_ecoli <- FP_ms2_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
FP_ms2_weighted_None_ecoli <- FP_ms2_weighted_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins)) 
FP_ms2_MD_ecoli <- FP_ms2_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
FP_ms2_weighted_MD_ecoli <- FP_ms2_weighted_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))

FP_ms3_None_ecoli <- FP_ms3_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
FP_ms3_weighted_None_ecoli <- FP_ms3_weighted_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins)) 
FP_ms3_MD_ecoli <- FP_ms3_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
FP_ms3_weighted_MD_ecoli <- FP_ms3_weighted_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))


MQ_ms2_None_ecoli <- MQ_ms2_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
MQ_ms2_weighted_None_ecoli <- MQ_ms2_weighted_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
MQ_ms2_MD_ecoli <- MQ_ms2_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
MQ_ms2_weighted_MD_ecoli <- MQ_ms2_weighted_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))

MQ_ms3_None_ecoli <- MQ_ms3_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
MQ_ms3_weighted_None_ecoli <- MQ_ms3_weighted_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
MQ_ms3_MD_ecoli <- MQ_ms3_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
MQ_ms3_weighted_MD_ecoli <- MQ_ms3_weighted_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))


PD_ms2_None_ecoli <- PD_ms2_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
PD_ms2_MD_ecoli <- PD_ms2_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))

PD_ms3_None_ecoli <- PD_ms3_None_data %>% dplyr::filter(!(ID %in% spikedin_proteins))
PD_ms3_MD_ecoli <- PD_ms3_MD_data %>% dplyr::filter(!(ID %in% spikedin_proteins))


# Write formatted data for revision analysis
write.table(FP_ms2_MD_ecoli , file = file.path(outdir, "FP_ms2_MD_ecoli.tsv"), quote = F, sep = "\t", row.names = F)
write.table(MQ_ms2_MD_ecoli, file = file.path(outdir, "MQ_ms2_MD_ecoli.tsv"), quote = F, sep = "\t", row.names = F)
write.table(PD_ms2_MD_ecoli, file = file.path(outdir, "PD_ms2_MD_ecoli.tsv"), quote = F, sep = "\t", row.names = F)
# write.table(MQ_ms2_None_ecoli, file = file.path(outdir, "MQ_ms2_None_ecoli.tsv"), quote = F, sep = "\t", row.names = F)
# write.table(PD_ms2_None_ecoli, file = file.path(outdir, "PD_ms2_None_ecoli.tsv"), quote = F, sep = "\t", row.names = F)
write.table(FP_ms3_MD_ecoli, file = file.path(outdir, "FP_ms3_MD_ecoli.tsv"), quote = F, sep = "\t", row.names = F)
write.table(MQ_ms3_MD_ecoli, file = file.path(outdir, "MQ_ms3_MD_ecoli.tsv"), quote = F, sep = "\t", row.names = F)
write.table(PD_ms3_MD_ecoli, file = file.path(outdir, "PD_ms3_MD_ecoli.tsv"), quote = F, sep = "\t", row.names = F)
# write.table(MQ_ms3_None_ecoli, file = file.path(outdir, "MQ_ms3_None_ecoli.tsv"), quote = F, sep = "\t", row.names = F)
# write.table(PD_ms3_None_ecoli, file = file.path(outdir, "PD_ms3_None_ecoli.tsv"), quote = F, sep = "\t", row.names = F)


# ------
# E coli protein ratios
# ------
calculate_observed_ratios <- function(data, category="FragPipe") {
  data[data==0] <- NA
  # define the channels
  channels <- c("126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N")
  
  # generate all combinations of channel pairs
  combn_plans <- combn(channels, 2)
  ratio_plans <- apply(combn_plans, 2, function(pair) {
    list(ratio_name = paste(pair, collapse = "/"), numerator = pair[1], denominator = pair[2])
  })
  
  # initialize list to store results
  result_list <- vector("list", nrow(data))
  
  # iterate over rows in data
  for (i in seq_len(nrow(data))) {
    gene_i <- data$ID[i]
    row_data <- data[i, channels, drop = FALSE] 
    
    # filter non-NA ratios and compute
    ratios_df <- lapply(ratio_plans, function(plan) {
      if (all(!is.na(row_data[, c(plan$numerator, plan$denominator)]))) {
        ratio_value <- as.numeric(row_data[, plan$numerator]) / as.numeric(row_data[, plan$denominator])
        return(data.frame(
          ID = gene_i,
          RatioPlan = plan$ratio_name,
          Observed = ratio_value,
          Category = category
        ))
      }
    })
    
    # combine results for the current row
    result_list[[i]] <- do.call(rbind, ratios_df)
  }
  
  # combine results for all rows
  obv_ratios_df <- do.call(rbind, result_list)
  
  return(obv_ratios_df)
}


FP_ms2_None_ecoli_pr_ratios <- calculate_observed_ratios(data = FP_ms2_None_ecoli, 
                                                         category="FragPipe_MS2_None")
FP_ms2_weighted_None_ecoli_pr_ratios <- calculate_observed_ratios(data = FP_ms2_weighted_None_ecoli,
                                                                  category = "FragPipe_MS2_weighted_None")
FP_ms2_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = FP_ms2_MD_ecoli,
                                                       category = "FragPipe_MS2_MD")
FP_ms2_weighted_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = FP_ms2_weighted_MD_ecoli,
                                                                category = "FragPipe_MS2_weighted_MD")

FP_ms3_None_ecoli_pr_ratios <- calculate_observed_ratios(data = FP_ms3_None_ecoli, 
                                                         category="FragPipe_MS3_None")
FP_ms3_weighted_None_ecoli_pr_ratios <- calculate_observed_ratios(data = FP_ms3_weighted_None_ecoli,
                                                                  category = "FragPipe_MS3_weighted_None")
FP_ms3_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = FP_ms3_MD_ecoli,
                                                       category = "FragPipe_MS3_MD")
FP_ms3_weighted_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = FP_ms3_weighted_MD_ecoli,
                                                                category = "FragPipe_MS3_weighted_MD")


MQ_ms2_None_ecoli_pr_ratios <- calculate_observed_ratios(data = MQ_ms2_None_ecoli, 
                                                         category="MaxQuant_MS2_None")
MQ_ms2_weighted_None_ecoli_pr_ratios <- calculate_observed_ratios(data = MQ_ms2_weighted_None_ecoli,
                                                                  category = "MaxQuant_MS2_weighted_None")
MQ_ms2_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = MQ_ms2_MD_ecoli,
                                                       category = "MaxQuant_MS2_MD")
MQ_ms2_weighted_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = MQ_ms2_weighted_MD_ecoli,
                                                                category = "MaxQuant_MS2_weighted_MD")

MQ_ms3_None_ecoli_pr_ratios <- calculate_observed_ratios(data = MQ_ms3_None_ecoli, 
                                                         category="MaxQuant_MS3_None")
MQ_ms3_weighted_None_ecoli_pr_ratios <- calculate_observed_ratios(data = MQ_ms3_weighted_None_ecoli,
                                                                  category = "MaxQuant_MS3_weighted_None")
MQ_ms3_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = MQ_ms3_MD_ecoli,
                                                       category = "MaxQuant_MS3_MD")
MQ_ms3_weighted_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = MQ_ms3_weighted_MD_ecoli,
                                                                category = "MaxQuant_MS3_weighted_MD")


PD_ms2_None_ecoli_pr_ratios <- calculate_observed_ratios(data = PD_ms2_None_ecoli, 
                                                         category="Proteome Discoverer_MS2_None")
PD_ms2_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = PD_ms2_MD_ecoli,
                                                       category = "Proteome Discoverer_MS2_MD")

PD_ms3_None_ecoli_pr_ratios <- calculate_observed_ratios(data = PD_ms3_None_ecoli, 
                                                         category="Proteome Discoverer_MS3_None")
PD_ms3_MD_ecoli_pr_ratios <- calculate_observed_ratios(data = PD_ms3_MD_ecoli,
                                                       category = "Proteome Discoverer_MS3_MD")


# ------
# Figure 4a: MD -vs- None in terms of E coli protein ratio distributions
# ------
combined_df <- Reduce(rbind, list(FP_ms2_None_ecoli_pr_ratios,
                                  FP_ms2_MD_ecoli_pr_ratios,
                                  MQ_ms2_None_ecoli_pr_ratios,
                                  MQ_ms2_MD_ecoli_pr_ratios,
                                  PD_ms2_None_ecoli_pr_ratios,
                                  PD_ms2_MD_ecoli_pr_ratios,
                                  
                                  FP_ms3_None_ecoli_pr_ratios,
                                  FP_ms3_MD_ecoli_pr_ratios,
                                  MQ_ms3_None_ecoli_pr_ratios,
                                  MQ_ms3_MD_ecoli_pr_ratios,
                                  PD_ms3_None_ecoli_pr_ratios,
                                  PD_ms3_MD_ecoli_pr_ratios))
combined_df$tool <- gsub("([^_]*)_MS[23]_.*","\\1",combined_df$Category)
combined_df$data <- gsub("[^_]*_(MS[23])_.*","\\1",combined_df$Category)
combined_df$normalization <- gsub("[^_]*_MS[23]_(.*)","\\1",combined_df$Category)
rownames(combined_df) <- NULL


ggplot(combined_df, aes(x=Observed, color=normalization)) +
  geom_vline(xintercept = 1, linetype="dashed", linewidth=0.35) +
  geom_density(linewidth=0.5) +
  xlim(0,2) +
  labs(x="Observed ratios for E. coli proteins", y="Density", color="Norm") +
  facet_grid(data~tool) +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "grey80", color="grey80"),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    panel.grid.major = element_line(color="grey90", linewidth = 0.3),
    text = element_text(color="black")
  )
ggsave(filename = file.path(outdir, "ecoli_protein_ratio_distribution.png"), width = 7.8, height = 2.9, units = "in", dpi = 300)
ggsave(filename = file.path(outdir, "ecoli_protein_ratio_distribution.pdf"), width = 7.8, height = 2.9, units = "in")



# ------
# Supplementary figure 3c: Weighted_MD -vs- conventional_MD in terms of number of outliers in E coli protein ratio distributions
# ------
combined_df <- Reduce(rbind, list(FP_ms2_MD_ecoli_pr_ratios, 
                                  FP_ms3_MD_ecoli_pr_ratios,
                                  FP_ms3_weighted_MD_ecoli_pr_ratios,
                                  FP_ms2_weighted_MD_ecoli_pr_ratios,
                                  MQ_ms2_MD_ecoli_pr_ratios, 
                                  MQ_ms2_weighted_MD_ecoli_pr_ratios,
                                  MQ_ms3_MD_ecoli_pr_ratios, 
                                  MQ_ms3_weighted_MD_ecoli_pr_ratios)) 
combined_df$tool <- gsub("([^_-]*).*_MS[23]_.*","\\1",combined_df$Category)
combined_df$data <- gsub("[^_]*_(MS[23])_.*","\\1",combined_df$Category)
combined_df$method <- gsub("[^_]*_MS[23]_(.*)","\\1",combined_df$Category)
rownames(combined_df) <- NULL

ggplot(combined_df, aes(x=Observed, color=method)) + 
  geom_vline(xintercept = 1, linetype="dashed", linewidth=0.35) +
  geom_density(linewidth=0.5) +
  xlim(0,2) +
  labs(x="Observed ratios for E. coli proteins", y="Density") +
  facet_grid(data~tool) +
  theme_classic() +
  theme(
    legend.position = "top",
    strip.background = element_rect(fill = "grey80", color="grey80"),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    panel.grid.major = element_line(color="grey90", linewidth = 0.3),
    text = element_text(color="black")
  )
ggsave(filename = file.path(outdir, "ecoli_protein_weightedRatio-VS-ratio_density_distribution.png"), width = 5, height = 3, units = "in", dpi = 300)
ggsave(filename = file.path(outdir, "ecoli_protein_weightedRatio-VS-ratio_density_distribution.pdf"), width = 5, height = 3, units = "in")

FP_ecoli_combined_df <- combined_df[combined_df$tool=="FragPipe", ]



# ------
# Spiked-in protein tables
# ------
FP_ms2_None_sp <- FP_ms2_None_data %>% dplyr::filter(ID %in% spikedin_proteins)
FP_ms2_weighted_None_sp <- FP_ms2_weighted_None_data %>% dplyr::filter(ID %in% spikedin_proteins)
FP_ms2_MD_sp <- FP_ms2_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)
FP_ms2_weighted_MD_sp <- FP_ms2_weighted_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)

FP_ms3_None_sp <- FP_ms3_None_data %>% dplyr::filter(ID %in% spikedin_proteins)
FP_ms3_weighted_None_sp <- FP_ms3_weighted_None_data %>% dplyr::filter(ID %in% spikedin_proteins) 
FP_ms3_MD_sp <- FP_ms3_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)
FP_ms3_weighted_MD_sp <- FP_ms3_weighted_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)


MQ_ms2_None_sp <- MQ_ms2_None_data %>% dplyr::filter(ID %in% spikedin_proteins)
MQ_ms2_weighted_None_sp <- MQ_ms2_weighted_None_data %>% dplyr::filter(ID %in% spikedin_proteins)
MQ_ms2_MD_sp <- MQ_ms2_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)
MQ_ms2_weighted_MD_sp <- MQ_ms2_weighted_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)

MQ_ms3_None_sp <- MQ_ms3_None_data %>% dplyr::filter(ID %in% spikedin_proteins)
MQ_ms3_weighted_None_sp <- MQ_ms3_weighted_None_data %>% dplyr::filter(ID %in% spikedin_proteins)
MQ_ms3_MD_sp <- MQ_ms3_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)
MQ_ms3_weighted_MD_sp <- MQ_ms3_weighted_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)


PD_ms2_None_sp <- PD_ms2_None_data %>% dplyr::filter(ID %in% spikedin_proteins)
PD_ms2_MD_sp <- PD_ms2_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)

PD_ms3_None_sp <- PD_ms3_None_data %>% dplyr::filter(ID %in% spikedin_proteins)
PD_ms3_MD_sp <- PD_ms3_MD_data %>% dplyr::filter(ID %in% spikedin_proteins)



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

true_sp_ratios$FP_MS2_None <- propagate_observed_ratios_to_theoretical_ratio_df(FP_ms2_None_sp, true_sp_ratios)
true_sp_ratios$FP_MS2_weighted_None <- propagate_observed_ratios_to_theoretical_ratio_df(FP_ms2_weighted_None_sp, true_sp_ratios)
true_sp_ratios$FP_MS2_MD <- propagate_observed_ratios_to_theoretical_ratio_df(FP_ms2_MD_sp, true_sp_ratios)
true_sp_ratios$FP_MS2_weighted_MD <- propagate_observed_ratios_to_theoretical_ratio_df(FP_ms2_weighted_MD_sp, true_sp_ratios)
true_sp_ratios$FP_MS3_None <- propagate_observed_ratios_to_theoretical_ratio_df(FP_ms3_None_sp, true_sp_ratios)
true_sp_ratios$FP_MS3_weighted_None <- propagate_observed_ratios_to_theoretical_ratio_df(FP_ms3_weighted_None_sp, true_sp_ratios)
true_sp_ratios$FP_MS3_MD <- propagate_observed_ratios_to_theoretical_ratio_df(FP_ms3_MD_sp, true_sp_ratios)
true_sp_ratios$FP_MS3_weighted_MD <- propagate_observed_ratios_to_theoretical_ratio_df(FP_ms3_weighted_MD_sp, true_sp_ratios)
true_sp_ratios$MQ_MS2_None <- propagate_observed_ratios_to_theoretical_ratio_df(MQ_ms2_None_sp, true_sp_ratios)
true_sp_ratios$MQ_MS2_weighted_None <- propagate_observed_ratios_to_theoretical_ratio_df(MQ_ms2_weighted_None_sp, true_sp_ratios)
true_sp_ratios$MQ_MS2_MD <- propagate_observed_ratios_to_theoretical_ratio_df(MQ_ms2_MD_sp, true_sp_ratios)
true_sp_ratios$MQ_MS2_weighted_MD <- propagate_observed_ratios_to_theoretical_ratio_df(MQ_ms2_weighted_MD_sp, true_sp_ratios)
true_sp_ratios$MQ_MS3_None <- propagate_observed_ratios_to_theoretical_ratio_df(MQ_ms3_None_sp, true_sp_ratios)
true_sp_ratios$MQ_MS3_weighted_None <- propagate_observed_ratios_to_theoretical_ratio_df(MQ_ms3_weighted_None_sp, true_sp_ratios)
true_sp_ratios$MQ_MS3_MD <- propagate_observed_ratios_to_theoretical_ratio_df(MQ_ms3_MD_sp, true_sp_ratios)
true_sp_ratios$MQ_MS3_weighted_MD <- propagate_observed_ratios_to_theoretical_ratio_df(MQ_ms3_weighted_MD_sp, true_sp_ratios)
true_sp_ratios$PD_MS2_None <- propagate_observed_ratios_to_theoretical_ratio_df(PD_ms2_None_sp, true_sp_ratios)
true_sp_ratios$PD_MS2_MD <- propagate_observed_ratios_to_theoretical_ratio_df(PD_ms2_MD_sp, true_sp_ratios)
true_sp_ratios$PD_MS3_None <- propagate_observed_ratios_to_theoretical_ratio_df(PD_ms3_None_sp, true_sp_ratios)
true_sp_ratios$PD_MS3_MD <- propagate_observed_ratios_to_theoretical_ratio_df(PD_ms3_MD_sp, true_sp_ratios)



# ------
# Figure 4b, 4c: Plot spike-in protein ratio distribution 
# ------
df <- data.table::setDT(true_sp_ratios) %>%
  data.table::melt(id.vars = c("Label","Theoretical"), 
                   value.name = "Observed", 
                   variable.name = "Category") %>%
  dplyr::mutate(Observed = log2(Observed/Theoretical)) %>%
  as.data.frame()


# MS2 MD
ratio_df <- true_sp_ratios[,c("Label","Theoretical","MQ_MS2_MD","MQ_MS2_weighted_MD","PD_MS2_MD","FP_MS2_MD","FP_MS2_weighted_MD")]
ratio_df <- reshape2::melt(ratio_df, id.vars = c("Label","Theoretical"), variable.name = "Category", value.name = "Observed")
ratio_df$Theoretical <- factor(ratio_df$Theoretical, levels = c("1","2","4","5","10","20","40"))

colors <- hue_pal()(5) 
color_plan <- c("MQ_MS2_MD"=colors[1],"MQ_MS2_weighted_MD"=colors[2],"FP_MS2_MD"=colors[3],"FP_MS2_weighted_MD"=colors[4],"PD_MS2_MD"=colors[5])
new_labels <- c('MQ_MS2_MD' = 'MQ',"MQ_MS2_weighted_MD" = 'MQ-wr', 'FP_MS2_MD' = 'FP', 'FP_MS2_weighted_MD' = 'FP-wr', 'PD_MS2_MD' = 'PD')  

ggplot(ratio_df, aes(x=Theoretical, y=log2(Observed), color=Category)) +
  labs(x="Theoretical ratios", y="log2(Observed ratios)") +
  scale_x_discrete(expand = c(0.02,0.02)) +
  scale_y_continuous(
    limits = c(-2.5, 8.4),         # set the y-axis range
    breaks = seq(-2.5, 8.4, by = 2.5), # set the breaks
    labels = scales::number_format(accuracy = 0.1) 
  ) +
  annotate("segment", x = 0.5, y = log2(1), xend = 1+0.4, yend = log2(1),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(2), xend = 2+0.4, yend = log2(2),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(4), xend = 3+0.4, yend = log2(4),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(5), xend = 4+0.4, yend = log2(5),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(10), xend = 5+0.4, yend = log2(10),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(20), xend = 6+0.4, yend = log2(20),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(40), xend = 7+0.5, yend = log2(40),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  geom_boxplot(outlier.size = 1, outlier.shape = 16, linewidth=0.25, width=0.9) +
  scale_color_manual(values = color_plan, labels = new_labels) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    panel.grid = element_blank(),
    text = element_text(color = "black")
  )

ggsave(filename = file.path(outdir, "all_13sp_ms2_boxplot.pdf"), width = 9, height = 3, units = "in")
ggsave(filename = file.path(outdir, "all_13sp_ms2_boxplot.png"), width = 9, height = 3, units = "in", dpi = 300)


# MS3 MD
ratio_df <- true_sp_ratios[,c("Label","Theoretical","MQ_MS3_MD","PD_MS3_MD","FP_MS3_MD","FP_MS3_weighted_MD")]
ratio_df <- reshape2::melt(ratio_df, id.vars = c("Label","Theoretical"), variable.name = "Category", value.name = "Observed")
ratio_df$Theoretical <- factor(ratio_df$Theoretical, levels = c("1","2","4","5","10","20","40"))

colors <- hue_pal()(5)
color_plan <- c("MQ_MS3_MD"=colors[1],"FP_MS3_MD"=colors[3],"FP_MS3_weighted_MD"=colors[4],"PD_MS3_MD"=colors[5])
new_labels <- c('MQ_MS3_MD' = 'MQ', 'FP_MS3_MD' = 'FP', 'FP_MS3_weighted_MD' = 'FP-wr', 'PD_MS3_MD' = 'PD')  

ggplot(ratio_df, aes(x=Theoretical, y=log2(Observed), color=Category)) +
  labs(x="Theoretical ratios", y="log2(Observed ratios)") +
  scale_x_discrete(expand = c(0.02,0.02)) +
  scale_y_continuous(
    limits = c(-2.5, 7.5),         
    breaks = seq(-2.5, 7.5, by = 2.5), 
    labels = scales::number_format(accuracy = 0.1) 
  ) +
  annotate("segment", x = 0.5, y = log2(1), xend = 1+0.4, yend = log2(1),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(2), xend = 2+0.4, yend = log2(2),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(4), xend = 3+0.4, yend = log2(4),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(5), xend = 4+0.4, yend = log2(5),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(10), xend = 5+0.4, yend = log2(10),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(20), xend = 6+0.4, yend = log2(20),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(40), xend = 7+0.5, yend = log2(40),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  geom_boxplot(outlier.size = 1, outlier.shape = 16, linewidth=0.25, width=0.9) +
  scale_color_manual(values = color_plan, labels = new_labels) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    panel.grid = element_blank(),
    text = element_text(color = "black")
  )

ggsave(filename = file.path(outdir, "all_13sp_ms3_boxplot.pdf"), width = 9, height = 3, units = "in")
ggsave(filename = file.path(outdir, "all_13sp_ms3_boxplot.png"), width = 9, height = 3, units = "in", dpi = 300)


# ------
# Supplementary figure 3b: MQ MS3 weighted MD
# ------
ratio_df <- true_sp_ratios[,c("Label","Theoretical","MQ_MS3_weighted_MD")]
ratio_df <- reshape2::melt(ratio_df, id.vars = c("Label","Theoretical"), variable.name = "Category", value.name = "Observed")
ratio_df$Theoretical <- factor(ratio_df$Theoretical, levels = c("1","2","4","5","10","20","40"))

colors <- hue_pal()(5)
color_plan <- c("MQ_MS3_weighted_MD"=colors[2])
new_labels <- c('MQ_MS3_weighted_MD' = 'MQ-wr')  

ggplot(ratio_df, aes(x=Theoretical, y=log2(Observed), color=Category)) +
  labs(x="Theoretical ratios", y="log2(Observed ratios)") +
  scale_x_discrete(expand = c(0.02,0.02)) +
  scale_y_continuous(
    limits = c(-1, 5.5),         
    breaks = seq(-2.5, 5, by = 2.5), 
    labels = scales::number_format(accuracy = 0.1) 
  ) +
  annotate("segment", x = 0.4, y = log2(1), xend = 1, yend = log2(1),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.4, y = log2(2), xend = 2, yend = log2(2),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.4, y = log2(4), xend = 3, yend = log2(4),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.4, y = log2(5), xend = 4, yend = log2(5),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.4, y = log2(10), xend = 5, yend = log2(10),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.4, y = log2(20), xend = 6, yend = log2(20),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.4, y = log2(40), xend = 7, yend = log2(40),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 7, y = log2(40), xend = 7+0.6, yend = log2(40),
           color = "white",
           linewidth = 0.25,
           linetype = "dashed") +
  geom_boxplot(outlier.size = 1, outlier.shape = 16, linewidth=0.25, width=0.9) +
  scale_color_manual(labels = new_labels, values = color_plan) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    panel.grid = element_blank(),
    text = element_text(color = "black")
  )
ggsave(filename = file.path(outdir, "MQ_13sp_ms3_boxplot.pdf"), width = 8.1, height = 2.6, units = "in")
ggsave(filename = file.path(outdir, "MQ_13sp_ms3_boxplot.png"), width = 8.1, height = 2.6, units = "in", dpi = 300)


# ------
# Supplementary figure 3a: spiked-in protein ratio for MS2 and MS3 None normalization
# ------
# MS2 None
ratio_df <- true_sp_ratios[,c("Label","Theoretical","MQ_MS2_None","MQ_MS2_weighted_None","PD_MS2_None","FP_MS2_None","FP_MS2_weighted_None")]
ratio_df <- reshape2::melt(ratio_df, id.vars = c("Label","Theoretical"), variable.name = "Category", value.name = "Observed")
ratio_df$Theoretical <- factor(ratio_df$Theoretical, levels = c("1","2","4","5","10","20","40"))

colors <- hue_pal()(5)
color_plan <- c("MQ_MS2_None"=colors[1],"MQ_MS2_weighted_None"=colors[2],"FP_MS2_None"=colors[3],"FP_MS2_weighted_None"=colors[4],"PD_MS2_None"=colors[5])
new_labels <- c('MQ_MS2_None' = 'MQ',"MQ_MS2_weighted_None" = 'MQ-wr', 'FP_MS2_None' = 'FP', 'FP_MS2_weighted_None' = 'FP-wr', 'PD_MS2_None' = 'PD')  

ggplot(ratio_df, aes(x=Theoretical, y=log2(Observed), color=Category)) +
  labs(x="Theoretical ratios", y="log2(Observed ratios)") +
  scale_x_discrete(expand = c(0.02,0.02)) +
  scale_y_continuous(
    limits = c(-2.5, max(log2(ratio_df$Observed))),         
    breaks = seq(-2.5, max(log2(ratio_df$Observed)), by = 2.5), 
    labels = scales::number_format(accuracy = 0.1) 
  ) +
  annotate("segment", x = 0.5, y = log2(1), xend = 1+0.4, yend = log2(1),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(2), xend = 2+0.4, yend = log2(2),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(4), xend = 3+0.4, yend = log2(4),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(5), xend = 4+0.4, yend = log2(5),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(10), xend = 5+0.4, yend = log2(10),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(20), xend = 6+0.4, yend = log2(20),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(40), xend = 7+0.5, yend = log2(40),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  geom_boxplot(outlier.size = 1, outlier.shape = 16, linewidth=0.25, width=0.9) +
  scale_color_manual(values = color_plan, labels = new_labels) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    panel.grid = element_blank(),
    text = element_text(color = "black")
  )
ggsave(filename = file.path(outdir, "all_13sp_ms2_boxplot_None.pdf"), width = 9, height = 3, units = "in")
ggsave(filename = file.path(outdir, "all_13sp_ms2_boxplot_None.png"), width = 9, height = 3, units = "in", dpi = 300)


# MS3 None
ratio_df <- true_sp_ratios[,c("Label","Theoretical","MQ_MS3_None","PD_MS3_None","FP_MS3_None","FP_MS3_weighted_None")]
ratio_df <- reshape2::melt(ratio_df, id.vars = c("Label","Theoretical"), variable.name = "Category", value.name = "Observed")
ratio_df$Theoretical <- factor(ratio_df$Theoretical, levels = c("1","2","4","5","10","20","40"))

colors <- hue_pal()(5)
color_plan <- c("MQ_MS3_None"=colors[1],"FP_MS3_None"=colors[3],"FP_MS3_weighted_None"=colors[4],"PD_MS3_None"=colors[5])
new_labels <- c('MQ_MS3_None' = 'MQ', 'FP_MS3_None' = 'FP', 'FP_MS3_weighted_None' = 'FP-wr', 'PD_MS3_None' = 'PD')  

ggplot(ratio_df, aes(x=Theoretical, y=log2(Observed), color=Category)) +
  labs(x="Theoretical ratios", y="log2(Observed ratios)") +
  scale_x_discrete(expand = c(0.02,0.02)) +
  scale_y_continuous(
    limits = c(-2.5, max(log2(ratio_df$Observed))),         
    breaks = seq(-2.5, max(log2(ratio_df$Observed)), by = 2.5), 
    labels = scales::number_format(accuracy = 0.1) 
  ) +
  annotate("segment", x = 0.5, y = log2(1), xend = 1+0.4, yend = log2(1),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(2), xend = 2+0.4, yend = log2(2),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(4), xend = 3+0.4, yend = log2(4),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(5), xend = 4+0.4, yend = log2(5),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(10), xend = 5+0.4, yend = log2(10),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(20), xend = 6+0.4, yend = log2(20),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  annotate("segment", x = 0.5, y = log2(40), xend = 7+0.5, yend = log2(40),
           color = "grey",
           linewidth = 0.25,
           linetype = "dashed") +
  geom_boxplot(outlier.size = 1, outlier.shape = 16, linewidth=0.25, width=0.9) +
  scale_color_manual(values = color_plan, labels = new_labels) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    panel.grid = element_blank(),
    text = element_text(color = "black")
  )
ggsave(filename = file.path(outdir, "all_13sp_ms3_boxplot_None.pdf"), width = 9, height = 3, units = "in")
ggsave(filename = file.path(outdir, "all_13sp_ms3_boxplot_None.png"), width = 9, height = 3, units = "in", dpi = 300)



#-----
# Figure 4d: Theoretical -VS- Observed linechart for spiked-in protein ratio medians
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

# MS2 MD
ratio_df <- true_sp_ratios[,c("Label","Theoretical","MQ_MS2_MD","MQ_MS2_weighted_MD","PD_MS2_MD","FP_MS2_MD","FP_MS2_weighted_MD")]
mdf <- reshape2::melt(ratio_df, id.vars = c("Label","Theoretical"), variable.name = "Category", value.name = "Observed")
mdf$Observed <- as.numeric(as.character(mdf$Observed))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Observed", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=5 & Theoretical>='1')

colors <- hue_pal()(5)
color_plan <- c("MQ_MS2_MD"=colors[1],"MQ_MS2_weighted_MD"=colors[2],"FP_MS2_MD"=colors[3],"FP_MS2_weighted_MD"=colors[4],"PD_MS2_MD"=colors[5])
new_labels <- c('MQ_MS2_MD' = 'MQ',"MQ_MS2_weighted_MD" = 'MQ-wr', 'FP_MS2_MD' = 'FP', 'FP_MS2_weighted_MD' = 'FP-wr', 'PD_MS2_MD' = 'PD')  

pd <- position_dodge(0.1) 
p1 <- ggplot(tgc, aes(x=Theoretical, y=Observed, colour=Category)) + 
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", linewidth=0.5) +
  geom_line(position=pd, size=0.5, aes(colour=Category)) +
  geom_point(position=pd, size=1, shape=21, fill="white")+
  scale_color_manual(values = color_plan, labels=new_labels) +
  xlab("Theoretical ratios") +
  ylab("Median observed ratio") + 
  annotate("text", 
           x = 5, y = 38, 
           label = "MS2", 
           color = "black", size = 4) +
  xlim(0, 41) +
  ylim(0, 41) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    text = element_text(size=12,color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    axis.line = element_line(linewidth = 0.35)
  ) +
  coord_fixed(ratio = 1) 


# MS3 MD
ratio_df <- true_sp_ratios[,c("Label","Theoretical","MQ_MS3_MD","PD_MS3_MD","FP_MS3_MD","FP_MS3_weighted_MD")]
mdf <- reshape2::melt(ratio_df, id.vars = c("Label","Theoretical"), variable.name = "Category", value.name = "Observed")
mdf$Observed <- as.numeric(as.character(mdf$Observed))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Observed", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=5 & Theoretical>='1')

colors <- hue_pal()(5)
color_plan <- c("MQ_MS3_MD"=colors[1],"FP_MS3_MD"=colors[3],"FP_MS3_weighted_MD"=colors[4],"PD_MS3_MD"=colors[5])
new_labels <- c('MQ_MS3_MD' = 'MQ', 'FP_MS3_MD' = 'FP', 'FP_MS3_weighted_MD' = 'FP-wr', 'PD_MS3_MD' = 'PD')  


pd <- position_dodge(0.1) 
p2 <- ggplot(tgc, aes(x=Theoretical, y=Observed, colour=Category)) + 
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", linewidth=0.5) +
  geom_line(position=pd, size=0.5, aes(colour=Category)) +
  geom_point(position=pd, size=1, shape=21, fill="white")+
  scale_color_manual(values = color_plan, labels=new_labels) +
  xlab("Theoretical ratios") +
  ylab("Median observed ratio") + 
  annotate("text", 
           x = 5, y = 38, 
           label = "MS3", 
           color = "black", size = 4) +
  xlim(0, 41) +
  ylim(0, 41) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    text = element_text(size=12,color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    axis.line = element_line(linewidth = 0.35)
  ) +
  coord_fixed(ratio = 1) 


ggpubr::ggarrange(plotlist = list("MS2"=p1,"MS3"=p2), widths = c(0.5,0.5), nrow = 1, common.legend = T) +
  theme(plot.background = element_rect(fill = "white", colour = "white"))
ggsave(filename = file.path(outdir, "combined_13sp_linechart.pdf"), width = 5, height = 3, units = "in")
ggsave(filename = file.path(outdir, "combined_13sp_linechart.png"), width = 5, height = 3, units = "in", dpi = 300)



#-----
# Figure 4e: weighted -vs conventional on E coli protein data regarding noise-to-signal-ratio NSR
#-----
FP_ecoli_combined_df <- Reduce(
  rbind,
  list(
    FP_ms2_MD_ecoli_pr_ratios,
    FP_ms3_MD_ecoli_pr_ratios,
    FP_ms3_weighted_MD_ecoli_pr_ratios,
    FP_ms2_weighted_MD_ecoli_pr_ratios
  )
) 
FP_ecoli_combined_df$tool <- gsub("([^_-]*).*_MS[23]_.*","\\1",FP_ecoli_combined_df$Category)
FP_ecoli_combined_df$data <- gsub("[^_]*_(MS[23])_.*","\\1",FP_ecoli_combined_df$Category)
FP_ecoli_combined_df$method <- gsub("[^_]*_MS[23]_(.*)","\\1",FP_ecoli_combined_df$Category)
rownames(FP_ecoli_combined_df) <- NULL
# Calculate whiskers for each group
whiskers <- FP_ecoli_combined_df %>%
  dplyr::group_by(data, method) %>%
  dplyr::summarise(
    Q1 = quantile(Observed, 0.25),
    Q3 = quantile(Observed, 0.75),
    IQR = Q3 - Q1,
    lower_whisker = max(min(Observed), Q1 - 1.5 * IQR),
    upper_whisker = min(max(Observed), Q3 + 1.5 * IQR),
    .groups = "drop"
  )
print(whiskers)

# Calculate summary statistics with p-values
summary_stats <- FP_ecoli_combined_df %>%
  dplyr::group_by(data) %>%
  dplyr::summarise(
    p_value = t.test(
      Observed[method == "MD"], 
      Observed[method == "weighted_MD"]       
    )$p.value,
    mean_conventional = mean(Observed[method == "MD"]),
    mean_weighted = mean(Observed[method == "weighted_MD"]),
    .groups = "drop"
  )
summary_stats <- summary_stats[match(summary_stats$data, c("MS2", "MS3")),]
print(summary_stats)


brackets <- data.frame(
  type = c("MS2", "MS3"),               
  xmin = c(1 - 0.2, 2 - 0.2),       
  xmax = c(1 + 0.2, 2 + 0.2),     
  y.position = c(max(whiskers[whiskers$data=="MS2",]$upper_whisker) + 0.3, 
                 max(whiskers[whiskers$data=="MS3",]$upper_whisker) + 0.3),         
  label = sprintf("p = %.2e", summary_stats$p_value), 
  group1 = c("MS2", "MS3"),
  group2 = c("MS2", "MS3")
)
print(brackets)

colors <- hue_pal()(5)
color_plan <- c("MD"=colors[3],"weighted_MD"=colors[4])
new_labels <- c('MD' = 'FP',"weighted_MD" = 'FP-wr')

plt2 <- ggplot(FP_ecoli_combined_df, aes(x=data, y=Observed, color=method)) +
  geom_boxplot(position = position_dodge(0.7), width=0.68, outlier.shape = NA, linewidth = 0.35) +
  scale_y_continuous(limits = c(min(whiskers$lower_whisker-0.1), max(whiskers$upper_whisker+0.1))) +
  scale_color_manual(values = color_plan, labels=new_labels) +
  labs(x = "E. coli protein data", y = "Observed ratios", color = "Method") +
  theme_bw() +
  theme(legend.position = "top",
        text = element_text(size=12,color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        axis.line = element_line(linewidth = 0.35)) 
plt2
ggsave(filename = file.path(outdir, "spikedin_observed_ratio_boxplot.pdf"), width = 2.6, height = 3, units = "in")
ggsave(filename = file.path(outdir, "spikedin_observed_ratio_boxplot.png"), width = 2.6, height = 3, units = "in", dpi = 300)




#-----
# Supplementary figure 3d: weighted -vs conventional on ccRCC proteome data in terms of noise-to-signal-ratio NSR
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

flist <- list("FP" = "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/fragpipe/tmt-report-default/abundance_gene_MD.tsv",
              "FP-wr" = "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/fragpipe/tmt-report-weighted/abundance_gene_MD.tsv")

dlist <- list()
for(method in names(flist)) {
  d <- read.delim(flist[[method]], check.names = F)
  rownames(d) <- d$Index
  
  sl <- read.delim("Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/ccRCC_proteome/ccRcc_proteome_TMT_sample_annotation.tsv", sep = "\t", check.names = F)
  sl <- sl[sl$prot_aliquot %in% colnames(d), ]
  
  d <- d %>%
    dplyr::rename(ID = Index) %>%
    dplyr::select(ID, all_of(sl$prot_aliquot))
  colnames(d)[2:ncol(d)] <- sl$caseID
  
  combined_NSR_df <- do.call(rbind, lapply(c("NCI","QC"), function(type) {
    NSR_values <- calc_NSR(d, qc_prefix=type)
    NSR_df <- data.frame(
      "ID"=names(NSR_values),
      "Category" = method,
      "type" = type,
      "NSR" = NSR_values,
      row.names = NULL
    )
    NSR_df <- na.omit(NSR_df)
    return(NSR_df)
  }))
  print(paste0(method,": ", nrow(d)))
  dlist[[method]] <- combined_NSR_df
}

all_NSR_df <- do.call(rbind, dlist)
all_NSR_df$Category <- factor(all_NSR_df$Category, levels = names(flist))
all_NSR_df$type <- factor(all_NSR_df$type, levels = c("NCI","QC"))

# Calculate whiskers for each group
whiskers <- all_NSR_df %>%
  dplyr::group_by(type, Category) %>%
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
      NSR[Category == "FP"], 
      NSR[Category == "FP-wr"]       
    )$p.value,
    mean_conventional = mean(NSR[Category == "FP"]),
    mean_weighted = mean(NSR[Category == "FP-wr"]),
    .groups = "drop"
  )
summary_stats <- summary_stats[match(summary_stats$type, c("NCI", "QC")),]
print(summary_stats)


brackets <- data.frame(
  type = c("NCI", "QC"),               
  xmin = c(1 - 0.2, 2 - 0.2),       
  xmax = c(1 + 0.2, 2 + 0.2),     
  y.position = c(max(whiskers[whiskers$type=="NCI",]$upper_whisker) + 0.3, 
                 max(whiskers[whiskers$type=="QC",]$upper_whisker) + 0.3),         
  label = sprintf("p = %.2e", summary_stats$p_value), 
  group1 = c("NCI","QC"),
  group2 = c("NCI","QC")
)
print(brackets)


colors <- hue_pal()(5)
color_plan <- c("FP"=colors[3],"FP-wr"=colors[4])

plt1 <- ggplot(all_NSR_df, aes(x=type, y=NSR, color=Category)) +
  geom_boxplot(position = position_dodge(0.7), width=0.68, outlier.shape = NA, linewidth = 0.35) +
  scale_y_continuous(limits = c(0, max(whiskers$upper_whisker+0.5))) +
  scale_color_manual(values = color_plan) +
  stat_pvalue_manual(
    data = brackets,
    label = "label",
    xmin = "xmin",
    xmax = "xmax",
    y.position = "y.position",
    brackets.nudge.y = 0.01,
    brackets.size = 0.05,
    vjust = -0.45,
    size = 3,
    inherit.aes = FALSE # don't use global aes mappings
  ) +
  labs(x="ccRCC proteome data", y="Noise to signal ratio (NSR)") +
  theme_bw() +
  theme(legend.position = "top",
        text = element_text(size=12,color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.35),
        axis.ticks = element_line(linewidth = 0.35),
        axis.line = element_line(linewidth = 0.35)) 
plt1
ggsave(filename = file.path(outdir, "ccRcc_proteome_NSR_boxplot.pdf"), width = 2.6, height = 3, units = "in")
ggsave(filename = file.path(outdir, "ccRcc_proteome_NSR_boxplot.png"), width = 2.6, height = 3, units = "in", dpi = 300)



