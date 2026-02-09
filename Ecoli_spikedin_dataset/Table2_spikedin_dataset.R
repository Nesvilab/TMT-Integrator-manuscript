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
ms2_FP_ratio_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS2_mzML/tmt-report-default/abundance_gene_MD.tsv"

ms3_PD_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/proteomediscoverer/PD-ms3-ouputs/Ecoli_12prot_spike_MS3_Proteins.txt"
ms3_MQ_ratio_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/maxquant/maxquant-ms3-ratio/txt/proteinGroups.txt"
ms3_FP_ratio_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/PXD005486/fragpipe/Results_MS3_mzML/tmt-report-default/abundance_gene_MD.tsv"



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
FP_ms2_data <- fread(ms2_FP_ratio_file, stringsAsFactors = F, data.table = F) %>%
  dplyr::rename(ID = "Index") %>%
  dplyr::select(ID, all_of(channels)) %>%
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) # reverse log2 for ratio values

FP_ms3_data <- fread(ms3_FP_ratio_file, stringsAsFactors = F, data.table = F) %>%
  dplyr::rename(ID = "Index") %>%
  dplyr::select(ID, all_of(channels)) %>%
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) # reverse log2 for ratio values


# ------
# Process MaxQuant 
# ------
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


MQ_ms2_data <- fread(ms2_MQ_ratio_file, stringsAsFactors = FALSE, data.table = FALSE) %>% 
  dplyr::mutate(ID = sapply(`Fasta headers`, extract_gene_from_header)) %>%
  dplyr::filter(ID != "") %>%
  dplyr::filter(`Only identified by site` != "+",
                `Reverse` != "+",
                is.na(`Potential contaminant`) | `Potential contaminant` != "+") %>%
  dplyr::group_by(ID) %>%
  dplyr::slice_max(`Peptide counts (razor+unique)`) %>% # collapse to genes by retaining the one with max peptide count
  dplyr::select(ID, matches("^Reporter intensity corrected [0-9]*")) %>% # select sample columns alongwith gene ID
  dplyr::rename_with(~ channels, .cols = -ID) %>% # rename sample columns
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% # apply log2 to ratio values prior to median centering
  { median_normalization(data = ., sample_cols = channels) } %>% # apply median normalization
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) # reverse log2 for ratio values post median centering

MQ_ms3_data <- fread(ms3_MQ_ratio_file, stringsAsFactors = FALSE, data.table = FALSE) %>% 
  dplyr::mutate(ID = sapply(`Fasta headers`, extract_gene_from_header)) %>%
  dplyr::filter(ID != "") %>%
  dplyr::filter(`Only identified by site` != "+",
                `Reverse` != "+",
                is.na(`Potential contaminant`) | `Potential contaminant` != "+") %>%
  dplyr::group_by(ID) %>%
  dplyr::slice_max(`Peptide counts (razor+unique)`) %>% # collapse to genes by retaining the one with max peptide count
  dplyr::select(ID, matches("^Reporter intensity corrected [0-9]*")) %>% # select sample columns alongwith gene ID
  dplyr::rename_with(~ channels, .cols = -ID) %>% # rename sample columns
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% # apply log2 to ratio values prior to median centering
  { median_normalization(data = ., sample_cols = channels) } %>% # apply median normalization
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) # reverse log2 for ratio values post median centering


# ------
# Process PD
# ------
PD_ms2_data <- fread(ms2_PD_file, stringsAsFactors = F, data.table = F) %>%
  dplyr::filter(`Protein FDR Confidence: Combined` == "High",
                `Exp. q-value: Combined` < 0.05) %>%
  dplyr::rename(ID = "Gene Symbol") %>%
  dplyr::select(ID, matches("^Abundances \\(Scaled\\): *")) %>% # select sample columns alongwith gene ID
  dplyr::rename_with(~ channels, .cols = -ID) %>% # rename sample columns
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% # apply log2 to ratio values prior to median centering
  { median_normalization(data = ., sample_cols = channels) } %>% # apply median normalization
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) # reverse log2 for ratio values post median centering

PD_ms3_data <- fread(ms3_PD_file, stringsAsFactors = F, data.table = F) %>%
  dplyr::filter(`Protein FDR Confidence: Combined` == "High",
                `Exp. q-value: Combined` < 0.05) %>%
  dplyr::rename(ID = "Gene Symbol") %>%
  dplyr::select(ID, matches("^Abundances \\(Scaled\\): *")) %>% # select sample columns alongwith gene ID
  dplyr::rename_with(~ channels, .cols = -ID) %>% # rename sample columns
  dplyr::mutate(across(all_of(channels), ~ ifelse(.x>0, log2(.x), NA))) %>% # apply log2 to ratio values prior to median centering
  { median_normalization(data = ., sample_cols = channels) } %>% # apply median normalization
  dplyr::mutate(across(all_of(channels), ~ 2^.x)) # reverse log2 for ratio values post median centering



# ------
# Table 2
# ------
data_list <- list("MS2:FragPipe"=FP_ms2_data,
                  "MS2:MaxQuant"=MQ_ms2_data,
                  "MS2:Proteome Discoverer"=PD_ms2_data,
                  "MS3:FragPipe"=FP_ms3_data,
                  "MS3:MaxQuant"=MQ_ms3_data,
                  "MS3:Proteome Discoverer"=PD_ms3_data)

prot_id_stat <- do.call(rbind, lapply(names(data_list), function(dtype) {
  search_info <- unlist(strsplit(dtype,split = ":"))
  data_list[[dtype]] %>% 
    dplyr::select(ID) %>%
    dplyr::mutate(source = dplyr::if_else(ID %in% spikedin_proteins, "spiked-in","E. coli")) %>%
    dplyr::group_by(source) %>%
    dplyr::summarise(count=n(), .groups = "drop") %>%
    dplyr::mutate(data=search_info[1], tool=search_info[2]) %>%
    dplyr::bind_rows(tibble(source = "Total",
                            count = sum(.$count),
                            data = search_info[1],
                            tool = search_info[2]))
})) %>% 
  reshape2::dcast(data + source ~ tool, value.var = "count")

prot_id_stat
write.table(prot_id_stat, file = file.path(outdir, "Table2.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)













