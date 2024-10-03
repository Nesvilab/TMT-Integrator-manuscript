#  Licensed to the Apache Software Foundation (ASF) under one
#  or more contributor license agreements.  See the NOTICE file
#  distributed with this work for additional information
#  regarding copyright ownership.  The ASF licenses this file
#  to you under the Apache License, Version 2.0 (the
#  "License"); you may not use this file except in compliance
#  with the License.  You may obtain a copy of the License at
#
#    http://www.apache.org/licenses/LICENSE-2.0
#
#  Unless required by applicable law or agreed to in writing,
#  software distributed under the License is distributed on an
#  "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
#  KIND, either express or implied.  See the License for the
#  specific language governing permissions and limitations
#  under the License.

rm(list=ls())

library(data.table)
library(tidyverse)
library(stringr)
library(OmicsEV)

setwd("/storage/yufe/share/for_Alexey/TMT-Integrator_paper/scripts/R_scripts/OmicsEV/files")

print("Generating sample_list.tsv from the col_annot.tsv")
sl <- fread("col_annot.tsv", stringsAsFactors = F, data.table = F)
samplist <- sl %>%
  dplyr::select(caseID, type) %>%
  dplyr::mutate(batch = 1, order = row_number()) %>%
  dplyr::rename(sample = caseID, class = type)
write.table(samplist, "sample_list.tsv", quote = F, row.names = F, sep = "\t")

dir.create(file.path("datasets2"))

print("Processing TMT-Integrator tables")
inputList <- c("/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/FragPipe_Results/FP.tsv",
               "/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/FragPipe_Results/FP_NoNorm.tsv",
               "/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/FragPipe_Results/FP-NoFilters.tsv",
               "/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/FragPipe_Results/FP-RefIntMS2.tsv",
               "/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/FragPipe_Results/FP-VirtualRef.tsv",
               "/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/FragPipe_Results/FP-WeightedRatio.tsv")

outputList <- c("datasets2/FP.tsv",
                "datasets2/FP_NoNorm.tsv",
                "datasets2/FP-NoFilters.tsv",
                "datasets2/FP-RefIntMS2.tsv",
                "datasets2/FP-VirtualRef.tsv",
                "datasets2/FP-WeightedRatio.tsv")

for (i in seq(1, length(inputList))) {
  al_tmt <- fread(inputList[i], stringsAsFactors = F, data.table = F)

  cols <- data.frame(prot_aliquot = colnames(al_tmt)[-c(1:5)], stringsAsFactors = F) %>%
    dplyr::left_join(sl, by = "prot_aliquot") %>%
    dplyr::select(prot_aliquot, caseID) %>%
    na.omit()

  al_tmt <- al_tmt[, c("Index", cols$prot_aliquot)]
  colnames(al_tmt) <- c("ID", cols$caseID)
  al_tmt[,-1] <- 2^(al_tmt[, -1]) # TMT table's intensity has log2 transferred.

  write.table(al_tmt, outputList[i], quote = F, row.names = F, sep = "\t")
}

print("Process sample annotation for MaxQuant output")
combined_annot <- data.frame()
for (plex in list.files("/storage/data/CPTAC3/CCRCC/Proteome/")) {
  annot_file <- file.path("/storage/data/CPTAC3/CCRCC/Proteome/", plex, "annotation.txt")
  annot <- data.table::fread(annot_file, header = F, data.table = F, col.names = c("channel", "prot_aliquot"))
  annot <- annot %>% dplyr::mutate(maxquant_sample = paste0("Reporter intensity corrected ", 1:10, " ", plex))
  combined_annot <- rbind(combined_annot, annot)
}

sl <- fread("col_annot.tsv", stringsAsFactors = F, data.table = F) %>% dplyr::left_join(combined_annot, by = "prot_aliquot")

print("Processing MaxQuant tables")
inputList <- c("/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/w/maxquant-normalization-none/txt/proteinGroups.txt",
               "/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/w/maxquant-reference-channel-ratio/txt/proteinGroups.txt",
               "/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/w/maxquant-virtual-channel-ratio/txt/proteinGroups.txt",
               "/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/w/maxquant-reference-channel-weighted/txt/proteinGroups.txt",
               "/storage/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/w/maxquant-virtual-channel-weighted/txt/proteinGroups.txt"
)

outputList <- c("datasets2/MQ_NoNorm",
                "datasets2/MQ-RefRatio",
                "datasets2/MQ-VirtualRatio",
                "datasets2/MQ-RefWeightedRatio",
                "datasets2/MQ-VirtualWeightedRatio"
)

for (i in seq(1, length(inputList))) {
  print(inputList[i])
  d <- data.table::fread(inputList[i], stringsAsFactors = F, data.table = F)
  sample_cols <- colnames(d)[grepl("^Reporter intensity corrected [0-9]* .*CPTAC_CCRCC_W_JHU*", colnames(d))]

  d$ID <- sapply(d$`Fasta headers`, function(fasta_header) {
    gene_names <- regmatches(fasta_header, regexec("GN=([^ ]+)", fasta_header))
    if (length(gene_names) > 0) {
      return(gene_names[[1]][2]) # OmicsEV only supports a single gene for each row
    } else {
      return(NA)
    }
  })

  d_flt <- d %>%
    dplyr::filter(!is.na(ID)) %>%
    dplyr::filter(`Only identified by site` != "+" | is.na(`Only identified by site`)) %>%
    dplyr::filter(`Reverse` != "+" | is.na(`Reverse`)) %>%
    dplyr::filter(`Potential contaminant` != "+" | is.na(`Potential contaminant`)) %>%
    dplyr::group_by(ID) %>%
    dplyr::slice_max(`Peptide counts (razor+unique)`) %>%
    dplyr::select(ID, all_of(sl$maxquant_sample))

  colnames(d_flt)[2:ncol(d_flt)] <- sl$caseID
  d_flt[d_flt == 0] <- NA

  # MaxQuant's original resulat is bad, so need to perform an additional median normalization
  tt <- apply(d_flt[, 2:ncol(d_flt)], c(1, 2), function(x) ifelse(x>0, log2(x), NA))
  channel_medians <- apply(tt, 2, function(x) median(x, na.rm = T))
  global_median <- median(unlist(tt), na.rm = T)
  tt<- do.call(cbind, lapply(1:ncol(tt), function(i) {
    return(tt[, i] - channel_medians[i] + global_median)
  }))
  d_flt_normalized <- d_flt
  d_flt_normalized[, 2:ncol(d_flt_normalized)] <- apply(tt, c(1, 2), function(x) 2^x)

  write.table(d_flt, paste0(outputList[i], ".tsv"), quote = F, row.names = F, sep = "\t")
  write.table(d_flt_normalized, paste0(outputList[i], "-normalized.tsv"), quote = F, row.names = F, sep = "\t")
}

run_omics_evaluation(data_dir = "datasets2/",
                     sample_list = "sample_list.tsv",
                     x2 = "rpkm_rna_20220810.tsv",
                     cpu = 56,
                     method_for_fun = "co",
                     data_type = "gene",
                     class_for_cor = "Tumor",
                     class_for_fun = "Tumor",
                     class_for_ml = NULL,
                     use_existing_data=FALSE)

