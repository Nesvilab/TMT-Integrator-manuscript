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

setwd("Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/scripts/OmicsEV/files")

print("Generating sample_list.tsv from the col_annot.tsv")
sl <- fread("col_annot.tsv", stringsAsFactors = F, data.table = F)
samplist <- sl %>%
  dplyr::select(caseID, type) %>%
  dplyr::mutate(batch = 1, order = row_number()) %>%
  dplyr::rename(sample = caseID, class = type)
write.table(samplist, "sample_list.tsv", quote = F, row.names = F, sep = "\t")

dir.create(file.path("datasets2"))

print("Processing TMT-Integrator tables")
inputList <- c("Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/FragPipe_Results/FP.tsv",
               "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/FragPipe_Results/FP_NoNorm.tsv",
               "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/FragPipe_Results/FP-NoFilters.tsv",
               "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/FragPipe_Results/FP-RefIntMS2.tsv",
               "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/FragPipe_Results/FP-VirtualRef.tsv",
               "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/FragPipe_Results/FP-WeightedRatio.tsv")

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

  # # CPT0081990003 (C3N-00646-T) and CPT0086890003 (C3L-01836-N) are mislabeled. Should be switched.
  # wt <- which(colnames(al_tmt)=="C3N-00646-T")
  # wn <- which(colnames(al_tmt)=="C3L-01836-N")
  # colnames(al_tmt)[wt] <- "C3L-01836-N"
  # colnames(al_tmt)[wn] <- "C3N-00646-T"

  write.table(al_tmt, outputList[i], quote = F, row.names = F, sep = "\t")
}

print("Process sample annotation for MaxQuant output")
combined_annot <- data.frame()
for (plex in list.files("Z:/data/CPTAC3/CCRCC/Proteome/")) {
  annot_file <- file.path("Z:/data/CPTAC3/CCRCC/Proteome/", plex, "annotation.txt")
  annot <- data.table::fread(annot_file, header = F, data.table = F, col.names = c("channel", "prot_aliquot"))
  annot <- annot %>% dplyr::mutate(maxquant_sample = paste0("Reporter intensity corrected ", 1:10, " ", plex))
  combined_annot <- rbind(combined_annot, annot)
}

sl <- fread("col_annot.tsv", stringsAsFactors = F, data.table = F) %>% dplyr::left_join(combined_annot, by = "prot_aliquot")

print("Processing MaxQuant tables")
inputList <- c("Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/ccRCC/w/maxquant-normalization-none/txt/proteinGroups.txt",
               "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/ccRCC/w/maxquant-reference-channel-ratio/txt/proteinGroups.txt",
               "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/ccRCC/w/maxquant-virtual-channel-ratio/txt/proteinGroups.txt",
               "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/ccRCC/w/maxquant-reference-channel-weighted/txt/proteinGroups.txt",
               "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin_files/ccRCC/ccRCC/w/maxquant-virtual-channel-weighted/txt/proteinGroups.txt")

outputList <- c("datasets2/MQ_NoNorm.tsv",
                "datasets2/MQ-RefRatio.tsv",
                "datasets2/MQ-VirtualRatio.tsv",
                "datasets2/MQ-RefWeightedRatio.tsv",
                "datasets2/MQ-VirtualWeightedRatio.tsv")

for (i in seq(1, length(inputList))) {
  print(inputList[i])
  d <- data.table::fread(inputList[i], stringsAsFactors = F, data.table = F)
  sample_cols <- colnames(d)[grepl("^Reporter intensity corrected [0-9]* .*CPTAC_CCRCC_W_JHU*", colnames(d))]

  d_flt <- d %>%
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

  colnames(d_flt)[2:ncol(d_flt)] <- sl$caseID
  d_flt[d_flt == 0] <- NA

  # debug
  m <- colMeans(is.na(d_flt)) * 100
  x <- m[m > 80]
  print(inputList[i])
  print(x)

  write.table(d_flt, outputList[i], quote = F, row.names = F, sep = "\t")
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
                     use_existing_data=TRUE)

