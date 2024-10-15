rm(list=ls())
library(tidyverse)
library(data.table)
library(doParallel)



outdir <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc_phospho"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)

mq_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/p/maxquant-reference-channel-ratio/txt/Phospho (STY)Sites.txt"


# ------
# Make sample annotation
# ------
# MaxQuant sample annotation
combined_annot <- data.frame()
for (plex in list.files("Z:/data/CPTAC3/CCRCC/Phosphoproteome/")) {
  if (grepl("CPTAC_CCRCC_P",plex)){
    annot_file <- file.path("Z:/data/CPTAC3/CCRCC/Phosphoproteome/", plex, "annotation.txt")
    annot <- data.table::fread(annot_file, header = F, data.table = F, col.names = c("channel", "prot_aliquot"))
    annot <- annot %>% 
      dplyr::mutate(maxquant_sample = paste0("Reporter intensity corrected ", 1:10, " ", plex)) %>%
      dplyr::mutate(plex = as.numeric(gsub("^0","",gsub("([0-9]*)CPTAC_CCRCC_P_JHU_.*","\\1",plex))))
    combined_annot <- rbind(combined_annot, annot)
  }
}
sl <- fread("Z:/yufe/share/for_Alexey/TMT-Integrator_paper/scripts/R_scripts/OmicsEV/files/col_annot.tsv", stringsAsFactors = F, data.table = F) %>% 
  dplyr::right_join(combined_annot, by = "prot_aliquot") %>%
  dplyr::mutate(caseID = ifelse(!is.na(caseID), caseID, prot_aliquot)) %>%
  dplyr::mutate(maxquant_sample = gsub("20CPTAC_CCRCC_P_JHU_20180619", "20CPTAC_CCRCC_P_JHU_20180531", maxquant_sample)) 
write.table(sl, file = file.path(outdir, "ccRcc_TMT_channel_sample_info.tsv"), quote = F, row.names = F, sep = "\t")


# ------
# Process MaxQuant Phospho (STY)Sites.txt to generate both multi-site and single-site reports
# ------
# filter maxquant phospho site data
mq_d <- fread(mq_file, stringsAsFactors = F, check.names = F, data.table = F)
mq_d_flt <- mq_d %>%
  dplyr::filter(!grepl("REV_",`Leading proteins`)) %>%
  dplyr::filter(is.na(Reverse) | Reverse != "+") %>%
  dplyr::filter(is.na(`Potential contaminant`) | `Potential contaminant` != "+") %>%
  dplyr::filter(Protein != "" & !is.na(Position)) %>%
  dplyr::filter(`Number of Phospho (STY)` != "") 
  

# prepare single-site index
site_idxs <- sapply(1:nrow(mq_d_flt), function(i) {
  pr_id <- mq_d_flt$Protein[i]
  prs <- unlist(strsplit(mq_d_flt$Proteins[i], split = ";"))
  idx <- which(prs == pr_id)
  gn_id <- unlist(strsplit(mq_d_flt$`Gene names`[i], split = ";"))[idx]
  aa_pos <- paste0(mq_d_flt$`Amino acid`[i], mq_d_flt$Position[i])
  if(nchar(mq_d_flt$`Sequence window`[i]) > 0) {
    seq_win <- unlist(strsplit(mq_d_flt$`Sequence window`[i], split = ";"))[idx]
  } else {
    seq_win <- ""
  }
  site_id <- paste(pr_id, gn_id, aa_pos, seq_win, sep = "~")
})
mq_d_flt <- cbind("Index"=site_idxs,mq_d_flt)
rownames(mq_d_flt) <- site_idxs


# generate multi-site report
generate_multiSite_in_parallel <- function(dataset,
                                           min_phos_num = 1,
                                           max_phos_num = 3,
                                           sample_annotation = NULL) {
  
  proceoss_maxquant_phospho_site_data <- function(df_chunk, 
                                                  min_phos_num=1,
                                                  max_phos_num=3, 
                                                  sample_annotation=NULL) {
    df_result <- df_chunk %>%
      dplyr::filter(`Localization prob` > .75) %>%
      dplyr::select(Index, `Phospho (STY) Probabilities`, `Position in peptide`, `Localization prob`, matches("corrected.*[[:alpha:]].*\\_{3}[[:digit:]]$")) %>%
      tidyr::gather(Sample, Intensity, everything(), -Index, -`Phospho (STY) Probabilities`, -`Position in peptide`, -`Localization prob`) %>%
      dplyr::filter(Intensity != 0) %>%
      dplyr::mutate(phos_number = gsub(".*___([^_]*)","\\1", Sample)) %>%
      dplyr::mutate(Sample = gsub("(.*CPTAC_CCRCC_P_JHU_[^_]*)___[_0-9]*","\\1", Sample)) %>%
      dplyr::mutate(
        `Phospho (STY) Probabilities` = paste0(
          `Phospho (STY) Probabilities`,
          "_",
          `Position in peptide`,
          "_",
          phos_number
        )
      ) %>% 
      dplyr::filter(phos_number <= max_phos_num & phos_number >= min_phos_num) %>%
      dplyr::left_join(sample_annotation, join_by("Sample"=="maxquant_sample")) %>%
      dplyr::select(Index, `Phospho (STY) Probabilities`, `Localization prob`, caseID, Intensity)
    
    return(df_result)
  }

  start_time <- Sys.time()

  num_cores <- detectCores() - 1
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  cluster_time <- Sys.time()

  chunk_size <- nrow(dataset) %/% num_cores
  data_chunks <- split(dataset, ceiling(seq_along(dataset$Index) / chunk_size))
  chunk_time <- Sys.time()

  parallel_results <- foreach(chunk = data_chunks, .combine = rbind, .packages = "dplyr") %dopar% {
    proceoss_maxquant_phospho_site_data(chunk, 
                                        min_phos_num,
                                        max_phos_num, 
                                        sample_annotation)
  }

  end_time <- Sys.time()

  stopCluster(cl)

  time_diff_seconds <- function(t1, t2) {
    return(as.numeric(difftime(t1, t2, units = "secs")))
  }
  print(paste("Total time:", time_diff_seconds(end_time, start_time)))
  print(paste("Cluster init time:", time_diff_seconds(cluster_time, start_time)))
  print(paste("Chunk time:", time_diff_seconds(chunk_time, cluster_time)))
  print(paste("Processing time:", time_diff_seconds(end_time, chunk_time)))

  return(parallel_results)
}

multi_site_report <- generate_multiSite_in_parallel(dataset = mq_d_flt,
                                                    min_phos_num = 1,
                                                    max_phos_num = 3,
                                                    sample_annotation = sl)
multi_site_matrix <- data.table::dcast(
  data.table::setDT(multi_site_report),
  Index + `Phospho (STY) Probabilities` + `Localization prob` ~ caseID,
  value.var = "Intensity"
)
write.table(multi_site_matrix, file = file.path(outdir, "maxquant_phospho_multi-site_None.tsv"), row.names = F, quote = F, sep = "\t")


# generate single-site report
generate_singleSite_in_parallel <- function(multi_site_matrix,
                                            sample_cols = NULL) {
  
  generate_single_site_matrix <- function(df, sample_cols = NULL) {
    
    collapse_multiSites_to_singleSite <- function(ss_df,
                                                  sample_cols = NULL) {
      ss_df_flt <- ss_df[gsub(".*_([0-9]*)$", "\\1", ss_df$`Phospho (STY) Probabilities`) == "1", ]
      if (nrow(ss_df_flt) > 0) {
        ss_df_int <- ss_df_flt[, sample_cols]
      } else{
        ss_df_int <- ss_df[, sample_cols]
      }
      median_values <- apply(ss_df_int, 2, function(x) median(x, na.rm = TRUE))
      ss_df_collapsed <- data.frame(ss_df[1, setdiff(colnames(ss_df), sample_cols)],
                                    matrix(median_values, nrow = 1))
      colnames(ss_df_collapsed) <- colnames(ss_df)
      return(ss_df_collapsed)
    }
    
    ss_matrix <- df %>%
    dplyr::group_by(Index) %>%
      dplyr::group_modify( ~ collapse_multiSites_to_singleSite(.x, sample_cols = sample_cols))
    
    return(ss_matrix)
  }
  
  
  num_cores <- detectCores() - 1
  start_time <- Sys.time()
  
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  cluster_time <- Sys.time()
  
  single_sites_all <- unique(multi_site_matrix$Index)
  chunk_size <- ceiling(length(single_sites_all) / num_cores)
  split_points <- c(seq(1, length(single_sites_all), chunk_size), 
                    length(single_sites_all))
  
  data_chunks <- list()
  for(i in 2:length(split_points)) {
    prev_point <- ifelse(i==2, split_points[i-1], split_points[i-1]+1)
    post_point <- split_points[i]
    df_splited <- multi_site_matrix %>%
      dplyr::filter(Index %in% single_sites_all[prev_point:post_point]) 
    data_chunks[[i-1]] <- df_splited
  }
  chunk_time <- Sys.time()
  
  parallel_results <- foreach(chunk = data_chunks, .combine = rbind, .packages = "dplyr") %dopar% {
    generate_single_site_matrix(chunk, sample_cols = sample_cols)
  }
  
  end_time <- Sys.time()
  
  stopCluster(cl)
  
  time_diff_seconds <- function(t1, t2) {
    return(as.numeric(difftime(t1, t2, units = "secs")))
  }
  print(paste("Total time:", time_diff_seconds(end_time, start_time)))
  print(paste("Cluster init time:", time_diff_seconds(cluster_time, start_time)))
  print(paste("Chunk time:", time_diff_seconds(chunk_time, cluster_time)))
  print(paste("Processing time:", time_diff_seconds(end_time, chunk_time)))
  
  return(parallel_results)
}


sample_cols <- colnames(multi_site_matrix)[4:ncol(multi_site_matrix)]
single_site_matrix <- generate_singleSite_in_parallel(multi_site_matrix = multi_site_matrix,
                                                      sample_cols = sample_cols) 
write.table(single_site_matrix, file = file.path(outdir, "maxquant_phospho_single-site_None.tsv"), row.names = F, quote = F, sep = "\t")



# do median normalization
median_normalization <- function(data, 
                                 sample_cols = NULL,
                                 log2 = TRUE) {
  data <- as.data.frame(data)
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

single_site_matrix <- single_site_matrix %>%
  dplyr::select(Index, `Phospho (STY) Probabilities`, `Localization prob`, all_of(sl[,"caseID"])) %>%
  dplyr::select(-matches("pool.*"), -matches("^CPT00.*")) 

ss_MD_matrix <- median_normalization(single_site_matrix, 
                                     sample_cols = colnames(single_site_matrix)[4:ncol(single_site_matrix)],
                                     log2 = TRUE)
write.table(ss_MD_matrix, file = file.path(outdir, "maxquant_phospho_single-site_MD.tsv"), row.names = F, quote = F, sep = "\t")


multi_site_matrix <- multi_site_matrix %>%
  dplyr::select(Index, `Phospho (STY) Probabilities`, `Localization prob`, all_of(sl[,"caseID"])) %>%
  dplyr::select(-matches("pool.*"), -matches("^CPT00.*")) 

ms_MD_matrix <- median_normalization(multi_site_matrix, 
                                     sample_cols = colnames(multi_site_matrix)[4:ncol(multi_site_matrix)],
                                     log2 = TRUE)
write.table(ms_MD_matrix, file = file.path(outdir, "maxquant_phospho_multi-site_MD.tsv"), row.names = F, quote = F, sep = "\t")




































