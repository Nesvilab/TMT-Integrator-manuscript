rm(list=ls())
library(tidyverse)
library(data.table)
library(doParallel)
library(VennDiagram)
library(ggplot2)
library(ggpubr)



outdir <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/ccRcc_phospho"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)

# mq_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper_Hui-Yin/ccRCC/p/original/maxquant/Phospho (STY)Sites.txt"
mq_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/p/maxquant-reference-channel-ratio_old/txt/Phospho (STY)Sites.txt"
tmti_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/ccRCC/Results_ccRCC_Discovery_Phospho_forTMTIpaper/tmt-report/ratio_single-site_MD.tsv"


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
      # dplyr::filter(`Localization prob` > .75) %>%
      dplyr::select(Index, `Phospho (STY) Probabilities`, `Position in peptide`, matches("corrected.*[[:alpha:]].*\\_{3}[[:digit:]]$")) %>%
      tidyr::gather(Sample, Intensity, everything(), -Index, -`Phospho (STY) Probabilities`, -`Position in peptide`) %>%
      dplyr::filter(Intensity != 0) %>%
      # tidyr::separate(Sample, into = c("Sample", "Number of Phospho (STY)"), sep = "___") %>%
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
      # dplyr::left_join(sample_annotation, join_by("Sample"=="maxquant_sample")) %>%
      dplyr::inner_join(sample_annotation, join_by("Sample"=="maxquant_sample")) %>%
      dplyr::select(Index, `Phospho (STY) Probabilities`, caseID, Intensity)
    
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
  Index + `Phospho (STY) Probabilities` ~ caseID,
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


sample_cols <- colnames(multi_site_matrix)[3:ncol(multi_site_matrix)]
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
  dplyr::select(Index, `Phospho (STY) Probabilities`, all_of(sl[sl$plex<=20,"caseID"])) %>%
  dplyr::select(-matches("pool.*"), -matches("^CPT00.*")) 

ss_MD_matrix <- median_normalization(single_site_matrix, 
                                     sample_cols = colnames(single_site_matrix)[3:ncol(single_site_matrix)],
                                     log2 = TRUE)
write.table(ss_MD_matrix, file = file.path(outdir, "maxquant_phospho_single-site_MD.tsv"), row.names = F, quote = F, sep = "\t")


multi_site_matrix <- multi_site_matrix %>%
  dplyr::select(Index, `Phospho (STY) Probabilities`, all_of(sl[sl$plex<=20,"caseID"])) %>%
  dplyr::select(-matches("pool.*"), -matches("^CPT00.*")) 

ms_MD_matrix <- median_normalization(multi_site_matrix, 
                                     sample_cols = colnames(multi_site_matrix)[3:ncol(multi_site_matrix)],
                                     log2 = TRUE)
write.table(ms_MD_matrix, file = file.path(outdir, "maxquant_phospho_multi-site_MD.tsv"), row.names = F, quote = F, sep = "\t")



# ------
# Process FragPipe ratio_single-site_MD.tsv
# ------
fp_d <- fread(tmti_file, stringsAsFactors = F, check.names = F, data.table = F)
sl_common <- sl[(sl$prot_aliquot %in% colnames(fp_d)) & (sl$caseID %in% colnames(ss_MD_matrix)),]
  
fp_d_flt <- fp_d %>%
  dplyr::select(Index,Gene,all_of(sl_common$prot_aliquot)) 
colnames(fp_d_flt)[3:ncol(fp_d_flt)] <- sl_common[match(colnames(fp_d_flt)[3:ncol(fp_d_flt)], sl_common$prot_aliquot), "caseID"]
# reverse log2 transform to keep consistency with maxquant matrix for CV and R2 calculation
fp_d_flt[3:ncol(fp_d_flt)] <- apply(fp_d_flt[3:ncol(fp_d_flt)], c(1,2), function(x) 2^x)



# ------
# Plot venndiagram for single-site overlap
# ------
md_ssites <- unique(sapply(ss_MD_matrix$Index, function(idx) {
  paste0(unlist(strsplit(idx, split="~"))[c(1,3)], collapse="_")
}))

md_msites <- unique(sapply(ms_MD_matrix$Index, function(idx) {
  paste0(unlist(strsplit(idx, split="~"))[c(1,3)], collapse="_")
}))

dlist <- list("FragPipe"=fp_d_flt$Index, "MaxQuant"=md_msites)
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

png(filename = file.path(outdir, "ccRcc_phos_single-site_venn.png"), height = 4, width = 4, res = 300, units = "in")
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

nci7_runs <- colnames(fp_d_flt)[grepl("NCI7",colnames(fp_d_flt))]
qc_runs <- colnames(fp_d_flt)[grepl("QC",colnames(fp_d_flt))]


# R2 boxplot for NCI7 runs
mq_nci_r2 <- calc_r_squared(ss_MD_matrix[, nci7_runs])
tmti_nci_r2 <- calc_r_squared(fp_d_flt[, nci7_runs])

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
  theme_bw() +
  theme(legend.position = "none",
        text = element_text(size = 10))


# R2 boxplot for QC runs
mq_qc_r2 <- calc_r_squared(ss_MD_matrix[, qc_runs])
tmti_qc_r2 <- calc_r_squared(fp_d_flt[, qc_runs])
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
    label = paste0("R2 = ", annot_df$median_r2[1], "\nn = ", length(unique(qc_r2$pair)))
    # label = paste0(sprintf("R^2 = "), annot_df$median_r2[1], "\nn = ", length(unique(qc_r2$pair)))
    # label = expression(paste("R"^2, " = ", annot_df$median_r2[1], "\nn = ", length(unique(qc_r2$pair))))
  ) +
  annotate(
    "text",
    x = annot_df$Category[2],
    y = annot_df$median_r2[2],
    label = paste0("R^2 = ", annot_df$median_r2[2], "\nn = ", length(unique(qc_r2$pair)))
  ) +
  labs(x = "QC") +
  coord_cartesian(ylim = c(NA, 1)) +
  theme_bw() +
  theme(legend.position = "none",
        text = element_text(size = 10))


ggpubr::ggarrange(plotlist = list("NCI" = p1, "QC" = p2), nrow = 1, align = "h")
ggsave(filename = file.path(outdir, "ccRcc_single-site_r2_boxplot.pdf"), height = 4, width = 5, units = "in")
ggsave(filename = file.path(outdir, "ccRcc_single-site_r2_boxplot.png"), height = 3, width = 4, units = "in", dpi = 300)



# ------
# Plot the increase of single-site number varying CVs
# ------
rownames(ss_MD_matrix) <- ss_MD_matrix$Index
mq_qc <- ss_MD_matrix[(length(qc_runs) - rowSums(is.na(ss_MD_matrix[, qc_runs]))) > 1,qc_runs]
mq_nci <- ss_MD_matrix[(length(nci7_runs) - rowSums(is.na(ss_MD_matrix[, nci7_runs]))) > 1,nci7_runs]

mq_qc_cvs <- do.call(rbind, lapply(1:nrow(mq_qc), function(i) {
  data <- as.numeric(mq_qc[i,])
  cv_value <- (sd(data, na.rm = TRUE) / mean(data, na.rm = TRUE)) 
  return(data.frame("Index"=rownames(mq_qc)[i],
                    "CV"=cv_value))
}))
mq_qc_cvs <- mq_qc_cvs %>%
  dplyr::arrange(CV) %>%
  dplyr::mutate(accum_number = 1:nrow(mq_qc_cvs)) %>%
  dplyr::mutate(ratio = accum_number/nrow(mq_qc_cvs)) %>%
  dplyr::mutate(tool = "MaxQuant") 

mq_nci_cvs <- do.call(rbind, lapply(1:nrow(mq_nci), function(i) {
  data <- as.numeric(mq_nci[i,])
  cv_value <- (sd(data, na.rm = TRUE) / mean(data, na.rm = TRUE)) 
  return(data.frame("Index"=rownames(mq_nci)[i],
                    "CV"=cv_value))
}))
mq_nci_cvs <- mq_nci_cvs %>%
  dplyr::arrange(CV) %>%
  dplyr::mutate(accum_number = 1:nrow(mq_nci_cvs)) %>%
  dplyr::mutate(ratio = accum_number/nrow(mq_nci_cvs)) %>%
  dplyr::mutate(tool = "MaxQuant")


rownames(fp_d_flt) <- fp_d_flt$Index
fp_qc <- fp_d_flt[(length(qc_runs) - rowSums(is.na(fp_d_flt[, qc_runs]))) > 1,qc_runs]
fp_nci <- fp_d_flt[(length(nci7_runs) - rowSums(is.na(fp_d_flt[, nci7_runs]))) > 1,nci7_runs]

fp_qc_cvs <- do.call(rbind, lapply(1:nrow(fp_qc), function(i) {
  data <- as.numeric(fp_qc[i,])
  cv_value <- (sd(data, na.rm = TRUE) / mean(data, na.rm = TRUE)) 
  return(data.frame("Index"=rownames(fp_qc)[i],
                    "CV"=cv_value))
}))
fp_qc_cvs <- fp_qc_cvs %>%
  dplyr::arrange(CV) %>%
  dplyr::mutate(accum_number = 1:nrow(fp_qc_cvs)) %>%
  dplyr::mutate(ratio = accum_number/nrow(fp_qc_cvs)) %>%
  dplyr::mutate(tool = "FragPipe")

fp_nci_cvs <- do.call(rbind, lapply(1:nrow(fp_nci), function(i) {
  data <- as.numeric(fp_nci[i,])
  cv_value <- (sd(data, na.rm = TRUE) / mean(data, na.rm = TRUE)) 
  return(data.frame("Index"=rownames(fp_nci)[i],
                    "CV"=cv_value))
}))
fp_nci_cvs <- fp_nci_cvs %>%
  dplyr::arrange(CV) %>%
  dplyr::mutate(accum_number = 1:nrow(fp_nci_cvs)) %>%
  dplyr::mutate(ratio = accum_number/nrow(fp_nci_cvs)) %>%
  dplyr::mutate(tool = "FragPipe")



qc_cvs <- rbind(fp_qc_cvs, mq_qc_cvs)
ggplot(qc_cvs, aes(x=CV, y=accum_number, color=tool)) +
  geom_line(linewidth=1.5) +
  labs(x="CV of QC", y="Number of single-sites") +
  theme_bw() +
  theme(
    text = element_text(size = 10),
    legend.position = c(0.85,0.3)
  )
ggsave(filename = file.path(outdir, "ccRcc_single-site_QC_CV_linechart.pdf"), height = 2, width = 4, units = "in")
ggsave(filename = file.path(outdir, "ccRcc_single-site_QC_CV_linechart.png"), height = 2, width = 4, units = "in", dpi = 300)


nci_cvs <- rbind(fp_nci_cvs, mq_nci_cvs)
ggplot(nci_cvs, aes(x=CV, y=accum_number, color=tool)) +
  geom_line(linewidth=1.5) +
  labs(x="CV of NCI", y="Number of single-sites") +
  theme_bw() +
  theme(
    text = element_text(size = 10),
    legend.position = c(0.85,0.3)
  )
ggsave(filename = file.path(outdir, "ccRcc_single-site_NCI_CV_linechart.pdf"), height = 2, width = 4, units = "in")
ggsave(filename = file.path(outdir, "ccRcc_single-site_NCI_CV_linechart.png"), height = 2, width = 4, units = "in", dpi = 300)



# ------
# Plot SNR boxplot
# ------
calc_SNR <- function(df) {
  apply(cbind(t(scale(t(df[, grep('NCI', colnames(df))]), scale = FALSE)),
              t(scale(t(df[, grep('QC', colnames(df))]), scale = FALSE))), 
        1, 
        sd, na.rm = TRUE) /
    apply(df[, grep('^C3', colnames(df))], 1, sd, na.rm = TRUE)
}


fp_SNR_values <- calc_SNR(fp_d_flt)
mq_SNR_values <- calc_SNR(ss_MD_matrix)

ss_snr_df <- rbind(
  data.frame(
    "tool" = "MaxQuant",
    "level" = "single-site",
    "SNR" = mq_SNR_values,
    row.names = NULL
  ),
  data.frame(
    "tool" = "FragPipe",
    "level" = "single-site",
    "SNR" = fp_SNR_values,
    row.names = NULL
  )
) 
ss_snr_df <- na.omit(ss_snr_df)

ggplot(ss_snr_df, aes(x=level, y=SNR, fill=tool)) +
  geom_boxplot() +
  ylim(0,1)





















