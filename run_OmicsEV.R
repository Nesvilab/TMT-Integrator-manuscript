if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
install.packages("remotes")
BiocManager::install("theislab/kBET")
BiocManager::install("faahKO")
BiocManager::install("wenbostar/metaX")
BiocManager::install("bzhanglab/NetSAM")
BiocManager::install("bzhanglab/OmicsEV")


.libPaths()
remove.packages("C:/Users/User/Documents/R/win-library/4.0/backports")


#------------------------------------ Run OmicsEV

library(OmicsEV)
run_omics_evaluation(data_dir = "Z:\\OmicsEV\\data",
                     x2="Z:\\OmicsEV\\rna.tsv",
                     sample_list = "Z:\\OmicsEV\\sample_list.tsv",
                     cpu=0,
                     n_repeats_for_ml=3,
                     data_type="gene",
                     use_existing_data=FALSE,
                     snr_qc_sample=NULL,
                     class_for_cor="Tumor",
                     method_for_fun="co",
                     snr_bio_sample=c("Tumor","Normal"),
                     class_for_ml=c("Normal","Tumor"),
                     class_for_fun="Tumor",
                     x2_label="RNA",
                     add_x2=TRUE)
