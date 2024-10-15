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
ms2_tmti_ratio_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/FragPipe/Results_MS2_mzML/tmt-report-default/ratio_gene_MD.tsv"
ms2_tmti_weighted_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/FragPipe/Results_MS2_mzML/tmt-report-weighted/ratio_gene_MD.tsv"

ms3_tmti_ratio_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/FragPipe/Results_MS3_mzML/tmt-report-default/ratio_gene_MD.tsv"
ms3_tmti_weighted_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/PXD005486/FragPipe/Results_MS3_mzML/tmt-report-weighted/ratio_gene_MD.tsv"


filelist <- list(
  "MS2" = c("FragPipe" = ms2_tmti_ratio_file, "FragPipe-wt" = ms2_tmti_weighted_file),
  "MS3" = c("FragPipe" = ms3_tmti_ratio_file, "FragPipe-wt" = ms3_tmti_weighted_file)
)



# ------
# Prepare the theoretical E. coli protein ratios between each paired channels
# ------
# Obtain from table 1 in the paper https://pubs.acs.org/doi/10.1021/acs.jproteome.6b01050
spikedin_proteins <- c("ENO1","ARG1","FABP4","PTGES3","KPNA2",
                       "LASP1","HDAC3","KCNIP3","OTUB1","GABARAPL1",
                       "GAS7","EZR","ALB") #"Albumin"
channels <- c("126","127N","127C","128N","128C","129N","129C","130N","130C","131N")
combn_plans <- combn(channels, 2)
ecoli_ratios <- sapply(1:ncol(combn_plans), function(i) {
  pair <- paste0(combn_plans[,i], collapse = "/")
  return(pair)
})


colors <- hue_pal()(5)
color_plan <- c("FragPipe"=colors[3],"FragPipe-wr"=colors[4])
new_labels <- c('FragPipe' = 'FragPipe', 'FragPipe-wr' = 'FragPipe-wr')  


dlist <- list()
for(ms_level in names(filelist)) {
  print(paste0("working on ", ms_level))
  tmti_ratio_file <- filelist[[ms_level]]["FragPipe"]
  tmti_weighted_file <- filelist[[ms_level]]["FragPipe-wt"]

  # ------
  # Process FragPipe-ratio
  # ------
  tmti_r_MD <- fread(tmti_ratio_file, stringsAsFactors = F, data.table = F)
  tmti_r_flt_MD <- tmti_r_MD %>%
    dplyr::rename(ID = "Index") %>%
    dplyr::filter(!(ID %in% spikedin_proteins)) %>%
    dplyr::select(ID, all_of(channels)) %>%
    as.data.frame()
  # reverse log2
  tmti_r_flt_MD[,channels] <- apply(tmti_r_flt_MD[,channels], c(1,2), function(x) 2^x)

  temp_data <- tmti_r_flt_MD
  ecoli_ratios_df <- do.call(rbind, lapply(1:nrow(temp_data), function(i) {
      gene_i <- temp_data$ID[i]
      calc_ratio <- do.call(rbind, lapply(ecoli_ratios, function(r) {
        ratios <- unlist(strsplit(r, "/"))
        if (!any(is.na(temp_data[i, ratios]))) {
          return(
            data.frame(
              "ID" = gene_i,
              "Ratio" = r,
              "Theoretical" = temp_data[i, ratios[1]] / temp_data[i, ratios[2]],
              "Category" = "FragPipe"
            )
          )
        }
      }))
      return(calc_ratio)
    }))
  
  # ------
  # Process FragPipe-weighted
  # ------
  tmti_wr_MD <- fread(tmti_weighted_file, stringsAsFactors = F, data.table = F)
  tmti_wr_flt_MD <- tmti_wr_MD %>%
    dplyr::rename(ID = "Index") %>%
    dplyr::select(ID, all_of(channels)) %>%
    as.data.frame()
  # reverse log2
  tmti_wr_flt_MD[,channels] <- apply(tmti_wr_flt_MD[,channels], c(1,2), function(x) 2^x)

  temp_data <- tmti_wr_flt_MD
  ecoli_ratios_df <- rbind(ecoli_ratios_df, do.call(rbind, lapply(1:nrow(temp_data), function(i) {
      gene_i <- temp_data$ID[i]
      calc_ratio <- do.call(rbind, lapply(ecoli_ratios, function(r) {
        ratios <- unlist(strsplit(r, "/"))
        if (!any(is.na(temp_data[i, ratios]))) {
          return(
            data.frame(
              "ID" = gene_i,
              "Ratio" = r,
              "Theoretical" = temp_data[i, ratios[1]] / temp_data[i, ratios[2]],
              "Category" = "FragPipe-wr"
            )
          )
        }
      }))
      return(calc_ratio)
    })))
  
  
  # ------
  # Plot main figure: original protein ratio scale without outliers
  # ------
  theme_set(theme_bw(12))
  ggplot(ecoli_ratios_df, aes(x=Category, y=Theoretical, fill=Category)) +
    stat_boxplot(geom ='errorbar', width = 0.4, linewidth = 0.5) +
    geom_boxplot(outlier.shape = NA) +
    ylim(0.7,1.3) +
    scale_x_discrete(labels = new_labels) +
    scale_fill_manual(values = color_plan) +
    labs(x="",y="Protein ratios",title = paste0("E. coli proteins (",toupper(ms_level), ")")) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      axis.ticks = element_line(linewidth = 0.2)
    )     
  ggsave(filename = file.path(outdir, paste0("ecoli_",ms_level, "_boxplot.pdf")), width = 4, height = 4, units = "in")
  ggsave(filename = file.path(outdir, paste0("ecoli_",ms_level, "_boxplot.png")), width = 4, height = 4, units = "in", dpi = 300)
  
  
  # ------
  # Plot suppl figure: log2(protein ratio) scale to show all outliers
  # ------
  ecoli_ratios_df <- ecoli_ratios_df %>% 
    group_by(Category) %>% 
    mutate(outlier.high = Theoretical > quantile(Theoretical, .75) + 1.50*IQR(Theoretical),
           outlier.low = Theoretical < quantile(Theoretical, .25) - 1.50*IQR(Theoretical))
  
  ecoli_ratios_df$outlier.color <- NA
  ecoli_ratios_df$outlier.color[ecoli_ratios_df$outlier.high | ecoli_ratios_df$outlier.low] <- "black"
  
  ggplot(ecoli_ratios_df, aes(x=Category, y=log2(Theoretical), fill=Category)) + 
    geom_boxplot(outlier.shape = NA, linewidth=0.25, width = 0.6, fatten = 1)  + 
    geom_jitter(color = ecoli_ratios_df$outlier.color, width = 0.3, size=0.2) + # NA not plotted 
    scale_x_discrete(labels = new_labels) +
    scale_fill_manual(values = color_plan) +
    labs(x="",y="log2(Protein ratios)",title = paste0("E. coli proteins (",toupper(ms_level), ")")) +
    theme(
      legend.position = "none",
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      axis.ticks = element_line(linewidth = 0.2)
    )    
  
  ggsave(filename = file.path(outdir, paste0("ecoli_",ms_level, "_outlier_boxplot.pdf")), width = 3, height = 6, units = "in")
  ggsave(filename = file.path(outdir, paste0("ecoli_",ms_level, "_outlier_boxplot.png")), width = 3, height = 6, units = "in", dpi = 300)
  
  
  dlist[[ms_level]] <- ecoli_ratios_df
  write.table(ecoli_ratios_df, file = file.path(outdir, paste0("ecoli_",ms_level,"_prot_ratios.tsv")),
              sep = "\t", row.names = F, quote = F)
  
}


ms_level <- "MS3"
ecoli_ratios_df <-   dlist[[ms_level]]


ggplot(ecoli_ratios_df, aes(x=Category, y=log2(Theoretical), fill=Category)) + 
  geom_boxplot(outlier.shape = NA, linewidth=0.25, width = 0.6, fatten = 1)  + 
  geom_jitter(color = ecoli_ratios_df$outlier.color, width = 0.3, size=0.2) + # NA not plotted 
  scale_x_discrete(labels = new_labels) +
  scale_fill_manual(values = color_plan) +
  labs(x="",y="log2(Protein ratios)",title = paste0("E. coli proteins (",toupper(ms_level), ")")) +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    axis.ticks = element_line(linewidth = 0.2)
  )    

ggsave(filename = file.path(outdir, paste0("ecoli_",ms_level, "_outlier_boxplot.pdf")), width = 3, height = 6, units = "in")
ggsave(filename = file.path(outdir, paste0("ecoli_",ms_level, "_outlier_boxplot.png")), width = 3, height = 6, units = "in", dpi = 300)



















