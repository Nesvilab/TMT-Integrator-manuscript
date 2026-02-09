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
library(dplyr)
library(tidyr)
library(data.table)
library(tidyverse)
library(scales)
library(corrplot)



outdir <- "Z:/dengya/projects/tmt-integrator/Figures/ccRcc_proteome"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)



# ------
# FragPipe
# ------
# running on Windows desktop  
fp_rumtime_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/Runtime/FragPipe_windows_log_2025-08-13_07-30-13.txt"
last_line <- tail(readLines(fp_rumtime_file), 1)
cat(last_line, "\n")
fp_rt_mtime <- as.numeric(gsub(".*ALL JOBS DONE IN ([0-9\\.]+) MINUTES.*","\\1",last_line)) # 912.7 minutes


# running on linux
fp_linux_rumtime_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/Runtime/FragPipe_linux_log.txt"
last_line <- tail(readLines(fp_linux_rumtime_file), 1)
cat(last_line, "\n")
fp_linux_rt_mtime <- as.numeric(gsub(".*ALL JOBS DONE IN ([0-9\\.]+) MINUTES.*","\\1",last_line)) # 457.1 minutes



# ------
# MaxQuant
# ------
# # running on Windows desktop 
# mq_runtime_file <- "G:/data/CCRCC_Proteome/01CPTAC_CCRCC_W_JHU_20171007/combined/proc/#runningTimes.txt"
# mq_rt <- read.delim(mq_runtime_file, check.names = F) # 11776.54 minutes
# mq_rt_mtime <- mq_rt %>%
#   dplyr::pull(`Running time [min]`) %>%
#   sum()


# running on linux
mq_runtime_file <- "Z:/dengya/projects/tmt-integrator/tmt-integrator_paper_zenodo/Runtime/MaxQuant_linux_#runningTimes.txt"
mq_linux_rt <- read.delim(mq_runtime_file, check.names = F) # 2645.191 minutes
mq_linux_rt_mtime <- mq_linux_rt %>%
  dplyr::pull(`Running time [min]`) %>%
  sum()




rt_df <- rbind(
  tibble(
    "category" = "FragPipe",
    "runtime in minutes" = fp_rt_mtime,
    "system" = "Windows desktop",
    "computer" = "Intel Xeon W-2235 CPU (3.80 GHz, 6 physical cores, 12 threads) and 128 GB RAM"
  ),
  tibble(
    "category" = "FragPipe",
    "runtime in minutes" = fp_linux_rt_mtime,
    "system" = "Linux server",
    "computer" = "Intel Xeon Gold 6354 CPU (3.00GHz, 36 physical cores, 72 threads) and 755 GB RAM"
  ),
  # tibble(
  #   "category" = "MaxQuant",
  #   "runtime in minutes" = mq_rt_mtime,
  #   "system" = "Windows desktop",
  #   "computer" = "Intel Xeon W-2235 CPU (3.80 GHz, 6 physical cores, 12 threads) and 128 GB RAM"
  # ),
  tibble(
    "category" = "MaxQuant",
    "runtime in minutes" = mq_linux_rt_mtime,
    "system" = "Linux server",
    "computer" = "Intel Xeon Gold 6354 CPU (3.00GHz, 36 physical cores, 72 threads) and 755 GB RAM"
  )
)

rt_df$computer <- factor(rt_df$computer, 
                         levels = c("Intel Xeon W-2235 CPU (3.80 GHz, 6 physical cores, 12 threads) and 128 GB RAM",
                                    "Intel Xeon Gold 6354 CPU (3.00GHz, 36 physical cores, 72 threads) and 755 GB RAM"))



ggplot(rt_df, aes(x=category, y=`runtime in minutes`/60, fill=computer)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.92)) +
  geom_text(aes(label=paste0(round(`runtime in minutes`/60,2), " h")), position = position_dodge(width = 0.92)) +
  labs(y="Runtime (hours)") +
  theme_bw() +
  theme(
    legend.position = "top",
    legend.justification = "left",
    axis.text = element_text(color="black"),
    legend.title = element_text(size = 8),    
    legend.text  = element_text(size = 6),    
    legend.key.size = unit(3, "mm"),         
    legend.spacing.x = unit(0.1, "cm"),      
    legend.spacing.y = unit(0.1, "cm"),
    axis.title.x = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 2))

ggsave(filename = file.path(outdir, "runtime_ccrcc_hour.png"), width = 5, height = 5, dpi = 300, units = "in")
ggsave(filename = file.path(outdir, "runtime_ccrcc_hour.pdf"), width = 5, height = 5, units = "in")




























