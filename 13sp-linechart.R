rm(list = ls())
library(tidyverse)
library(ggplot2)


outdir <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/13sp"
if(!dir.exists(outdir)) dir.create(outdir, recursive = T)

ms_level <- "ms2"
combined_ratio_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/13sp/13sp-ms2.tsv"
# combined_ratio_file <- "Z:/yufe/share/for_Alexey/TMT-Integrator_paper/Figures/13sp/13sp-ms3.tsv"


#-----
# Function for counting vaild values, calculating SD and SE
#-----
summarySE <- function(data = NULL,
                      measurevar,
                      groupvars = NULL,
                      na.rm = FALSE,
                      conf.interval = .95,
                      .drop = TRUE) {
  library(plyr)
  
  # New version of length which can handle NA's: if na.rm==T, don't count them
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
  
  # Rename the "median" column
  datac <- rename(datac, c("median" = measurevar))
  
  datac$se <- datac$sd / sqrt(datac$N)  # Calculate standard error of the median
  
  # Confidence interval multiplier for standard error
  # Calculate t-statistic for confidence interval:
  # e.g., if conf.interval is .95, use .975 (above/below), and use df=N-1
  ciMult <- qt(conf.interval / 2 + .5, datac$N - 1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}


#-----
# Reshape and filter the ratio data
#-----
df <- read.table(combined_ratio_file, header=T, sep="\t", fill = TRUE, stringsAsFactors = F, check.names = F)
rownames(df) <- df[,1]
df <- df[,-1] 

mdf <- rbind(cbind(df[,1],"Tr",df[,2]),
             cbind(df[,1],"Tw",df[,3]), 
             cbind(df[,1],"P",df[,4]),
             cbind(df[,1],"Mr",df[,5]),
             cbind(df[,1],"Mw",df[,6]))
colnames(mdf) <- c("Theoretical","Category", "Ratios")

mdf <- as.data.frame(mdf)
mdf$Ratios <- as.numeric(as.character(mdf$Ratios))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Ratios", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=5 & Theoretical>='1')


#-----
# Plot figure
#-----
pd <- position_dodge(0.1) # move them .05 to the left and right
ggplot(tgc, aes(x=Theoretical, y=Ratios, colour=Category)) + 
  geom_abline(intercept = 0, slope = 1, color="black", linetype="dashed", size=0.5) +
  geom_line(position=pd, size=1.5, aes(linetype=Category)) +
  geom_point(position=pd, size=2, shape=21, fill="white")+
  annotate("text", 
           x = 5, y = 38, 
           label = toupper(ms_level), 
           color = "black", size = 4) +
  scale_linetype_manual(values=c("solid", "solid","solid","solid", "solid"))+
  scale_color_manual(values=c("Mr"="lightblue","Mw"="blue","P"="green3","Tr"="pink","Tw"="red"))+
  xlab("Theoretical Ratios") +
  ylab("Median Observed Ratio") + 
  xlim(0, 41) +
  ylim(0, 41) +
  theme(
    panel.background = element_rect(fill = 'white', color = 'grey'), 
    text = element_text(size=10),
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    axis.ticks = element_line(linewidth = 0.5)
  ) +
  coord_fixed(ratio = 1) 

if(ms_level=="ms3") {
  ggsave(filename = file.path(outdir, "13sp_ms3_linechart.pdf"), width = 4, height = 3, units = "in")
} else {
  ggsave(filename = file.path(outdir, "13sp_ms2_linechart.pdf"), width = 4, height = 3, units = "in")
}






