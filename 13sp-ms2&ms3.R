

library(ggplot2)

#-------------------------------------------------------------------------------------------------function
summarySE <- function(data=NULL, measurevar, groupvars=NULL, na.rm=FALSE,
                      conf.interval=.95, .drop=TRUE) {
  library(plyr)
  
  # New version of length which can handle NA's: if na.rm==T, don't count them
  length2 <- function (x, na.rm=FALSE) {
    if (na.rm) sum(!is.na(x))
    else       length(x)
  }
  
  # This does the summary. For each group's data frame, return a vector with
  # N, median, and sd
  datac <- ddply(data, groupvars, .drop=.drop,
                 .fun = function(xx, col) {
                   c(N    = length2(xx[[col]], na.rm=na.rm),
                     median = median   (xx[[col]], na.rm=na.rm),
                     sd   = sd     (xx[[col]], na.rm=na.rm)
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
  ciMult <- qt(conf.interval/2 + .5, datac$N-1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}




#---------------------------------------TMT-Integrator

df2 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms2\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df2) <- df2[,1]
df2 <- df2[,-1] 

df3 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df3) <- df3[,1]
df3 <- df3[,-1] 

mdf <- rbind(cbind(df2[,1],"MS2",df2[,3]),cbind(df3[,1],"MS3",df3[,3]))
colnames(mdf) <- c("Theoretical","Category", "Ratios")






#------abn-gene- MS2 vs. MS3
mdf <- as.data.frame(mdf)
mdf$Ratios <- as.numeric(as.character(mdf$Ratios))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Ratios", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=5&Theoretical!='0')

pd <- position_dodge(0.1) # move them .05 to the left and right
ggplot(tgc, aes(x=Theoretical, y=Ratios, colour=Category)) + 
  geom_errorbar(aes(ymin=Ratios-se, ymax=Ratios+se), width=.1, position=pd) +
  geom_line(position=pd) +
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", size=1) +
  geom_point(position=pd, size=3, shape=21, fill="white")+
  xlab("Theoretical Ratios") +
  ylab("Observed Ratios (MD)") + 
  ylim(0,40) +
  scale_colour_hue(name="", breaks=c("MS2", "MS3"), labels=c("MS2", "MS3"),l=40) +
  theme_bw()





#---------------------------------------PSM

df2 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms2\\13sp-PSM.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df2) <- df2[,1]
df2 <- df2[,-1] 

df3 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\13sp-PSM.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df3) <- df3[,1]
df3 <- df3[,-1] 

mdf <- rbind(cbind(df2[,2],"MS2",df2[,3]),cbind(df3[,2],"MS3",df3[,3]))
colnames(mdf) <- c("Theoretical","Category", "Ratios")


#------abn-gene- MS2 vs. MS3
mdf <- as.data.frame(mdf)
mdf$Ratios <- as.numeric(as.character(mdf$Ratios))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Ratios", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=1000&Theoretical!='0')

pd <- position_dodge(0.1) # move them .05 to the left and right
ggplot(tgc, aes(x=Theoretical, y=Ratios, colour=Category)) + 
  geom_errorbar(aes(ymin=Ratios-se, ymax=Ratios+se), width=.1, position=pd) +
  geom_line(position=pd) +
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", size=1) +
  geom_point(position=pd, size=3, shape=21, fill="white")+
  xlab("Theoretical Ratios") +
  ylab("Observed Ratios (MD)") + 
  ylim(0,40) +
  scale_colour_hue(name="", breaks=c("MS2", "MS3"), labels=c("MS2", "MS3"),l=40) +
  theme_bw()



#---------------------------------------MaxQuant-None

df2 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\MaxQuant-ms2-none\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df2) <- df2[,1]
df2 <- df2[,-1] 

df3 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\MaxQuant-ms3-none\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df3) <- df3[,1]
df3 <- df3[,-1] 

mdf <- rbind(cbind(df2[,1],"MS2",df2[,2]),cbind(df3[,1],"MS3",df3[,2]))
colnames(mdf) <- c("Theoretical","Category", "Ratios")


#------abn-gene- MS2 vs. MS3
mdf <- as.data.frame(mdf)
mdf$Ratios <- as.numeric(as.character(mdf$Ratios))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Ratios", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=5&Theoretical!='0')

pd <- position_dodge(0.1) # move them .05 to the left and right
ggplot(tgc, aes(x=Theoretical, y=Ratios, colour=Category)) + 
  geom_errorbar(aes(ymin=Ratios-se, ymax=Ratios+se), width=.1, position=pd) +
  geom_line(position=pd) +
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", size=1) +
  geom_point(position=pd, size=3, shape=21, fill="white")+
  xlab("Theoretical Ratios") +
  ylab("Observed Ratios (MD)") + 
  #ylim(0,40) +
  scale_colour_hue(name="", breaks=c("MS2", "MS3"), labels=c("MS2", "MS3"),l=40) +
  theme_bw()



#---------------------------------------MaxQuant-None vs. TMT-Integrator

library(tidyverse)

df2 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-gene-ms2-TMP-ratio.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df2) <- df2[,1]
df2 <- df2[,-1] 


df3 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-gene-ms3-TMP-ratio.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df3) <- df3[,1]
df3 <- df3[,-1] 


#ProtNomr=MD
mdf <- rbind(cbind(df2[,1],"T-MS2",df2[,3]),cbind(df3[,1],"T-MS3",df3[,3]), 
             cbind(df2[,1],"M-MS2",df2[,7]),cbind(df3[,1],"M-MS3",df3[,7]),
             cbind(df2[,1],"P-MS2",df2[,9]),cbind(df3[,1],"P-MS3",df3[,9]))
colnames(mdf) <- c("Theoretical","Category", "Ratios")


#------abn-gene- MS2 vs. MS3
mdf <- as.data.frame(mdf)
mdf$Ratios <- as.numeric(as.character(mdf$Ratios))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Ratios", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=5&Theoretical!='0')

pd <- position_dodge(0.1) # move them .05 to the left and right
ggplot(tgc, aes(x=Theoretical, y=Ratios, colour=Category)) + 
  geom_errorbar(aes(ymin=Ratios-se, ymax=Ratios+se), width=.1, position=pd) +
  geom_line(position=pd) +
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", size=1) +
  geom_point(position=pd, size=3, shape=21, fill="white")+
  scale_colour_manual(values=c("lightblue","blue","pink","red", "lightgreen", "green"))+
  xlab("Theoretical Ratios") +
  ylab("Observed Ratios") + 
  #ylim(0,40) +
  #scale_colour_hue(name="", breaks=c("TMT-I-MS2", "TMT-I-MS3", "MaxQuant-MS2", "MaxQuant-MS3"), labels=c("TMT-I-MS2", "TMT-I-MS3", "MaxQuant-MS2", "MaxQuant-MS3"),l=40) +
  theme_bw()



#--------------------------------------- TMT-Integrator(MD)/MaxQuant(MD)/PD(MD)

tf2 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms2\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(tf2) <- tf2[,1]
tf2 <- tf2[,-1] 

tf3 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(tf3) <- tf3[,1]
tf3 <- tf3[,-1] 

mf2 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\MaxQuant-ms2-ratio\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(mf2) <- mf2[,1]
mf2 <- mf2[,-1] 

mf3 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\MaxQuant-ms3-ratio\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(mf3) <- mf3[,1]
mf3 <- mf3[,-1] 

pf2 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\PD-ms2\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(pf2) <- pf2[,1]
pf2 <- pf2[,-1] 

pf3 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\PD-ms3\\13sp-gene.tsv"), header=T, sep="\t", fill = TRUE)
rownames(pf3) <- pf3[,1]
pf3 <- pf3[,-1] 


#ProtNorm=None
mdf <- rbind(cbind(tf2[,1],"TMT-Integrator-MS2",tf2[,7]),cbind(tf3[,1],"TMT-Integrator-MS3",tf3[,7]), cbind(mf2[,1],"MaxQuant-MS2",mf2[,3]),cbind(mf3[,1],"MaxQuant-MS3",mf3[,3]),
             cbind(pf2[,1],"PD-MS2",pf2[,3]),cbind(pf3[,1],"PD-MS3",pf3[,3]))

#ProtNorm=MD
#mdf <- rbind(cbind(tf2[,1],"TMT-Integrator-MS2",tf2[,6]),cbind(tf3[,1],"TMT-Integrator-MS3",tf3[,6]), cbind(mf2[,1],"MaxQuant-MS2",mf2[,2]),cbind(mf3[,1],"MaxQuant-MS3",mf3[,2]),
#             cbind(pf2[,1],"PD-MS2",pf2[,2]),cbind(pf3[,1],"PD-MS3",pf3[,2]))

colnames(mdf) <- c("Theoretical","Category", "Ratios")


#------ratio-gene- MS2 vs. MS3
mdf <- as.data.frame(mdf)
mdf$Ratios <- as.numeric(as.character(mdf$Ratios))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Ratios", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=5&Theoretical!='0')

pd <- position_dodge(0.1) # move them .05 to the left and right
ggplot(tgc, aes(x=Theoretical, y=Ratios, colour=Category)) + 
  #geom_errorbar(aes(ymin=Ratios-se, ymax=Ratios+se), width=.1, position=pd) +
  geom_line(position=pd, size=2, aes(linetype=Category)) +
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", size=1) +
  geom_point(position=pd, size=3, shape=21, fill="white")+
  scale_linetype_manual(values=c("twodash", "solid","twodash", "solid","twodash", "solid"))+
  scale_color_manual(values=c("lightblue","blue","green3","green4","pink","red"))+
  xlab("Theoretical Ratios") +
  ylab("Median Observed Ratio") + 
  #ylim(0,40) +
  #scale_colour_hue(name="", breaks=c("TMT-I-MS2", "TMT-I-MS3", "MaxQuant-MS2", "MaxQuant-MS3"), labels=c("TMT-I-MS2", "TMT-I-MS3", "MaxQuant-MS2", "MaxQuant-MS3"),l=40) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())


#--------------------------------------- TMT-Integrator(MD)/MaxQuant(MD)/PD(MD) conventional median

ms2 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-gene-ms2-TMP-ratio.tsv"), header=T, sep="\t", fill = TRUE)
rownames(ms2) <- ms2[,1]
ms2 <- ms2[,-1] 

ms3 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-gene-ms3-TMP-ratio.tsv"), header=T, sep="\t", fill = TRUE)
rownames(ms3) <- ms3[,1]
ms3 <- ms3[,-1] 


#ProtNorm=None
#mdf <- rbind(cbind(ms2[,1],"TMT-Integrator-MS2",ms2[,3]),
#             cbind(ms3[,1],"TMT-Integrator-MS3",ms3[,3]), 
#             cbind(ms2[,1],"MaxQuant-MS2",ms2[,7]),
#             cbind(ms3[,1],"MaxQuant-MS3",ms3[,7]),
#             cbind(ms2[,1],"PD-MS2",ms2[,5]),
#             cbind(ms3[,1],"PD-MS3",ms3[,5]))

#ProtNorm=MD
mdf <- rbind(cbind(ms2[,1],"TMT-Integrator-MS2",ms2[,3]),
             cbind(ms3[,1],"TMT-Integrator-MS3",ms3[,3]), 
             cbind(ms2[,1],"MaxQuant-MS2",ms2[,7]),
             cbind(ms3[,1],"MaxQuant-MS3",ms3[,7]),
             cbind(ms2[,1],"Proteome Discoverer-MS2",ms2[,9]),
             cbind(ms3[,1],"Proteome Discoverer-MS3",ms3[,9]))


colnames(mdf) <- c("Theoretical","Category", "Ratios")


#------ratio-gene- MS2 vs. MS3
mdf <- as.data.frame(mdf)
mdf$Ratios <- as.numeric(as.character(mdf$Ratios))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Ratios", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=5&Theoretical!='0')

pd <- position_dodge(0.1) # move them .05 to the left and right
ggplot(tgc, aes(x=Theoretical, y=Ratios, colour=Category)) + 
  geom_line(position=pd, size=2, aes(linetype=Category)) +
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", size=1) +
  geom_point(position=pd, size=3, shape=21, fill="white")+
  scale_linetype_manual(values=c("twodash", "solid","twodash", "solid","twodash", "solid"))+
  scale_color_manual(values=c("lightblue","blue","green3","green4","pink","red"))+
  xlab("Theoretical Ratios") +
  ylab("Median Observed Ratio") + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position="bottom")



#--------------------------------------- TMT-Integrator(MD)/MaxQuant(MD)/PD(MD) weighted median

ms2 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-gene-ms2-TMP-weighted.tsv"), header=T, sep="\t", fill = TRUE)
rownames(ms2) <- ms2[,1]
ms2 <- ms2[,-1] 

ms3 <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-gene-ms3-TMP-weighted.tsv"), header=T, sep="\t", fill = TRUE)
rownames(ms3) <- ms3[,1]
ms3 <- ms3[,-1] 


#ProtNorm=None
#mdf <- rbind(cbind(ms2[,1],"TMT-Integrator-MS2",ms2[,3]),
#             cbind(ms3[,1],"TMT-Integrator-MS3",ms3[,3]), 
#             cbind(ms2[,1],"MaxQuant-MS2",ms2[,7]),
#             cbind(ms3[,1],"MaxQuant-MS3",ms3[,7]),
#             cbind(ms2[,1],"PD-MS2",ms2[,5]),
#             cbind(ms3[,1],"PD-MS3",ms3[,5]))

#ProtNorm=MD
mdf <- rbind(cbind(ms2[,1],"TMT-Integrator-MS2",ms2[,2]),
             cbind(ms3[,1],"TMT-Integrator-MS3",ms3[,2]), 
             cbind(ms2[,1],"MaxQuant-MS2",ms2[,6]),
             cbind(ms3[,1],"MaxQuant-MS3",ms3[,6]),
             cbind(ms2[,1],"Proteome Discoverer-MS2",ms2[,4]),
             cbind(ms3[,1],"Proteome Discoverer-MS3",ms3[,4]))


colnames(mdf) <- c("Theoretical","Category", "Ratios")


#------ratio-gene- MS2 vs. MS3
mdf <- as.data.frame(mdf)
mdf$Ratios <- as.numeric(as.character(mdf$Ratios))
mdf$Theoretical <- as.numeric(as.character(mdf$Theoretical))
tgc <- summarySE(mdf, measurevar="Ratios", groupvars=c("Theoretical","Category"))
tgc <- subset(tgc, N>=5&Theoretical!='0')

pd <- position_dodge(0.1) # move them .05 to the left and right
ggplot(tgc, aes(x=Theoretical, y=Ratios, colour=Category)) + 
  geom_line(position=pd, size=2, aes(linetype=Category)) +
  geom_abline(intercept = 0, slope = 1, color="grey", linetype="dashed", size=1) +
  geom_point(position=pd, size=3, shape=21, fill="white")+
  scale_linetype_manual(values=c("twodash", "solid","twodash", "solid","twodash", "solid"))+
  scale_color_manual(values=c("lightblue","blue","green3","green4","pink","red"))+
  xlab("Theoretical Ratios") +
  ylab("Median Observed Ratio") + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())

