

library(tidyverse)
theme_set(theme_bw(16))

df <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-gene-ms3-TMP-ratio.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df) <- df[,1]
df <- df[,-1] 

a <- subset(df, (Theoretical=='1'|Theoretical=='2'|Theoretical=='4'|Theoretical=='5'|Theoretical=='10'|Theoretical=='20'|Theoretical=='40'))

# ProtNorm=None
b <- cbind(a[,1], log2(a[,4]/a[,1]), "TMT-Integrator")
b <- rbind(b, cbind(a[,1], log2(a[,8]/a[,1]), "MaxQuant"))
b <- rbind(b, cbind(a[,1], log2(a[,10]/a[,1]), "Proteome Discoverer"))

# ProtNorm=MD
#b <- cbind(a[,1], log2(a[,3]/a[,1]), "TMT-Integrator")
#b <- rbind(b, cbind(a[,1], log2(a[,7]/a[,1]), "MaxQuant"))
#b <- rbind(b, cbind(a[,1], log2(a[,9]/a[,1]), "Proteome Discoverer"))


b <- as.data.frame(b)
b[,1] <- as.character(b[,1])
b[,2] <- as.numeric(b[,2])
colnames(b) <- c("Theoretical","Observed","Category")
b$Theoretical <- factor(b$Theoretical , levels=c("1", "2", "4", "5", "10", "20", "40"), 
                        labels=c("1 [36]","2 [108]","4 [48]","5 [25]","10 [48]","20 [48]","40 [24]"))



ggplot()+
  geom_boxplot(data=b, aes(x=Category, y=Observed, fill=Category), outlier.shape=NA)+
  coord_cartesian(ylim=c(-2.5, 1.2))+
  #coord_cartesian(ylim=c(-1.5, 1.2))+
  geom_hline(yintercept=0, linetype="dashed", color = "red")+
  xlab('')+
  ylab('')+
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank())+
  scale_x_discrete(labels=c("M","P","T"))+
  facet_wrap(~Theoretical, ncol=7, labeller = label_value)


ggplot()+
  geom_boxplot(data=b, aes(x=Category, y=Observed, fill=Category))+
  #coord_cartesian(ylim=c(-2.5, 4))+
  geom_hline(yintercept=0, linetype="dashed", color = "red")+
  xlab('')+
  ylab('')+
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank())+
  scale_x_discrete(labels=c("M","P","T"))+
  facet_wrap(~Theoretical, ncol=7, labeller = label_value)



#-------------------------------------------------------------------weighted median



library(tidyverse)
theme_set(theme_bw(16))

df <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-gene-ms3-TMP-weighted.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df) <- df[,1]
df <- df[,-1] 

a <- subset(df, (Theoretical=='1'|Theoretical=='2'|Theoretical=='4'|Theoretical=='5'|Theoretical=='10'|Theoretical=='20'|Theoretical=='40'))

# ProtNorm=MD
b <- cbind(a[,1], (a[,2]-a[,1])/a[,1], "TMT-Integrator")
b <- rbind(b, cbind(a[,1], (a[,6]-a[,1])/a[,1], "MaxQuant"))
b <- rbind(b, cbind(a[,1], (a[,4]-a[,1])/a[,1], "Proteome Discoverer"))


b <- as.data.frame(b)
b[,1] <- as.character(b[,1])
b[,2] <- as.numeric(b[,2])
colnames(b) <- c("Theoretical","Observed","Category")
b$Theoretical <- factor(b$Theoretical , levels=c("1", "2", "4", "5", "10", "20", "40"), 
                        labels=c("1 [36]","2 [108]","4 [48]","5 [25]","10 [48]","20 [48]","40 [24]"))



ggplot()+
  geom_boxplot(data=b, aes(x=Category, y=Observed, fill=Category), outlier.shape=NA)+
  coord_cartesian(ylim=c(-1, 1.5))+
  geom_hline(yintercept=0, linetype="dashed", color = "red")+
  xlab('')+
  ylab('')+
  theme(legend.position="none")+
  scale_x_discrete(labels=c("M","P","T"))+
  facet_wrap(~Theoretical, ncol=7, labeller = label_value)


ggplot()+
  geom_boxplot(data=b, aes(x=Category, y=Observed, fill=Category))+
  geom_hline(yintercept=0, linetype="dashed", color = "red")+
  xlab('')+
  ylab('')+
  theme(legend.position="none")+
  scale_x_discrete(labels=c("M","P","T"))+
  facet_wrap(~Theoretical, ncol=7, labeller = label_value)

