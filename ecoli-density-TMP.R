

f1 <- "D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\ecoli-density-filtering\\"
f2 <- "D:\\01_TMT-Integrator\\Analysis\\PXD005486\\MaxQuant-ms3-ratio\\"
f3 <- "D:\\01_TMT-Integrator\\Analysis\\PXD005486\\PD-ms3\\"

e1 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=gene_protNorm=None_gu=0.tsv"), header=F, sep="\t", fill = TRUE)
e2 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=gene_protNorm=MD_gu=0.tsv"), header=F, sep="\t", fill = TRUE)
e3 <- read.table(paste(f2, sep = "", "Ecoli-density-gene-None.tsv"), header=F, sep="\t", fill = TRUE)
e4 <- read.table(paste(f2, sep = "", "Ecoli-density-gene-MD.tsv"), header=F, sep="\t", fill = TRUE)
e5 <- read.table(paste(f3, sep = "", "Ecoli-density-gene-None.tsv"), header=F, sep="\t", fill = TRUE)
e6 <- read.table(paste(f3, sep = "", "Ecoli-density-gene-MD.tsv"), header=F, sep="\t", fill = TRUE)

ne1 <- cbind(e1, 'None (T)')
ne2 <- cbind(e2, 'MD (T)')
ne3 <- cbind(e3, 'None (M)')
ne4 <- cbind(e4, 'MD (M)')
ne5 <- cbind(e5, 'None (P)')
ne6 <- cbind(e6, 'MD (P)')

colnames(ne1) <- c("ratio", "category")
colnames(ne2) <- c("ratio", "category")
colnames(ne3) <- c("ratio", "category")
colnames(ne4) <- c("ratio", "category")
colnames(ne5) <- c("ratio", "category")
colnames(ne6) <- c("ratio", "category")


library(ggplot2)
library(cowplot)
library(scales)


#----------------------------------------------------------------------------------------------

label <- c("MD", "None")
color <- c("mediumvioletred","midnightblue")


df <- rbind(ne1,ne2) 

p1 <- ggplot(df, aes(x=ratio, y = ..count.., color=category)) + 
  geom_density(size=1) +
  xlab("TMT-Integrator (MS3)") + 
  xlim(0, 2)+
  scale_colour_manual(name = "category", values = color, labels = label)+
  theme_classic()+
  theme(legend.position = "none")


df <- rbind(ne3,ne4) 
p2 <- ggplot(df, aes(x=ratio, y=..count.., color=category)) + 
  geom_density(size=1) +
  xlab("MaxQuant (MS3)") + 
  xlim(0, 2)+
  scale_colour_manual(name = "category", values = color, labels = label)+
  theme_classic()+
  theme(legend.position = "none")


df <- rbind(ne5,ne6) 
p3 <- ggplot(df, aes(x=ratio, y=..count.., color=category)) + 
  geom_density(size=1) +
  xlab("Proteome Discoverer (MS3)") + 
  xlim(0, 2)+
  scale_colour_manual(name = "category", values = color, labels = label)+
  theme_classic()+
  #theme(legend.position = c(0.8, 0.8))
  theme(legend.position = "none")

plot_grid(p1, p2, p3, label_size = 10, label_fontface = "plain", ncol=3, nrow=1)


#----------------------------------------------------------------------------------------------

label <- c("MaxQuant","TMT-Integrator")
color <- c("#00e7b8","#b800e7")
#color <- c( "#b800e7","#e7b800","#00e7b8")


df <- rbind(ne1,ne3) 

p1 <- ggplot(df, aes(x=ratio, y = ..count.., color=category)) + 
  geom_density(size=1) +
  xlab("None (MS3)") + 
  xlim(0, 2)+
  scale_colour_manual(name = "category", values = color, labels = label)+
  theme_classic()+
  theme(legend.position = "none")


df <- rbind(ne2,ne4) 
p2 <- ggplot(df, aes(x=ratio, y=..count.., color=category)) + 
  geom_density(size=1) +
  xlab("MD (MS3)") + 
  xlim(0, 2)+
  scale_colour_manual(name = "category", values = color, labels = label)+
  theme_classic()+
  #theme(legend.position=c(0.8, 0.8))
  theme(legend.position = "none")


plot_grid(p1, p2, label_size = 10, label_fontface = "plain", ncol = 2, nrow=1)

#plot_grid(p1, p2, labels = c('a','b'), label_size = 10, label_fontface = "plain", ncol = 2, nrow=1)

