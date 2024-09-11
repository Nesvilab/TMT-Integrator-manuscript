

library(ggplot2)


#----------------------------------------Different ProtNorm


f1 <- "D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\ecoli-cv-filtering\\"

e1 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=gene_protNorm=MD_gu=0.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df1 <- cbind(apply(e1, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "MD")
#df1 <- cbind(apply(e1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "None")

ne1 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=gene_protNorm=None_gu=0.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df2 <- cbind(apply(ne1, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(ne1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "None")
#df2 <- cbind(apply(ne1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "MD")


df <- as.data.frame(rbind(df1,df2))
colnames(df) <- c("Mean","CV", "Category")
#colnames(df) <- c("CV", "Category")
df <- na.omit(df)
df$Mean <- as.numeric(as.character(df$Mean))
df$CV <- as.numeric(as.character(df$CV))

ggplot(df, aes(x=Mean, y=CV, color=Category) ) +
  geom_density_2d()+
  geom_hline(yintercept=0, linetype="dashed", color = "gray", size=1)+
  geom_vline(xintercept=1, linetype="dashed", color = "gray", size=1)+
  theme_classic()+
  #ggtitle("Level= Gene; With Filtering (MS2)")+
  theme(plot.title = element_text(hjust = 0.5), legend.position="top")


#----------------------------------------Different groutby

f1 <- "D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\ecoli-cv-filtering\\"

e1 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=gene_protNorm=MD_gu=0.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df1 <- cbind(apply(e1, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "gene")

e2 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=peptide_protNorm=MD_gu=0.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df2 <- cbind(apply(e2, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e2, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "peptide")

e3 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=protein_protNorm=MD_gu=0.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df3 <- cbind(apply(e3, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e3, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "protein")


df <- as.data.frame(rbind(df1,df2, df3))
colnames(df) <- c("Mean","CV", "Category")
df <- na.omit(df)
df$Mean <- as.numeric(as.character(df$Mean))
df$CV <- as.numeric(as.character(df$CV))

ggplot(df, aes(x=Mean, y=CV, color=Category) ) +
  geom_density_2d()+
  geom_hline(yintercept=0, linetype="dashed", color = "gray", size=1)+
  geom_vline(xintercept=1, linetype="dashed", color = "gray", size=1)+
  scale_color_manual(values=c("#619CFF","#F8766D","#00BA38"))+
  theme_classic()+
  #ggtitle("ProtNorm=MD; With Filtering (MS2)")+
  theme(plot.title = element_text(hjust = 0.5), legend.position="top")


#----------------------dif groupby (protein/peptide)

f1 <- "D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\ecoli-cv-filtering\\"

e2 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=peptide_protNorm=MD_gu=0.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df2 <- cbind(apply(e2, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e2, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "peptide")

e3 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=protein_protNorm=MD_gu=0.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df3 <- cbind(apply(e3, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e3, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "protein")


df <- as.data.frame(rbind(df2, df3))
colnames(df) <- c("Mean","CV", "Category")
df <- na.omit(df)
df$Mean <- as.numeric(as.character(df$Mean))
df$CV <- as.numeric(as.character(df$CV))

ggplot(df, aes(x=Mean, y=CV, color=Category) ) +
  geom_density_2d()+
  geom_hline(yintercept=0, linetype="dashed", color = "gray", size=1)+
  geom_vline(xintercept=1, linetype="dashed", color = "gray", size=1)+
  scale_color_manual(values=c("#F8766D","#00BA38"))+
  theme_classic()+
  #ggtitle("ProtNorm=MD; With Filtering (MS2)")+
  theme(plot.title = element_text(hjust = 0.5), legend.position="top")



#----------------------------------------w, w/o filtering


f1 <- "D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\ecoli-cv-filtering\\"
f2 <- "D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\ecoli-cv-nofiltering\\"

e1 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=gene_protNorm=MD_gu=0.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df1 <- cbind(apply(e1, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "With")
#df1 <- cbind(apply(e1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "None")

ne1 <- read.table(paste(f2, sep = "", "r-Report_ratio_groupby=gene_protNorm=MD_gu=0.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df2 <- cbind(apply(ne1, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(ne1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "Without")
#df2 <- cbind(apply(ne1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "MD")


df <- as.data.frame(rbind(df1,df2))
colnames(df) <- c("Mean","CV", "Category")
#colnames(df) <- c("CV", "Category")
df <- na.omit(df)
df$Mean <- as.numeric(as.character(df$Mean))
df$CV <- as.numeric(as.character(df$CV))

ggplot(df, aes(x=Mean, y=CV, color=Category) ) +
  geom_density_2d()+
  geom_hline(yintercept=0, linetype="dashed", color = "gray", size=1)+
  geom_vline(xintercept=1, linetype="dashed", color = "gray", size=1)+
  theme_classic()+
  #ggtitle("Level= Gene; ProtNorm = MD (MS2)")+
  theme(plot.title = element_text(hjust = 0.5, ), legend.position="top")



#----------------------------------------Different virtual

f1 <- "D:\\01_TMT-Integrator\\Analysis\\PXD005486\\TMT-I-ms3\\ecoli-cv-virtual\\"

e1 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=gene_protNorm=MD_gu=0_virtual-avg.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df1 <- cbind(apply(e1, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e1, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "avg")

e2 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=gene_protNorm=MD_gu=0_virtual-median.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df2 <- cbind(apply(e2, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e2, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "med")

e3 <- read.table(paste(f1, sep = "", "r-Report_ratio_groupby=gene_protNorm=MD_gu=0_virtual-sum.tsv"), header=T, row.names = 1 , sep="\t", fill = TRUE)
df3 <- cbind(apply(e3, 1, function(x){round(mean(as.double(x)), digits=2)}), apply(e3, 1, function(x){round(sd(x)/mean(as.double(x)), digits=2)}), "sum")


df <- as.data.frame(rbind(df1,df2, df3))
colnames(df) <- c("Mean","CV", "Category")
df <- na.omit(df)
df$Mean <- as.numeric(as.character(df$Mean))
df$CV <- as.numeric(as.character(df$CV))

ggplot(df, aes(x=Mean, y=CV, color=Category) ) +
  geom_density_2d()+
  geom_hline(yintercept=0, linetype="dashed", color = "gray", size=1)+
  geom_vline(xintercept=1, linetype="dashed", color = "gray", size=1)+
  scale_color_manual(values=c("#619CFF","#F8766D","#00BA38"))+
  theme_classic()+
  #ggtitle("ProtNorm=MD; With Filtering (MS2)")+
  theme(plot.title = element_text(hjust = 0.5), legend.position="top")
