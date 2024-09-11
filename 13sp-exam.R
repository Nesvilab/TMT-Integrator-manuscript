

df <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-exam.tsv"), header=T, sep="\t", fill = TRUE)

boxplot(df, outline=FALSE,col=c("lightblue","red"))