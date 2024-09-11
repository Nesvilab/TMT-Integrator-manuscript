


library(tidyverse)
theme_set(theme_bw(16))

df <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-ms3.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df) <- df[,1]
df <- df[,-1] 


a <- subset(df, (Theoretical=='1'|Theoretical=='2'|Theoretical=='4'|Theoretical=='5'|Theoretical=='10'|Theoretical=='20'|Theoretical=='40'))


# ProtNorm=MD
b <- cbind(a[,1], log2(a[,2]/a[,1]), "Tr")
b <- rbind(b, cbind(a[,1], log2(a[,3]/a[,1]), "Tw"))
b <- rbind(b, cbind(a[,1], log2(a[,4]/a[,1]), "P"))
b <- rbind(b, cbind(a[,1], log2(a[,5]/a[,1]), "Mr"))
b <- rbind(b, cbind(a[,1], log2(a[,6]/a[,1]), "Mw"))



b <- as.data.frame(b)
b[,1] <- as.character(b[,1])
b[,2] <- as.numeric(b[,2])
colnames(b) <- c("Theoretical","Observed","Category")
b$Theoretical <- factor(b$Theoretical , levels=c("1", "2", "4", "5", "10", "20", "40"), 
                        labels=c("1 [36]","2 [108]","4 [48]","5 [25]","10 [48]","20 [48]","40 [24]"))


ggplot()+
  geom_boxplot(data=b, aes(x=Category, y=Observed, fill=Category))+
  #coord_cartesian(ylim=c(-2.5, 4))+
  geom_hline(yintercept=0, linetype="dashed", color = "red")+
  scale_fill_manual(values=c("lightblue","blue","green3","pink","red"))+
  xlab('')+
  ylab('')+
  theme(legend.position="none", panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        text = element_text(size=10))+
  #scale_x_discrete(labels=c("Mr","Mw","P","Tr","Tw"))+
  facet_wrap(~Theoretical, ncol=7, labeller = label_value)



