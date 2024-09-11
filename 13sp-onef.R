
library(tidyverse)
theme_set(theme_bw(16))

df <- read.table(paste("D:\\01_TMT-Integrator\\Analysis\\PXD005486\\13sp-gene-ms2-TMP-w&r.tsv"), header=T, sep="\t", fill = TRUE)
rownames(df) <- df[,1]
df <- df[,-1] 

a <- subset(df, (Theoretical=='1'|Theoretical=='2'|Theoretical=='4'|Theoretical=='5'|Theoretical=='10'|Theoretical=='20'|Theoretical=='40'))

# ProtNorm=None
#b <- cbind(a[,1], a[,4], "TMT-Integrator")
#b <- rbind(b, cbind(a[,1], a[,8], "MaxQuant"))
#b <- rbind(b, cbind(a[,1], a[,10], "Proteome Discoverer"))

# ProtNorm=MD
b <- cbind(a[,1], a[,2], "Tr")
b <- rbind(b, cbind(a[,1], a[,3], "Mr"))
b <- rbind(b, cbind(a[,1], a[,4], "Pr"))
b <- rbind(b, cbind(a[,1], a[,5], "Tw"))
b <- rbind(b, cbind(a[,1], a[,6], "Mw"))



b <- as.data.frame(b)
b[,1] <- as.character(b[,1])
b[,2] <- as.numeric(b[,2])
colnames(b) <- c("Theoretical","Observed","Category")
b$Theoretical <- factor(b$Theoretical , levels=c("1", "2", "4", "5", "10", "20", "40"))
#b$Category <- factor(b$Category, levels=c("Proteome Discoverer","TMT-Integrator","MaxQuant"))

b_med <- b %>% 
  group_by(Theoretical, Category) %>% 
  summarize(average = median(Observed)) %>%
  ungroup()

tv <- c(1, 2, 4, 5, 10, 20, 40)
t <- cbind(tv,tv,"TMT-Integrator")
t <- rbind(t,cbind(tv,tv,"MaxQuant"))
t <- rbind(t,cbind(tv,tv,"Proteome Discoverer"))
colnames(t) <- c("v1","v2","lab")
t <- as.data.frame(t)



ggplot()+
  geom_boxplot(data=b, aes(x=Theoretical, y=Observed, fill=Category), outlier.shape = NA)+
  coord_cartesian(ylim=c(0, 60))+
  geom_line(data=t, aes(x=v1, y=as.numeric(v2), group=1), size=1, linetype="dashed", color="red")+
  geom_point(data=t, aes(x=v1, y=as.numeric(v2), group=1), color="red", size=1)+
  xlab('Theoretical Ratios')+
  ylab('Observed Ratios')+
  theme(legend.position="none")
  #theme(legend.position="bottom", legend.box = "horizontal", legend.title = element_blank())




ggplot()+
  geom_boxplot(data=b, aes(x=Theoretical, y=Observed, fill=Category))+
  geom_line(data=t, aes(x=v1, y=as.numeric(v2), group=1), size=1, linetype="dashed", color="red")+
  geom_point(data=t, aes(x=v1, y=as.numeric(v2), group=1), color="red", size=1)+
  xlab('Theoretical Ratios')+
  ylab('Observed Ratios')+
  theme(legend.position="none")




# ProtNorm=None
b <- cbind(a[,1], a[,4], "TMT-Integrator (pow=NA)")
b <- rbind(b,cbind(a[,1], a[,6], "TMT-Integrator (pow=1)"))
b <- rbind(b, cbind(a[,1], a[,8], "MaxQuant"))
b <- rbind(b, cbind(a[,1], a[,10], "Proteome Discoverer"))

# ProtNorm=MD
#b <- cbind(a[,1], a[,3], "TMT-Integrator (pow=NA)")
#b <- rbind(b,cbind(a[,1], a[,5], "TMT-Integrator (pow=1)"))
#b <- rbind(b, cbind(a[,1], a[,7], "MaxQuant"))
#b <- rbind(b, cbind(a[,1], a[,9], "Proteome Discoverer"))

