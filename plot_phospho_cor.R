#source("../functions.R")
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(ggtext)

scaleFUN <- function(x) sprintf("%.2f", x)


get_cor_data=function(file,sample_type_prefix="QC",do_log2=TRUE){
    a <- read_tsv(file,guess_max = 100000)
    qc_data <- a %>% select(starts_with(sample_type_prefix)) %>% as.matrix()
    qc_data[!is.na(qc_data) & qc_data==0] <- NA
    if(do_log2==TRUE){
        qc_data <- log2(qc_data)
    }
    
    cor_qc <- cor(qc_data,use="pairwise.complete.obs")
    cor_1 <- cor_qc[lower.tri(cor_qc)]
    return(cor_1)
}

plot_cor_boxplot=function(x,sample_type_prefix="QC",do_log2=TRUE){
    
    dat <- lapply(x, get_cor_data, sample_type_prefix=sample_type_prefix, do_log2=do_log2)
    dataset_names <- names(dat)
    names(dataset_names) <- dataset_names
    dat <- lapply(dat, function(y){tibble(cor=y^2)})
    for(i in dataset_names){
        dat[[i]] <- dat[[i]] %>% mutate(Dataset=dataset_names[i])
    }
    dat <- bind_rows(dat)
    names(dat) <- c("R2","Dataset")
    
    set.seed(100)
    gg <- ggplot(dat,aes(x=Dataset,y=R2,color=Dataset)) + 
        geom_boxplot() + #geom_jitter(aes(color=type),size=0.6) +
        ylab(bquote(R^2)) + xlab(sample_type_prefix) +
        theme_bw() + theme(legend.position="none") + 
        geom_jitter(width = 0.1)+
        geom_richtext(data=dat %>% group_by(Dataset) %>% summarise(md=median(R2),n=n()),mapping = aes(x=Dataset,y=md,label=paste("<I>R</I><sup>2</sup> = ",sprintf("%.2f",md),"<br>n = ",n,sep = "")),
                      color="black",fill = NA, label.color = NA,size=3.2)+
        scale_y_continuous(labels=scaleFUN)
    
    
    return(list(plot_data=dat,ggplot=gg))
}

qc_res <- plot_cor_boxplot(x=list(`TMT-I`="D:\\01_TMT-Integrator\\Analysis\\ccRCC\\w\\run7-M-T-all\\data\\FP-r-MD.tsv",
                                  MQ="D:\\01_TMT-Integrator\\Analysis\\ccRCC\\w\\run7-M-T-all\\data\\MQ-r-MD.tsv"),
                           sample_type_prefix = "QC",do_log2 = TRUE)

nci_res <- plot_cor_boxplot(x=list(`TMT-I`="D:\\01_TMT-Integrator\\Analysis\\ccRCC\\w\\run7-M-T-all\\data\\FP-r-MD.tsv",
                                  MQ="D:\\01_TMT-Integrator\\Analysis\\ccRCC\\w\\run7-M-T-all\\data\\MQ-r-MD.tsv"),
                           sample_type_prefix = "NCI",do_log2 = TRUE)

library(ggpubr)
gg <- ggarrange(qc_res$ggplot,nci_res$ggplot,ncol=2,nrow=1,labels = "AUTO")
pdf("D:\\01_TMT-Integrator\\Analysis\\ccRCC\\w\\run7-M-T-all\\cor_qc_nci_20220212.pdf",height = 4,width = 6)
print(gg)
dev.off()
