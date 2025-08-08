rm(list = ls())
setwd("/data/nas1/huangyunxia/project/21_YQNJ_10407_5/")
if (! dir.exists("./16_cor")){
  dir.create("./16_cor")
}
setwd("./16_cor")

library(tidyverse)
library(readr)
library(dplyr)

dat<-read.csv('../00_rawdata/GSE7307/dat.GSE7307.csv', row.names = 1, check.names = F)%>% lc.tableToNum
colnames(dat)<-gsub('.','-',colnames(dat),fixed = T)
group <- read.csv('../00_rawdata/GSE7307/group.GSE7307.csv', check.names = F) %>% lc.tableToNum()

 
#相关性
hub_gene <- read.csv('../10_expression_verification/GSE7307/hub_gene.csv')
#colnames(hub_gene)[1] <- 'symbol'
hub_data <- dat[rownames(dat) %in% hub_gene$symbol, ] %>% t() %>% as.data.frame()
#hub_data$sample <- rownames(hub_data)
cor_data <- hub_data

cor_res <- round(cor(cor_data, method = 'spearman'), 3)
p.mat <- ggcorrplot::cor_pmat(cor_data)
write.csv(p.mat , 'p.mat .csv', row.names = F)
write.csv(cor_res, 'cor_res.csv', row.names = F)
## 相关性热图——获取下三角形
library(corrplot)
library(RColorBrewer)
library(ggcorrplot)
library(ggplot2)
library(ggpubr)
library(ggExtra)

col1 = colorRampPalette(colors =c("blue","gray","red"),space="Lab") # space参数选择使用RGB或者CIE Lab颜色空间

pdf(file = "04.cor_heatmap.pdf",width = 8,height = 8,family="Times")
corrplot(corr = cor_res,
         p.mat = p.mat,
         method = "pie",
         type = "upper",
         tl.pos = "lt", tl.cex = 1.2, tl.col = "black", tl.srt = 45, tl.offset=0.5,
         insig = "label_sig", sig.level = c(.001, .01, .05), pch.cex = 1.2,
         col = col1(20)) # 用*作为显著性标签，sig.level参数表示0.05用*表示。0.01用**。0.001用***。pch.cex = 0.8,用于设置显著性标签的字符大小。
corrplot(corr = cor_res,
         type="lower",
         add=TRUE,
         method="number",
         tl.pos = "n",
         cl.pos = "n",
         diag=FALSE,
         number.cex = 1.4,
         col = col1(20))
dev.off()

png(file = "04.cor_heatmap.png",width = 8,height = 8,family="Times",units = 'in', res = 600)
corrplot(corr = cor_res,
         p.mat = p.mat,
         method = "pie",
         type = "upper",
         tl.pos = "lt", tl.cex = 1.2, tl.col = "black", tl.srt = 45, tl.offset=0.5,
         insig = "label_sig", sig.level = c(.001, .01, .05), pch.cex = 1.2,
         col = col1(20)) # 用*作为显著性标签，sig.level参数表示0.05用*表示。0.01用**。0.001用***。pch.cex = 0.8,用于设置显著性标签的字符大小。
corrplot(corr = cor_res,
         type="lower",
         add=TRUE,
         method="number",
         tl.pos = "n",
         cl.pos = "n",
         diag=FALSE,
         number.cex = 1.4,
         col = col1(20))
dev.off()

