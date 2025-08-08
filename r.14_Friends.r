rm(list = ls())
setwd("/data/nas1/huangyunxia/project/21_YQNJ_10407_5/")
if (! dir.exists("./14_Friends")){
  dir.create("./14_Friends")
}
setwd("./14_Friends")

#  Part 01-3.功能相似性分析 ----------------------------------------------------
library(pacman)
pacman::p_load(tidyverse, org.Hs.eg.db, GOSemSim, reshape2, ggplot2, gghalves)
hub_gene <- read.table("../10_expression_verification/GSE7307/hub_gene.csv", header = T,sep = ',')
hubgene_symbol <- hub_gene$symbol
names(hubgene_symbol) <-"symbol"
#hubgene_symbol <- gsub("Pvalb","Ntng1",hubgene_symbol)
hubgene_id <- mapIds(x = org.Hs.eg.db,#注释包
                     keys = hubgene_symbol, #需要转换的基因Symbol
                     keytype = "SYMBOL", #需要转换的类型
                     column = "ENTREZID") #需要转换为的类型
head(hubgene_id)
hubgene_id <- data.frame(hubgene_id)
colnames(hubgene_id) <- 'ENTREZID'
hubgene_id$SYMBOL <- rownames(hubgene_id)
hubgene_id$ENTREZID <- as.character(hubgene_id$ENTREZID)
rt <- hubgene_id


# 计算相似性------
bp <- godata('org.Hs.eg.db', ont= "BP", computeIC = FALSE)
cc <- godata('org.Hs.eg.db', ont= "CC", computeIC = FALSE)
mf <- godata('org.Hs.eg.db', ont= "MF", computeIC = FALSE)

#完成注释文件准备，计算相似度
simbp<- mgeneSim(rt$ENTREZID, semData= bp, measure= "Wang", drop= NULL, combine= "BMA")
simcc<- mgeneSim(rt$ENTREZID, semData= cc, measure= "Wang", drop= NULL, combine= "BMA")
simmf<- mgeneSim(rt$ENTREZID, semData= mf, measure= "Wang", drop= NULL, combine= "BMA")

#得到评分
fsim<- (simmf * simcc * simbp)^( 1/ 3)
colnames(fsim) <- rt$SYMBOL
rownames(fsim) <- rt$SYMBOL

#去除基因与本身基因之间的相关性，使用melt函数将宽格式数据转化成长格式数据
for(i in 1:ncol(fsim)){
  fsim[i,i] <- NA
}
dat <- melt(fsim)
dat <- dat[! is.na(dat$ value),]
dat <- dat[,c(1,3)]
head(dat)
#dat$Var1 <- gsub("Irgm1","Irgm",dat$Var1)
#绘制boxplot图
dat.mean <- aggregate(value~Var1, dat, mean)
m<- dat.mean$value
names(m) <- dat.mean$Var1
dat$Var1 <- factor(dat$Var1, levels=names(sort(m)))
str(dat)

#云雨图
colnames(dat)<-c("genes","value")

mycolor<-c("#85C0D9","#CE97B0","#F4A9A8","#9DCD82","#F8B62D","#FF69B4","#008B8B")
p<-ggplot(dat,aes(x=genes,y=value,fill=factor(genes)))+    #建立映射
  scale_color_manual(values=rev(mycolor))+
  scale_fill_manual(values=rev(mycolor))+
  geom_half_violin(position=position_nudge(x=0.1,y=0),    #绘制一半的小提琴图
                   side='R',adjust=1.2,trim=F,alpha=0.8)+   #参数调整：
  #position：位置调整，这里将其向右水平移动0.1；
  #side：显示哪一侧， "I"代表左侧，"R"代表右侧，默认"I"；
  #adjust：调整带宽，这里设为1.2使宽带略变平滑；
  #trim：小提琴图尾部的数据修整，默认为"T",表示将尾部修整到数据范围；"F"表示不修剪尾部；
  geom_point(aes(x = as.numeric(genes)-0.1,#散点位置向左平移0.1
                 y = value,
                 color = factor(genes)),
             position = position_jitter(width =0.03),size =0.8, shape = 20)+   #调整散点，使取值相同的原重合散点分散开
  geom_boxplot(outlier.shape = NA, #隐藏离群点；
               width =0.1,         #在散点和二分之一小提琴图中间添加箱线图
               alpha=0.7)+
  coord_flip()+                    #图形翻转
  theme_bw()+                      #去掉灰底
  theme(panel.grid=element_blank())#去掉背景网格线
p
ggsave('01.Friends.png',p,width =8,height = 6)
ggsave('01.Friends.pdf',p,width =8,height = 6,family = "Times")

