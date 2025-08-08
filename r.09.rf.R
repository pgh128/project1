# # rf ####
rm(list = ls())
setwd("/data/nas1/huangyunxia/project/21_YQNJ_10407_5/")
if (! dir.exists("./09.rf")){
  dir.create("./09.rf")
}
setwd("./09.rf")

train_data <- read.csv("../00_rawdata/GSE7307/dat.GSE7307.csv", row.names = 1) %>% lc.tableToNum() # 行名为全部基因名，每列为样本名
data_group <- read.csv("../00_rawdata/GSE7307/group.GSE7307.csv") # 为每个样本的分组信息（tumor和normal）
# data_group$X <- data_group$id
# data_group <- data_group[,-3]
#
# colnames(data_group) <- c('sample', 'group')
hubgene <- read.csv("../03_PPI/candi0.05.csv", check.names = F) # 取到的候选基因（这里用的degs和拟素化基因取到的交集基因并经过MCODE算法筛选）
#colnames(hubgene) <- "symbol"
#colnames(hubgene)[5] <- 'symbol'
temp1 <- train_data[rownames(train_data) %in% hubgene$symbol, ] %>%
  t() %>%
  as.data.frame() # 整理后行为样本名，列为基因名
temp1$sample <- rownames(temp1)
temp2 <- merge(temp1, data_group, var = "sample")
temp2 <- column_to_rownames(temp2, var = "sample") %>% as.data.frame()

hubgene_exp <- temp2
group <- as.factor(hubgene_exp$group)

dat <- hubgene_exp


library(randomForest)
# rownames(dat)<-dat[,1] #将数据框的第一列作为行名
# dat<-dat[,-1] #将数据框的第一列删除，只留下剩余的列作为数据
# dat[,1:10] <- as.data.frame(lapply(dat[,1:10],as.numeric))
dat$group<-factor(dat$group,level=c('disease','control'))
# 
set.seed(648954)
res.rf = randomForest(group~ ., data = dat, ntree =500)
png("01.RF_ntree.png", width = 7, height = 7, bg = "white", units = "in", res = 600,family='Times')
par(pin = c(4,4), mar = c(6,6,6,1))
plot(res.rf, main = NULL,
     cex.axis=1.8,  ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=2.0,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=2.0,   ##标题的缩放倍数。
     #font.axis = 2,
     font.lab = 2,
     font.main = 2,
     font.sub =2)
dev.off()

pdf("01.RF_ntree.pdf", width = 7, height = 7,family = 'Times')
par(pin = c(4,4), mar = c(6,6,6,1))
plot(res.rf, main = NULL,
     cex.axis=1.8,  ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=2.0,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=2.0,   ##标题的缩放倍数。
     #font.axis = 2,
     font.lab = 2,
     font.main = 2,
     font.sub =2)
dev.off()

ntree = which.min(res.rf$err.rate[,1])  #22
res.rf = randomForest(group ~ ., data = dat, ntree = ntree)

rf_importance<-data.frame(res.rf$importance)     ##“mean decrease gini”计算每个变量对分类树每个节点上观测值的异质性的影响，从而比较变量的重要性。该值越大表示该变量的重要性越大。
write.csv(rf_importance,'02.RF_importance.csv',quote=F)
rf_importance$gene<-rownames(rf_importance)
colnames(rf_importance)
ggplot(rf_importance, aes(x= reorder(gene,MeanDecreaseGini), y=MeanDecreaseGini,fill='blue')) +
  geom_bar(stat="identity") +
  theme_classic() +
  guides(fill=FALSE)+
  #theme(legend.position = )+
  # geom_hline(yintercept = median(rf_importance$MeanDecreaseGini),lty = 4,col = "darkred",lwd = 0.8) +
  coord_flip()+
  theme_bw()+
  ggtitle('Random Forest')+
  theme(plot.title = element_text(size=24,color='black', face = "bold",family='Times'),
        axis.title.x =element_text(size=18,color='black', face = "bold",family='Times'),
        axis.text.x =element_text(size=16, color='black', face = "bold",family='Times'),
        axis.title.y =element_blank(),
        axis.text.y=element_text(size=16,   color='black',face = "bold",family='Times'),
        legend.title=element_text(size=20, color='black', face = "bold",family='Times'),
        legend.text=element_text(size=18, color='black', face = "bold",family='Times'),
        title=element_text(size=20, color='black', face = "bold",family='Times'),
        strip.text = element_text(size = 14,family = "Times", face = "bold"))+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  labs(x="gene",y="MeanDecreaseGini",fill="")
ggsave('03.RF_importance.pdf',w=10,h=10,family = 'Times')
ggsave('03.RF_importance.png',w=10,h=10)
rf_gene<-rf_importance[rf_importance$MeanDecreaseGini>median(rf_importance$MeanDecreaseGini),]
write.csv(rownames(rf_gene),'04.RF_genes.csv',sep = "\t",row.names = F,col.names = T,quote = F)
