rm(list = ls())
setwd("/data/nas1/huangyunxia/project/21_YQNJ_10407_5/")
if (! dir.exists("./08.SVM-RFE")){
  dir.create("./08.SVM-RFE")
}
setwd("./08.SVM-RFE")

library(magrittr)
library(tibble)
library(mlbench)
library(caret)
library(tidyverse)
library(dplyr)
library(lance)

## 数据整理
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
# seed cycle
# library(plyr)
# SVM_seed_res <- data.frame()
# i <- 1
# for (i in c(1:10)) {
#   set.seed(i) # 设置种子
#   control <- rfeControl(functions = caretFuncs, method = "cv", number = 5) # cv 交叉验证次数5
#   # 执行SVM-RFE算法
#   num <- ncol(hubgene_exp)-1
#   results <- rfe(hubgene_exp[, 1:num], # 除去最后一列，其余列均为预测变量（也就是hubgene的表达量）
#                  group, # 分组信息
#                  sizes = c(1:num),
#                  rfeControl = control,
#                  method = "svmRadial"
#   )
#   ## 结果分析
#   svmrfe_result <- data.frame(symbol = predictors(results))
#   svmrfe_result # 6个基因
#   gene <- data.frame(gene = '')
#   for (j in svmrfe_result$symbol) {
#     temp1 <- data.frame(gene = j)
#     gene <- cbind(gene, temp1)
#   }
#   gene <- gene[, -1]
#   temp1 <- data.frame(seed = i,
#                       gene_number = length(svmrfe_result$symbol))
#   temp1 <- cbind(temp1, gene)
#   SVM_seed_res <- rbind.fill(SVM_seed_res, temp1)
# }
# write.csv(SVM_seed_res, file = './SVM_seed_res.csv')
# SVM_seed_res <- read.csv('./SVM_seed_res.csv')
# table(SVM_seed_res$gene_number)
# SVM_seed <- SVM_seed_res[, c(-1, -2)]
# SVM_seed <- distinct(SVM_seed, .keep_all = T)

set.seed(7) # 设置种子
control <- rfeControl(functions = caretFuncs, method = "cv", number = 5) # cv 交叉验证次数5
# 执行SVM-RFE算法
num <- ncol(hubgene_exp)-1
results <- rfe(hubgene_exp[, 1:num], # 除去最后一列，其余列均为预测变量（也就是hubgene的表达量）
               group, # 分组信息
               sizes = c(1:num), 
               rfeControl = control,
               method = "svmRadial"
)
## 结果分析
svmrfe_result <- data.frame(symbol = predictors(results))
svmrfe_result 

write.csv(svmrfe_result, file = 'svm_rfe_gene.csv')
## 绘图
library(ggplotify)
library(cowplot)
p1 <- plot(results, type=c("o"),
           xgap.axis = 1)
p1 <- as.ggplot(plot_grid(p1))+
  labs(title="SVM_RFE_analyse", x="", y = "",size=25) +
  # theme_bw()+
  theme(plot.title = element_text(hjust =0.5,colour="black",face="bold",size=25),
        axis.text.x = element_blank(), 
        axis.text.y = element_blank(), 
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        legend.text = element_blank(),
        legend.title = element_blank(),
        legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
p1
ggsave('./01.SVM_RFE.pdf', p1, width = 8, height = 6,family = 'Times')
ggsave('./01.SVM_RFE.png', p1, width = 8, height = 6, dpi = 600)


# # 提取样本重要度
# temp3 <- as.data.frame(results$variables)
# hubgene
# overall <- data.frame()
# final_data <- data.frame()
# fold <- c('Fold1', 'Fold2', 'Fold3', 'Fold4', 'Fold5', 'Fold6', 'Fold7', 'Fold8', 'Fold9', 'Fold10')
# for (symbol in hubgene$symbol) {
#   for (i in c(1 : 19)) {
#     for (foldnum in fold) {
#       temp4 <- temp3$Overall[temp3$var == symbol & temp3$Variables == i & temp3$Resample == foldnum]
#       overall <- rbind(temp4, overall)
#     }
#   }
#   mean_temp1 <- mean(overall[, 1]) %>% as.data.frame()
#   names(mean_temp1) <- 'overall'
#   mean_temp1$symbol <- symbol
#   final_data <- rbind(final_data, mean_temp1)
#   overall <- data.frame()
# }
# 
# final_data <- final_data[order(final_data$overall, decreasing = T), ]
# head(final_data, 10)
# 
# ## 重要度绘图
# p2 <- ggplot(final_data, aes(x = reorder(symbol, -overall), y = overall, fill = symbol)) +
#   geom_col() +
#   labs(title="Gene_importance", x="", y = "Importance",size=25) +
#   theme_bw()+
#   theme(
#     plot.title = element_text(hjust =0.5,colour="black",face="bold",size=25),
#     panel.grid = element_blank(),
#     legend.title = element_blank(),
#     legend.position = "none",
#     legend.text = element_text(face="bold", # 标签文字字体
#                                color="black", # 标签文字颜色
#                                family = "Times", # 标签文字格式（例如：宋体，Times new rowman等）
#                                size=13), # 标签文字
#     
#     axis.text.x = element_text(face = "bold",
#                                color = "black",
#                                size = 15,
#                                angle = 45,
#                                hjust = 1),
#     axis.text.y = element_text(face = "bold",
#                                color = "black"),
#     
#     axis.title.y = element_text(face = "bold",
#                                 color = "black",
#                                 size = 15),
#   )
# p2
# ggsave('./02.gene_importance.png', p2, width = 8, height = 6)
# ggsave('./02.gene_importance.pdf', p2, width = 8, height = 6, dpi = 600)
# 
# 
# finally_plot <- plot_grid(p1, p2, labels = c("A", "B"))
# ggsave('./03.finally_plot.png', finally_plot, width = 15, height = 8)
# ggsave('./03.finally_plot.pdf', finally_plot, width = 15, height = 8, dpi = 600)
# 
