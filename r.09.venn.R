rm(list = ls())
setwd("/data/nas1/huangyunxia/project/21_YQNJ_10407_5/")
if (! dir.exists("./09_venn")){
  dir.create("./09_venn")
}
setwd("./09_venn")
library(ggvenn)
#lasso_gene <- read.csv('../06_lasso/lasso_gene.csv')
#boruta_gene <- read.csv('../07_Boruta/05.boruta_geneids.csv')
#rows_to_delete <- c(16, 4, 19, 26,15,17)
#boruta_gene <- boruta_gene[-rows_to_delete, ]
RF <- read.csv('../09.rf/04.RF_genes.csv')
#XGboost <- read.csv('../07_XGboost/03.XGBoost_gene.csv')
SVM_RFE <- read.csv('../08.SVM-RFE/svm_rfe_gene.csv')
# 整理数据，绘制Venn图
Venn_dat <- list('SVM_RFE' = SVM_RFE$symbol,
                # 'XGboost' = XGboost$symbol,
                 'RF' = RF$x)

## 输出Venn图
pdf('0.Venn.pdf',w=6,h=6,family = 'Times')
ggvenn(Venn_dat,
       c( 'RF','SVM_RFE'),
      # fill_color = c("#ffb2b2","#A1C7E0","#FFB67D"),
      fill_color = c("#ffb2b2","#A1C7E0"),
       show_percentage = T,
       fill_alpha = 0.5,
       stroke_alpha = 1,
       stroke_size = 0.4,
       text_size = 5,
       stroke_color=NA,
       stroke_linetype="solid",
       set_name_color=c("#ffb2b2","#A1C7E0"),
       set_name_size = 6,
       text_color = 'black'
)
dev.off()

png('0.Venn.png',w=6,h=6,units="in", res = 300,family='Times')
ggvenn(Venn_dat,
       c( 'RF','SVM_RFE'),
       fill_color = c("#ffb2b2","#A1C7E0"),
       show_percentage = T,
       fill_alpha = 0.5,
       stroke_alpha = 1,
       stroke_size = 0.4,
       text_size = 5,
       stroke_color=NA,
       stroke_linetype="solid",
       set_name_color=c("#ffb2b2","#A1C7E0"),
       set_name_size = 6,
       text_color = 'black'
)
dev.off()


## 输出交集基因
candi_gene1 <- data.frame(symbol = intersect(SVM_RFE$symbol, RF$x))
#candi_gene <- data.frame(symbol = intersect(candi_gene1$symbol,SVM_RFE$symbol))
write.csv(candi_gene1,'venn_gene1.csv',row.names = F)

# 
# 
# #交集基因数据
# DEG <- read.csv("../01_DEGs/DEG_sig.csv")
# rownames(DEG) <- DEG$X
# DEG <- DEG[,-1]
# extracted_genes <- DEG[candi_gene$symbol,]
# 
# write.csv(extracted_genes, file = "09.candi_summary.csv", row.names = TRUE)
# 
