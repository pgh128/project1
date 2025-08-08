# 1. GO富集分析------------------------------------
rm(list = ls())
setwd('/data/nas1/huangyunxia/project/21_YQNJ_10407_5/')
if(!dir.exists('./05_GO+KEGG_enrichment')){
  dir.create('./05_GO+KEGG_enrichment')
}
setwd('./05_GO+KEGG_enrichment/')

library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
library(lance)
library(enrichplot)
library(GOplot)

if(!dir.exists('./GO')){
  dir.create('./GO')
}
setwd('./GO')

GO_database <- 'org.Hs.eg.db'  # GO是org.Hs.eg.db数据库

inter_gene <- read.csv('../../03_venn/candi0.05.csv', check.names = F)

## gene ID转换
gene <- bitr(inter_gene$symbol, fromType = 'SYMBOL', toType = 'ENTREZID', OrgDb = GO_database)

## GO富集分析
GO <- enrichGO(gene$ENTREZID, # GO富集分析
               OrgDb = GO_database,
               keyType = "ENTREZID", # 设定读取的gene ID类型
               ont = "ALL", # (ont为ALL因此包括 Biological Process,Cellular Component,Mollecular Function三部分）
               pvalueCutoff = 0.5, # 设定p值阈值
               qvalueCutoff = 0.5, # 设定q值阈值
               readable = T)
go_res <- data.frame(GO) # 将GO结果转为数据框
go_res <- mutate(go_res, richFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))
go_res <- go_res[go_res$pvalue<0.05, ]
table(go_res$ONTOLOGY) 
#   BP   CC   MF 
# 1512   61  195  
write.csv(go_res, file = "./GO_res.csv")

## 1.1 柱状图-----------------------
# 提取BP的行并排序
Go_bp <- go_res[go_res$ONTOLOGY == 'BP', ]
Go_bp <- arrange(Go_bp, desc(Count))
Go_bp <- Go_bp[1:5,]

# 提取CC的行并排序
Go_cc <- go_res[go_res$ONTOLOGY == 'CC', ]
Go_cc <- arrange(Go_cc, desc(Count))
Go_cc <- Go_cc[1:5,]

# 提取MF的行并排序
Go_mf <- go_res[go_res$ONTOLOGY == 'MF', ]
Go_mf <- arrange(Go_mf, desc(Count))
Go_mf <- Go_mf[1:5,]

go_res2 <- rbind(Go_bp, Go_cc, Go_mf)
write.csv(go_res2, file = "./GO_res2.csv")

GO_text <- paste0(go_res2$Description, '(', ')', ', ')
write.csv(GO_text, 'GO_text.csv', row.names = F)
go_res2$Description <- factor(go_res2$Description, levels = go_res2$Description)
# go_res2$Description <- factor(as.integer(go_res2$Description), labels = go_res2$Description)

CPCOLS <- c("#6495ED", "#8FBC8F", "#F4A460")
color <- brewer.pal(3,"Dark2")
colorl <- rep(color,each=5)

p1 <- ggplot(go_res2) +
  aes(x = Description, y = Count, fill = ONTOLOGY) +
  geom_bar(stat = "identity",colour="black") +
  #scale_fill_hue() +
  scale_fill_manual(values =color)+
  theme(
    axis.title=element_text(size=15,face="plain",color="black"),
    axis.text = element_text(size=12,face="plain",color="black"),
    axis.text.x = element_text(angle = 45,colour = colorl,hjust=1,vjust=1),
    axis.title.x = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 8, face = "bold"),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"),
    legend.direction = "horizontal",
    legend.position = c(0.8,0.9),
    legend.background = element_blank(),
    panel.background = element_rect(fill = "transparent",colour = "black"),
    
    plot.background = element_blank()
  )
p1
ggsave('01.go_res_Horizontal_bar.pdf',p1,w=15,h=10)
ggsave('01.go_res_Horizontal_bar.png',p1,w=15,h=10)

#纵向柱状图#
p1 <- ggplot(go_res2, 
             aes(x = reorder(Description, Count), y = Count, fill=ONTOLOGY)) + #x、y轴定义；根据ONTOLOGY填充颜色
  geom_bar(stat="identity", width=0.8) +  #柱状图宽度
  scale_fill_manual(values =color)+  #柱状图填充颜色
  facet_grid(ONTOLOGY~., scale = 'free_y', space = 'free_y')+
  coord_flip() +  #让柱状图变为纵向
  xlab("") +  #x轴标签
  ylab("Gene_Number") +  #y轴标签
  labs(title = "GO Terms Enrich")+  #设置标题
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(family="Times", face = "bold", color="gray50", size = 14),
        axis.text.y = element_text(family="Times", face = "bold", color="black", size = 14),
        legend.title = element_text(family="Times", face = "bold", size = 15), # 图例标题大小
        legend.text = element_text(family="Times", face = "bold", size = 15), # 图例标签文字大小
        axis.title = element_text(family="Times", face = "bold", size = 15), # 坐标轴标题大小
        legend.position = "right",
        plot.title = element_text(family="Times", face = "bold", size = 15, hjust = 0.45), # 标题设置
        panel.background = element_rect(fill = "#f2f2f2") # 面板背景颜色
  )
p1
ggsave('02.go_res_vertical_bar.pdf',p1,w=10,h=12)
ggsave('02.go_res_vertical_bar.png',p1,w=10,h=12)

## 1.2 GO弦表图-----------------------
DEGs <- read.csv('../../01_DEGs/GSE7307/DEG_sig.csv', row.names = 1, check.names = F)

genedata <- data.frame(ID = DEGs$symbol, logFC = DEGs$log2FoldChange) # 选择差异基因文件（DEGs）中的GeneSymbol和log2FoldChange做成单独一个数据框文件，这一步是为了得到差异基因的log2foldchange
genedata <- lc.tableToNum(genedata) # 要转成数值型

go <- data.frame(Category = go_res2$ONTOLOGY, 
                 ID = go_res2$ID, 
                 Term = go_res2$Description, 
                 Genes = gsub("/", ", ", go_res2$geneID), 
                 adj_pval = go_res2$p.adjust
)

go_circle <- circle_dat(go, genedata)

## 绘图
go_circl <- GOCircle(go_circle,
                     nsub = 15, # 指定GO trem的个数
                     rad1 = 2.5, # 内径大小
                     rad2 = 3.5, # 外径大小
                     label.size = 3, # GO标签大小
                     label.fontface = 'bold', # 字体格式设置
                     zsc.col = c('firebrick3', 'white', 'royalblue3'),# z-score颜色
                     lfc.col = c('firebrick3', 'royalblue3'), # 基因up或down的颜色
                     table.legend = T, # 右侧表格设置
)
ggsave('./03.go_circle.png', go_circl, width = 15, height = 8)
ggsave('./03.go_circle.pdf', go_circl, width = 15, height = 8, dpi = 1280)


# 2. KEGG富集分析---------------------------------------
rm(list = ls())
setwd('/data/nas1/huangyunxia/project/21_YQNJ_10407_5/')
if(!dir.exists('./05_GO+KEGG_enrichment')){
  dir.create('./05_GO+KEGG_enrichment')
}
setwd('./05_GO+KEGG_enrichment/')

library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
library(lance)
library(enrichplot)
library(GOplot)

if(!dir.exists('./KEGG')){
  dir.create('./KEGG')
}
setwd('./KEGG')

GO_database <- 'org.Hs.eg.db'  # GO是org.Hs.eg.db数据库
KEGG_database <- 'hsa' # KEGG是hsa数据库

inter_gene <- read.csv('../../03_venn/candi0.05.csv', check.names = F)

## gene ID转换
gene <- bitr(inter_gene$symbol, fromType = 'SYMBOL', toType = 'ENTREZID', OrgDb = GO_database)

KEGG <- enrichKEGG(gene$ENTREZID,
                   keyType = "kegg",
                   organism = KEGG_database,
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.5,
                   qvalueCutoff = 0.5)

kegg_res <- setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

write.csv(kegg_res@result, file = "./KEGG_res.csv")
temp1 <- kegg_res@result
temp1 <- temp1[temp1$pvalue < 0.05, ]

plot_data <- temp1[order(temp1$Count, decreasing = T), ]
if (nrow(temp1) > 10) {
  plot_data <- plot_data[c(1:10), ]
}else{
  plot_data <- plot_data
}
## 2.1 柱状图-----------------------
plot_data$Description <- factor(plot_data$Description, levels = plot_data$Description)
# go_res2$Description <- factor(as.integer(go_res2$Description), labels = go_res2$Description)

CPCOLS <- c("#6495ED", "#8FBC8F", "#F4A460")
color <- brewer.pal(3,"Dark2")
colorl <- rep(color,each=5)

p1 <- ggplot(plot_data) +
  aes(x = Description, y = Count, fill = -log10(pvalue)) +
  geom_bar(stat = "identity",colour="black") +
  #scale_fill_hue() +
  # scale_fill_manual(values =color)+
  scale_fill_gradient(low="lightblue",high="#CC6666")+
  theme(
    axis.title=element_text(size=15,face="plain",color="black"),
    axis.text = element_text(size=12,face="plain",color="black"),
    axis.text.x = element_text(angle = 45,colour = 'black',hjust=1,vjust=1),
    axis.title.x = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 8, face = "bold"),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"),
    legend.direction = "horizontal",
    legend.position = c(0.8,0.9),
    legend.background = element_blank(),
    panel.background = element_rect(fill = "transparent",colour = "black"),
    
    plot.background = element_blank()
  )
p1
ggsave('01.kegg_res_Horizontal_bar.pdf',p1,w=15,h=10)
ggsave('01.kegg_res_Horizontal_bar.png',p1,w=15,h=10)

plot_data <- mutate(plot_data, richFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))
#纵向柱状图#
p1 <- ggplot(plot_data, 
             aes(x = reorder(Description, richFactor), y = richFactor, fill = -log10(pvalue))) + #x、y轴定义；根据ONTOLOGY填充颜色
  geom_bar(stat="identity", width=0.8) +  #柱状图宽度
  # scale_fill_manual(values =color)+  #柱状图填充颜色
  # facet_grid(ONTOLOGY~., scale = 'free_y', space = 'free_y')+
  scale_fill_gradient(low="lightblue",high="#CC6666")+
  coord_flip() +  #让柱状图变为纵向
  xlab("") +  #x轴标签
  ylab("Gene_Number") +  #y轴标签
  labs(title = "KEGG Terms Enrich")+  #设置标题
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(family="Times", face = "bold", color="gray50", size = 14),
        axis.text.y = element_text(family="Times", face = "bold", color="black", size = 14),
        legend.title = element_text(family="Times", face = "bold", size = 15), # 图例标题大小
        legend.text = element_text(family="Times", face = "bold", size = 15), # 图例标签文字大小
        axis.title = element_text(family="Times", face = "bold", size = 15), # 坐标轴标题大小
        legend.position = "right",
        plot.title = element_text(family="Times", face = "bold", size = 15, hjust = 0.45), # 标题设置
        panel.background = element_rect(fill = "#f2f2f2") # 面板背景颜色
  )
p1
ggsave('02.kegg_res_vertical_bar.pdf',p1,w=10,h=12)
ggsave('02.kegg_res_vertical_bar.png',p1,w=10,h=12)

## 2.2 GO弦表图-----------------------
DEGs <- read.csv('../../01_DEGs/GSE7307/DEG_sig.csv', row.names = 1, check.names = F)

genedata <- data.frame(ID = DEGs$symbol, logFC = DEGs$log2FoldChange) # 选择差异基因文件（DEGs）中的GeneSymbol和log2FoldChange做成单独一个数据框文件，这一步是为了得到差异基因的log2foldchange
genedata <- lc.tableToNum(genedata) # 要转成数值型

go <- data.frame(Category = 'ALL', 
                 ID = plot_data$ID, 
                 Term = plot_data$Description, 
                 Genes = gsub("/", ", ", plot_data$geneID), 
                 adj_pval = plot_data$p.adjust
)

go_circle <- circle_dat(go, genedata)

kegg_res2 <- data.frame(Category = "ALL",
                        ID = plot_data$ID,
                        Term = plot_data$Description,
                        Genes = gsub("/", ", ", plot_data$geneID),
                        adj_pval = plot_data$p.adjust
)

kegg_circle <- circle_dat(kegg_res2, genedata)
#kegg_circle <- kegg_circle[c(1:500), ]
kegg_chord <- chord_dat(kegg_circle, genedata)

source('/data/nas1/xuguangxin/pipeline/KEGG_enrichment/pre_GOCluster.R.R')
source('/data/nas1/xuguangxin/pipeline/KEGG_enrichment/GOCluster.R.R')
kegg_c <- GOChord(kegg_chord, 
                  space = 0.02, #弦的间隔
                  gene.order = 'logFC', #基因排序方式
                  gene.space = 0.25, #基因名称和图的间隔
                  gene.size = 5, #基因名的大小
                  process.label = 13, # #GO Term字体大小
                  nlfc =1, #是否有logFC
                  border.size= 0.2, #彩虹边框大小
                  lfc.col=c('red','black','cyan')) #自定义logFC 颜色
kegg_c
ggsave(filename = './03.KEGG_chord1.pdf', kegg_c, w=12, h=14,family = 'Times')
ggsave(filename = './03.KEGG_chord.png', kegg_c, w=12, h=14, bg='white', dpi = 600)

