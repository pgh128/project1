rm(list = ls())
setwd("/data/nas1/huangyunxia/project/21_YQNJ_10407_5/")
if (! dir.exists("./03_venn")){
  dir.create("./03_venn")
}
setwd("./03_venn")
library(ggvenn)
diff <- read.csv('../01_DEGs/GSE7307/DEG_sig.csv')
modGene <- read.csv('../00_rawdata/Drug.csv')

# 整理数据，绘制Venn图
Venn_dat <- list('DEGs' = diff$symbol,
                 'key module genes' = modGene$Gene)


## 输出Venn图
pdf('Venn11.pdf',w=6,h=6,family="Times")
ggvenn(Venn_dat,
       c('DEGs', 'key module genes'),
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

png('Venn11.png',w=6,h=6,units="in", res = 300,family="times")
ggvenn(Venn_dat,
       c('DEGs', 'key module genes'),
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
candi_gene <- data.frame(symbol = intersect(diff$symbol, modGene$Gene))
write.csv(candi_gene,'candi0.05.csv',row.names = F)


