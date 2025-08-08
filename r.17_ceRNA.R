rm(list = ls())
setwd("/data/nas1/huangyunxia/project/21_YQNJ_10407_5/")
if (! dir.exists("./17_ceRNA/")){
  dir.create("./17_ceRNA")
}
setwd("./17_ceRNA")

library(multiMiR)
hubgene <- read.csv("../10_expression_verification/GSE7307/hub_gene.csv", row.names = 1)
colnames(hubgene) <- 'symbol'
hubgene$symbol
gene2mir <- get_multimir(org     = 'hsa',
                         target  = hubgene$symbol,
                         table   = 'predicted',
                         summary = TRUE,
                         predicted.cutoff.type = 'n',
                         predicted.cutoff= 500000)
table(gene2mir@data$database)
# diana_microt        elmmo    microcosm      miranda        mirdb 
# 144           56           29           51           94 
# pictar         pita   targetscan 
# 63           51           83 
mirdb <- gene2mir@data[gene2mir@data$database == "mirdb", ]
colnames(mirdb)
mirdb <- dplyr::select(mirdb, mature_mirna_acc, mature_mirna_id, target_symbol)
colnames(mirdb) <- c('miRNA_ID', 'miRNA', 'symbol')
write.csv(mirdb, "mirdb.csv")

miranda <- gene2mir@data[gene2mir@data$database == "miranda", ]
colnames(miranda)
miranda <- dplyr::select(miranda, mature_mirna_acc, mature_mirna_id, target_symbol)
colnames(miranda) <- c('miRNA_ID', 'miRNA', 'symbol')
write.csv(miranda, "miranda.csv")

microcosm <- gene2mir@data[gene2mir@data$database == "microcosm", ]
colnames(microcosm)
microcosm <- dplyr::select(microcosm, mature_mirna_acc, mature_mirna_id, target_symbol)
colnames(microcosm) <- c('miRNA_ID', 'miRNA', 'symbol')
write.csv(microcosm, "microcosm.csv")

targetscan <- gene2mir@data[gene2mir@data$database == "targetscan", ]
colnames(targetscan)
targetscan <- dplyr::select(targetscan, mature_mirna_acc, mature_mirna_id, target_symbol)
colnames(targetscan) <- c('miRNA_ID', 'miRNA', 'symbol')
write.csv(targetscan, "targetscan.csv")

diana_microt <- gene2mir@data[gene2mir@data$database == "diana_microt", ]
colnames(diana_microt)
diana_microt <- dplyr::select(diana_microt, mature_mirna_acc, mature_mirna_id, target_symbol)
colnames(diana_microt) <- c('miRNA_ID', 'miRNA', 'symbol')
write.csv(diana_microt, "diana_microt.csv")

inter_miRNA <- intersect(diana_microt$miRNA, mirdb$miRNA) %>% as.data.frame()
inter_miRNA <- mirdb$miRNA %>% as.data.frame()
inter_miRNA <- rbind(mirdb[mirdb$miRNA %in% inter_miRNA$., ], diana_microt[diana_microt$miRNA %in% inter_miRNA$., ])
inter_miRNA <- inter_miRNA[!duplicated(inter_miRNA), ]
table(inter_miRNA$symbol)
# CLPP HMGCR  NQO1  SORD 
# 6    37    27    17 
write.csv(inter_miRNA, "inter_miRNA.csv")
#lncRNA-------------------------------------------------------------------
rm(list = ls())
setwd("/data/nas1/huangyunxia/project/21_YQNJ_10407_5/")
if (! dir.exists("./17_ceRNA/")){
  dir.create("./17_ceRNA")
}
setwd("./17_ceRNA")

starbase <- read.table('/data/nas1/xuguangxin/pipeline/miRNA/lncRNA_miRNA_interaction.txt', header = T, check.names = F, sep = "\t")
mirna <- read.csv('./inter_miRNA.csv', row.names = 1)

lncRNA <- merge(starbase, mirna, by.x = "miRNAid", by.y = "miRNA_ID")
lncRNA <- lncRNA[which(lncRNA$clipExpNum > 4), ]
colnames(lncRNA)
lncRNA <- dplyr::select(lncRNA, geneName, miRNA, symbol)
colnames(lncRNA) <- c('lncRNA', 'miRNA', 'symbol')
lncRNA <- lncRNA[!duplicated(lncRNA), ]
table(lncRNA$symbol)
write.csv(lncRNA, "miRNA_lncRNA_gene.csv")

temp1 <- lncRNA[, c(1,2)]
colnames(temp1) <- c('var1', 'var2')
temp2 <- lncRNA[, c(2,3)]
colnames(temp2) <- c('var1', 'var2')

cytoscape_res <- rbind(temp1, temp2)
cytoscape_res <- cytoscape_res[!duplicated(cytoscape_res), ]
write.csv(cytoscape_res, "cytoscape_res.csv")

length(unique(lncRNA$lncRNA))
table(lncRNA$symbol)
# CLPP HMGCR  NQO1  SORD 
# 55   114    16    98 
# 桑基图--------------------------------
# rm(list = ls())
# setwd("/data/nas1/xuguangxin/project/18_BJTC-537-1/")
# if (! dir.exists("./14_ceRNA/")){
#   dir.create("./14_ceRNA")
# }
# setwd("./14_ceRNA")
# 
# library(ggalluvial)
# library(cols4all)
# 
# dat <- read.csv('./miRNA_lncRNA_gene.csv', row.names = 1)
# length(unique(dat$lncRNA))
# length(unique(dat$miRNA))
# 
# df <- to_lodes_form(dat[, 1 : ncol(dat)],
#                     axes = 1 : ncol(dat),
#                     id = "value")
# 
# # c4a_gui() #查看色板
# color <- rep(c4a('bold',7), 10)
# #绘图
# p1 <- ggplot(df, aes(x = x, fill=stratum, label=stratum,
#                      stratum = stratum, alluvium  = value))+#数据
#   geom_flow(width = 0.3,#连线宽度
#             curve_type = "sine",#曲线形状，有linear、cubic、quintic、sine、arctangent、sigmoid几种类型可供调整
#             alpha = 0.5,#透明度
#             color = 'white',#间隔颜色
#             size = 0.1)+#间隔宽度
#   geom_stratum(width = 0.28)+#图中方块的宽度
#   geom_text(stat = 'stratum', size = 4, color = 'black')+
#   scale_fill_manual(values = color)+#自定义颜色
#   theme_void()+#主题（无轴及网格线）
#   theme(legend.position = 'none')#去除图例
# p1
# ggsave(paste0('01.ceRNA_sanky.pdf'),p1,width = 8,height = 12)
# ggsave(paste0('01.ceRNA_sanky.png'),p1,width = 8,height = 12)