

# 1. GSE20864(芯片数据)-------------------------
library(tidyverse)
library(lance)
library(limma)
library(patchwork)
library(ggrepel)
library(ggthemes)
library(ggplot2)
library(ComplexHeatmap)

rm(list = ls())
setwd('/data/nas1/huangyunxia/project/21_YQNJ_10407_5/')
if(!dir.exists('./01_DEGs')){
  dir.create('./01_DEGs')
}
setwd('./01_DEGs/')

GEO_data <- 'GSE7307'
threshold_p <- 0.05
threshold_logfc <- 0.5

if(!dir.exists(paste0(GEO_data))){
  dir.create(paste0(GEO_data))
}
setwd(paste0(GEO_data))

# 训练集数据
train_data <- read.csv('../../00_rawdata/GSE7307/dat.GSE7307.csv', row.names = 1) %>% lc.tableToNum()
max(train_data)
# train_data <- log2(train_data + 0.1)
# keep <- rowSums(train_data > 1) >= 2 # 筛选掉低表达的基因
# train_data <- train_data[keep, ]

# 分组信息
group <- read.csv('../../00_rawdata/GSE7307/group.GSE7307.csv')
table(group$group)
group$group <- factor(group$group, levels = c("disease","control")) 
table(group$group)
limma_own <- function(data, group, p = 'p.adj', threshold_p = threshold_p, threshold_logfc = threshold_logfc){
  design <- cbind(control = ifelse(group$group == "control", 1, 0), 
                  disease = ifelse(group$group == "disease", 1, 0))
  contrast.matrix <- makeContrasts(contrasts = 'disease-control', levels = design)
  fit <- lmFit(data, design)
  fit2 <- contrasts.fit(fit, contrast.matrix)
  fit2 <- eBayes(fit2 , trend = TRUE)
  
  tempOutput <- topTable(fit2, coef = 1, n = nrow(fit2), adjust="fdr")  ###所有基因检验结果
  tempOutput <- na.omit(tempOutput) ## 去掉数据中有NA的行或列
  # 对p值进行判断
  if (p == 'p.adj') {
    DEG <- tempOutput
    DEG$change <- as.factor(ifelse(DEG$adj.P.Val < threshold_p & abs(DEG$logFC) >= threshold_logfc, 
                                   ifelse(DEG$logFC > threshold_logfc, 'Up', 'Down'), 'Not'))
    DEG_write <- cbind(symbol = rownames(DEG), DEG)
    sig_diff <- subset(DEG, DEG$adj.P.Val < threshold_p & abs(DEG$logFC) >= threshold_logfc)
    sig_diff_write <- cbind(symbol = rownames(sig_diff), sig_diff)
    return(list(DEG_res = DEG, sig_res = sig_diff_write, DEG_write = DEG_write, sig_write = sig_diff_write))
    
  }else if (p == 'p.value') {
    DEG <- tempOutput
    DEG$change <- as.factor(ifelse(DEG$P.Value < threshold_p & abs(DEG$logFC) >= threshold_logfc, 
                                   ifelse(DEG$logFC > threshold_logfc, 'Up', 'Down'), 'Not'))
    DEG_write <- cbind(symbol = rownames(DEG), DEG)
    sig_diff <- subset(DEG, DEG$P.Value < threshold_p & abs(DEG$logFC) >= threshold_logfc)
    sig_diff_write <- cbind(symbol = rownames(sig_diff), sig_diff)
    return(list(DEG_res = DEG, sig_res = sig_diff, DEG_write = DEG_write, sig_write = sig_diff_write))
  }
}

## p可选p.adj/p.value
DEGs_res <- limma_own(train_data, group, p = 'p.value', threshold_p, threshold_logfc)

DEG <- DEGs_res$DEG_res
sig_res <- DEGs_res$sig_res

DEG_write <- DEGs_res$DEG_write
colnames(DEG_write)[2] <- 'log2FoldChange'
colnames(DEG_write)[5] <- 'pvalue'
colnames(DEG_write)[6] <- 'adjp'
colnames(DEG_write)
sig_write <- DEGs_res$sig_write
colnames(sig_write)[2] <- 'log2FoldChange'
colnames(sig_write)[5] <- 'pvalue'
colnames(DEG_write)[6] <- 'adjp'
colnames(sig_write)
table(DEG_write$change)

write.csv(DEG_write, file = paste0('DEG_all.csv'))
write.csv(sig_write, file = paste0('DEG_sig.csv'))


# 4. 热图------------------------------------------
rm(list = ls())
setwd('/data/nas1/huangyunxia/project/21_YQNJ_10407_5/')
if(!dir.exists('./01_DEGs')){
  dir.create('./01_DEGs')
}
setwd('./01_DEGs/')

GEO_data <- 'GSE7307'

if(!dir.exists(paste0(GEO_data))){
  dir.create(paste0(GEO_data))
}
setwd(paste0(GEO_data))

# pheatmap
suppressMessages(library(pheatmap))
suppressMessages(library(RColorBrewer))
library(ComplexHeatmap)

train_data <- read.csv('../../00_rawdata/GSE7307/dat.GSE7307.csv', row.names = 1, check.names = F)
max(train_data)
# train_data <- log2(train_data + 1)
colnames(train_data) <- gsub('.', '-', colnames(train_data), fixed = TRUE)
group <- read.csv('../../00_rawdata/GSE7307/group.GSE7307.csv')
group <- group[order(group$group), ]
train_data <- train_data[, group$sample]

DEG <- read.csv('../../01_DEGs/GSE7307/DEG_all.csv', row.names = 1, check.names = F)
sig_diff <- read.csv('../../01_DEGs/GSE7307/DEG_sig.csv', row.names = 1, check.names = F)
table(DEG$change)
# Down   Not    Up 
# 193 34151   350 

dat_rep <- DEG[rownames(DEG) %in%
                 rownames(rbind(head(sig_diff[order(sig_diff$log2FoldChange, decreasing = T), ], 10),
                                head(sig_diff[order(sig_diff$log2FoldChange, decreasing = F), ], 10))), ]
# dat_rep <- sig_diff
# 
# dat_rep <- sig_diff[order(abs(sig_diff$pvalue)), ]
# dat_rep <- dat_rep[1 : 50, ]

dat_rep <- dat_rep[order(dat_rep$change), ]
exprSet <- train_data
mat <- exprSet[(rownames(dat_rep)),]
mat <- t(scale(t(mat)))
mat[mat>2] <- 2
mat[mat <- 2] <- -2

group$group <- factor(group$group, levels = c( "control","disease"))
annotation_col <- data.frame(
  Group = group$group,
  row.names = group$sample
)
ann_colors <- list(
  Group = c(control="#66C2A5", disease="#FC8D62"),
  Expression = c(Up="#c82423",Down="#2878b5")
)

mat <- mat[, group[order(group$group),]$sample]

# phtmap <- pheatmap::pheatmap(mat, 
#                              show_colnames = T, 
#                              show_rownames = T,
#                              cluster_cols = F,
#                              cluster_rows = F,
#                              # scale = "row",
#                              annotation_col = annotation_col,
#                              # annotation_row = gene_col,
#                              annotation_colors = ann_colors,
#                              color = colorRampPalette(c("navy", "white", "firebrick3"))(50))
# ggsave(paste0('02.', GEO_data, '_phtmap.png'), phtmap, width = 8, height = 6)
# ggsave(paste0('02.', GEO_data, '_phtmap.pdf'), phtmap, width = 8, height = 6, dpi = 600)


pdf(paste0('02.', GEO_data, '_heatmap.pdf'),  w=8,h=8,family='Times')
densityHeatmap(mat ,title = "Distribution as heatmap", ylab = " ",height = unit(3, "cm")) %v%
  HeatmapAnnotation(Group = group$group, col = list(Group = c("disease" = "#B72230", "control" = "#104680"))) %v%
  Heatmap(mat, 
          row_names_gp = gpar(fontsize = 9),
          show_column_names = F,
          show_row_names = T,
          ###show_colnames = FALSE,
          name = "expression", 
          ###cluster_cols = F,
          cluster_rows = T,
          height = unit(6, "cm"),
          #cluster_columns = FALSE,
          ###cluster_rows = FALSE,
          col = colorRampPalette(c("#0A878D", "white","#D80305"))(100))
dev.off()

png(paste0('02.', GEO_data, '_heatmap.png'),  w=8,h=8,units = 'in', res = 600)
densityHeatmap(mat ,title = "Distribution as heatmap", ylab = " ",height = unit(3, "cm")) %v%
  HeatmapAnnotation(Group = group$group, col = list(Group = c("disease" = "#B72230", "control" = "#104680"))) %v%
  Heatmap(mat, 
          row_names_gp = gpar(fontsize = 9),
          show_column_names = F,
          show_row_names = T,
          ###show_colnames = FALSE,
          name = "expression", 
          ###cluster_cols = F,
          cluster_rows = T,
          height = unit(6, "cm"),
          #cluster_columns = FALSE,
          ###cluster_rows = FALSE,
          col = colorRampPalette(c("#0A878D", "white","#D80305"))(100))
dev.off()


# 5.火山图-------------------------------------------
# rm(list = ls())
# setwd('/data/nas1/huangyunxia/project/02_YQKM_20415_1/')
# if(!dir.exists('./01_DEGs')){
#   dir.create('./01_DEGs')
# }
# setwd('./01_DEGs/')
# 
# GEO_data <- 'GSE2208'
# 
# if(!dir.exists(paste0(GEO_data))){
#   dir.create(paste0(GEO_data))
# }
# setwd(paste0(GEO_data))

library(tidyverse)
library(lance)
library(DESeq2)
library(patchwork)
library(ggrepel)
library(ggthemes)
library(ggplot2)
library(ComplexHeatmap)

threshold_p <- 0.05
threshold_logfc <- 0.5

DEG <- read.csv('./DEG_all.csv', row.names = 1, check.names = F)
sig_diff <- read.csv('./DEG_sig.csv', row.names = 1, check.names = F)

DEG <- na.omit(DEG)
dat_rep <- DEG[rownames(DEG) %in%
                 rownames(rbind(head(sig_diff[order(sig_diff$log2FoldChange, decreasing = T), ], 10),
                                head(sig_diff[order(sig_diff$log2FoldChange, decreasing = F), ], 10))), ]

volcano_plot <- ggplot(data = DEG, aes(x = log2FoldChange, y = -log10(pvalue), color = change)) +
  scale_color_manual(values = c("#104680", "darkgray","firebrick3")) + # 设置颜色
  geom_point(size = 1.2, alpha = 0.4, na.rm = T) + # 设置点的大小和透明度
  theme_bw(base_size = 12, base_family = "Times") + # 添加主题
  geom_vline(xintercept = c(-threshold_logfc,threshold_logfc), # 给x坐标轴的-1,1处添加竖线
             lty = 4, # lty参数设置竖线的形式（直线，虚线等）
             col = "black", # 竖线颜色设置为黑色
             lwd = 0.4 # 设置线条的宽度
  ) +
  # scale_x_continuous(limits = c(-10,15)) + # x坐标轴范围
  geom_hline(yintercept = -log10(0.05), # 给x坐标轴的-1,1处添加竖线
             lty = 4, # lty参数设置竖线的形式（直线，虚线等）
             col = "black", # 竖线颜色设置为黑色
             lwd = 0.4 # 设置线条的宽度
  ) +
  theme(
    # legend.position = 'right',  # 标签的位置
    legend.position = c(0,1),
    legend.background = element_rect(fill = "white", color = "black", size = 0.2),
    panel.grid = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(face="bold",color="black",family = "Times",size=12),
    plot.title = element_text(hjust = 0.5, face = "bold",color = "black",family = "Times",size = 18),
    axis.text.x = element_text(face = "bold",color = "black",size = 12),
    axis.text.y = element_text(face = "bold",color = "black",size = 12),
    axis.title.x = element_text(face = "bold",color = "black",family = "Times",size = 18),
    axis.title.y = element_text(face = "bold",color = "black",family = "Times",size = 18),
    plot.subtitle = element_text(hjust = 0.5,family = "Times", size = 12, face = "italic", colour = "black"),
    legend.justification = c(0,1)
  ) +
  geom_label_repel(data = dat_rep, 
                   aes(label = rownames(dat_rep)), 
                   max.overlaps = 20, 
                   size = 3, 
                   box.padding = unit(0.5, "lines"), 
                   min.segment.length = 0,
                   point.padding = unit(0.8, "lines"),
                   segment.color = "black", 
                   color = "black",
                   show.legend = FALSE 
  ) +
  labs(x = "log2(Fold_Change)",y = "-log10(pvalue)",
       title = "Disease vs Control",
       subtitle = paste(sprintf('pvalue:  %.2f;', 0.05),
                        sprintf("log2FC: %.2f;", threshold_logfc),
                        sprintf('Up: %1.0f; Down: %1.0f;', table(sig_diff$change)[2], table(sig_diff$change)[1]),
                        sprintf('Total: %1.0f', dim(sig_diff)[1])))
volcano_plot
ggsave(paste0('01.', GEO_data, '_volcano.png'), volcano_plot, width = 8, height = 8)
ggsave(paste0('01.', GEO_data, '_volcano.pdf'), volcano_plot, width = 8, height = 8, dpi = 600,family = 'Times')



