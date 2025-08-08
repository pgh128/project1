# 1. 基因在人类染色体上的分布----------
rm(list = ls())
setwd("/data/nas1/huangyunxia/project/21_YQNJ_10407_5/")
if (! dir.exists("./15_cell_localization/")){
  dir.create("./15_cell_localization")
}
setwd("./15_cell_localization")

library(OmicCircos)
library(S4Vectors)
library(tidyverse)
library(rtracklayer)
library(RCircos)

#gene
DEG <- read.csv('../01_DEGs/GSE7307/DEG_sig.csv', row.names = 1)
gene <- read.csv('../10_expression_verification/GSE7307/hub_gene.csv', row.names = 1)
colnames(gene) <- 'symbol'
# hub_gene <- read.csv('../07_Lasso/lasso_genes.csv', row.names = 1)

dat_rep <- DEG[rownames(DEG) %in% gene$symbol,]
gene <- data.frame(Symbol = rownames(dat_rep), change=dat_rep$change)
gene$colour <- ifelse(gene$change=='Up','red','blue')

#染色体位置
hg19.gencode.gtf <- import.gff(con = '/data/nas1/xuguangxin/pipeline/gtf/gencode.v19.annotation.gtf.gz')
chr<-data.frame(hg19.gencode.gtf)
chr<-subset(chr,source=='HAVANA' & type=='gene')  ##HAVANA
chr<-chr[chr$gene_name %in% gene$Symbol, ] 
chr <- chr[chr$gene_status=='KNOWN', ]

RCircos.Gene.Label <- data.frame(chr$seqnames,
                                 chr$start,
                                 chr$end,
                                 chr$gene_name)  
data(RCircos.Gene.Label.Data)
colnames(RCircos.Gene.Label) <- colnames(RCircos.Gene.Label.Data)

RCircos.Gene.Label$pos <- NA
cnt <- 1
while (cnt < nrow(chr)+1) {
  RCircos.Gene.Label$pos[cnt] <- mean(c(RCircos.Gene.Label$chromStart[cnt],
                                        RCircos.Gene.Label$chromEnd[cnt])
  )
  cnt = cnt + 1
}
gene_fus<-data.frame(chr=RCircos.Gene.Label$Chromosome,
                     pos=RCircos.Gene.Label$pos,
                     Symbol=RCircos.Gene.Label$Gene,
                     gene=RCircos.Gene.Label$Gene)

#基因上下调
gene_chr <- merge(gene_fus, gene, by='Symbol')
gene_chr <- gene_chr[, -1]
colnames(gene_chr)[3] <- 'Symbol'
gene_chr <- gene_chr[order(gene_chr$pos, decreasing = F),]
gene_chr <- gene_chr[order(gene_chr$chr, decreasing = F),]
chrom <- unique(gene_fus$chr)
gene_chr$chr <- factor(gene_chr$chr, levels = chrom)

#表达
expr <- read.csv('../00_rawdata/GSE7307/dat.GSE7307.csv', row.names = 1, check.names = F)
group <- read.csv(file = '../00_rawdata/GSE7307/group.GSE7307.csv')

x<-expr
mat <- t(scale(t(x)))#归一化
# mat <- x
# mat <- 2^mat-1
# mat <- log2(mat+0.01)
mat[mat < (-2)] <- (-2)
mat[mat > 2] <- 2
expr <- mat

##disease
disease <- subset(group, group == 'disease')
exp_gene_disease <- subset(expr, select=disease$sample) %>% as.data.frame() ##33个
exp_gene_disease$Symbol <- rownames(exp_gene_disease)
chr_heatmap1 <- merge(gene_fus,exp_gene_disease, by='Symbol')
chr_heatmap1 <- chr_heatmap1[, -1]

##control
control <- subset(group, group == 'control')
exp_gene_control <- subset(expr,select=control$sample) %>% as.data.frame() ##33个
exp_gene_control$Symbol <- rownames(exp_gene_control)
chr_heatmap2 <- merge(gene_fus, exp_gene_control,by='Symbol')
chr_heatmap2 <- chr_heatmap2[, -1]


#logfc
logfc <- DEG
logfc <- data.frame(Symbol = rownames(DEG), logfc = DEG$log2FoldChange)
logfc<-merge(gene_chr,logfc, by='Symbol')
logfc <- logfc[,c('chr', 'pos', 'Symbol', 'logfc', 'colour')]
logfc <- logfc[order(logfc$pos,decreasing = F),]
logfc <- logfc[order(logfc$chr,decreasing = F),]
chrom <- unique(gene_fus$chr)
logfc$chr <- factor(logfc$chr, levels = chrom)

pdf('01.gene_OmicCircos.pdf',w=9,h=9,family='Times')
par(mfrow = c(1,1),pin = c(5,5), mar = c(6,6,6,5),family='Times',font=2)
plot(c(1,800),c(1,800),type='n',axes=F,xlab='',ylab='',main='')
circos(R=330,cir = 'hg18',W=40,mapping=gene_chr,type = 'label',side = 'out',col=gene_chr$colour,cex =0.8,lwd = 1)  
circos(R=300,cir = 'hg18',W=10,type = 'chr',print.chr.lab = T,scale = T,cex=10)  ##
circos(R=220,cir = 'hg18',W=80,mapping = chr_heatmap1,col.v = 4,type = 'heatmap2',cluster = F,col.bar = F,lwd = 1,col = 'black')  ##lwd 线段宽度
circos(R=140,cir = 'hg18',W=80,mapping = chr_heatmap2,col.v = 4,type = 'heatmap2',cluster = F,col.bar = F,lwd = -1,col = 'black')
circos(R=90,cir="hg18",W=50,mapping=logfc,col.v=4,type="s",B=TRUE,col=logfc$colour)
#circos(R=80, cir="hg19", W=50, mapping=gene_link2, type="link2", lwd=2, col='blue') 
#circos(R=80, cir="hg19", W=50, mapping=gene_link1, type="link2", lwd=2, col='red')
dev.off()

png('01.gene_OmicCircos.png',w=9,h=9,units='in',res=600,family='Times')
par(mfrow = c(1,1),pin = c(5,5), mar = c(6,6,6,5),family='Times',font=2)
plot(c(1,800),c(1,800),type='n',axes=F,xlab='',ylab='',main='')
circos(R=330,cir = 'hg18',W=40,mapping=gene_chr,type = 'label',side = 'out',col=gene_chr$colour,cex =0.8,lwd = 1)  
circos(R=300,cir = 'hg18',W=10,type = 'chr',print.chr.lab = T,scale = T,cex=10)  ##
circos(R=220,cir = 'hg18',W=80,mapping = chr_heatmap1,col.v = 4,type = 'heatmap2',cluster = F,col.bar = F,lwd = 1,col = 'black')  ##lwd 线段宽度
circos(R=140,cir = 'hg18',W=80,mapping = chr_heatmap2,col.v = 4,type = 'heatmap2',cluster = F,col.bar = F,lwd = -1,col = 'black')
circos(R=90,cir="hg18",W=50,mapping=logfc,col.v=4,type="s",B=TRUE,col=logfc$colour)
#circos(R=80, cir="hg19", W=50, mapping=gene_link2, type="link2", lwd=2, col='blue') 
#circos(R=80, cir="hg19", W=50, mapping=gene_link1, type="link2", lwd=2, col='red')
dev.off()

