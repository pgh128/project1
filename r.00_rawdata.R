
# 1. GSE7307(芯片数据)---------------------------------------
rm(list = ls())
setwd('/data/nas1/huangyunxia/project/21_YQNJ_10407_5/')
if(!dir.exists('./00_rawdata')){
  dir.create('./00_rawdata')
}
setwd('./00_rawdata/')

### 常规情况（非高通量数据可以在GEO数据库直接用getGEO函数读取，否则要自己手动到网站下载表达矩阵）
library(GEOquery)
library(tidyverse)
library(lance)
library(dplyr)

GEO_data <- 'GSE7307'
gene_annotation <- 'GPL570'

if(!dir.exists(paste0(GEO_data))){
  dir.create(paste0(GEO_data))
}
setwd(paste0(GEO_data))

gset <- getGEO(GEO_data , # 前面创建GEO_data对象
               destdir = '.',
               GSEMatrix = T,
               getGPL = F) # getGEO函数自动从官网中获取对应的数据集
# gset$GSE89748_series_matrix.txt.gz@annotation
expr <- exprs(gset[[1]]) # 将获取的数据集的表达矩阵提取出来，如果没有表达矩阵，说明是高通量数据需要到网站自己下载
qx <- as.numeric(quantile(expr, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0) ||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
if (LogC) { 
  expr[which(expr <= 0)] <- NaN
  expr <- log2(expr + 0.1) 
  print("log2 transform finished")
}else{
  print("log2 transform not needed")
}
expr <- as.data.frame(expr)

gpl <- getGEO(gene_annotation, destdir = '.') 
gpl <- Table(gpl)
colnames(gpl)
probe2symbol <- dplyr::select(gpl, 'ID', 'Gene Symbol')
probe2symbol <- filter(probe2symbol, `Gene Symbol` != '')
probe2symbol <- separate(probe2symbol, `Gene Symbol`, into = c('symbol','drop'), sep = '///')
probe2symbol <- dplyr::select(probe2symbol, -drop)
names(probe2symbol) <- c('ID', 'symbol')
probe2symbol <- probe2symbol[probe2symbol$symbol != ' --- ', ]
probe2symbol$symbol <- gsub(' ', '', probe2symbol$symbol)

dat <- expr
dat$ID <- rownames(dat)
dat$ID <- as.character(dat$ID)
probe2symbol$ID <- as.character(probe2symbol$ID)

dat <- dat %>%
  merge(probe2symbol, by='ID')%>%
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol, everything())%>%     ## 重新排列
  mutate(rowMean = rowMeans(.[grep('GSM', names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol, .keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)%>%     ## 反向选择去除rowMean这一列
  tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除

# protein_gene <- read.delim2('/data/nas1/xuguangxin/pipeline/PCG/PCG.xls(v22)')
# dat <- dat[rownames(dat) %in% protein_gene$gene_name, ]

a <- gset[[1]]
pd <- pData(a)
# write.csv(pd, 'pd.csv')
colnames(pd)
#table(pd$title)
table(pd$characteristics_ch1.3)
table(pd$characteristics_ch1)
pd4 <- pd[pd$characteristics_ch1 %in% 'Tissue/Cell Line [C]: prostate gland', ]
pd5 <- pd[pd$characteristics_ch1 %in% 'Tissue/Cell Line [C]: prostate_gland', ]
pd <- rbind( pd4,pd5)
table(pd$`Disease type:ch1`)
#pd1 <- pd[pd$source_name_ch1.3 %in% '', ]
# pd2 <- pd[pd$characteristics_ch1.3 %in% 'Disease type: BPH', ]
# pd3 <- pd[pd$characteristics_ch1.3 %in% 'Disease type: Normal', ]
# pd <- rbind( pd2,pd3)
group <- data.frame(sample = pd$geo_accession, group = pd$`Disease type:ch1`)
table(group$group)

#group <- group[group$group %in% c('category: Control', 'category: KD'), ]
group$group <- ifelse(grepl("Normal", group$group), "control", "disease")
#group$group <- ifelse(group$group == 'subject group: CNTL; healthy control', 'control', 'disease')
table(group$group)

dat <- dat[, colnames(dat) %in% group$sample]
dat <- dat[, colnames(dat) != 'GSM175938']
dat <- na.omit(dat)
group <- group[group$sample %in% colnames(dat), ]

write.csv(dat, file = paste0('dat.', GEO_data, '.csv'))
write.csv(group, file = paste0('group.', GEO_data, '.csv'), row.names = F)


# 1. GSE132714(高通量测序数据)---------------------------------------
rm(list = ls())
setwd('/data/nas1/huangyunxia/project/21_YQNJ_10407_5/')
if(!dir.exists('./00_rawdata')){
  dir.create('./00_rawdata')
}
setwd('./00_rawdata/')

GEO_data <- 'GSE132714'

if(!dir.exists(paste0(GEO_data))){
  dir.create(paste0(GEO_data))
}
setwd(paste0(GEO_data))

urld <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
path <- paste(urld, "acc=GSE132714", "file=GSE132714_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="&");
tbl <- as.matrix(data.table::fread(path, header=T, colClasses="integer"), rownames="GeneID")
ncol(tbl)
expr <- as.data.frame(tbl)
write.csv(expr, paste0(GEO_data, '__raw_count.csv'))
expr <- read.csv('./GSE132714__raw_count.csv', row.names = 1, check.names = F)
# load gene annotations 
apath <- paste(urld, "type=rnaseq_counts", "file=Human.GRCh38.p13.annot.tsv.gz", sep="&")
annot <- data.table::fread(apath, header=T, quote="", stringsAsFactors=F, data.table=F)
rownames(annot) <- annot$GeneID
write.csv(annot, 'gene_annoation.csv')
annot <- read.csv('./gene_annoation.csv', row.names = 1, check.names = F)

table(annot$GeneType)
annot <- annot[annot$GeneType == 'protein-coding', ]
colnames(annot)
probe2symbol <- dplyr::select(annot, 'GeneID', 'Symbol')
probe2symbol <- filter(probe2symbol, `Symbol` != '')
names(probe2symbol) <- c('ID', 'symbol')
probe2symbol <- na.omit(probe2symbol)

expr$ID <- rownames(expr)
dat <- expr
dat$ID <- as.character(dat$ID)
probe2symbol$ID <- as.character(probe2symbol$ID)

dat <- dat %>%
  merge(probe2symbol, by='ID')%>%
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol, everything())%>%     ## 重新排列
  mutate(rowMean = rowMeans(.[grep('GSM', names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol, .keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)%>%     ## 反向选择去除rowMean这一列
  tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除

gset <- getGEO(GEO_data ,
               destdir = '.',
               GSEMatrix = T,
               getGPL = F) 
a <- gset[[1]]
pd <- pData(a)
# write.csv(pd, 'pd.csv')
table(pd$characteristics_ch1)
group <- data.frame(sample = pd$geo_accession, group = pd$characteristics_ch1)
table(group$group)
group$group <- ifelse(group$group == 'condition: control', 'control', 'disease')
table(group$group) 
group <- group[order(group$group), ]
# colnames(dat) <- gsub('X', '', colnames(dat))
# colnames(dat) <- gsub('.', '-', colnames(dat), fixed = T)

colnames(dat)
group$sample
dat <- dat[, colnames(dat) %in% group$sample]
dat <- na.omit(dat)
group <- group[group$sample %in% colnames(dat), ]

write.csv(dat, file = paste0('dat.', GEO_data, '_count.csv'))
write.csv(group, file = paste0('group.', GEO_data, '.csv'), row.names = F)

## FPKM
colnames(annot)
gene_length <- dplyr::select(annot, Symbol, Length)

countToFpkm <- function(counts, effLen){
  N <- sum(counts)
  exp( log(counts) + log(1e9) - log(effLen) - log(N) )
}

dat <- dat[gene_length$Symbol, ]
expr_fpkm <- apply(dat, 2, countToFpkm, effLen = gene_length$Length)
qx <- as.numeric(quantile(expr_fpkm, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0) ||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
if (LogC) { 
  #expr_fpkm[which(expr_fpkm <= 0)] <- NaN
  expr_fpkm <- log2(expr_fpkm+1) 
  print("log2 transform finished")
}else{
  print("log2 transform not needed")
}
expr_fpkm <- data.frame(expr_fpkm)
write.csv(expr_fpkm, file = paste0('dat.', GEO_data, '_fpkm.csv'))


# 1. GSE119195(芯片数据)---------------------------------------
rm(list = ls())
setwd('/data/nas1/huangyunxia/project/21_YQNJ_10407_5/')
if(!dir.exists('./00_rawdata')){
  dir.create('./00_rawdata')
}
setwd('./00_rawdata/')

### 常规情况（非高通量数据可以在GEO数据库直接用getGEO函数读取，否则要自己手动到网站下载表达矩阵）
library(GEOquery)
library(tidyverse)
library(lance)
library(dplyr)

GEO_data <- 'GSE119195'
gene_annotation <- 'GPL6244'

if(!dir.exists(paste0(GEO_data))){
  dir.create(paste0(GEO_data))
}
setwd(paste0(GEO_data))

gset <- getGEO(GEO_data , # 前面创建GEO_data对象
               destdir = '.',
               GSEMatrix = T,
               getGPL = F) # getGEO函数自动从官网中获取对应的数据集
# gset$GSE89748_series_matrix.txt.gz@annotation
expr <- exprs(gset[[1]]) # 将获取的数据集的表达矩阵提取出来，如果没有表达矩阵，说明是高通量数据需要到网站自己下载
qx <- as.numeric(quantile(expr, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0) ||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
if (LogC) { 
  expr[which(expr <= 0)] <- NaN
  expr <- log2(expr + 0.1) 
  print("log2 transform finished")
}else{
  print("log2 transform not needed")
}
expr <- as.data.frame(expr)

gpl <- getGEO(gene_annotation, destdir = '.') 
gpl <- Table(gpl)
colnames(gpl)
probe2symbol <- dplyr::select(gpl, 'ID', 'gene_assignment')
probe2symbol <- filter(probe2symbol, `gene_assignment` != '')
probe2symbol <- separate(probe2symbol, `gene_assignment`, into = c('symbol','drop'), sep = '//')
probe2symbol <- dplyr::select(probe2symbol, -symbol)
names(probe2symbol) <- c('ID', 'symbol')
probe2symbol <- probe2symbol[probe2symbol$symbol != ' --- ', ]
probe2symbol$symbol <- gsub(' ', '', probe2symbol$symbol)
probe2symbol <- na.omit(probe2symbol)

dat <- expr
dat$ID <- rownames(dat)
dat$ID <- as.character(dat$ID)
probe2symbol$ID <- as.character(probe2symbol$ID)

dat <- dat %>%
  merge(probe2symbol, by='ID')%>%
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol, everything())%>%     ## 重新排列
  mutate(rowMean = rowMeans(.[grep('GSM', names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol, .keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)%>%     ## 反向选择去除rowMean这一列
  tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除

# protein_gene <- read.delim2('/data/nas1/xuguangxin/pipeline/PCG/PCG.xls(v22)')
# dat <- dat[rownames(dat) %in% protein_gene$gene_name, ]

a <- gset[[1]]
pd <- pData(a)
# write.csv(pd, 'pd.csv')
colnames(pd)
#table(pd$title)
table(pd$characteristics_ch1)
table(pd$source_name_ch1)
# pd1 <- pd[pd$source_name_ch1 %in% 'peripheral blood samples from healthy control', ]
# pd2 <- pd[pd$source_name_ch1 %in% 'peripheral blood samples from patient with diabetes mellitus', ]
# pd3 <- pd[pd$source_name_ch1 %in% 'peripheral blood samples from pantient with diabetes mellitus', ]
# pd <- rbind(pd1, pd2,pd3)
group <- data.frame(sample = pd$geo_accession, group = pd$characteristics_ch1)
table(group$group)
#group <- group[group$group %in% c('category: Control', 'category: KD'), ]
group$group <- ifelse(grepl("disease state: normal", group$group), "control", "disease")
#group$group <- ifelse(group$group == 'subject group: CNTL; healthy control', 'control', 'disease')
table(group$group)

dat <- dat[, colnames(dat) %in% group$sample]
#dat <- dat[, colnames(dat) != 'GSM1894671']
dat <- na.omit(dat)
group <- group[group$sample %in% colnames(dat), ]

write.csv(dat, file = paste0('dat.', GEO_data, '.csv'))
write.csv(group, file = paste0('group.', GEO_data, '.csv'), row.names = F)


# 1. GSE6099(芯片数据)---------------------------------------
rm(list = ls())
setwd('/data/nas1/huangyunxia/project/21_YQNJ_10407_5/')
if(!dir.exists('./00_rawdata')){
  dir.create('./00_rawdata')
}
setwd('./00_rawdata/')

### 常规情况（非高通量数据可以在GEO数据库直接用getGEO函数读取，否则要自己手动到网站下载表达矩阵）
library(GEOquery)
library(tidyverse)
library(lance)
library(dplyr)

GEO_data <- 'GSE6099'
gene_annotation <- 'GPL2013'

if(!dir.exists(paste0(GEO_data))){
  dir.create(paste0(GEO_data))
}
setwd(paste0(GEO_data))

gset <- getGEO(GEO_data , # 前面创建GEO_data对象
               destdir = '.',
               GSEMatrix = T,
               getGPL = F) # getGEO函数自动从官网中获取对应的数据集
# gset$GSE89748_series_matrix.txt.gz@annotation
expr <- exprs(gset[[1]]) # 将获取的数据集的表达矩阵提取出来，如果没有表达矩阵，说明是高通量数据需要到网站自己下载
qx <- as.numeric(quantile(expr, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0) ||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
if (LogC) { 
  expr[which(expr <= 0)] <- NaN
  expr <- log2(expr + 0.1) 
  print("log2 transform finished")
}else{
  print("log2 transform not needed")
}
expr <- as.data.frame(expr)

gpl <- getGEO(gene_annotation, destdir = '.') 
gpl <- Table(gpl)
colnames(gpl)
probe2symbol <- dplyr::select(gpl, 'ID', 'GENE')
probe2symbol <- filter(probe2symbol, `GENE` != '')
probe2symbol <- separate(probe2symbol, `GENE`, into = c('symbol','drop'), sep = ' | ')
probe2symbol <- dplyr::select(probe2symbol, -drop)
names(probe2symbol) <- c('ID', 'symbol')
probe2symbol <- probe2symbol[probe2symbol$symbol != '---', ]
probe2symbol$symbol <- gsub(' ', '', probe2symbol$symbol)
probe2symbol <- na.omit(probe2symbol)

dat <- expr
dat$ID <- rownames(dat)
dat$ID <- as.character(dat$ID)
probe2symbol$ID <- as.character(probe2symbol$ID)

dat <- dat %>%
  merge(probe2symbol, by='ID')%>%
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol, everything())%>%     ## 重新排列
  mutate(rowMean = rowMeans(.[grep('GSM', names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol, .keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)%>%     ## 反向选择去除rowMean这一列
  tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除

# protein_gene <- read.delim2('/data/nas1/xuguangxin/pipeline/PCG/PCG.xls(v22)')
# dat <- dat[rownames(dat) %in% protein_gene$gene_name, ]

a <- gset[[1]]
pd <- pData(a)
# write.csv(pd, 'pd.csv')
colnames(pd)
#table(pd$title)
table(pd$characteristics_ch1)
table(pd$source_name_ch1)
# pd1 <- pd[pd$source_name_ch1 %in% 'peripheral blood samples from healthy control', ]
# pd2 <- pd[pd$source_name_ch1 %in% 'peripheral blood samples from patient with diabetes mellitus', ]
# pd3 <- pd[pd$source_name_ch1 %in% 'peripheral blood samples from pantient with diabetes mellitus', ]
# pd <- rbind(pd1, pd2,pd3)
group <- data.frame(sample = pd$geo_accession, group = pd$characteristics_ch1)
table(group$group)
#group <- group[group$group %in% c('category: Control', 'category: KD'), ]
group$group <- ifelse(grepl("disease state: normal", group$group), "control", "disease")
#group$group <- ifelse(group$group == 'subject group: CNTL; healthy control', 'control', 'disease')
table(group$group)

dat <- dat[, colnames(dat) %in% group$sample]
#dat <- dat[, colnames(dat) != 'GSM1894671']
dat <- na.omit(dat)
group <- group[group$sample %in% colnames(dat), ]

write.csv(dat, file = paste0('dat.', GEO_data, '.csv'))
write.csv(group, file = paste0('group.', GEO_data, '.csv'), row.names = F)
