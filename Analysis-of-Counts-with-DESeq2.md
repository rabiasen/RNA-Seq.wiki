###  Set the working directory
setwd("....")

#Install and load packages
BiocManager::install("DESeq2")
library(DESeq2)
BiocManager::install("tidyverse")
library(tidyverse)
BiocManager::install("apeglm")
library(apeglm)
BiocManager::install("EnhancedVolcano")
library(EnhancedVolcano)

#Read in counts data
counts_data <- as.data.frame(read.csv('countmatrix.csv'))
counts_data <- counts_data %>% remove_rownames %>% column_to_rownames(var="X")
colData <-as.data.frame(read.csv('metadata.csv'))
colData <- colData %>% remove_rownames %>% column_to_rownames(var="Sample")
all(colnames(counts_data) %in% rownames(colData)) #TRUE
all(colnames(counts_data) == rownames(colData))  #TRUE

dds <- DESeqDataSetFromMatrix(countData = counts_data,colData = colData, design = ~condition )

# pre-filtering: removing rows with low gene counts
# keeping rows that have at least 9 reads (samplesize=10)
keep <- rowSums(counts(dds)) >= 9
dds <- dds[keep,]
dds 

# set the factor level- or using relevel, just specifying the reference level
dds$condition <- relevel(dds$condition, ref = "Control")

----------------------Differential expression analysis----------------------
dds <- DESeq(dds)
res <- results(dds)

#Annotation
library("org.Mm.eg.db")
columns(org.Mm.eg.db)
res$symbol <- mapIds(org.Mm.eg.db, 
                     rownames(res)<-gsub("\\..*","",rownames(res)), 
                     column="SYMBOL", 
                     keytype = "ENSEMBL",
                     multiVals="first")

# order results by padj value (most significant to least)
resOrdered <- res[order(res$pvalue),]

#adjusted p-values were less than 0.05
res05 <- results(dds, alpha=0.05)

summary(res05)
sum(res05$padj < 0.05, na.rm=TRUE)

#In DESeq2, the function plotMA shows the log2 fold changes attributable to a given variable over the mean of normalized counts for all the samples in the DESeqDataSet. Points will be colored red if the adjusted p value is less than 0.1. Points which fall out of the window are plotted as open triangles pointing either up or down.
plotMA(res, ylim=c(-2,2))

#It is more useful visualize the MA-plot for the shrunken log2 fold changes, which remove the noise associated with log2 fold changes from low count genes without requiring arbitrary filtering thresholds.
plotMA(resLFC, ylim=c(-2,2))

resNorm <- lfcShrink(dds, coef=2, type="normal")
resAsh <- lfcShrink(dds, coef=2, type="ashr")

#par(mfrow=c(1,3), mar=c(4,4,2,1))
#xlim <- c(1,1e5); ylim <- c(-3,3)
#plotMA(resLFC, xlim=xlim, ylim=ylim, main="apeglm")
#plotMA(resNorm, xlim=xlim, ylim=ylim, main="normal")
#plotMA(resAsh, xlim=xlim, ylim=ylim, main="ashr")
#Note that we could have specified the coefficient or contrast we want to build a results table for, using either of the following equivalent commands:
resLFC <- lfcShrink(dds, coef="condition_EAE_vs_Control", type="apeglm")
resLFC

plotCounts(dds, gene=which.min(res$padj), intgroup="condition")

#For customized plotting, an argument returnData specifies that the function should only return a data.frame for plotting with ggplot.
d <- plotCounts(dds, gene=which.min(res$padj), intgroup="condition", 
                returnData=TRUE)

library("ggplot2")
ggplot(d, aes(x=condition, y=count)) + 
  geom_point(position=position_jitter(w=0.1,h=0)) + 
  scale_y_log10(breaks=c(25,100,400))

# save data results and normalized reads to csv
write.csv(as.data.frame(resOrdered), 
          file="condition_EAE_results.csv")

# send normalized counts to tab delimited file for GSEA, etc.
write.table(as.data.frame(counts(dds),normalized=T), file = "normalized_counts.txt"), sep = '\t')

par(mar=c(10,5,2,2))
boxplot(log10(assays(dds)[["cooks"]]), range=0, las=2)

rld <- rlog(dds,, blind=FALSE)
#pcaData<- plotPCA(rld,returnData=TRUE)

percentVar <- round(100 * attr(pcaData, "percentVar"))
ggplot(pcaData, aes(PC1, PC2, color=condition, shape=condition)) +
  geom_point(size=5) +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +
  geom_text(label=rownames(pcaData), 
    nudge_x = 0.25, nudge_y = 1.00, 
    check_overlap = T )+
  coord_fixed()

library("pheatmap")
select <- order(rowMeans(counts(dds,normalized=TRUE)),decreasing=TRUE)[1:20]
df <- as.data.frame(colData(dds)['condition'])
pheatmap(assay(dds)[select,], cluster_rows=FALSE, show_rownames=FALSE,
         cluster_cols=FALSE, annotation_col=df)


res <- results(dds, tidy=TRUE, contrast=c("condition","Control", "EAE")) %>%
  arrange(padj, pvalue) %>%
  tbl_df()
res



library("RColorBrewer")
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- paste(ntd$condition, sep="-")
colnames(sampleDistMatrix) <- NULL
colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
pheatmap(sampleDistMatrix,
         clustering_distance_rows=sampleDists,
         clustering_distance_cols=sampleDists,
         col=colors)

EnhancedVolcano(res,
                lab = '',
                x = 'log2FoldChange',
                y = 'padj',
                pCutoff = 0.05)


EnhancedVolcano(res, x = 'log2FoldChange', y = 'padj', lab = res$symbol)