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

###Read in counts data
counts_data <- as.data.frame(read.csv('countmatrix.csv'))
counts_data <- counts_data %>% remove_rownames %>% column_to_rownames(var="X")
colData <-as.data.frame(read.csv('metadata.csv'))
colData <- colData %>% remove_rownames %>% column_to_rownames(var="Sample")
all(colnames(counts_data) %in% rownames(colData)) #TRUE
all(colnames(counts_data) == rownames(colData))  #TRUE

dds <- DESeqDataSetFromMatrix(countData = counts_data,colData = colData, design = ~condition )

###Pre-filtering: removing rows with low gene counts - keeping rows that have at least 9 reads (samplesize=10)
keep <- rowSums(counts(dds)) >= 9
dds <- dds[keep,]
dds 

### set the factor level- or using relevel, just specifying the reference level
dds$condition <- relevel(dds$condition, ref = "Control")

### ----------------------Differential expression analysis----------------------
dds <- DESeq(dds)
res <- results(dds)

###Annotation
library("org.Mm.eg.db")
columns(org.Mm.eg.db)
res$symbol <- mapIds(org.Mm.eg.db, 
                     rownames(res)<-gsub("\\..*","",rownames(res)), 
                     column="SYMBOL", 
                     keytype = "ENSEMBL",
                     multiVals="first")

###Order results by padj value (most significant to least)
resOrdered <- res[order(res$pvalue),]

###Adjusted p-values were less than 0.05
res05 <- results(dds, alpha=0.05)

summary(res05)
sum(res05$padj < 0.05, na.rm=TRUE)

#Shrink log2 fold changes
resLFC <- lfcShrink(dds, coef="condition_EAE_vs_Control", type="apeglm")
resLFC

## Exploratory data analysis of the data
###MA plot of RNAseq data for entire dataset
http://en.wikipedia.org/wiki/MA_plot
plotMA(res, ylim=c(-2,2))
dev.copy(png, paste0(outputPrefix, "-MAplot_initial_analysis.png"))
dev.off()

###MA plot of shrunken log2 fold changes, which remove the noise associated with log2 fold changes from low count genes 
plotMA(resLFC, ylim=c(-2,2))

par(mar=c(10,5,2,2))
boxplot(log10(assays(dds)[["cooks"]]), range=0, las=2)
# transform raw counts into normalized values

DESeq2 has two options:  1) rlog transformed and 2) variance stabilization
variance stabilization is very good for heatmaps, etc.
rld <- rlog(dds, blind=FALSE)

percentVar <- round(100 * attr(pcaData, "percentVar"))
pcaplot<- ggplot(pcaData, aes(PC1, PC2, color=condition, shape=condition)) +
          geom_point(size=5) +
          xlab(paste0("PC1: ",percentVar[1],"% variance")) +
          ylab(paste0("PC2: ",percentVar[2],"% variance")) +
          geom_text(label=rownames(pcaData), nudge_x = 0.25, nudge_y = 1.00, check_overlap = T )+
    coord_fixed()
ggsave(pcaplot,file=paste0(outputPrefix, "-ggplot2.pdf"))

# 1000 top expressed genes with heatmap.2
library("pheatmap")
select <- order(rowMeans(counts(dds,normalized=TRUE)),decreasing=TRUE)[1:1000]
df <- as.data.frame(colData(dds)['condition'])
pheatmap(assay(dds)[select,], cluster_rows=FALSE, show_rownames=FALSE, cluster_cols=FALSE, annotation_col=df)
dev.copy(png, paste0(outputPrefix, "-HEATMAP.png"))
dev.off()

#For customized plotting, an argument returnData specifies that the function should only return a data.frame for plotting with ggplot.
d <- plotCounts(dds, gene=which.min(res$padj), intgroup="condition", returnData=TRUE)
library("ggplot2")
ggplot(d, aes(x=condition, y=count)) + 
  geom_point(position=position_jitter(w=0.1,h=0)) + 
  scale_y_log10(breaks=c(25,100,400))

EnhancedVolcano(res, x = 'log2FoldChange', y = 'padj', lab = res$symbol)

# save data results and normalized reads to csv
write.csv(as.data.frame(resOrdered), file="condition_EAE_results.csv")

# send normalized counts to tab delimited file for GSEA, etc.
write.table(as.data.frame(counts(dds),normalized=T), file = "normalized_counts.txt"), sep = '\t')