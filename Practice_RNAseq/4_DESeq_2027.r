####  DESeq2 Script for Differential Gene Expression Analysis in 
## Functional Genomics BIOL: 5850/6850
## Resources and Citations:
## Love, M.I., Huber, W., & Anders, S. (2014). Moderated estimation of fold
## change and dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12),
## 550. doi:10.1186/s13059-014-0550-8
## https://bioconductor.riken.jp/packages/2.14/bioc/vignettes/DESeq2/inst/doc/DESeq2.pdf
## http://master.bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html


### You will need to set your working directory to the location you have your count data.
## You can do this by using  the Session menu to set working directory To Source File Directory

#### Install the DESeq2 package if you have not already

#if (!requireNamespace("BiocManager", quietly = TRUE))
#install.packages("BiocManager")
#BiocManager::install("DESeq2")

## Load the DESeq2 library 
library(DESeq2)

## Use the Session menu to set working directory To Source File Directory

##########   1.3 Input data   ##############

### Input the count data, the gene(/transcript) count matrix and labels
### How you inport this will depend on what your final output was from the mapper/counter that you used.
## this works with output from PrepDE.py from Ballgown folder.
countdata <- as.matrix(read.csv("gene_count_matrix.csv", row.names="gene_id"))
dim(countdata)
head(countdata)

#### IF necessary,depending on what program made the count matrix. Remove the unwanted row (the * and zero row)
# countdata<- countdata[-1,c(-1)]
## OR   Remove the unwanted column (length)
#countdata<- countdata[,c(-1)]
#dim(countdata)
#head(countdata)

### Input the meta data or phenotype data
## Note: The PHENO_DATA file contains information on each sample, e.g., sex or population. The exact way to import this depends on the format of the file.
##  Make sure the individual names match between the count data and the metadata
coldata <-(read.table("PHENO_DATA.txt", header=TRUE, row.names=1))
dim(coldata)
head(coldata)


## Check all sample IDs in colData are also in CountData
all(rownames(coldata) %in% colnames(countdata))
## This reorders (and subsets) the columns of countdata so they match the exact order of rows in coldata.
## The comma inside [ means you're indexing a 2D object — the empty space before the comma means "keep all rows", 
## and rownames(coldata) after the comma selects and orders the columns.
## When you pass a character vector as a column index in R, R doesn't just filter — 
## it selects columns in the exact order specified by that vector. So if rownames(coldata) is 
## c("sample3", "sample1", "sample2"), R will return the columns of countdata in that sequence: 
## sample3 first, then sample1, then sample2, regardless of their original order.
countdata <- countdata[, rownames(coldata)]
## This checks all sample IDs are in colData AND in the same order as in CountData
all(rownames(coldata) == colnames(countdata))

## Create the DESEQ dataset and define the statistical model (page 6 of the manual)

## Note this generates a warning, but it doesn't impact the analysis.
## The factors need to be set as data type factor, and they start out as characters
## So Deseq2 is converting the coldata to be factors before continuing - generating the warning
## We will set our own factors and levels below
dds <- DESeqDataSetFromMatrix(countData = countdata, colData=coldata,  design = ~treatment)
## look at it
dds

## Set factors for statistical analyses and levels to our treatment names in the PHENO_DATA: 
## Ad_lib is the control, Caloric_Restriction is the treatment group
## example: #dds$condition <- factor(dds$condition, levels=c("untreated","treated"))
dds$treatment <- factor(dds$treatment, levels=c("Ad_lib","Caloric_Restriction"))

## Check the model matrix matches the column data
model.matrix(~ treatment, data = coldata)
coldata

#####   Prefiltering    Manual - starting at  1.3.6 
## Here we perform a minimal pre-filtering to remove rows that have less than 20 reads mapped.

## You can play around with this number to see how it affects your results!
## To do this you must rerun from the start to create an unfiltered dds
dds <- dds[ rowSums(counts(dds)) > 20, ]
## look.  How many genes were filtered out?
dds


######     1.4 Differential expression analysis
### Question 2. Look at the manual - what is happening at this point?
## This extracts the results table from the fitted model. 
## By default it takes the last variable in your design formula (treatment) and compares 
## the last level against the first (your reference level — in this case Caloric_restriction vs Ad_lib). 
dds <- DESeq(dds)
res <- results(dds)
###  Question 2. What does each column of res mean?
res


## We can order our results table by the smallest adjusted p value:
  resOrdered <- res[order(res$padj),]
  resOrdered
## We can summarize some basic tallies using the summary function the default is p<0.1.
###  Question 3. Make a “Manuscript Ready” Table of results for the data, based on adjusted p-values < 0.1 and adjusted  p-value < 0.05. 
  summary(res)
## How many adjusted p-values were less than 0.1?
  sum(res$padj < 0.1, na.rm=TRUE)
## If the adjusted p value will be a value other than 0.1, alpha should be set to that value:
  res05 <- results(dds, alpha=0.05)
  summary(res05)
  sum(res05$padj < 0.05, na.rm=TRUE)

  #View the most significant genes
  head(res[order(res$padj),], 10)
  
  
###    1.5.1 MA-plot
## plotMA shows the log2 fold changes attributable to a given variable over the meanof normalized counts. 
## Points will be colored red if the adjusted p value is less than 0.1. 
## Points which fall out of the window are plotted as open triangles pointing either up or down
  plotMA(res, main="DESeq2", ylim=c(-8,8))
  
## After calling plotMA, one can use the function identify to interactively detect the row number of individual genes by clicking on the plot. 
## One can then recover the gene identiers by saving the resulting indices:
##Note, this is cool - but doesn't play well with R Studio's Plots viewer
 # idx <- identify(res$baseMean, res$log2FoldChange)
## after selecting a gene. You need to press escape to move on
 # rownames(res)[idx]

##  1.5.2 Plot counts - sanity check!
  
## You can select the gene to plot by rowname or by numeric index.
  plotCounts(dds, gene="FUN_025750", intgroup="treatment")
## You can plot the gene with the lowest adjuated P-value
  plotCounts(dds, gene=which.min(res$padj), intgroup="treatment")
  dds
  
##  Write your results to a file 
  write.csv(as.data.frame(resOrdered), file="DGESeq_results.csv")  

## 2.1.2 Extracting transformed values
  rld <- rlog(dds)
  vsd <- varianceStabilizingTransformation(dds)
  head(assay(rld), 3)
  
### Heatmap of the count matrix
#library("genefilter")
  topVarGenes <- head(order(rowVars(assay(vsd)), decreasing = TRUE), 50)
  
  library("pheatmap")
  mat  <- assay(vsd)[ topVarGenes, ]
  mat  <- mat - rowMeans(mat)
  anno <- as.data.frame(colData(vsd)[, c("treatment", "type")])
  df <- as.data.frame(colData(dds)[,c("treatment","type")])
    pheatmap(mat, annotation_col = anno)
  
  
## 2.2.1 Heatmap of the count matrix
#  library("pheatmap")
#  select <- order(rowMeans(counts(dds,normalized=TRUE)),decreasing=TRUE)[1:50]
#  nt <- normTransform(dds) # defaults to log2(x+1)
#  log2.norm.counts <- assay(nt)[select,]
#   df <- as.data.frame(colData(dds)[,c("treatment","type")])
#  pheatmap(assay(vsd)[mat,], cluster_rows=TRUE, show_rownames=TRUE,
#          cluster_cols=TRUE, annotation_col=df)
  
# pheatmap(log2.norm.counts, cluster_rows=FALSE, show_rownames=FALSE, cluster_cols=FALSE, annotation_col=df)
#  pheatmap(assay(rld)[select,], cluster_rows=FALSE, show_rownames=FALSE,  cluster_cols=FALSE, annotation_col=df) 
  
  
##  2.2.2 Heatmap of the sample-to-sample distances
  sampleDists <- dist(t(assay(rld)))
  library("RColorBrewer")
  sampleDistMatrix <- as.matrix(sampleDists)
  rownames(sampleDistMatrix) <- paste(rld$treatment)
  colnames(sampleDistMatrix) <- NULL
  colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
  pheatmap(sampleDistMatrix,
           clustering_distance_rows=sampleDists,
           clustering_distance_cols=sampleDists,
           col=colors)
  
  
## 2.2.3 Principal component plot of the samples
  plotPCA(rld, intgroup=c("treatment"))
  
