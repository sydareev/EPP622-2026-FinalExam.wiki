# Differential Gene Expression – DESeq2

## Overview

I used DESeq2 to compare gene expression between the 0h and 3h cold-treated *Arabidopsis thaliana* samples. There were three biological replicates per treatment.

## RStudio Server Setup

RStudio Server 2026 settings on ISAAC Open OnDemand:

| Parameter | Value |
|---|---|
| Account | ISAAC-UTK0505 |
| Partition | short |
| QOS | short |
| Hours | 3 |
| Cores | 4 |

Before launching RStudio, I created a directory for this analysis.

```bash
cd /lustre/isaac24/proj/UTK0505/sydareev/rnaseq

mkdir -p 03_deseq2
```

### Working Directory

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/`

### Input Directory

The six featureCounts output files were used as input.

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star/03_featureCounts/`

## Load R Packages

I used the R packages provided in the course directory.

```r
.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R"))

library(tidyverse)
library(tximport)
library(GenomicFeatures)
library(txdbmaker)
library(pheatmap)
library(DESeq2)
library(apeglm)
library(EnhancedVolcano)
library(ggpubr)

setwd("/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2")

getwd()
```

## Software Versions

I checked the software versions:

```r
R.version.string

packageVersion("DESeq2")

packageVersion("EnhancedVolcano")

packageVersion("pheatmap")
```

| Software | Version |
|---|---|
| R | 4.6.0 |
| DESeq2 | 1.52.0 |
| EnhancedVolcano | 1.30.0 |
| pheatmap | 1.0.13 |

## Import featureCounts Results

I imported the count files and extracted the sample names from the filenames.

```r
count_files <- list.files("../02_star/03_featureCounts",
                          pattern = "\\.counts\\.txt$",
                          full.names = TRUE)

sample_names <- gsub("\\.counts\\.txt$", "", basename(count_files))

sample_names
```

All six samples were successfully identified.

## Construct Count Matrix

I extracted the last column (read counts) from each featureCounts file and combined the counts into one matrix.

```r
count_list <- lapply(count_files, function(f) {
  tab <- read.table(f, header = TRUE, sep = "\t", row.names = 1,
                    comment.char = "#", check.names = FALSE)
  tab[[ncol(tab)]]
})

count_matrix <- as.data.frame(count_list)

colnames(count_matrix) <- sample_names

gene_ids <- rownames(read.table(count_files[1], header = TRUE,
                                sep = "\t", row.names = 1,
                                comment.char = "#",
                                check.names = FALSE))

rownames(count_matrix) <- gene_ids

count_matrix[] <- lapply(count_matrix, as.integer)

head(count_matrix)
```

### Example Count Matrix

| Gene ID | Col_0h_rep1 | Col_0h_rep2 | Col_0h_rep3 | Col_3h_rep1 | Col_3h_rep2 | Col_3h_rep3 |
|---|---:|---:|---:|---:|---:|---:|
| gene-AT1G01010 | 674 | 622 | 614 | 574 | 638 | 572 |
| gene-AT1G01020 | 692 | 694 | 584 | 617 | 670 | 614 |
| gene-AT1G03987 | 0 | 0 | 0 | 0 | 0 | 0 |
| gene-AT1G01030 | 251 | 224 | 206 | 314 | 344 | 301 |
| gene-AT1G01040 | 2028 | 2213 | 1900 | 2223 | 2380 | 2036 |
| gene-AT1G03993 | 0 | 0 | 2 | 4 | 3 | 2 |

The resulting count matrix contained 33,245 gene entries and six sample columns.

## Construct Sample Metadata

I used the sample names to create a metadata table with the treatment time and replicate number.

```r
samples <- data.frame(
  sample_id = sample_names,
  time      = sub("^Col_(0h|3h)_rep[0-9]+$", "\\1", sample_names),
  replicate = sub("^Col_(0h|3h)_rep([0-9]+)$", "\\2", sample_names)
)

samples$time <- factor(samples$time, levels = c("0h", "3h"))

samples$replicate <- factor(samples$replicate)

stopifnot(all(samples$sample_id == colnames(count_matrix)))

samples
```

### Sample Metadata

| Sample ID | Time | Biological Replicate |
|---|---|---:|
| Col_0h_rep1 | 0h | 1 |
| Col_0h_rep2 | 0h | 2 |
| Col_0h_rep3 | 0h | 3 |
| Col_3h_rep1 | 3h | 1 |
| Col_3h_rep2 | 3h | 2 |
| Col_3h_rep3 | 3h | 3 |

I set 0h as the reference condition. Positive log2 fold changes indicate higher expression at 3h, and negative values indicate lower expression at 3h.

## Differential Expression Analysis

I created the DESeq2 object from the raw counts and sample metadata using time as the variable of interest.

```r
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = samples,
  design    = ~ time
)

dds <- DESeq(dds)
```

DESeq2 estimated size factors and gene-specific dispersions and used the Wald test to identify differential expression.

## Dispersion Plot

```r
plotDispEsts(dds)
```

![Dispersion Plot](https://raw.githubusercontent.com/sydareev/EPP622-2026-FinalExam/main/dispersion_plot.png)

*Figure 1. DESeq2 gene-specific, fitted, and final dispersion estimates plotted against mean normalized counts.*

### Interpretation

Genes with lower mean counts generally had higher dispersion. The black points are the initial gene-specific estimates, the red line is the fitted trend, and the blue points are the final estimates. Most final estimates were closer to the fitted trend, which helps stabilize dispersion estimates when there is limited information for individual genes.

Output:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/dispersion_plot.png`

## Extract Differential Expression Results

```r
res <- results(dds)

head(res)

summary(res)

res_ord <- res[order(res$padj, -abs(res$log2FoldChange)),]

write.csv(res_ord, file="star_featurecounts_results.csv")

resultsNames(dds)
```

I sorted the results by adjusted p-value and used absolute log2 fold change to break ties. The comparison was:

```text
[1] "Intercept"     "time_3h_vs_0h"
```

### Initial DESeq2 Summary

The initial results used the default DESeq2 alpha value of 0.10.

| Metric | Number of Genes |
|---|---:|
| Total gene entries | 33,245 |
| Genes with nonzero counts | 26,059 |
| Upregulated (padj < 0.10) | 4,886 |
| Downregulated (padj < 0.10) | 4,501 |
| Outliers | 12 |
| Low-count genes independently filtered | 2,490 |

Genes with zero total counts could not be tested for differential expression. Independent filtering also excluded some low-count genes from adjusted p-value calculations.

The full results table was saved as:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/star_featurecounts_results.csv`

## Principal Component Analysis

I used variance-stabilized counts for the PCA.

```r
vsd <- vst(dds)

plotPCA(vsd, intgroup = c("time"))
```

This transformation reduces the dependence of variance on mean expression.

![PCA Plot](https://raw.githubusercontent.com/sydareev/EPP622-2026-FinalExam/main/PCA_plot.png)

*Figure 2. Principal component analysis of variance-stabilized gene expression counts for the six biological samples.*

### Interpretation

PC1 explained 96% of the variation and clearly separated the 0h and 3h samples. PC2 explained 3% of the variation. One 0h replicate was more separated from the other two along PC2, but all samples grouped by treatment along PC1. I did not see any outliers that justified removing a sample.

Output:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/PCA_plot.png`

## MA Plots

I compared log2 fold changes to mean normalized counts using MA plots.

### Comparison of 3h versus 0h

```r
res_time <- results(dds, alpha = 0.05,
                    contrast = c("time", "3h", "0h"))

plotMA(res_time, ylim=c(-12,12))
```

![MA Plot 3h vs 0h](https://raw.githubusercontent.com/sydareev/EPP622-2026-FinalExam/main/MA_plot_3h_vs_0h.png)

*Figure 3. MA plot comparing gene expression at 3h relative to 0h. Positive log2 fold change values indicate increased expression following cold treatment. Blue points represent significantly differentially expressed genes at an adjusted p-value threshold of 0.05.*

### Comparison of 0h versus 3h

```r
res_time <- results(dds, alpha = 0.05,
                    contrast = c("time", "0h", "3h"))

plotMA(res_time, ylim=c(-12,12))
```

![MA Plot 0h vs 3h](https://raw.githubusercontent.com/sydareev/EPP622-2026-FinalExam/main/MA_plot_0h_vs_3h.png)

*Figure 4. MA plot showing the reversed comparison of gene expression at 0h relative to 3h.*

### Interpretation

Both plots showed significant changes in expression across a range of mean normalized counts. Genes with lower counts generally had more variable log2 fold changes.

Reversing the comparison changed the sign of the log2 fold changes but not the mean normalized counts or statistical significance. I used the 3h versus 0h comparison for the rest of the analysis.

### Output Files

3h versus 0h:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/MA_plot_3h_vs_0h.png`

0h versus 3h:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/MA_plot_0h_vs_3h.png`

## Identify Significantly Differentially Expressed Genes

I filtered the original DESeq2 results using an adjusted p-value threshold of 0.05.

```r
res_sig <- as.data.frame(res[which(res$padj < 0.05),])

res_sig <- res_sig[order(res_sig$padj,
                         -abs(res_sig$log2FoldChange)),]

write.csv(res_sig, file="star_featurecounts_sig_results.csv")

nrow(res_sig)

sum(res_sig$log2FoldChange > 0)

sum(res_sig$log2FoldChange < 0)
```

### Significance Criteria

- Adjusted p-value < 0.05
- Benjamini-Hochberg multiple testing correction
- No minimum absolute log2 fold change threshold was applied to this results table.

I applied the 0.05 cutoff to the original `results(dds)` output, which used the default alpha of 0.10 for independent filtering.

### Differential Expression Results

| Category | Number of Genes |
|---|---:|
| Total significantly differentially expressed genes | 8,130 |
| Upregulated at 3h | 4,286 |
| Downregulated at 3h | 3,844 |

Approximately 52.7% of the significant genes were upregulated and 47.3% were downregulated following cold treatment.

The significant differential expression results were saved as:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/star_featurecounts_sig_results.csv`

## Volcano Plot

```r
EnhancedVolcano(res,
                x = 'log2FoldChange',
                lab = row.names(res),
                pCutoff = 1e-100,
                FCcutoff = 2,
                y = 'padj')
```

### Visualization Thresholds

| Parameter | Value |
|---|---|
| Adjusted p-value cutoff | 1 × 10^-100 |
| Absolute log2 fold change cutoff | 2 |

I used stricter cutoffs for this plot to highlight genes with large, highly significant expression changes. An absolute log2 fold change of 2 corresponds to a fourfold difference in expression.

![Volcano Plot](https://raw.githubusercontent.com/sydareev/EPP622-2026-FinalExam/main/volcano_plot.png)

*Figure 5. Volcano plot of differential gene expression following cold treatment. Red points represent genes meeting both the adjusted p-value threshold of 1e-100 and the absolute log2 fold change threshold of 2.*

### Interpretation

The plot showed large changes in expression in both directions, although more genes meeting both plotting cutoffs appeared to be upregulated. Some adjusted p-values were reported as zero because of numerical precision limits. EnhancedVolcano adjusted these values for plotting, which accounts for the horizontal group of points near the top.

The stricter cutoffs were only used for visualization. The 8,130 significant DEGs were identified using an adjusted p-value below 0.05 with no minimum fold change.

Output:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/volcano_plot.png`

## Individual Gene Expression

I examined the normalized expression counts for gene AT4G25480 across all six samples.

```r
plotCounts(dds, gene="gene-AT4G25480", intgroup="time")
```

![AT4G25480 Expression](https://raw.githubusercontent.com/sydareev/EPP622-2026-FinalExam/main/AT4G25480_expression.png)

*Figure 6. Normalized expression counts for gene AT4G25480 across the three biological replicates of each treatment.*

### Interpretation

AT4G25480 had much higher expression in all three cold-treated samples than in the 0h samples. Expression was also consistent among the 3h replicates.

Output:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/AT4G25480_expression.png`

## Heatmap

I selected the top 20 DEGs by adjusted p-value, using absolute log2 fold change to break ties.

```r
top_genes <- rownames(res_sig)[head(order(res_sig$padj,
                         -abs(res_sig$log2FoldChange)), 20)]

mat <- assay(vsd)[top_genes, ]

mat <- mat - rowMeans(mat)

mat <- data.frame(mat)

pheatmap(mat, cluster_rows=TRUE, show_rownames=TRUE,
         cluster_cols=TRUE)
```

I centered the variance-stabilized values by subtracting each gene's mean expression.

![Heatmap](https://raw.githubusercontent.com/sydareev/EPP622-2026-FinalExam/main/heatmap.png)

*Figure 7. Hierarchically clustered heatmap of the 20 most statistically significant differentially expressed genes using mean-centered, variance-stabilized expression values.*

### Interpretation

The replicates clustered by treatment, as they did in the PCA. Of the 20 genes in the heatmap, 19 had higher expression at 3h. AT1G04770 was the only gene that showed the opposite pattern.

Output:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/heatmap.png`

## Interactive MA Plot

I used the interactive MA plot to select individual genes.

```r
plotMA(res, alpha=0.05, ylim=c(-12,12))

idx <- identify(res$baseMean, res$log2FoldChange)

rownames(res)[idx]
```

The six selected gene IDs were:

- gene-AT1G02620
- gene-AT1G04163
- gene-AT1G69730
- gene-AT3G44900
- gene-AT4G01250
- gene-AT5G51190

## Saving Results and Workspace

I saved the R workspace and command history.

```r
save.image("deseq2_workspace.RData")

savehistory("deseq2_code.Rhistory")
```

I also exported the raw count matrix, normalized count matrix, sample metadata, and genes selected during the interactive MA plot.

```r
setwd("/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2")

write.csv(count_matrix, "raw_count_matrix.csv")

write.csv(counts(dds, normalized=TRUE),
          "normalized_count_matrix.csv")

write.csv(samples, "sample_metadata.csv", row.names=FALSE)

write.csv(data.frame(gene=rownames(res)[idx]),
          "interactive_MA_genes.csv", row.names=FALSE)
```

## Exporting Figures

I exported the figures as PNG files for inclusion in the wiki.

```r
# Dispersion plot
png("dispersion_plot.png", width=2400, height=1800, res=300)
plotDispEsts(dds)
dev.off()

# PCA plot
ggsave("PCA_plot.png",
       plot=plotPCA(vsd, intgroup=c("time")),
       width=8, height=6, dpi=300)

# MA plot: 3h vs 0h
png("MA_plot_3h_vs_0h.png", width=2400, height=1800, res=300)

plotMA(results(dds, alpha=0.05,
               contrast=c("time", "3h", "0h")),
       ylim=c(-12,12))

dev.off()

# MA plot: 0h vs 3h
png("MA_plot_0h_vs_3h.png", width=2400, height=1800, res=300)

plotMA(results(dds, alpha=0.05,
               contrast=c("time", "0h", "3h")),
       ylim=c(-12,12))

dev.off()

# Volcano plot
ggsave("volcano_plot.png",
       plot=EnhancedVolcano(res,
                            x="log2FoldChange",
                            lab=rownames(res),
                            pCutoff=1e-100,
                            FCcutoff=2,
                            y="padj"),
       width=10, height=8, dpi=300)

# Individual gene expression plot
png("AT4G25480_expression.png", width=2400,
    height=1800, res=300)

plotCounts(dds, gene="gene-AT4G25480", intgroup="time")

dev.off()

# Heatmap
pheatmap(mat, cluster_rows=TRUE,
         show_rownames=TRUE,
         cluster_cols=TRUE,
         filename="heatmap.png",
         width=8, height=10)

list.files()
```

I checked that all seven PNG files were present on ISAAC:

```bash
cd /lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2

ls -lh *.png
```

### Exported Figures

| Figure | Filename | File Size |
|---|---|---:|
| Individual gene expression | AT4G25480_expression.png | 32 KB |
| Dispersion plot | dispersion_plot.png | 340 KB |
| Heatmap | heatmap.png | 203 KB |
| MA plot (0h vs 3h) | MA_plot_0h_vs_3h.png | 92 KB |
| MA plot (3h vs 0h) | MA_plot_3h_vs_0h.png | 91 KB |
| PCA plot | PCA_plot.png | 53 KB |
| Volcano plot | volcano_plot.png | 830 KB |

I transferred the figures from ISAAC using MobaXterm SFTP and uploaded them to the main branch of my repository:

https://github.com/sydareev/EPP622-2026-FinalExam

## Final Output Files

### Raw Count Matrix

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/raw_count_matrix.csv`

### Normalized Count Matrix

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/normalized_count_matrix.csv`

### Sample Metadata

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/sample_metadata.csv`

### Full Differential Expression Results

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/star_featurecounts_results.csv`

### Significant Differential Expression Results

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/star_featurecounts_sig_results.csv`

### Interactive MA Plot Gene IDs

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/interactive_MA_genes.csv`

### R Workspace

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/deseq2_workspace.RData`

### R Command History

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2/deseq2_code.Rhistory`

## Identification of Cold-Responsive Genes

For Question 1 of the reflection, I selected the top 200 DEGs using the same ranking as above.

```r
setwd("/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/03_deseq2")

deg <- read.csv("star_featurecounts_sig_results.csv", row.names=1)

top200 <- head(deg[order(deg$padj, -abs(deg$log2FoldChange)),], 200)

top200[,c("log2FoldChange","padj")]
```

I checked the fold changes, adjusted p-values, and ranks of several known cold-responsive genes.

```r
cold_genes <- c(
    CBF1 = "AT4G25490",
    CBF2 = "AT4G25470",
    CBF3 = "AT4G25480",
    COR15A = "AT2G42540",
    COR15B = "AT2G42530",
    COR47 = "AT1G20440",
    COR78 = "AT5G52310",
    COR8.5 = "AT2G23120",
    KIN1 = "AT5G15960",
    KIN2 = "AT5G15970",
    ERD10 = "AT1G20450"
)

gene_ids <- paste0("gene-", cold_genes)

cold_results <- data.frame(
    Gene = names(cold_genes),
    TAIR_ID = unname(cold_genes),
    log2FoldChange = deg[gene_ids, "log2FoldChange"],
    padj = deg[gene_ids, "padj"],
    Rank = match(gene_ids, rownames(deg)),
    In_Top200 = gene_ids %in% rownames(top200)
)

print(cold_results, row.names = FALSE)
```

I discuss these results in Question 1 on Page 08.

## Summary

I identified 8,130 significant DEGs at an adjusted p-value below 0.05. Of these, 4,286 were upregulated and 3,844 were downregulated at 3h. I used these results for the functional enrichment analyses on Page 07.