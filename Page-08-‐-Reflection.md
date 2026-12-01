# Final Reflection

## Question 1

**Within your list of top DEGs, what is the log 2 fold expression between normal and cold stress for COR and CBF? (See figure 9 in the paper) Are the COR and CBF up or down regulated in the cold stressed samples? (To answer, look at the top 200 DEGs, not just the top 20. You can check your output csv file.)**

Several COR and CBF genes were among my top 200 differentially expressed genes. CBF2 ranked first with a log2 fold change of 9.4870, and CBF3 ranked 181st with a log2 fold change of 9.6277. Other cold-responsive genes in the top 200 included COR35 (7.4073), ERD10 (2.5118), COR47 (2.2155), COR8.5 (1.9242), and COR78 (1.8550).

All of these genes were upregulated in the cold-stressed samples. These values represent cold stress relative to normal conditions, so reversing the comparison would make the log2 fold change values negative.

I also found that CBF1 was strongly upregulated, with a log2 fold change of 9.3711, although it ranked 228th and was not among the top 200.

These results are consistent with the cold-response model shown in Figure 9 of Ding et al. (2022). However, since I only compared wild-type plants before and after cold treatment, I cannot determine whether these changes in expression were dependent on CPK28 or NLP7.

## Question 2

**Walk through your mapping qc and featureCounts output. From STAR, what fraction of reads mapped uniquely, unmapped, and multimapped? Is anything in those numbers a red flag, and how would you know? For featureCounts, what percent of reads have features (assigned), unassigned due to multimapping, unassigned due to lack of a feature, and unassigned due to abiguity? What do each of these categories mean? Is anything in those numbers a red flag, and how would you know?**

The STAR results showed that 97.29–97.51% of read pairs mapped to a single location, 1.01–1.15% mapped to multiple locations, and 1.48–1.60% did not map successfully.

I did not see any red flags because the mapping rates were high and consistent across all six samples. Low mapping rates could indicate poor sequencing quality, contamination, or problems with the reference genome.

For featureCounts, 96.18–96.50% of reads were successfully assigned to genes. Between 2.52% and 2.83% were unassigned due to mapping to multiple genomic locations, 0.53–0.72% did not overlap an eligible annotated feature, and 0.26–0.28% overlapped multiple eligible genes and could not be assigned unambiguously.

The high assignment percentages were consistent across samples. I would be concerned if one sample had substantially lower assignment rates or if a large proportion of reads could not be assigned due to problems with the annotation or counting parameters.

The STAR and featureCounts percentages are not directly comparable because STAR evaluated the original paired-end input, while featureCounts counted individual reads from the BAM files. Neither set of results gave me reason to exclude any samples.

## Question 3

**Look at your PCA or sample-distance plot. Do the samples group by treatment? If a replicate misbehaves in an RNASeq analysis, what would you do about it in a real project and what are the consequences of dropping it?**

The samples grouped by treatment in the PCA plot, with PC1 explaining 96% of the variation and PC2 explaining 3%. There was more variation among the 0h replicates, but they still grouped separately from the 3h replicates.

If a replicate did not group with the other samples from its treatment, I would first try to determine why. I would look back at the sequencing quality, mapping statistics, and read assignment percentages and consider whether there could have been an issue with sample preparation or labeling.

Removing a replicate could reduce variability if there was a technical issue with that sample. However, it would also reduce the statistical power of the analysis and could affect dispersion estimates and which genes were identified as significantly differentially expressed. If the sample represented actual biological variation, removing it could bias the results.

Since I only had three biological replicates per treatment, removing one would leave that treatment with two replicates. I did not find any major quality issues that justified removing a sample, so I kept all six samples in my analysis.

## Question 4

**Counting reads per gene requires an annotation. Name one specific way your annotation choice (its completeness, how it handles isoforms, how reads on feature boundaries are assigned) could change which genes come out significant.**

In this analysis, I used the modified GFF annotation provided in the course materials and counted reads associated with entire annotated gene regions rather than only annotated exons. This means that reads originating from intronic regions could contribute to the counts for a gene.

If the proportion of intronic reads differed between the 0h and 3h samples, including those reads could affect the estimated differences in gene expression. Counting only reads associated with annotated exons could therefore produce different counts for some genes.

Since DESeq2 uses these counts to determine whether genes are differentially expressed, changing which reads are assigned to a gene could affect its log2 fold change, dispersion estimate, and adjusted p-value. This could result in a gene being considered significantly differentially expressed using one counting approach but not another.

I retained the annotation and counting parameters used in the course lab, so I did not directly compare the results of these two approaches.

## Reference

Ding et al. (2022). CPK28-NLP7 module integrates cold-induced Ca2+ signal and transcriptional reprogramming in Arabidopsis. *Science Advances*, 8, eabn7901.

https://doi.org/10.1126/sciadv.abn7901