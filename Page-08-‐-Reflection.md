# Final Reflection

## Question 1

**Within your list of top DEGs, what is the log 2 fold expression between normal and cold stress for COR and CBF? (See figure 9 in the paper) Are the COR and CBF up or down regulated in the cold stressed samples? (To answer, look at the top 200 DEGs, not just the top 20. You can check your output csv file.)**

Several COR and CBF genes were present among my top 200 differentially expressed genes. CBF2 was the highest-ranked gene in my results, with a log2 fold change of 9.4870, while CBF3 ranked 181st with a log2 fold change of 9.6277. Several cold-responsive genes were also identified, including COR35 (7.4073), ERD10 (2.5118), COR47 (2.2155), COR8.5 (1.9242), and COR78 (1.8550).

All of these genes were upregulated in the cold-stressed samples. These values represent cold stress relative to normal conditions. Reversing the comparison would result in negative log2 fold change values.

Although CBF1 was not among the top 200 genes, it ranked 228th and was also strongly upregulated, with a log2 fold change of 9.3711.

These results are consistent with the cold-response model presented in Figure 9 of Ding et al. (2022). However, because my analysis only compared wild-type plants before and after cold treatment, I cannot conclude that these changes in expression were specifically dependent on CPK28 or NLP7.

## Question 2

**Walk through your mapping qc and featureCounts output. From STAR, what fraction of reads mapped uniquely, unmapped, and multimapped? Is anything in those numbers a red flag, and how would you know? For featureCounts, what percent of reads have features (assigned), unassigned due to multimapping, unassigned due to lack of a feature, and unassigned due to abiguity? What do each of these categories mean? Is anything in those numbers a red flag, and how would you know?**

The STAR results showed that 97.29–97.51% of reads mapped uniquely, meaning they aligned to a single location in the reference genome. Approximately 1.01–1.15% were multimapped, meaning they aligned to multiple locations, and 1.48–1.60% were unmapped.

I did not identify any major red flags because mapping percentages were high and consistent across all six samples. Low mapping rates could indicate poor sequencing quality, contamination, or an inappropriate reference genome.

The featureCounts results showed that 96.18–96.50% of reads were successfully assigned to genes. Approximately 2.52–2.83% were unassigned due to multimapping, meaning they aligned to multiple genomic locations. Between 0.53% and 0.72% were unassigned due to a lack of eligible annotated features, while 0.26–0.28% were unassigned due to ambiguity, meaning they overlapped multiple eligible genes.

I did not identify any major red flags in these results. Low assignment percentages or unusually high percentages within individual unassigned categories could indicate problems with the reference annotation or counting parameters. STAR and featureCounts multimapping percentages are not directly comparable because STAR evaluated paired-end input, while featureCounts evaluated individual reads and alignment records within the BAM files. The consistently high assignment and mapping percentages across samples supported retaining all six biological replicates for differential expression analysis.

## Question 3

**Look at your PCA or sample-distance plot. Do the samples group by treatment? If a replicate misbehaves in an RNASeq analysis, what would you do about it in a real project and what are the consequences of dropping it?**

The PCA plot showed clear separation between the 0h and 3h treatment groups. PC1 explained 96% of the variation, while PC2 explained 3%. The biological replicates grouped by treatment, although there was more variation among the 0h replicates.

If a replicate did not group with the other replicates from its treatment, I would investigate the cause before removing it. I would examine its sequencing quality, mapping statistics, and read assignment percentages. I would also consider potential issues with sample preparation or labeling.

Removing a replicate could reduce variability within a treatment group if the sample was affected by a technical error. However, removing a replicate would also reduce statistical power and could affect dispersion estimates and which genes are identified as significantly differentially expressed. Removing a sample representing legitimate biological variation could also bias the results.

Because this experiment only included three biological replicates per treatment, removing one would leave that group with only two replicates. I did not identify any major quality concerns that justified removing a sample, so all six biological replicates were retained.

## Question 4

**Counting reads per gene requires an annotation. Name one specific way your annotation choice (its completeness, how it handles isoforms, how reads on feature boundaries are assigned) could change which genes come out significant.**

One specific annotation choice that could affect differential expression results is whether reads are counted across entire annotated gene regions or only across annotated exons.

In my analysis, I used the modified GFF annotation provided in the course materials and specified gene as the feature type in featureCounts. An alternative approach would be to count reads overlapping annotated exons and group those counts by gene.

Counting reads across entire gene regions could result in the inclusion of reads originating from introns that would otherwise be excluded when counting only exonic reads. If the proportion of intronic reads differed between treatment groups, this could affect the estimated differences in gene expression.

Because DESeq2 uses the counts generated by featureCounts, differences in read assignment could affect log2 fold change values, dispersion estimates, and adjusted p-values. As a result, a gene identified as significantly differentially expressed using one counting approach might not be significant using another. Although my assignment percentages were high, this does not necessarily mean that the annotation and counting parameters were optimal.

## Reference

Ding et al. (2022). CPK28-NLP7 module integrates cold-induced Ca2+ signal and transcriptional reprogramming in Arabidopsis. *Science Advances*, 8, eabn7901.

https://doi.org/10.1126/sciadv.abn7901
