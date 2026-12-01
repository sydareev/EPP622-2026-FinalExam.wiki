Welcome to the EPP622-2026-FinalExam wiki!

# EPP 622 – Exam 4: RNA-Seq

## Setup

For this exam, I selected Option 1, which involves working through an RNA-seq analysis pipeline to identify differentially expressed genes in *Arabidopsis thaliana* in response to cold stress.

The dataset consists of six paired-end sequencing samples, with three biological replicates at each of two time points (0h and 3h). The 0h samples are used as the reference condition for differential gene expression analysis.

I am following the RNA-seq methods provided in the EPP 622 and EPP 575 course materials. The workflow includes quality assessment, read alignment, read counting, and differential gene expression analysis. For the additional analysis required by this exam, I selected functional enrichment using Gene Ontology (GO) and KEGG.

### Input Data

Raw sequencing reads:

`/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/`

Reference files:

`/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/`

Working directory:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/`

### Computational Environment

All analyses were performed on ISAAC-NG using the `rnaseq` Conda environment and RStudio Server 2026.

### Course Materials

- [[EPP 622 Exam 4 – Option 1](https://github.com/mestato/EPP622_2026/wiki/Option-1)](https://github.com/mestato/EPP622_2026/wiki/Option-1)
- [[EPP 575 RNA-Seq Labs](https://github.com/ryandkuster/EPP_575_RNA_26/wiki)](https://github.com/ryandkuster/EPP_575_RNA_26/wiki)