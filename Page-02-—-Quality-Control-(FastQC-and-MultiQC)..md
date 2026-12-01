# Quality Control

## Environment Setup

I created a Conda environment containing the software required for quality control and read alignment.

```bash
conda create -n rnaseq multiqc fastqc star
conda activate rnaseq
```

## Software Versions

- FastQC: 0.13.0
- MultiQC: 1.35

The software was run within the `rnaseq` Conda environment.

## FastQC

FastQC was used to assess the quality of the raw sequencing reads before alignment to the reference genome.

### Input Directory

`/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/`

### Commands

```bash
cd /lustre/isaac24/proj/UTK0505/sydareev/rnaseq

mkdir -p fastqc_output

fastqc --outdir ./fastqc_output -t 4 /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*.fastq.gz
```

FastQC was run on all 12 FASTQ files using four threads.

### Output Directory

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/fastqc_output/`

FastQC generated 12 HTML reports and 12 ZIP files, one of each for every input FASTQ file.

## MultiQC

MultiQC was used to combine the individual FastQC reports into a single report, allowing for easier comparison of sequencing quality across all samples.

### Commands

```bash
multiqc ./fastqc_output
```

### Output Files

MultiQC HTML report:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/multiqc_report.html`

MultiQC data directory:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/multiqc_data/`

### Evaluation of Quality Control Results

I examined the MultiQC summary statistics and FastQC status reports using the following commands:

```bash
cat multiqc_data/multiqc_general_stats.txt

cat multiqc_data/fastqc-status-check-heatmap.txt

cat multiqc_data/multiqc_fastqc.txt
```

#### General Sequencing Statistics

| Sample | Read | Total Sequences (Millions) | GC Content (%) | Mean Read Length (bp) | Duplication (%) |
|---|---|---:|---:|---:|---:|
| Col_0h_rep1 | R1 | 25.96 | 46 | 144.82 | 56.45 |
| Col_0h_rep1 | R2 | 25.96 | 46 | 144.09 | 67.95 |
| Col_0h_rep2 | R1 | 26.39 | 46 | 145.05 | 51.95 |
| Col_0h_rep2 | R2 | 26.39 | 46 | 144.38 | 68.72 |
| Col_0h_rep3 | R1 | 24.86 | 46 | 145.08 | 51.57 |
| Col_0h_rep3 | R2 | 24.86 | 46 | 144.48 | 67.81 |
| Col_3h_rep1 | R1 | 26.89 | 46 | 144.74 | 55.64 |
| Col_3h_rep1 | R2 | 26.89 | 46 | 144.03 | 67.54 |
| Col_3h_rep2 | R1 | 28.47 | 46 | 145.41 | 52.74 |
| Col_3h_rep2 | R2 | 28.47 | 46 | 144.77 | 69.14 |
| Col_3h_rep3 | R1 | 25.05 | 46 | 145.04 | 52.53 |
| Col_3h_rep3 | R2 | 25.05 | 46 | 144.17 | 67.58 |

The number of sequences was consistent between paired-end files for each sample. All samples had a GC content of 46% and a median read length of 150 bp. Sequencing depth was also relatively consistent across biological replicates.

#### FastQC Summary

| Quality Control Category | Forward Reads (R1) | Reverse Reads (R2) |
|---|---|---|
| Basic Statistics | Pass | Pass |
| Per Base Sequence Quality | Pass | Pass |
| Per Sequence Quality Scores | Pass | Pass |
| Per Base Sequence Content | Fail | Warning |
| Per Sequence GC Content | Pass | Pass |
| Per Base N Content | Pass | Pass |
| Sequence Length Distribution | Warning | Warning |
| Sequence Duplication Levels | Fail | Fail |
| Overrepresented Sequences | Pass | Pass |
| Adapter Content | Pass | Pass |

The same pattern of FastQC passes, warnings, and failures was observed across all six samples.

#### Interpretation

All 12 sequencing files passed the per-base sequence quality, per-sequence quality, and adapter content assessments. This suggests that the reads were of sufficient quality for downstream alignment.

The per-base sequence content assessment failed for the forward reads and produced a warning for the reverse reads. Uneven base composition can occur in RNA-seq data due to biases introduced during library preparation.

All files failed the sequence duplication assessment, with duplication levels ranging from approximately 52% to 69%. High duplication levels in RNA-seq data do not necessarily indicate a problem because highly expressed genes are expected to be represented by many similar or identical reads. However, technical duplication cannot be ruled out based on FastQC alone.

The sequence length distribution produced a warning for all files. Read lengths ranged from 50 to 150 bp, although the median read length was 150 bp in every file.

## Decision Regarding Read Trimming

I did not perform additional read trimming because all samples passed the sequence quality and adapter content assessments. The warnings and failures observed were consistent across samples and did not provide sufficient evidence that additional trimming was necessary.

This decision also follows the November 23 update to the exam instructions, which indicated that additional trimming was not necessary for the provided RNA-seq dataset.

The provided reads were therefore used directly for alignment with STAR.