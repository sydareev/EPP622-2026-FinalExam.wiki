# STAR Alignment

## Setup

STAR was used to align the paired-end RNA-seq reads to the *Arabidopsis thaliana* TAIR10.1 reference genome. STAR is a splice-aware aligner that can account for reads spanning exon-exon junctions.

### Working Directory and Environment

```bash
cd /lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star

conda activate rnaseq

STAR --version
```

STAR version: 2.7.11b

### Input Files

Raw sequencing reads:

`/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/`

Reference genome:

`/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/GCA_000001735.2_TAIR10.1_genomic.fna`

Genome annotation:

`/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff`

## STAR Genome Indexing

Before aligning the reads, I generated an index of the reference genome using STAR. The genome annotation was also supplied during index generation to provide information about known splice junctions.

### Script: star_index.qsh

```bash
#!/bin/bash
#SBATCH --job-name star_index
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=sydareev@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

mkdir -p Star_index

STAR \
--runMode genomeGenerate \
--genomeDir ./Star_index \
--genomeFastaFiles /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/GCA_000001735.2_TAIR10.1_genomic.fna \
--runThreadN 8 \
--genomeSAindexNbases 12 \
--sjdbGTFfile /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
--sjdbGTFtagExonParentTranscript Parent \
--sjdbGTFtagExonParentGene gene \
--sjdbGTFtagExonParentGeneName locus_tag \
--sjdbOverhang 149
```

### Job Submission

```bash
sbatch star_index.qsh

squeue --me
```

### Indexing Parameters

| Parameter | Value | Purpose |
|---|---|---|
| runMode | genomeGenerate | Generate a reference genome index |
| runThreadN | 8 | Number of threads |
| genomeSAindexNbases | 12 | Suffix array indexing parameter adjusted for genome size |
| sjdbGTFtagExonParentTranscript | Parent | Identify transcript relationships in the GFF annotation |
| sjdbGTFtagExonParentGene | gene | Identify gene attributes |
| sjdbGTFtagExonParentGeneName | locus_tag | Identify gene names |
| sjdbOverhang | 149 | Read length minus one, based on 150 bp reads |

### Output

The genome index was successfully generated and verified using:

```bash
ls -lh Star_index
```

The resulting index directory was approximately 1.6 GB.

Full path to the STAR genome index:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star/Star_index/`

## Paired-End Read Alignment

Following genome indexing, I aligned the six paired-end RNA-seq samples to the reference genome. A loop was used to identify the forward and reverse read files for each sample and generate a coordinate-sorted BAM file.

### Script: mapping.qsh

```bash
#!/bin/bash
#SBATCH --job-name star
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=sydareev@vols.utk.edu
#SBATCH --mem=64G

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Run star on each of the sequence sets
for R1 in /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*1.fastq.gz
do
    # Get R2 name by switching the _1 with _2, retaining the full path
    R2="${R1/_1.fastq/_2.fastq}"

    # Build a short sample name.
    # Step 1: ${VAR##*/} removes everything up to and including the last "/", i.e. remove path
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just the sample name
    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_1.fastq.gz}"

    echo "$R1 $R2 $SAMPLE"

    STAR \
     --genomeDir ./Star_index \
     --readFilesIn $R1 $R2 \
     --readFilesCommand zcat \
     --outFileNamePrefix ${SAMPLE}. \
     --outSAMtype BAM SortedByCoordinate \
     --runThreadN 8 \
     --outTmpDir ./tmp_${SAMPLE}

done
```

### Job Submission

```bash
sbatch mapping.qsh

squeue --me
```

### Alignment Parameters

| Parameter | Purpose |
|---|---|
| genomeDir | Location of the previously generated STAR index |
| readFilesIn | Forward and reverse FASTQ files |
| readFilesCommand zcat | Read compressed FASTQ files without manually decompressing them |
| outFileNamePrefix | Assign sample-specific output filenames |
| outSAMtype BAM SortedByCoordinate | Generate coordinate-sorted BAM files |
| runThreadN 8 | Use eight threads for alignment |
| outTmpDir | Assign a separate temporary directory to each sample |

## Troubleshooting

During alignment, STAR encountered an error because temporary directories from previous alignment attempts already existed. I removed the leftover temporary directories and modified a copy of the original alignment script to rerun only the affected samples. This allowed me to complete the remaining alignments without repeating the successful ones.

```bash
squeue --me

rm -rf tmp_Col_0h_rep2 tmp_Col_0h_rep3

cp mapping.qsh mapping_retry.qsh

sed -i 's|\*1.fastq.gz|Col_0h_rep{2,3}_1.fastq.gz|' mapping_retry.qsh

sed -i 's/--job-name star/--job-name star_retry/' mapping_retry.qsh

cat mapping_retry.qsh

sbatch mapping_retry.qsh

squeue --me
```

The only changes to the original alignment script were the job name and the samples included in the loop. All alignment parameters remained unchanged.

I verified that the retry job completed successfully using:

```bash
sacct -j 6658925 --format=JobID,JobName,State,Elapsed,ExitCode
```

| Job ID | Job Name | State | Elapsed Time | Exit Code |
|---|---|---|---|---|
| 6658925 | star_retry | COMPLETED | 00:11:57 | 0:0 |

## Alignment Results

I verified that all six BAM files and final STAR alignment reports were present using the following commands:

```bash
ls -lh *.bam

ls -lh *.Log.final.out
```

### BAM Files

| Sample | BAM File Size |
|---|---:|
| Col_0h_rep1 | 2.5 GB |
| Col_0h_rep2 | 2.5 GB |
| Col_0h_rep3 | 2.4 GB |
| Col_3h_rep1 | 2.6 GB |
| Col_3h_rep2 | 2.7 GB |
| Col_3h_rep3 | 2.4 GB |

### Full Output File Paths

**Col_0h_rep1**

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star/Col_0h_rep1.Aligned.sortedByCoord.out.bam`

**Col_0h_rep2**

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star/Col_0h_rep2.Aligned.sortedByCoord.out.bam`

**Col_0h_rep3**

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star/Col_0h_rep3.Aligned.sortedByCoord.out.bam`

**Col_3h_rep1**

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star/Col_3h_rep1.Aligned.sortedByCoord.out.bam`

**Col_3h_rep2**

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star/Col_3h_rep2.Aligned.sortedByCoord.out.bam`

**Col_3h_rep3**

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star/Col_3h_rep3.Aligned.sortedByCoord.out.bam`

### STAR Alignment Reports

STAR also generated a `Log.final.out` file for each sample containing alignment statistics. These files are located in:

`/lustre/isaac24/proj/UTK0505/sydareev/rnaseq/02_star/`

All six samples produced nonempty BAM files of relatively similar sizes, and all six final alignment reports were present. However, BAM file size alone is not sufficient to evaluate alignment quality. The STAR alignment statistics and additional mapping quality assessments will be examined in the next section.