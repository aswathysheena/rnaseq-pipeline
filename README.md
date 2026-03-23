# Bulk RNA-Seq Pipeline

A robust, Snakemake-powered pipeline for processing bulk RNA-seq data, supporting automated FASTQ retrieval from BaseSpace or S3, STAR alignment, TPM calculation, and HLA typing using arcasHLA.

## Table of Contents
1. [Prerequisites](#prerequisites)
2. [Setup](#setup)
3. [Configuration](#configuration)
4. [Usage](#usage)
5. [Pipeline Steps](#pipeline-steps)
6. [Cluster Execution](#cluster-execution)
7. [Tools & Dependencies](#tools-and-dependencies)

---

## Tools & Dependencies

The following core tools are installed via the Conda environment:

- **Snakemake**: Workflow management system.
- **STAR**: Spliced Transcripts Alignment to a Reference (typically downloaded from S3 or provided as binary).
- **Samtools**: Utilities for manipulating alignments (SAM/BAM/CRAM).
- **arcasHLA**: Tool for HLA genotyping from RNA-seq data.
- **Python Packages**: `pandas`, `numpy`, `biopython`, `scipy`.
- **Other Utilities**: `pigz` (parallel gzip), `htslib`.

---

## Prerequisites

- **Conda**: For environment management.
- **AWS CLI**: If fetching data from S3.
- **BaseSpace CLI (bs)**: If fetching data from Illumina BaseSpace.
- **Linux/WSL2**: The pipeline uses Linux-native tools (STAR, arcasHLA).

## Setup

1. **Create the environment**:
   ```bash
   conda env create -f pipeline/environment.yml
   conda activate bulk-rnaseq
   ```

2. **Verify Dependencies**:
   The pipeline automatically attempts to download the STAR binary and reference files (Genome Index, GTF) from S3 if they are not present in the `deps/` directory. Ensure your `AWS_PROFILE` or credentials are set up.

## Configuration

Default paths and S3 URIs are managed in `pipeline/config.py`. You can override these via command-line arguments in `run_pipeline.py`.

---

## Usage

The primary entry point is `run_pipeline.py`. It prepares the environment, handles data retrieval, and triggers the Snakemake workflow.

### 1. From BaseSpace (via SampleSheet)
Use this if you have an Illumina SampleSheet and want to pull data from BaseSpace.
```bash
python pipeline/run_pipeline.py -i path/to/sample_sheet.csv -o output_dir
```

### 2. From S3
Fetch all `.fastq.gz` files from a specific S3 location.
```bash
python pipeline/run_pipeline.py -r s3://bucket/path/to/fastqs/ -o output_dir
```

### 3. Using Local Files
If you already have FASTQs downloaded, specify the directory containing the `fastqs/` folder.
```bash
python pipeline/run_pipeline.py -s SampleName1,SampleName2 -d path/to/input_dir
```
*Note: `input_dir` must contain a `fastqs/` subdirectory with your `.fastq.gz` files.*

### 4. Dry Run
To see the commands that will be executed without actually running them:
```bash
python pipeline/run_pipeline.py -r s3://your-bucket/path/ --dry-run
```

### 5. Running Snakemake Directly (Manual)
If you already have a `config.json` and a `samples.txt` file generated, you can run Snakemake directly with the `-n` flag from the `pipeline` directory:
```bash
cd pipeline
snakemake -s Snakefile --configfile config.json -n
```

---

## Pipeline Steps

The pipeline (orchestrated by `Snakefile`) includes the following steps:

1.  **FASTQ Retrieval**: Downloads or localizes input files.
2.  **STAR Alignment**: Performs splice-aware alignment using STAR.
3.  **TPM Calculation**: Computes Transcripts Per Million (TPM) from STAR gene counts.
4.  **HLA Typing (arcasHLA)**:
    - `extract`: Extracts HLA-related reads from BAM files.
    - `genotype`: Predicts HLA genotypes.
    - `merge`: Consolidates genotypes across samples.

---

## Cluster Execution

The pipeline supports SLURM cluster submission. Use the `--slurm` flag to submit each rule as a separate cluster job.
```bash
python pipeline/run_pipeline.py -r s3://path/to/fastqs -o output_dir --slurm --threads 16 --mem 64GB
```

---

## Output Structure

```text
output_dir/
└── [ProjectName]/
    ├── fastqs/             # Downloaded FASTQ files
    ├── STAR/               # Alignment results (BAM, Counts, TPM)
    │   └── [SampleID]/
    │       ├── Aligned.sortedByCoord.out.bam
    │       ├── ReadsPerGene.out.tab
    │       └── tpm_values.csv
    ├── HLA-TYPING/         # HLA genotyping results
    │   └── [SampleID]/
    │       └── genotype.json
    └── logs/               # Snakemake and tool logs
```
