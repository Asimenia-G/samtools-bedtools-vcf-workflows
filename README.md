# Command-Line Genomics Coursework

This repository contains a polished version of a command-line bioinformatics assignment using common genomics file formats and tools.

The exercises cover FASTQ read counting, SAM/BAM conversion and indexing, mapping summaries, genome coverage, target-region manipulation, extraction of overlapping reads, BAM-to-FASTQ conversion, and comparison of VCF files.

## Main file

- `genomics_cli_workflow.sh` — reusable Bash implementation of the assignment tasks

## Topics covered

- Counting sequencing reads in FASTQ files
- Counting mapped and unmapped alignment records
- Converting SAM to BAM
- Coordinate sorting and BAM indexing
- Generating coverage histograms and BEDGRAPH tracks
- Converting paired BAM records back to FASTQ
- Extending, sorting, and merging BED regions
- Extracting reads that overlap target regions
- Compressing, indexing, and comparing VCF files

## Requirements

A Conda environment is provided:

```bash
conda env create -f environment.yml
conda activate genomics-cli
```

The workflow uses:

- SAMtools
- BEDTools
- BCFtools
- HTSlib utilities
- Bash
- gzip

## Usage

Make the script executable:

```bash
chmod +x genomics_cli_workflow.sh
```

Display all commands:

```bash
./genomics_cli_workflow.sh
```

Examples:

```bash
./genomics_cli_workflow.sh count-fastq sample_1.fastq sample_2.fastq
./genomics_cli_workflow.sh alignment-summary aligned.sam
./genomics_cli_workflow.sh prepare-bam aligned.sam sample
./genomics_cli_workflow.sh coverage sample.sorted.bam sample
./genomics_cli_workflow.sh bam-to-fastq sample.sorted.bam sample
./genomics_cli_workflow.sh prepare-targets TargetRegion.bed human_g1k_v37.genome targets
./genomics_cli_workflow.sh extract-targets sample.sorted.bam targets.expanded_100bp.merged.bed target_reads.bam
./genomics_cli_workflow.sh compare-vcfs A.vcf B.vcf vcf_comparison
```

## Reported results from the original assignment

Using the original course files, the submitted analysis reported:

- 5,000 reads in each input FASTQ file
- 9,818 mapped and 182 unmapped SAM records
- 104 alignment records overlapping the expanded target regions
- 723 shared VCF reference sites, with 717 matching alternate alleles and six alternate-allele mismatches

The input course datasets are not included in this repository, so these values are retained only as historical assignment results.

## Corrections and modernization

The polished script makes several small changes to the submitted commands:

- It removes the unused `-g` argument from `bedtools genomecov` when BAM input is supplied.
- It groups paired alignments by read name before converting BAM to FASTQ.
- It uses modern `samtools fastq` for paired-read extraction.
- It uses current BEDTools syntax for BAM intersection.
- It replaces the legacy `vcf-compare` command with `bcftools isec` and `bcftools stats`.
- It adds input checks, configurable thread counts, clearer output names, and error handling.

## Limitations

- The original FASTQ, SAM, BAM, BED, genome-size, and VCF course files are not distributed here.
- VCF comparison is most reliable when both files use the same reference build and are normalized beforehand.
- The workflow is intended as educational coursework rather than a production analysis pipeline.

## Author

Asimenia Giagli
