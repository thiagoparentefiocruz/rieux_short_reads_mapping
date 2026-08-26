# Rieux Short Reads Mapping

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19281220.svg)](https://doi.org/10.5281/zenodo.19281220)

A configurable pipeline for mapping short paired-end NGS reads to a reference genome on SLURM-based HPC clusters.

The workflow performs read QC, adapter trimming, optional host depletion, optional competitive mapping against a control reference, target-purified BAM generation, coverage analysis, variant calling, and final run-level report consolidation.

Originally developed for the Fiocruz Rieux HPC, the pipeline is now configurable for other SLURM environments through a cluster-specific CONFIG block at the top of the script.

---

## Overview

`rieux_short_reads_mapping.sh` is a Bash/SLURM wrapper for short paired-end read processing and reference-based mapping.

The pipeline is organized into three stages:

1. **Reference indexing**
   - builds the target index
   - optionally creates a combined target + control competitive reference

2. **Per-sample array processing**
   - FASTQ validation
   - trimming with `fastp`
   - post-trim QC with `FastQC`
   - optional host depletion
   - target/competitive mapping
   - target-purified BAM generation
   - coverage metrics
   - variant calling
   - per-sample metrics table

3. **Final consolidation**
   - MultiQC report
   - failed sample report
   - aggregated feature counts
   - consolidated `sample_metrics.tsv`
   - human-readable run summary
   - machine-readable run configuration

---

## Key features

- 3-stage SLURM workflow: indexing, array processing, and merge/consolidation
- configurable cluster block for modules, partitions, and scratch paths
- optional host read depletion before target analysis
- optional competitive mapping against a control reference
- target-purified BAM output for downstream inspection
- per-sample coverage and mapping-quality statistics
- per-sample variant calling with consolidated reporting
- resume mode for skipping already completed valid samples
- dry-run mode for generating SBATCH scripts without job submission
- final reproducibility outputs:
  - `run_command.sh`
  - `run_config.json`
  - `SUMMARY.txt`

---

## Requirements

This pipeline assumes a SLURM cluster environment and module-based software availability.

### Required tools

- `fastp`
- `fastqc`
- `bwa-mem2`
- `samtools`
- `bcftools`
- `bedtools`
- `multiqc`

Versions can be adapted in the CONFIG block inside the script.

---

## Installation

Clone the repository:

    git clone https://github.com/thiagoparentefiocruz/rieux_short_reads_mapping.git
    cd rieux_short_reads_mapping

### Option 1 — Install as a command

This creates a command named `rieux_short_reads_mapping` in `~/.local/bin`:

    chmod +x install.sh
    ./install.sh --mode command

After reloading your shell, you can run:

    rieux_short_reads_mapping -i <fastq_dir> -r <target.fasta> -g <target.gff3> [options]

### Option 2 — Install as a sourced shell function

This adds the pipeline to your shell startup file so the function is available in future sessions:

    chmod +x install.sh
    ./install.sh --mode source

After reloading your shell, you can run:

    rieux_short_reads_mapping -i <fastq_dir> -r <target.fasta> -g <target.gff3> [options]

### Manual alternative

You can also source the script manually in the current session:

    source rieux_short_reads_mapping.sh

---

## Usage

### Direct execution (recommended)

    ./rieux_short_reads_mapping.sh -i <fastq_dir> -r <target.fasta> -g <target.gff3> [options]

### Sourced execution

    source rieux_short_reads_mapping.sh
    rieux_short_reads_mapping -i <fastq_dir> -r <target.fasta> -g <target.gff3> [options]

Run with no arguments to display the help message.

---

## Required arguments

- `-i` Input directory containing paired-end FASTQ files (`*.fastq.gz`)
- `-r` Target reference genome (FASTA)
- `-g` Target reference annotation (GFF3)

---

## Optional arguments

- `-h` Host genome index prefix for read depletion
- `-c` Control reference FASTA for competitive mapping
- `-m` Minimum MAPQ for target read counting
- `-w` Coverage window size in bp
- `-d` Minimum depth for variant calling
- `-e` Email address for SLURM notifications
- `-o` Output directory
- `-p` SLURM partition
- `-t` CPUs per task
- `-M` Memory per task
- `-R` Resume mode
- `-n` Dry-run mode
- `--version` Print version and exit
- `--help` Print help and exit

---

## Example

    ./rieux_short_reads_mapping.sh \
      -i ./fastq \
      -r ./reference/target.fasta \
      -g ./reference/target.gff3 \
      -h ./reference/host_index_prefix \
      -c ./reference/control.fasta \
      -m 20 \
      -o ./results

---

## Main outputs

Under the output directory, the pipeline generates:

### Final reports

- `final_reports/sample_metrics.tsv` — main consolidated metrics table
- `final_reports/multiqc_report.html` — aggregated QC report
- `final_reports/failed_samples.tsv` — skipped samples and reasons
- `final_reports/SUMMARY.txt` — human-readable run summary
- `final_reports/run_command.sh` — exact command used to launch the run
- `final_reports/run_config.json` — machine-readable run configuration

### Per-sample outputs

- `05_mapping_target/*.bam` — target-purified sorted BAM files
- `05_mapping_target/*.bam.bai` — BAM indexes
- `05_mapping_target/*.counts.tsv` — per-sample metrics before final merge
- `06_variants/*.vcf.gz` — per-sample variant calls
- `06_variants/*.vcf.gz.tbi` — VCF indexes
- `06_variants/*.bcftools_stats.txt` — variant statistics

---

## Cluster portability

The script was originally designed for the Fiocruz Rieux HPC but is portable to other SLURM clusters by editing the CONFIG block at the top of the script:

- software module names
- partition names
- memory thresholds
- scratch base path

---

## Reproducibility

Each run records:

- exact execution command
- key parameters
- input paths
- resource settings
- timestamp
- run summary

This makes the pipeline easier to audit, rerun, and document in downstream analyses.

---

## Versioning

This repository follows release-based versioning.

Current major release:
- **v2.0.0** — generalized and consolidated SLURM short-read mapping workflow

---

## Citation

- **Concept DOI (all versions / latest landing page):** [10.5281/zenodo.19281220](https://doi.org/10.5281/zenodo.19281220)

---

## License

MIT License. See `LICENSE`.
~
