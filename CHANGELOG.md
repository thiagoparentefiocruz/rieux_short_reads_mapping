# Changelog

All notable changes to this project will be documented in this file.

## [2.0.0] - 2026-06-01

### Added
- 3-stage SLURM workflow:
  - reference indexing
  - per-sample array execution
  - final consolidation/merge
- configurable cluster block for modules, partitions, and scratch storage
- optional host depletion
- optional competitive mapping against a control reference
- resume mode for skipping already completed valid samples
- dry-run mode for generating SBATCH scripts without submission
- machine-readable run metadata with `run_config.json`
- reproducibility helper output with `run_command.sh`
- human-readable `SUMMARY.txt`
- failed-sample reporting with `failed_samples.tsv`
- optional `install.sh` helper for installing the pipeline either as a command in `~/.local/bin` or as a sourced shell function

### Changed
- expanded output organization under `final_reports/`
- consolidated per-sample metrics into `sample_metrics.tsv`
- generalized the pipeline for portability across SLURM clusters while preserving Fiocruz Rieux defaults
- updated repository documentation to reflect the v2.0 workflow and outputs

### Notes
- This release corresponds to the script version marker `RIEUX_VERSION="2.0"`.
