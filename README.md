# Bioinformatics Sequence-Alignment Project

This repository contains the data, scripts, benchmark results, figures, and screenshots for the bioinformatics sequence-alignment project.

## Contents

- `dataset/` — reference sequences, synthetic variants, BLAST database files, analysis scripts, results, and figures.
- `screenshots/` — screenshots documenting the analysis workflow and results.

## Main analysis files

- `dataset/download_and_qc_16S.py` — downloads and performs quality-control processing for the 16S data.
- `dataset/generate_16S_variants.py` — generates synthetic sequence variants.
- `dataset/run_alignment_benchmark.py` — runs the alignment benchmark.
- `dataset/summarize_and_plot_results.py` — summarizes results and creates plots.

The synthetic variants were generated using the fixed random seed `20261203`.

The written report is intentionally not included in this repository upload.
