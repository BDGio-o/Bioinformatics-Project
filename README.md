# Bioinformatics Sequence-Alignment Project

This repository contains the data, scripts, benchmark results, figures, and screenshots for a comparison of BLASTN, Needleman–Wunsch, and Smith–Waterman sequence-alignment methods using 16S rRNA sequences.

The written report is intentionally not included in this repository upload.

## Software requirements

- Python 3.9 or newer
- NCBI BLAST+ command-line tools, including `blastn`
- Internet access only when downloading the reference sequences from NCBI

The benchmark was developed and tested on Windows. The BLASTN script first checks whether `blastn` is available on the system `PATH`. It also checks the default Windows location used in the project:

```text
C:\Program Files\NCBI\blast-2.17.0+\bin\blastn.exe
```

If BLAST+ is installed somewhere else, add its `bin` directory to the system `PATH` or update `BLASTN_DEFAULT` in `dataset/run_alignment_benchmark.py`.

## Python dependencies

Install the required Python packages with:

```bash
python -m pip install -r requirements.txt
```

The dependencies are:

- `biopython` — pairwise alignment with `Bio.Align.PairwiseAligner`
- `matplotlib` — result plots and figures

The scripts otherwise use Python's standard library.

## Input datasets

The project uses five approved NCBI 16S rRNA reference sequences:

- *Bacillus subtilis* — `NR_102783.2`
- *Bacteroides fragilis* — `NR_074784.2`
- *Mycobacterium tuberculosis* — `NR_102810.2`
- *Pseudomonas aeruginosa* — `NR_026078.1`
- *Staphylococcus aureus* — `NR_118997.2`

The repository already includes the downloaded references, generated variants, metadata, local BLAST database, result tables, and figures. Therefore, the complete analysis can be reproduced without downloading the data again.

## Directory structure

```text
.
├── README.md
├── requirements.txt
├── dataset/
│   ├── 16S_reference_sequences.fasta
│   ├── 16S_qc.tsv
│   ├── 16S_variants.fasta
│   ├── 16S_variant_metadata.tsv
│   ├── 16S_reference_db.*
│   ├── download_and_qc_16S.py
│   ├── generate_16S_variants.py
│   ├── run_alignment_benchmark.py
│   ├── summarize_and_plot_results.py
│   ├── alignment_results.tsv
│   ├── alignment_runtime_summary.tsv
│   ├── blastn_results_raw.tsv
│   ├── accuracy_summary.tsv
│   ├── accuracy_by_error_type.png
│   ├── identity_by_error_type.png
│   └── runtime_comparison.png
└── screenshots/
    └── workflow and result screenshots
```

## Reproducing the analysis

Open a terminal in the repository's top-level folder.

### 1. Install Python dependencies

```bash
python -m pip install -r requirements.txt
```

### 2. Optional: download the reference sequences and run QC

This step requires internet access. On Windows PowerShell, set an email address for NCBI's request identification before running the script:

```powershell
$env:NCBI_EMAIL = "your_email@example.com"
python dataset/download_and_qc_16S.py
```

This creates or replaces:

- `dataset/16S_reference_sequences.fasta`
- `dataset/16S_qc.tsv`

### 3. Generate the synthetic variants

```bash
python dataset/generate_16S_variants.py
```

This uses the fixed random seed `20261203` and creates:

- `dataset/16S_variants.fasta`
- `dataset/16S_variant_metadata.tsv`

### 4. Run the alignment benchmark

```bash
python dataset/run_alignment_benchmark.py
```

The script compares BLASTN with global Needleman–Wunsch and local Smith–Waterman alignment. It creates:

- `dataset/alignment_results.tsv`
- `dataset/alignment_runtime_summary.tsv`
- `dataset/blastn_results_raw.tsv`

### 5. Summarize results and create figures

```bash
python dataset/summarize_and_plot_results.py
```

This creates:

- `dataset/accuracy_summary.tsv`
- `dataset/accuracy_by_error_type.png`
- `dataset/identity_by_error_type.png`
- `dataset/runtime_comparison.png`

## Reproducibility notes

The variant-generation script uses `random.Random(20261203)`, so the same input references produce the same synthetic variants. The experiment uses four error rates—1%, 5%, 10%, and 20%—and four error types: substitution, insertion, deletion, and mixed sequencing error. The five references produce 80 input variants in total.

The benchmark uses fixed alignment scores: match `1.0`, mismatch `-1.0`, gap opening `-2.0`, and gap extension `-0.5`. BLASTN is run with one thread against the included local reference database.
