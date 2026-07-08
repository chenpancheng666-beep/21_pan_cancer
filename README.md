# Early-Onset Pan-Cancer Analysis

This repository contains analysis code for an early-onset pan-cancer study. The scripts clean and integrate public/cohort mutation and clinical data, calculate TMB-related metrics, compare mutation frequencies and hotspots, perform mutational signature analyses, evaluate actionable mutations, and generate manuscript figures and tables.

## Repository Contents

- `main.R`: entry point that sources the analysis scripts in order.
- `scripts/`: R and Python scripts for data cleaning, statistical analyses, signature analysis, and figure/table generation.
- `21_pan_cancer.Rproj`: RStudio project file.

Large raw data, processed data, generated outputs, local virtual environments, manuscript drafts, references, and API credentials are intentionally excluded from Git.

## Data

The analysis expects local data under `data/raw/` and writes processed files and figures/tables under `data/processed/` and `output/`. These directories are not included because they contain large files and controlled or externally sourced datasets.

## OncoKB Token

`scripts/17_actionable_mutations.R` requires an OncoKB API token. Set it in the shell before running the script:

```bash
export ONCOKB_API_TOKEN="your-token-here"
```

## Running

Open `21_pan_cancer.Rproj` in RStudio or run:

```r
source("main.R")
```

Install the R/Python dependencies used by the scripts as needed in your local environment.
