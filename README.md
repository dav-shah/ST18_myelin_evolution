# Myelin Evolution Project: Ensembl Web Gene Tree Pipeline

This repository contains the pipeline used to infer the evolutionary origin (phylostratigraphy) of myelin-associated genes using the Ensembl REST API.

## Repository Structure

- `code/`: Python scripts and utility functions for data processing and visualization.
- `data/`: Input gene sets (human/mouse) and species metadata.
- `results/`: Output tables and generated plots.

## Setup

### Environment
A Conda environment file `code/myelin-evolution.yml` is provided to handle all dependencies (Python 3.12+, Requests, Pandas, Matplotlib, Seaborn).

1. Create and activate the conda environment:
   ```bash
   conda env create -f code/myelin-evolution.yml
   conda activate myelin-evolution
   ```

2. Configuration:
   The pipeline settings are managed in `code/config.json`. Ensure the `base_path` is set to the repository root.

## Usage

To run the full pipeline for a specific species:
```bash
./code/run_pipeline.sh <human|mouse>
```

The script will:
1. Resolve gene symbols to Ensembl IDs.
2. Query Ensembl gene trees and extract ancestral taxonomy nodes.
3. Apply filters and generate distribution plots.

## Methodology

This pipeline uses high-resolution taxonomic nodes (e.g., *Vertebrata*, *Gnathostomata*) as proxies for evolutionary milestones. By mapping genes to the Most Recent Common Ancestor (MRCA) in Ensembl's Compara trees, we can estimate when specific genes first appeared in the lineage leading to humans and mice. More can be read about this here: `https://www.ensembl.org/info/genome/compara/homology_method.html`.
