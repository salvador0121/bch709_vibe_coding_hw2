# BCH709 Homework 2: Clustering Analysis of Top 200 Yeast Stress Response Genes

## Overview

This project performs hierarchical clustering analysis on the top 200 genes from a yeast stress response dataset (Gasch 2000). The analysis includes z-score normalization, Euclidean distance-based clustering with Ward's linkage, and visualization via a clustered heatmap.

## Files

### Input Files
- **`data/gasch2000.txt`** – Gasch 2000 yeast stress dataset with gene expression profiles across 173 stress conditions
- **`results/yeast_stress_cv_top200.tsv`** – Top 200 genes selected by coefficient of variation (from Example 2)

### R Script
- **`hw2_cluster_top200.R`** – Main analysis script that performs all clustering operations

### Configuration
- **`environment.yml`** – Conda environment specification with R dependencies

### Output Files
- **`results/cluster_assignment.tsv`** – Tab-separated file containing gene IDs and their assigned clusters (1–4)
- **`results/cv_top200_cluster_heatmap.pdf`** – Clustered heatmap visualization (18 × 12 inches) with:
  - Z-score normalized gene expression across all conditions
  - Hierarchical clustering on rows (genes)
  - Cluster annotations as color bars on rows
  - Rotated column labels for readability

## Setup

### Prerequisites
- [Miniconda](https://docs.conda.io/projects/miniconda/en/latest/) or [Conda](https://docs.conda.io/)

### Installation

1. Clone or navigate to this repository:
   ```bash
   cd /Users/salvadormendez/bch709_vibe_coding_hw2
   ```

2. Create the conda environment:
   ```bash
   conda env create -f environment.yml
   ```

3. Activate the environment:
   ```bash
   conda activate bch709_hw2
   ```

## Usage

Run the analysis with:
```bash
Rscript hw2_cluster_top200.R
```

## Analysis Workflow

### Step 1: Load Top 200 Genes
- Reads gene IDs from `results/yeast_stress_cv_top200.tsv`
- Handles both `UID` and `gene_id` column names

### Step 2: Extract Expression Data
- Reads the full Gasch 2000 dataset
- Filters to retain only the top 200 genes
- Extracts numeric expression values across 173 stress conditions
- Removes metadata columns (UID, NAME, GWEIGHT)

### Step 3: Z-Score Normalization
- Normalizes each gene independently: $z = \frac{\text{value} - \text{mean}}{\text{sd}}$
- Applied row-wise across all conditions
- Removes genes with zero standard deviation (unable to normalize)
- **Result:** 30 genes retained (170 removed due to zero variance)

### Step 4: Hierarchical Clustering
- Computes pairwise Euclidean distances between genes
- Applies Ward's linkage (ward.D2) for agglomerative clustering
- Cuts dendrogram into 4 clusters

### Step 5: Save Cluster Assignments
- Writes gene-to-cluster mapping to `results/cluster_assignment.tsv`
- Sorted by cluster ID (1–4)

### Step 6: Generate Heatmap
- Creates publication-quality clustered heatmap PDF
- Dimensions: 18 × 12 inches
- Features:
  - Rows: genes (clustered)
  - Columns: stress conditions (fixed order)
  - Colors: Z-score values
  - Row annotations: cluster membership (color bars)
  - Column labels: rotated 90°, font size 6

## Results Summary

| Metric | Value |
|--------|-------|
| Initial genes (top 200) | 200 |
| Genes after normalizing | 30 |
| Total clusters | 4 |
| Cluster 1 | 10 genes |
| Cluster 2 | 11 genes |
| Cluster 3 | 4 genes |
| Cluster 4 | 5 genes |

## Output Files Description

### cluster_assignment.tsv
```
gene_id    cluster
YAL002W    1
YAL065C    1
...
YBL022C    2
...
```

### cv_top200_cluster_heatmap.pdf
- Heat colors represent z-scores (blue = down-regulated, red = up-regulated)
- Rows are ordered by hierarchical cluster
- Visual cluster boundaries are apparent in the heatmap structure
- Color bar on left shows cluster assignments (1–4)

## Dependencies

- **R (≥ 4.0)**
- **pheatmap** – For heatmap visualization

All dependencies are automatically installed via the conda environment.

## Notes

- The analysis removed 85% of genes (170 of 200) during normalization due to zero standard deviation. This suggests these genes have constant expression across all stress conditions.
- The heatmap PDF is wide (18 inches) to accommodate all 173 condition labels while keeping them readable.
- Column labels are rotated 90° and set at font size 6 for optimal visibility.
- The clustering preserves the original condition column order (no reordering).

## Author

BCH709 Homework 2

## License

Educational use
