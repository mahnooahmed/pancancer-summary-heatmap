# Pan-Cancer Summary Heatmap
R script for generating pan-cancer summary heatmaps of gene expression across cancer types, using TCGA RNA-seq TPM data.

## What it does
- Computes log2 fold-change (Tumor vs Normal) per gene per cancer type
- Applies global-shift correction using a random reference gene panel
- Row z-scores (capped at ±2) across cancer types
- Ward.D2 hierarchical clustering on rows and columns
- Wilcoxon rank-sum test with Benjamini-Hochberg correction
- Outputs heatmap PNGs and a significance table (Excel)

## Why log2FC
Each cancer type in this dataset has a different number of tumor and normal samples, and different baseline expression levels, 
so raw TPM values aren't directly comparable across cancer types. Taking the log2 fold-change (median log2(TPM+1) in tumor minus 
median log2(TPM+1) in normal) puts every cancer type on the same scale: a value of +1 means a 2-fold increase in tumor regardless 
of the cancer type or its absolute expression level. This makes it possible to summarize and compare directional change across many
cancer types in a single heatmap. Log2 is used specifically because fold-changes are naturally multiplicative and skewed 
(e.g. a 4-fold increase and a 4-fold decrease should be symmetric in magnitude); log2 transforms this into an additive, symmetric 
scale where +2 and -2 represent equal and opposite effect sizes.
 
A global-shift correction is applied on top of this, subtracting the median log2FC of a large random reference gene panel per 
cancer type, to remove any systematic tumor-vs-normal shift in that cancer type that isn't specific to the genes of interest.

## Requirements
R packages: `readxl`, `dplyr`, `pheatmap`, `RColorBrewer`, `data.table`, `scales`, `grid`, `openxlsx`

## Input data
No data files are included in this repo. To run the script, you'll need to provide your own:
 
- **Expression matrix (TSV)** : TPM values, samples as rows, with `sample_id`, `cancer_type`, and `sample_group` metadata columns
  plus one column per gene (Ensembl IDs)
- **Gene annotation (TSV)** : maps Ensembl gene IDs to gene symbols (`gene_id`, `gene_name` columns)
- **Gene list (Excel)** : one sheet listing the genes you want to include (a flat list; no category columns needed)
- **UUID-to-barcode map (TSV)** : maps sample UUIDs to TCGA barcodes (`sample_uuid`, `tcga_barcode` columns),
  needed if your expression matrix uses UUIDs

Update the file paths and filenames in the config section near the top of the script to point to your own files.
 
## Exclusions you need to handle yourself
This script does not hardcode any cancer-type or patient exclusions — that was specific to the original dataset it was built on. It automatically drops any cancer type that doesn't have at least `MIN_SAMPLES_PER_CONDITION` samples in **both** Normal and Tumor groups, so cancer types with no matched normal/tumor samples are already excluded for you.
 
What it does *not* do automatically:
- **Metastatic samples.** For BRCA specifically, only `Primary_Tumor` samples are counted as "Tumor" (Metastatic/Recurrent samples are excluded). For every other cancer type, any non-Normal sample is treated as Tumor, which means Metastatic samples get counted as Tumor unless you change this. If your dataset has cancer types where you don't want Metastatic samples included, either filter them out of your input file before running the script, or edit the `classify_other()` function to exclude them explicitly.
- **Ambiguous/duplicate patients.** The script flags BRCA patients with more than one sample (e.g. a patient with both a Metastatic and a Primary_Tumor sample) and writes them to `BRCA_patient_duplicates_report.csv`. Review that report after a first run — if any of those patients should be excluded from your analysis, add your own filter for their patient IDs before the metadata is finalized (right after the duplicate report is written, in STEP 3).

## Usage
Set `rna_dir`, `path_genelist`, and `path_out_dir` in the config section near the top of the script to your own paths, then run:
 
```r
source("pancancer_summary_heatmap.R")
```
 
## Output
- Heatmap PNGs (full list, effect-filtered, top-N)
- `significance_tables.xlsx`
- Supporting CSVs (log2FC values, z-scores, QC reports)
 
An example from an earlier run of the script, before the category/annotation system was removed (it still shows the colored E1/E2/E3/DUB sidebar and per-category grouping, which the current version of the script no longer produces), is included to illustrate the general layout: cancer types as columns, genes as rows, clustered on both axes, colour = row z-score of log2FC. 
The current script produces the same kind of heatmap without the category sidebar or coloring. 

