USAGE:

bash rds_2_anndata.sh YOUR_RDS_PATH OUT_H5AD_PATH [ASSAY]

The h5ad is written directly from R. No Python and no intermediate files.
An existing OUT_H5AD_PATH is overwritten.

CHOOSING THE MAIN ASSAY (the one stored in X):
Pass its name as ASSAY, e.g. bash rds_2_anndata.sh in.rds out.h5ad Spatial
Without it, the first assay with counts is used, in this order:
1. RNA
2. The active assay (DefaultAssay)
3. Any other assay
SCT is never used.
The choice is printed at the start of the run.

WHAT IS KEPT:
X       Counts of the main assay
layers  Every other layer with the same cells and genes as X, named ASSAY_LAYER (e.g. RNA_data)
obs     Cell metadata
var     Gene names
obsm    All embeddings covering the same cells, with their Seurat names (e.g. pca, umap)

Split Seurat v5 layers (counts.s1, counts.s2, ...) are joined first.

WHAT IS NOT KEPT:
- scale.data
- SCT assays (corrected values, with dense negative residuals)
- Layers with negative values (e.g. batch-corrected data from an integrated assay)
- Assays whose cells or genes differ from the main assay,
  because h5ad layers must have the same shape as X
Every skipped layer is printed.

REQUIREMENTS:
R >= 4.5. Missing packages are installed automatically the first time:
Seurat, Matrix, BiocManager, rhdf5, anndataR
