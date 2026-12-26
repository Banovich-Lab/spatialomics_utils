USAGE:

bash rds_2_anndata.sh YOUR_RDS_PATH OUT_H5AD_PATH

The h5ad is written directly from R. No Python and no intermediate files.
An existing OUT_H5AD_PATH is overwritten.

WHAT IS KEPT:
X       RNA counts
layers  Every other layer with the same cells and genes as X, named ASSAY_LAYER (e.g. RNA_data)
obs     Cell metadata
var     Gene names
obsm    All embeddings covering the same cells, with their Seurat names (e.g. pca, umap)

Split Seurat v5 layers (counts.s1, counts.s2, ...) are joined first.

WHAT IS NOT KEPT:
- scale.data
- Assays whose cells or genes differ from the RNA assay (usually SCT),
  because h5ad layers must have the same shape as X
Every skipped layer is printed.

REQUIREMENTS:
R >= 4.5. Missing packages are installed automatically the first time:
Seurat, Matrix, BiocManager, rhdf5, anndataR
