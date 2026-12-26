# spatialomics_utils
Functions for spatial omics data analysis

## Includes:
### 1. Tissue-background segmentation
- Simply define a threshold to distinguish between background and tissue region. 
- Overview of all algorithms:

![Skimage Algorithm](img/skimage_algo.png)


### 2. Mask dilation
- Image dilation: Broaden the "mask" to the black pixels, within the defined radius
- Coordinates dilation: Dilate "Unlabeled" point to its nearest "Labeled" point, within the defined radius

![segment and dilate](img/demo.gif)

### 3. Convert Anndata <-> Rds
- Mitigate dependency on other pre-build packages
- Anndata -> Rds: break the anndata object into small components (.mtx, .csv), then build up the rds
- Rds -> Anndata: write the h5ad directly from R with `anndataR` (no Python needed)

### 4. Reading Ome.Tiff
- Lazyly crop Ome Tiff image without loading huge image to the RAM