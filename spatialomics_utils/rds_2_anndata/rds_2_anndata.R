if (getRversion() < "4.5.0") {
    stop("rds_2_anndata needs R >= 4.5.0 (required by anndataR)")
}

ensure_package <- function(package_name, bioconductor = FALSE) {
    if (!requireNamespace(package_name, quietly = TRUE)) {
        print(paste("Installing missing R package:", package_name))
        if (bioconductor) {
            ensure_package("BiocManager")
            BiocManager::install(package_name, update = FALSE, ask = FALSE)
        } else {
            install.packages(package_name, repos = "https://cloud.r-project.org")
        }
    }
    suppressPackageStartupMessages(library(package_name, character.only = TRUE))
}

ensure_package("Seurat")
ensure_package("Matrix")
ensure_package("rhdf5", bioconductor = TRUE)
ensure_package("anndataR", bioconductor = TRUE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
    stop("Usage: rds_2_anndata.R YOUR_RDS_PATH OUT_H5AD_PATH")
}
INPUT_RDS <- args[1]
OUTPUT_H5AD <- args[2]

MAIN_ASSAY <- "RNA"
MAIN_LAYER <- "counts"

## Seurat v5 can split a layer by sample (counts.s1, counts.s2, ...).
## h5ad needs a single matrix over all cells, so join them back.
join_split_layers <- function(assay) {
    if (!inherits(assay, "Assay5")) {
        return(assay)
    }
    for (layer in c("counts", "data")) {
        layer_names <- Layers(assay)
        is_split <- !(layer %in% layer_names) &&
            any(startsWith(layer_names, paste0(layer, ".")))
        if (is_split) {
            print(paste("Joining split layers:", layer))
            assay <- JoinLayers(assay, layers = layer)
        }
    }
    return(assay)
}

## Seurat is genes x cells stored by column; AnnData is cells x genes stored by
## row. Those are the same three vectors, so relabel them instead of transposing.
to_cells_by_genes <- function(mat) {
    mat <- as(as(as(mat, "CsparseMatrix"), "generalMatrix"), "dMatrix")
    return(new(
        "dgRMatrix",
        p = mat@p,
        j = mat@i,
        x = mat@x,
        Dim = rev(mat@Dim)
    ))
}

## Returns NULL when the layer does not cover exactly the same cells and genes
## as X, because h5ad cannot store it as a layer.
read_layer <- function(assay, layer, cells, genes) {
    mat <- LayerData(assay, layer = layer)
    if (!setequal(colnames(mat), cells) || !setequal(rownames(mat), genes)) {
        return(NULL)
    }
    if (!identical(colnames(mat), cells) || !identical(rownames(mat), genes)) {
        mat <- mat[genes, cells, drop = FALSE]
    }
    return(to_cells_by_genes(mat))
}

read_layers <- function(seurat_obj, cells, genes) {
    layers <- list()
    for (assay_name in names(seurat_obj@assays)) {
        print(paste("Reading the layers of assay:", assay_name))
        assay <- join_split_layers(seurat_obj@assays[[assay_name]])
        for (layer in Layers(assay)) {
            layer_name <- paste0(assay_name, "_", layer)
            ## Already stored as X
            if (assay_name == MAIN_ASSAY && layer == MAIN_LAYER) {
                next
            }
            ## scale.data is intentionally never kept
            if (layer == "scale.data" || startsWith(layer, "scale.data.")) {
                print(paste("- Skipping (scaled data):", layer_name))
                next
            }
            mat <- read_layer(assay, layer, cells, genes)
            if (is.null(mat)) {
                print(paste("- Skipping (cells/genes differ from X):", layer_name))
                next
            }
            print(paste("- Keeping:", layer_name))
            layers[[layer_name]] <- mat
        }
    }
    return(layers)
}

## Missing values in text columns would be written as the string "NA".
## Factors store them as real missing values.
read_metadata <- function(seurat_obj, cells) {
    print("Reading the obs metadata")
    metadata <- seurat_obj@meta.data[cells, , drop = FALSE]
    for (column in names(metadata)) {
        if (is.character(metadata[[column]]) && anyNA(metadata[[column]])) {
            metadata[[column]] <- factor(metadata[[column]])
        }
    }
    return(metadata)
}

read_embeddings <- function(seurat_obj, cells) {
    print("Reading the embeddings")
    embeddings <- list()
    for (reduc_name in names(seurat_obj@reductions)) {
        embedding <- Embeddings(seurat_obj, reduction = reduc_name)
        if (!setequal(rownames(embedding), cells)) {
            print(paste("- Skipping (cells differ from X):", reduc_name))
            next
        }
        print(paste("- Keeping:", reduc_name))
        embeddings[[reduc_name]] <- unname(embedding[cells, , drop = FALSE])
    }
    return(embeddings)
}

rds_2_anndata <- function(input_rds, output_h5ad) {
    print("Reading the rds")
    seurat_obj <- readRDS(input_rds)
    if (!(MAIN_ASSAY %in% names(seurat_obj@assays))) {
        stop("No ", MAIN_ASSAY, " assay found. Assays in this object: ",
             paste(names(seurat_obj@assays), collapse = ", "))
    }

    main_assay <- join_split_layers(seurat_obj@assays[[MAIN_ASSAY]])
    seurat_obj@assays[[MAIN_ASSAY]] <- main_assay
    cells <- colnames(main_assay)
    genes <- rownames(main_assay)

    print("Reading the main matrix")
    counts <- NULL
    if (MAIN_LAYER %in% Layers(main_assay)) {
        counts <- read_layer(main_assay, MAIN_LAYER, cells, genes)
    }
    if (is.null(counts)) {
        stop("The ", MAIN_ASSAY, " assay has no complete ", MAIN_LAYER, " layer")
    }

    adata <- AnnData(
        X = counts,
        obs = read_metadata(seurat_obj, cells),
        var = data.frame(row.names = genes),
        layers = read_layers(seurat_obj, cells, genes),
        obsm = read_embeddings(seurat_obj, cells)
    )

    print(paste("Writing:", output_h5ad))
    ## mode "w" overwrites an existing file
    write_h5ad(adata, output_h5ad, mode = "w")
}

rds_2_anndata(INPUT_RDS, OUTPUT_H5AD)
