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
if (!(length(args) %in% c(2, 3))) {
    stop("Usage: rds_2_anndata.R YOUR_RDS_PATH OUT_H5AD_PATH [ASSAY]")
}
INPUT_RDS <- args[1]
OUTPUT_H5AD <- args[2]
## Optional: which assay becomes X. NULL means choose automatically.
REQUESTED_ASSAY <- if (length(args) == 3) args[3] else NULL

DEFAULT_ASSAY <- "RNA"
MAIN_LAYER <- "counts"

has_counts <- function(assay) {
    layer_names <- Layers(assay)
    return(MAIN_LAYER %in% layer_names ||
        any(startsWith(layer_names, paste0(MAIN_LAYER, "."))))
}

## SCT assays are never written: they hold corrected values, and their scaled
## residuals are dense and negative.
is_sct <- function(seurat_obj, assay_name) {
    return(assay_name == "SCT" ||
        inherits(seurat_obj@assays[[assay_name]], "SCTAssay"))
}

## Order of preference: the requested assay, RNA, the active assay, then the
## first remaining one. Only non-SCT assays with counts qualify.
choose_main_assay <- function(seurat_obj, requested = NULL) {
    all_assays <- names(seurat_obj@assays)
    is_usable <- vapply(
        all_assays,
        function(a) !is_sct(seurat_obj, a) && has_counts(seurat_obj@assays[[a]]),
        logical(1)
    )
    usable <- all_assays[is_usable]
    print(paste("Assays found:", paste(all_assays, collapse = ", ")))

    if (!is.null(requested)) {
        if (!(requested %in% usable)) {
            stop("Assay '", requested, "' does not exist, has no counts, ",
                 "or is SCT. Usable assays: ", paste(usable, collapse = ", "))
        }
        main <- requested
    } else {
        if (length(usable) == 0) {
            stop("No non-SCT assay has counts. Assays in this object: ",
                 paste(all_assays, collapse = ", "))
        }
        preferred <- c(DEFAULT_ASSAY, DefaultAssay(seurat_obj), usable)
        main <- preferred[preferred %in% usable][1]
    }

    print(paste("Using assay for X:", main))
    n_cells <- ncol(seurat_obj@assays[[main]])
    if (n_cells < ncol(seurat_obj)) {
        print(paste("Note:", main, "covers", n_cells, "of", ncol(seurat_obj),
                    "cells; only those are written"))
    }
    return(main)
}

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

read_layers <- function(seurat_obj, main_name, cells, genes) {
    layers <- list()
    for (assay_name in names(seurat_obj@assays)) {
        if (is_sct(seurat_obj, assay_name)) {
            print(paste("Skipping SCT assay:", assay_name))
            next
        }
        print(paste("Reading the layers of assay:", assay_name))
        assay <- join_split_layers(seurat_obj@assays[[assay_name]])
        for (layer in Layers(assay)) {
            layer_name <- paste0(assay_name, "_", layer)
            ## Already stored as X
            if (assay_name == main_name && layer == MAIN_LAYER) {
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
            ## Negative values mean scaled or batch-corrected data, which is
            ## dense and would bloat the h5ad
            if (any(mat@x < 0, na.rm = TRUE)) {
                print(paste("- Skipping (negative values):", layer_name))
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

rds_2_anndata <- function(input_rds, output_h5ad, requested_assay = NULL) {
    print("Reading the rds")
    seurat_obj <- readRDS(input_rds)
    main_name <- choose_main_assay(seurat_obj, requested_assay)

    main_assay <- join_split_layers(seurat_obj@assays[[main_name]])
    seurat_obj@assays[[main_name]] <- main_assay
    cells <- colnames(main_assay)
    genes <- rownames(main_assay)

    print("Reading the main matrix")
    counts <- NULL
    if (MAIN_LAYER %in% Layers(main_assay)) {
        counts <- read_layer(main_assay, MAIN_LAYER, cells, genes)
    }
    if (is.null(counts)) {
        stop("The ", main_name, " assay has no complete ", MAIN_LAYER, " layer")
    }

    adata <- AnnData(
        X = counts,
        obs = read_metadata(seurat_obj, cells),
        var = data.frame(row.names = genes),
        layers = read_layers(seurat_obj, main_name, cells, genes),
        obsm = read_embeddings(seurat_obj, cells)
    )

    print(paste("Writing:", output_h5ad))
    ## mode "w" overwrites an existing file
    write_h5ad(adata, output_h5ad, mode = "w")
}

rds_2_anndata(INPUT_RDS, OUTPUT_H5AD, REQUESTED_ASSAY)
