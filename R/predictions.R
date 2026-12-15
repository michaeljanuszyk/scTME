#' Run scTME Predictions
#'
#' Annotates the cells of a query dataset against the scTME reference atlas
#' (or a user-supplied reference) with SingleR.
#'
#' @importFrom SingleR SingleR
#' @importFrom Seurat as.SingleCellExperiment NormalizeData GetAssayData Idents
#' @export
#' @param obj The query dataset (Seurat or SingleCellExperiment object).
#' @param ref The reference atlas. If `NULL`, the built-in scTME atlas is used.
#' @param clusters Optional cluster labels: a vector with one entry per cell of
#'   `obj` (in the same order as `colnames(obj)`, or named by cell), the name of
#'   a metadata column, or `"auto"` to use the object's active identities.
#' @param level Resolution level (1 or 2).
#' @param label.col Target metadata column in the reference.
#' @param max.cells Optional downsampling threshold. The default (`Inf`) uses
#'   every cell. If set to a number smaller than the number of cells in `obj`,
#'   a random subset of `max.cells` cells is used for the prediction and a
#'   message is printed. With `clusters`, every cell still receives the label
#'   of its cluster. Without `clusters`, cells outside the random subset are
#'   returned as `NA`.
#' @param return.details Return prediction strength metrics.
#' @param seed Optional random seed for the `max.cells` downsampling.
#' @return A character vector with one prediction per cell of `obj`, in the
#'   same order as `colnames(obj)` and named by cell, so it can be added
#'   directly to the object (e.g. `obj$prediction <- res`). If
#'   `return.details = TRUE`, a list with elements `cell.level.predictions`
#'   (that vector), `cluster.level.details` (the SingleR output), and
#'   `cells.used` (the cells that were used for the prediction).
scTME <- function (obj, ref = NULL, clusters = NULL, level = 2, label.col = NULL, max.cells = Inf, return.details = FALSE, seed = NULL) {

    # Record the query cells up front: the output always has one entry per
    # query cell, in this order, named by cell.
    all_cells <- colnames(obj)
    if (is.null(all_cells) || anyDuplicated(all_cells) > 0) {
        stop("Error: the query object must have unique cell names (colnames).")
    }
    if (length(max.cells) != 1 || is.na(max.cells) || max.cells < 1) {
        stop("Error: 'max.cells' must be a single positive number (or Inf to use every cell).")
    }

    # 0. Track if we are using the default atlas
    using_default_ref <- is.null(ref)
    if (using_default_ref) {
        message("No reference provided. Loading built-in scTME atlas...")
        utils::data("scTME_atlas", package = "scTME", envir = environment())
        ref <- scTME_atlas
    }

    # Helper function: safely check if a Seurat object needs normalization (v4 & v5 compatible)
    needs_norm <- function(seurat_obj) {
        tryCatch({
            suppressWarnings({
                counts_mat <- Seurat::GetAssayData(seurat_obj, layer = "counts")
                data_mat <- Seurat::GetAssayData(seurat_obj, layer = "data")
                identical(counts_mat, data_mat)
            })
        }, error = function(e) {
            tryCatch({
                suppressWarnings({
                    counts_mat <- Seurat::GetAssayData(seurat_obj, slot = "counts")
                    data_mat <- Seurat::GetAssayData(seurat_obj, slot = "data")
                    identical(counts_mat, data_mat)
                })
            }, error = function(e2) {
                TRUE 
            })
        })
    }

    # 1. Defensive Prep: Normalize and clean the Query (obj)
    if (inherits(obj, "Seurat")) {
        if (needs_norm(obj)) {
            message("Log-normalizing query object...")
            obj <- Seurat::NormalizeData(obj, verbose = FALSE)
        }
        obj@reductions <- list()
    }

    # 2. Defensive Prep: Normalize the Reference (ref)
    if (inherits(ref, "Seurat")) {
        # Check if the 'data' layer exists in the RNA assay
        has_norm <- "data" %in% SeuratObject::Layers(ref[["RNA"]])
    
        if (!has_norm) {
            message("Log-normalizing reference object...")
            ref <- Seurat::NormalizeData(ref, verbose = FALSE)
        }
        ref@reductions <- list()
    }

    # 3. Resolve the query clusters on the FULL object, before any downsampling,
    #    so that cluster labels always stay matched to their cells.
    cluster_vec <- NULL
    if (!is.null(clusters)) {
        if (length(clusters) == 1 && is.character(clusters) && length(all_cells) != 1) {
            if (clusters == "auto") {
                cluster_vec <- if (inherits(obj, "Seurat")) Seurat::Idents(obj) else SingleCellExperiment::colLabels(obj)
            } else {
                if (inherits(obj, "Seurat")) {
                    if (!clusters %in% colnames(obj@meta.data)) stop(paste("Cluster column", clusters, "not found in query metadata."))
                    cluster_vec <- obj@meta.data[[clusters]]
                } else {
                    if (!clusters %in% colnames(obj@colData)) stop(paste("Cluster column", clusters, "not found in query metadata."))
                    cluster_vec <- obj@colData[[clusters]]
                }
            }
        } else {
            cluster_vec <- clusters
            if (length(cluster_vec) != length(all_cells)) {
                stop(paste0("Error: 'clusters' has ", length(cluster_vec), " entries but the query has ", length(all_cells), " cells."))
            }
            # If the vector is named by cell, match it to the query by name.
            if (!is.null(names(cluster_vec)) && all(all_cells %in% names(cluster_vec))) {
                cluster_vec <- cluster_vec[all_cells]
            }
        }
        if (length(cluster_vec) != length(all_cells)) {
            stop("Error: could not obtain one cluster label per query cell.")
        }
        cluster_vec <- as.character(cluster_vec)
        names(cluster_vec) <- all_cells
    }

    # 3b. Optional downsampling of the query (off by default)
    cells_used <- all_cells
    if (is.finite(max.cells) && length(all_cells) > max.cells) {
        if (!is.null(seed)) set.seed(seed)
        # sort() keeps the sampled cells in their original order
        cells_used <- all_cells[sort(sample.int(length(all_cells), max.cells))]
        obj <- obj[, cells_used]
        if (is.null(cluster_vec)) {
            message("scTME: the query has ", length(all_cells), " cells, more than max.cells = ", max.cells,
                    ". Predicting on a random subset of ", length(cells_used),
                    " cells; the other cells are returned as NA. Use max.cells = Inf to predict every cell.")
        } else {
            message("scTME: the query has ", length(all_cells), " cells, more than max.cells = ", max.cells,
                    ". Cluster-level predictions are computed from a random subset of ", length(cells_used),
                    " cells and then assigned to every cell by cluster.")
        }
    }

    # 4. Convert query to SingleCellExperiment
    if (!inherits(obj, "SingleCellExperiment")) {
        sce = Seurat::as.SingleCellExperiment(obj)
    } else {
        sce = obj
    }
    
    # 5. Convert reference to SingleCellExperiment
    if (!inherits(ref, "SingleCellExperiment")) {
        ref_sce = Seurat::as.SingleCellExperiment(ref)
    } else {
        ref_sce = ref
    }

    # 7. Extract reference labels dynamically
    if (using_default_ref && is.null(label.col)) {
        if (level == 1) {
            target_col <- "cellType_fine_abbr"
        } else if (level == 2) {
            target_col <- "cellType_fine"
        } else {
            stop("Error: 'level' must be 1 (coarse) or 2 (fine).")
        }
        
        if (!target_col %in% colnames(ref_sce@colData)) {
            stop(paste0("Error: Target atlas column '", target_col, "' not found. Available metadata columns are: ", paste(colnames(ref_sce@colData), collapse = ", ")))
        }
        labels <- ref_sce@colData[[target_col]]
        
    } else if (is.null(label.col)) {
        if (inherits(ref, "Seurat")) {
            labels <- Seurat::Idents(ref)
        } else {
            if (!is.null(SingleCellExperiment::colLabels(ref_sce))) {
                labels <- SingleCellExperiment::colLabels(ref_sce)
            } else if ("ident" %in% colnames(ref_sce@colData)) {
                labels <- ref_sce@colData[["ident"]]
            } else {
                stop("Error: No default labels found in reference. Please specify label.col.")
            }
        }
    } else {
        if (!label.col %in% colnames(ref_sce@colData)) {
            stop(paste0("Error: Column '", label.col, "' not found in reference metadata."))
        }
        labels <- ref_sce@colData[[label.col]]
    }

    # 8. Run the SingleR Pipeline
    common <- intersect(rownames(sce), rownames(ref_sce))
    sce <- sce[common, ]
    ref_sce <- ref_sce[common, ]
    
    # Predictions are returned for ALL query cells, in the original order, named by cell.
    out <- rep(NA_character_, length(all_cells))
    names(out) <- all_cells

    if( !is.null(cluster_vec) ) {
      used_clusters <- cluster_vec[cells_used]
      pred <- SingleR::SingleR(test = sce, ref = ref_sce, labels = labels, de.method = "wilcox", clusters = used_clusters, assay.type.test = "logcounts", assay.type.ref = "logcounts")
      newLabels <- pred$labels
      names(newLabels) <- rownames(pred)
      # Assign each cell the label of its cluster (all cells, not only the sampled ones)
      out[] <- unname(newLabels[cluster_vec])
      missing_clusters <- setdiff(unique(cluster_vec), names(newLabels))
      if (length(missing_clusters) > 0) {
          warning("scTME: ", length(missing_clusters), " cluster(s) had no cells in the random subset and are returned as NA: ",
                  paste(utils::head(missing_clusters, 10), collapse = ", "),
                  if (length(missing_clusters) > 10) ", ..." else "",
                  ". Increase max.cells or use max.cells = Inf.")
      }
    } else {
      pred <- SingleR::SingleR(test = sce, ref = ref_sce, labels = labels, de.method = "wilcox" , assay.type.test = "logcounts", assay.type.ref = "logcounts")
      out[colnames(sce)] <- pred$labels
    }

    # 9. Return Logic
    if (return.details) {
        returnList = list(out, pred, cells_used)
        names(returnList) = c("cell.level.predictions", "cluster.level.details", "cells.used")
        return(returnList)
    } else {
        return(out)
    }
}
