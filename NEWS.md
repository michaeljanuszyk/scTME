# scTME 1.1.2

* `scTME()` now returns one prediction per query cell, in the same order as `colnames(obj)` and named by cell. Previously, queries larger than `max.cells` were randomly subsampled and the predictions were returned for the subset only, shuffled and without cell names.
* `max.cells` now defaults to `Inf` (no downsampling). When downsampling is requested, a message is printed; cluster-level predictions are still assigned to every cell, and in cell-level mode the cells outside the subset are returned as `NA`.
* New `seed` argument for reproducible downsampling.
* `clusters` is now matched to cells before any downsampling, and its length is checked.
