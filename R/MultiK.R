#' MultiK: Determine optimal cluster numbers via consensus clustering
#'
#' Performs subsampling-based consensus clustering across multiple resolution
#' parameters to identify robust cluster numbers in single-cell RNA-seq data.
#'
#' @param seu A Seurat object
#' @param resolution Numeric vector of resolution parameters for Seurat clustering.
#'   Default is seq(0.05, 2, 0.05)
#' @param nPC Number of principal components. Default is 30
#' @param reps Number of subsampling iterations. Default is 100
#' @param pSample Proportion of cells to subsample. Default is 0.8
#' @param k.param Number of nearest neighbors for graph construction. Default is 20
#' @param nfeatures Number of variable features to select. Default is 2000
#' @param seed Random seed for reproducibility. Default is NULL
#' @param cores Number of cores for parallel processing. Default is 1
#'
#' @return A list containing:
#'   \item{k}{Vector of K values from all clustering runs}
#'   \item{clusters}{Clustering results for each K}
#'   \item{consensus}{Consensus matrix for each K}
#'
#' @export
MultiK <- function(seu,
                   resolution = seq(0.05, 2, 0.05),
                   nPC = 30,
                   reps = 100,
                   pSample = 0.8,
                   k.param = 20,
                   nfeatures = 2000,
                   seed = NULL,
                   cores = 1) {

  # Input validation

  if (!inherits(seu, "Seurat")) {
    stop("'seu' must be a Seurat object")
  }
  if (pSample <= 0 || pSample > 1) {
    stop("'pSample' must be between 0 and 1")
  }
  if (reps < 1) {
    stop("'reps' must be at least 1")
  }

  if (!is.null(seed)) set.seed(seed)

  cell_names <- colnames(seu)
  n_cells <- length(cell_names)
  n_sample <- round(n_cells * pSample)

  if (n_sample < 10) {
    stop("Too few cells after subsampling. Increase 'pSample' or use more cells.")
  }

  # Pre-generate subsampling indices for reproducibility
  subsample_idx <- lapply(seq_len(reps), function(i) {
    sample(seq_len(n_cells), n_sample, replace = FALSE)
  })

  # Configure parallel backend
  if (is.null(cores)) {
    cores <- max(1, parallel::detectCores() - 1)
  }
  cores <- as.integer(cores)

  if (cores > 1) {
    future::plan(future::multisession, workers = cores)
    on.exit(future::plan(future::sequential), add = TRUE)
  }

  # Single iteration function
  run_iteration <- function(iter) {
    cells <- cell_names[subsample_idx[[iter]]]
    obj <- seu[, cells]

    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, nfeatures = nfeatures, verbose = FALSE)
    hvg <- Seurat::VariableFeatures(obj)
    # Scale only HVG for efficiency
    obj <- Seurat::ScaleData(obj, features = hvg, verbose = FALSE)

    npcs_use <- min(nPC, n_sample - 1)
    obj <- Seurat::RunPCA(obj, features = hvg, npcs = npcs_use, verbose = FALSE)
    obj <- Seurat::FindNeighbors(obj, k.param = k.param,
                                 dims = seq_len(npcs_use), verbose = FALSE)
    obj <- Seurat::FindClusters(obj, resolution = resolution, verbose = FALSE)

    # Extract results
    res_cols <- grep("_snn_res\\.", colnames(obj@meta.data), value = TRUE)
    lapply(res_cols, function(col) {
      clust <- obj@meta.data[[col]]
      list(k = length(unique(clust)), cells = cells, clusters = as.character(clust))
    })
  }

  message("Running ", reps, " iterations...")

  if (cores > 1) {
    results <- future.apply::future_lapply(seq_len(reps), run_iteration, future.seed = TRUE)
  } else {
    results <- lapply(seq_len(reps), function(i) {
      if (i %% 10 == 0) message("  ", i, "/", reps)
      run_iteration(i)
    })
  }

  # Aggregate results
  k_values <- integer(0)
  cluster_list <- list()

  for (res in results) {
    for (entry in res) {
      k <- entry$k
      k_str <- as.character(k)
      k_values <- c(k_values, k)
      if (is.null(cluster_list[[k_str]])) cluster_list[[k_str]] <- list()
      cluster_list[[k_str]][[length(cluster_list[[k_str]]) + 1]] <- entry
    }
  }

  # Compute consensus matrices
  message("Computing consensus matrices...")
  consensus <- list()
  for (k in sort(unique(k_values))) {
    k_str <- as.character(k)
    if (length(cluster_list[[k_str]]) > 1) {
      consensus[[k_str]] <- .compute_consensus(cluster_list[[k_str]], cell_names)
    }
  }

  message("Done.")
  list(k = k_values, clusters = cluster_list, consensus = consensus)
}


#' Compute consensus matrix from clustering results
#' @param entries List of clustering entries
#' @param all_cells Vector of all cell names
#' @return Consensus matrix
#' @keywords internal
.compute_consensus <- function(entries, all_cells) {
  n <- length(all_cells)
  cell_idx <- stats::setNames(seq_len(n), all_cells)

  # Use integer matrices for memory efficiency
  co_cluster <- matrix(0L, n, n)
  co_sample <- matrix(0L, n, n)

  for (entry in entries) {
    idx <- cell_idx[entry$cells]
    co_sample[idx, idx] <- co_sample[idx, idx] + 1L

    for (cl in unique(entry$clusters)) {
      cl_idx <- idx[entry$clusters == cl]
      if (length(cl_idx) >= 1) {
        # Update co-clustering for all pairs including self
        co_cluster[cl_idx, cl_idx] <- co_cluster[cl_idx, cl_idx] + 1L
      }
    }
  }

  # Compute consensus proportion
  # Avoid division by zero: cells never co-sampled get consensus 0
  consensus <- matrix(0, n, n)
  sampled <- co_sample > 0
  consensus[sampled] <- co_cluster[sampled] / co_sample[sampled]

  dimnames(consensus) <- list(all_cells, all_cells)
  consensus
}
