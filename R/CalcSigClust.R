#' Pairwise SigClust tests between clusters
#'
#' Performs statistical significance testing for cluster separability using
#' the SigClust method on all pairwise combinations of clusters.
#'
#' @param seu A Seurat object
#' @param clusters Vector of cluster assignments
#' @param nsim Number of simulations for SigClust. Default is 100
#' @param nfeatures Number of variable features. Default is 2000
#' @param cores Number of cores for parallel processing. Default is 1
#'
#' @return A symmetric matrix of p-values from pairwise SigClust tests.
#'   Diagonal elements are NA. P-values indicate significance of cluster separation.
#'
#' @export
CalcSigClust <- function(seu, clusters, nsim = 100, nfeatures = 2000, cores = 1) {

  # Input validation
  if (!inherits(seu, "Seurat")) {
    stop("'seu' must be a Seurat object")
  }
  if (length(clusters) != ncol(seu)) {
    stop("Length of 'clusters' must equal number of cells in 'seu'")
  }

  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  seu <- Seurat::FindVariableFeatures(seu, nfeatures = nfeatures, verbose = FALSE)
  hvg <- Seurat::VariableFeatures(seu)
  expr <- .get_expression(seu, features = hvg, layer = "data")

  clust_labels <- as.character(clusters)
  unique_clust <- sort(unique(clust_labels))
  n <- length(unique_clust)

  if (n < 2) {
    stop("Need at least 2 clusters for pairwise comparison")
  }

  # Prepare cluster expression matrices
  expr_list <- lapply(unique_clust, function(cl) {
    expr[, clust_labels == cl, drop = FALSE]
  })
  names(expr_list) <- unique_clust

  # Check cluster sizes
  sizes <- vapply(expr_list, ncol, integer(1))
  if (any(sizes < 2)) {
    warning("Some clusters have fewer than 2 cells. P-values will be NA for those comparisons.")
  }

  # Generate pairs
  pairs <- utils::combn(seq_len(n), 2, simplify = FALSE)

  # Configure parallel
  if (is.null(cores)) cores <- max(1, parallel::detectCores() - 1)
  cores <- as.integer(cores)

  if (cores > 1) {
    future::plan(future::multisession, workers = cores)
    on.exit(future::plan(future::sequential), add = TRUE)
  }

  test_pair <- function(idx) {
    i <- pairs[[idx]][1]
    j <- pairs[[idx]][2]
    res <- .run_sigclust(expr_list[[i]], expr_list[[j]], nsim = nsim)
    # Handle both real sigclust objects and mock objects
    p <- if (inherits(res, "sigclust")) res@pval else res$pval
    list(i = i, j = j, p = p)
  }

  message("Running ", length(pairs), " pairwise tests...")

  if (cores > 1 && length(pairs) > 1) {
    results <- future.apply::future_lapply(seq_along(pairs), test_pair, future.seed = TRUE)
  } else {
    results <- lapply(seq_along(pairs), function(idx) {
      if (idx %% 5 == 0) message("  ", idx, "/", length(pairs))
      test_pair(idx)
    })
  }

  # Build p-value matrix
  pval <- matrix(NA_real_, n, n)
  rownames(pval) <- colnames(pval) <- paste0("cluster", unique_clust)

  for (r in results) {
    pval[r$i, r$j] <- r$p
    pval[r$j, r$i] <- r$p
  }

  message("Done.")
  pval
}
