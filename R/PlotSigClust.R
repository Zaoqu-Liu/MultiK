#' Visualize SigClust results with dendrogram and heatmap
#'
#' Generates a combined visualization showing:
#' (1) Hierarchical clustering dendrogram of cluster centroids
#' (2) Heatmap of pairwise SigClust p-values
#'
#' Node shapes indicate statistical significance:
#' - Filled circles: significant separation (p < 0.05)
#' - Open circles: non-significant separation (p >= 0.05)
#'
#' @param seu A Seurat object
#' @param clusters Vector of cluster assignments
#' @param pval P-value matrix from CalcSigClust
#' @param nfeatures Number of variable features. Default is 2000
#'
#' @return Invisibly returns NULL; displays the combined plot
#'
#' @export
PlotSigClust <- function(seu, clusters, pval, nfeatures = 2000) {

  # Input validation
  if (!inherits(seu, "Seurat")) {
    stop("'seu' must be a Seurat object")
  }
  if (length(clusters) != ncol(seu)) {
    stop("Length of 'clusters' must equal number of cells in 'seu'")
  }
  if (!is.matrix(pval)) {
    stop("'pval' must be a matrix")
  }

  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  seu <- Seurat::FindVariableFeatures(seu, nfeatures = nfeatures, verbose = FALSE)
  hvg <- Seurat::VariableFeatures(seu)
  expr <- .get_expression(seu, features = hvg, layer = "data")

  clust_labels <- as.character(clusters)
  unique_clust <- sort(unique(clust_labels))
  n_clust <- length(unique_clust)

  if (n_clust < 2) {
    stop("Need at least 2 clusters for visualization")
  }

  # Compute cluster centroids (mean expression per cluster)
  centroids <- vapply(unique_clust, function(cl) {
    idx <- clust_labels == cl
    n_cells <- sum(idx)
    if (n_cells == 1) {
      expr[, idx]
    } else {
      rowMeans(expr[, idx, drop = FALSE])
    }
  }, numeric(nrow(expr)))
  colnames(centroids) <- paste0("cluster", unique_clust)

  # Hierarchical clustering on centroids using correlation distance
  dist_mat <- stats::as.dist(1 - stats::cor(centroids))
  hc <- stats::hclust(dist_mat, method = "average")

  # Create heatmap
  hp <- .pval_heatmap(pval, order = hc$order)

  # Create annotated dendrogram
  shapes <- .assign_shapes(hc, pval)
  dend <- stats::as.dendrogram(hc)
  p_dend <- .plot_dendrogram(dend, shapes)

  # Combine plots with layout
  layout <- rbind(c(1, 2), c(1, 2))
  gridExtra::grid.arrange(grobs = list(p_dend, hp[[4]]), layout_matrix = layout)

  invisible(NULL)
}
