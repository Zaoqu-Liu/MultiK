#' Extract cluster assignments for specified K values
#'
#' Performs Seurat clustering and retrieves cluster assignments for the
#' specified optimal K values.
#'
#' @param seu A Seurat object
#' @param optK Vector of target cluster numbers
#' @param nPC Number of principal components. Default is 30
#' @param k.param Number of nearest neighbors. Default is 20
#' @param nfeatures Number of variable features. Default is 2000
#'
#' @return A list containing:
#'   \item{clusters}{Matrix of cluster assignments (cells x K values)}
#'   \item{resolution}{Resolution parameters used for each K}
#'
#' @export
getClusters <- function(seu, optK, nPC = 30, k.param = 20, nfeatures = 2000) {

  # Input validation
  if (!inherits(seu, "Seurat")) {
    stop("'seu' must be a Seurat object")
  }
  if (length(optK) == 0) {
    stop("'optK' must contain at least one value")
  }
  optK <- as.integer(optK)
  if (any(optK < 1)) {
    stop("All values in 'optK' must be positive integers")
  }

  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  seu <- Seurat::FindVariableFeatures(seu, nfeatures = nfeatures, verbose = FALSE)
  hvg <- Seurat::VariableFeatures(seu)

  # Scale only HVG for efficiency
  seu <- Seurat::ScaleData(seu, features = hvg, verbose = FALSE)

  n_cells <- ncol(seu)
  npcs <- min(nPC, n_cells - 1, length(hvg) - 1)

  seu <- Seurat::RunPCA(seu, features = hvg, npcs = npcs, verbose = FALSE)
  seu <- Seurat::FindNeighbors(seu, k.param = k.param,
                               dims = seq_len(npcs), verbose = FALSE)

  # Scan resolution range
  res_range <- seq(0.05, 2.0, by = 0.05)
  seu <- Seurat::FindClusters(seu, resolution = res_range, verbose = FALSE)

  res_cols <- grep("_snn_res\\.", colnames(seu@meta.data), value = TRUE)
  meta <- seu@meta.data[, res_cols, drop = FALSE]
  ks <- vapply(meta, function(x) length(unique(x)), integer(1))
  names(ks) <- res_cols

  # Initialize output matrices
  clusters <- matrix(NA_integer_, nrow = n_cells, ncol = length(optK))
  colnames(clusters) <- paste0("K_", optK)
  rownames(clusters) <- colnames(seu)
  res_used <- numeric(length(optK))
  names(res_used) <- paste0("K_", optK)

  for (i in seq_along(optK)) {
    target <- optK[i]

    if (any(ks == target)) {
      # Use the first matching resolution
      col <- names(ks)[which(ks == target)[1]]
      clusters[, i] <- as.integer(as.character(meta[[col]]))
      res_used[i] <- as.numeric(gsub(".*res\\.", "", col))
    } else {
      # Search for appropriate resolution via binary search
      r <- .find_resolution(seu, ks, target)
      res_used[i] <- r
      seu <- Seurat::FindClusters(seu, resolution = r, verbose = FALSE)
      clusters[, i] <- as.integer(as.character(seu@meta.data$seurat_clusters))
    }
  }

  list(clusters = clusters, resolution = res_used)
}
