# Internal utility functions for MultiK

#' Pairwise SigClust test
#' @param x1 Expression matrix for cluster 1 (genes x cells)
#' @param x2 Expression matrix for cluster 2 (genes x cells)
#' @param nsim Number of simulations
#' @return sigclust result object
#' @keywords internal
.run_sigclust <- function(x1, x2, nsim = 100) {
  # Check minimum cell requirements
  n1 <- ncol(x1)
  n2 <- ncol(x2)

  if (n1 < 2 || n2 < 2) {
    warning("Cluster has fewer than 2 cells. Returning NA for p-value.")
    # Return a mock object with NA pval
    result <- list(pval = NA_real_)
    class(result) <- "sigclust"
    attr(result, "pval") <- NA_real_
    return(structure(list(pval = NA_real_), class = "mock_sigclust"))
  }

  combined <- cbind(x1, x2)
  labels <- c(rep(1L, n1), rep(2L, n2))

  # Wrap in tryCatch for robustness
  result <- tryCatch({
    sigclust::sigclust(x = t(combined), nsim = nsim, labflag = 1, label = labels)
  }, error = function(e) {
    warning("SigClust failed: ", conditionMessage(e), ". Returning NA.")
    structure(list(pval = NA_real_), class = "mock_sigclust")
  })

  result
}


#' Calculate PAC (Proportion of Ambiguous Clustering)
#' @param lower Lower bound for ambiguous region. Default 0.1
#' @param upper Upper bound for ambiguous region. Default 0.9
#' @param kvec Vector of K values
#' @param consensus_list List of consensus matrices
#' @return List with pac and rpac vectors
#' @keywords internal
.calc_pac <- function(lower = 0.1, upper = 0.9, kvec, consensus_list) {
  pac <- vapply(as.character(kvec), function(k) {
    if (is.null(consensus_list[[k]])) return(NA_real_)
    mat <- consensus_list[[k]]
    m <- mat[lower.tri(mat)]
    if (length(m) == 0) return(NA_real_)
    mean(m > lower & m < upper)
  }, numeric(1))

  # Calculate relative PAC, handling edge cases
  max_pac <- max(pac, na.rm = TRUE)
  if (is.na(max_pac) || max_pac == 0) {
    # All PAC are 0 or NA - perfect clustering or no data
    rpac <- ifelse(is.na(pac), NA_real_, 0)
  } else {
    rpac <- pac / max_pac
  }

  list(pac = pac, rpac = rpac)
}


#' Find optimal K via Pareto frontier
#' @param df Data frame with ks, Freq, one_minus_rpac columns
#' @return Character vector of optimal K values
#' @keywords internal
.find_optimal_k <- function(df) {
  if (nrow(df) == 0) return(character(0))
  if (nrow(df) == 1) return(as.character(df$ks[1]))

  x <- df$one_minus_rpac
  y <- df$Freq
  n <- nrow(df)

  # Pareto-optimal: not dominated by any other point
  optimal <- vapply(seq_len(n), function(i) {
    others <- setdiff(seq_len(n), i)
    !any(x[others] >= x[i] & y[others] >= y[i] &
           (x[others] > x[i] | y[others] > y[i]))
  }, logical(1))

  opt_ks <- df$ks[optimal]
  # Sort by frequency (descending) for consistent output
  as.character(opt_ks[order(df$Freq[optimal], decreasing = TRUE)])
}


#' Binary search for resolution giving target K
#' @param seu Seurat object with computed neighbors
#' @param ks Named vector of K values for tested resolutions
#' @param target Target number of clusters
#' @return Resolution parameter
#' @keywords internal
.find_resolution <- function(seu, ks, target) {
  res_vals <- as.numeric(gsub(".*res\\.", "", names(ks)))

  # Find bracketing resolutions safely
  below <- which(ks < target)
  above <- which(ks > target)

  res_lo <- if (length(below) == 0) 0.01 else res_vals[max(below)]
  res_hi <- if (length(above) == 0) max(res_vals) + 0.5 else res_vals[min(above)]

  # Ensure valid range
  if (res_lo >= res_hi) {
    res_lo <- max(0.01, res_hi - 0.5)
  }

  # Binary search with max iterations

  for (iter in seq_len(20)) {
    res_mid <- (res_lo + res_hi) / 2
    obj <- Seurat::FindClusters(seu, resolution = res_mid, verbose = FALSE)
    k <- length(unique(obj@meta.data$seurat_clusters))

    if (k == target) return(res_mid)
    if (k < target) res_lo <- res_mid else res_hi <- res_mid
    if (abs(res_hi - res_lo) < 0.001) break
  }

  res_mid
}


#' Create p-value heatmap
#' @param pval P-value matrix
#' @param order Cluster ordering vector
#' @return List containing the heatmap plot at position 4
#' @keywords internal
.pval_heatmap <- function(pval, order) {
  pval_ord <- pval[order, order]
  n <- nrow(pval_ord)
  rnames <- rownames(pval_ord)
  cnames <- colnames(pval_ord)

  # Create long-format data frame (column-major order)
  df <- data.frame(
    Cluster1 = factor(rep(rnames, times = n), levels = rnames),
    Cluster2 = factor(rep(cnames, each = n), levels = cnames),
    pvalue = as.vector(pval_ord)
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Cluster1, y = Cluster2, fill = pvalue)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::scale_fill_gradient2(
      low = "red", mid = "orange", high = "white",
      midpoint = 0.025, na.value = "grey90",
      limits = c(0, 0.1), oob = scales::squish, name = "P-value"
    ) +
    ggplot2::geom_text(ggplot2::aes(
      label = ifelse(is.na(pvalue), "", sprintf("%.3f", pvalue))), size = 2.5) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.title = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    ) +
    ggplot2::coord_fixed()

  # Return as list for compatibility with PlotSigClust
  list(NULL, NULL, NULL, p)
}


#' Assign node shapes based on significance
#' @param hc hclust object
#' @param pval P-value matrix
#' @return Integer vector of shape codes
#' @keywords internal
.assign_shapes <- function(hc, pval) {
  merge <- hc$merge
  n_merge <- nrow(merge)
  shapes <- rep(16L, n_merge)  # filled circle = significant (class)

  for (i in seq_len(n_merge)) {
    left_labs <- .get_leaves(merge, merge[i, 1], hc$labels)
    right_labs <- .get_leaves(merge, merge[i, 2], hc$labels)

    significant <- TRUE
    for (l in left_labs) {
      if (!significant) break
      for (r in right_labs) {
        p <- pval[l, r]
        if (is.na(p)) p <- pval[r, l]
        if (is.na(p) || p >= 0.05) {
          significant <- FALSE
          break
        }
      }
    }
    if (!significant) shapes[i] <- 1L  # open circle = non-significant (subclass)
  }
  shapes
}


#' Get leaf labels from merge matrix recursively
#' @param merge Merge matrix from hclust
#' @param node Node index (negative = leaf, positive = internal)
#' @param labels Cluster labels vector
#' @return Character vector of leaf labels
#' @keywords internal
.get_leaves <- function(merge, node, labels) {
  if (node < 0) {
    return(labels[-node])
  }
  c(.get_leaves(merge, merge[node, 1], labels),
    .get_leaves(merge, merge[node, 2], labels))
}


#' Plot dendrogram with node shape annotations
#' @param dend Dendrogram object
#' @param shapes Integer vector of node shapes
#' @return ggplot object
#' @keywords internal
.plot_dendrogram <- function(dend, shapes) {
  dd <- .dendro_to_df(dend)

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = dd$segments,
                          ggplot2::aes(x = x, y = y, xend = xend, yend = yend)) +
    ggplot2::geom_text(data = dd$labels,
                       ggplot2::aes(x = x, y = y, label = label),
                       hjust = 1, nudge_y = -0.02, size = 3) +
    ggplot2::coord_flip() +
    ggplot2::scale_y_reverse() +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(10, 10, 10, 10))

  if (nrow(dd$nodes) > 0 && length(shapes) == nrow(dd$nodes)) {
    dd$nodes$shape <- shapes
    p <- p + ggplot2::geom_point(data = dd$nodes,
                                  ggplot2::aes(x = x, y = y),
                                  shape = dd$nodes$shape, size = 3)
  }
  p
}


#' Convert dendrogram to data frames for ggplot
#' @param dend Dendrogram object
#' @return List with segments, labels, and nodes data frames
#' @keywords internal
.dendro_to_df <- function(dend) {
  hc <- stats::as.hclust(dend)
  n <- length(hc$labels)

  if (n < 2) {
    return(list(
      segments = data.frame(x = numeric(0), y = numeric(0),
                            xend = numeric(0), yend = numeric(0)),
      labels = data.frame(x = 1, y = 0, label = hc$labels[1]),
      nodes = data.frame(x = numeric(0), y = numeric(0))
    ))
  }

  ord <- hc$order
  leaf_x <- stats::setNames(seq_len(n), hc$labels[ord])
  node_x <- numeric(n - 1)
  node_y <- hc$height

  segs <- vector("list", 3 * (n - 1))
  nodes <- vector("list", n - 1)

  idx <- 1
  for (i in seq_len(n - 1)) {
    left <- hc$merge[i, 1]
    right <- hc$merge[i, 2]

    xl <- if (left < 0) leaf_x[hc$labels[-left]] else node_x[left]
    yl <- if (left < 0) 0 else node_y[left]
    xr <- if (right < 0) leaf_x[hc$labels[-right]] else node_x[right]
    yr <- if (right < 0) 0 else node_y[right]

    node_x[i] <- (xl + xr) / 2
    yn <- node_y[i]

    # Vertical segments and horizontal connector
    segs[[idx]] <- data.frame(x = xl, y = yl, xend = xl, yend = yn)
    segs[[idx + 1]] <- data.frame(x = xr, y = yr, xend = xr, yend = yn)
    segs[[idx + 2]] <- data.frame(x = xl, y = yn, xend = xr, yend = yn)
    idx <- idx + 3

    nodes[[i]] <- data.frame(x = node_x[i], y = yn)
  }

  labs <- data.frame(
    x = unname(leaf_x[hc$labels[ord]]),
    y = 0,
    label = hc$labels[ord],
    stringsAsFactors = FALSE
  )

  list(
    segments = do.call(rbind, segs),
    labels = labs,
    nodes = do.call(rbind, nodes)
  )
}


#' Get expression data (Seurat v4/v5 compatible)
#' @param seu Seurat object
#' @param features Features to extract (NULL for all)
#' @param layer Data layer name
#' @return Dense expression matrix
#' @keywords internal
.get_expression <- function(seu, features = NULL, layer = "data") {
  # SeuratObject 5.0.0+ requires 'layer' parameter (slot is defunct)
  # Use tryCatch for maximum compatibility across versions
  mat <- tryCatch({
    # Modern approach: use layer parameter (SeuratObject >= 5.0.0)
    Seurat::GetAssayData(seu, assay = "RNA", layer = layer)
  }, error = function(e) {
    # Fallback for older SeuratObject versions that still use slot
    tryCatch({
      Seurat::GetAssayData(seu, assay = "RNA", slot = layer)
    }, error = function(e2) {
      # Last resort: direct access
      seu[["RNA"]]@data
    })
  })

  if (!is.null(features)) {
    features <- intersect(features, rownames(mat))
    if (length(features) == 0) {
      stop("No requested features found in expression matrix")
    }
    mat <- mat[features, , drop = FALSE]
  }

  # Convert sparse to dense if needed
  if (methods::is(mat, "sparseMatrix")) {
    mat <- as.matrix(mat)
  }

  mat
}
