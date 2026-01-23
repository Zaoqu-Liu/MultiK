#' Three Cell Line Mixture Dataset
#'
#' A Seurat object containing single-cell RNA-seq data from a mixture of
#' three cell lines (H2228, H1975, HCC827). This dataset is used for 
#' demonstrating the MultiK workflow.
#'
#' @format A Seurat object with approximately 2,600 cells and the following structure:
#' \describe{
#'   \item{assays}{RNA assay with count and normalized data}
#'   \item{meta.data}{Cell metadata including cell line annotations}
#' }
#' @source Dong et al. 2019 (PMID: 31925417)
#' @examples
#' \donttest{
#' data(p3cl)
#' p3cl
#' }
"p3cl"
