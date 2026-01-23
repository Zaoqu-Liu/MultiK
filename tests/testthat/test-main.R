# Test main functions

test_that("MultiK runs without error on small data",
{
  skip_if_not_installed("Seurat")
  skip_if_not_installed("MultiK")
  skip_on_cran()
  
  # Create minimal test data
  set.seed(42)
  counts <- matrix(rpois(500 * 50, lambda = 10), nrow = 500, ncol = 50)
  rownames(counts) <- paste0("Gene", 1:500)
  colnames(counts) <- paste0("Cell", 1:50)
  
  seu <- Seurat::CreateSeuratObject(counts = counts)
  
  # Run with minimal parameters
  result <- MultiK::MultiK(seu, 
                   resolution = c(0.1, 0.5, 1.0),
                   nPC = 10,
                   reps = 3,
                   pSample = 0.8,
                   nfeatures = 100,
                   seed = 123,
                   cores = 1)
  
  expect_type(result, "list")
  expect_named(result, c("k", "clusters", "consensus"))
  expect_true(length(result$k) > 0)
})

test_that("getClusters returns correct structure", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("MultiK")
  skip_on_cran()
  
  set.seed(42)
  counts <- matrix(rpois(500 * 50, lambda = 10), nrow = 500, ncol = 50)
  rownames(counts) <- paste0("Gene", 1:500)
  colnames(counts) <- paste0("Cell", 1:50)
  
  seu <- Seurat::CreateSeuratObject(counts = counts)
  
  result <- MultiK::getClusters(seu, optK = c(2, 3), nPC = 10, nfeatures = 100)
  
  expect_type(result, "list")
  expect_named(result, c("clusters", "resolution"))
  expect_equal(ncol(result$clusters), 2)
  expect_equal(nrow(result$clusters), 50)
})

test_that("CalcSigClust returns symmetric p-value matrix", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("sigclust")
  skip_if_not_installed("MultiK")
  skip_on_cran()
  
  set.seed(42)
  counts <- matrix(rpois(500 * 60, lambda = 10), nrow = 500, ncol = 60)
  rownames(counts) <- paste0("Gene", 1:500)
  colnames(counts) <- paste0("Cell", 1:60)
  
  seu <- Seurat::CreateSeuratObject(counts = counts)
  
  # Create fake clusters
  clusters <- rep(c(0, 1, 2), each = 20)
  
  pval <- MultiK::CalcSigClust(seu, clusters, nsim = 10, nfeatures = 100, cores = 1)
  
  expect_true(is.matrix(pval))
  expect_equal(nrow(pval), 3)
  expect_equal(ncol(pval), 3)
  
  # Check symmetry
  expect_equal(pval[1, 2], pval[2, 1])
  expect_equal(pval[1, 3], pval[3, 1])
  expect_equal(pval[2, 3], pval[3, 2])
  
  # Diagonal should be NA
  expect_true(all(is.na(diag(pval))))
  
  # P-values should be between 0 and 1
  off_diag <- pval[!is.na(pval)]
  expect_true(all(off_diag >= 0 & off_diag <= 1))
})

test_that("DiagMultiKPlot handles valid input", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("cowplot")
  skip_if_not_installed("MultiK")
  
  # Create mock data
  ks <- c(rep(2, 50), rep(3, 80), rep(4, 30))
  
  # Create mock consensus matrices
  consensus <- list(
    "2" = matrix(runif(100), 10, 10),
    "3" = matrix(runif(100), 10, 10),
    "4" = matrix(runif(100), 10, 10)
  )
  
  # Should not error
  expect_no_error({
    suppressMessages(MultiK::DiagMultiKPlot(ks, consensus))
  })
})

test_that("DiagMultiKPlot errors on invalid input", {
  skip_if_not_installed("MultiK")
  
  # No K appears more than once
  ks <- c(1, 2, 3, 4, 5)
  consensus <- list()
  
  expect_error(MultiK::DiagMultiKPlot(ks, consensus), 
               "No K values appear more than once")
})

test_that("Input validation works for MultiK", {
  skip_if_not_installed("MultiK")
  
  # Not a Seurat object
  expect_error(MultiK::MultiK(matrix(1:10, 2, 5)), 
               "must be a Seurat object")
})

test_that("Input validation works for getClusters", {
  skip_if_not_installed("MultiK")
  
  # Not a Seurat object
  expect_error(MultiK::getClusters(matrix(1:10, 2, 5), optK = 2), 
               "must be a Seurat object")
  
  # Empty optK
  expect_error(MultiK::getClusters(NULL, optK = c()), 
               "must be a Seurat object")
})
