# Test internal utility functions

test_that("PAC calculation is correct", {
  skip_if_not_installed("MultiK")
  
  # Create a perfect consensus matrix (all 0 or 1)
  perfect <- matrix(c(1, 0, 0, 1), nrow = 2)
  
  # Create an ambiguous consensus matrix (value 0.5 is between 0.1 and 0.9)
  ambiguous <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
  
  consensus_list <- list("2" = perfect, "3" = ambiguous)
  
  calc_pac <- MultiK:::.calc_pac
  result <- calc_pac(lower = 0.1, upper = 0.9, 
                     kvec = c("2", "3"), 
                     consensus_list = consensus_list)
  
  # Perfect matrix: lower triangle has one element (0), not between 0.1-0.9
  expect_equal(unname(result$pac["2"]), 0)
  
  # Ambiguous matrix: lower triangle has one element (0.5), is between 0.1-0.9
  expect_equal(unname(result$pac["3"]), 1)
})

test_that("Pareto optimal K finding works", {
  skip_if_not_installed("MultiK")
  
  df <- data.frame(
    ks = factor(c("2", "3", "4")),
    Freq = c(50, 100, 30),
    one_minus_rpac = c(0.8, 0.6, 0.9)
  )
  
  find_optimal_k <- MultiK:::.find_optimal_k
  opt <- find_optimal_k(df)
  
  # Should return at least one optimal K
  expect_true(length(opt) >= 1)
  expect_true(any(c("2", "3", "4") %in% opt))
})

test_that("Consensus matrix computation is correct", {
  skip_if_not_installed("MultiK")
  
  all_cells <- c("A", "B", "C", "D")
  
  # Two clustering results where A,B always cluster together
  entries <- list(
    list(cells = c("A", "B", "C"), clusters = c("1", "1", "2")),
    list(cells = c("A", "B", "D"), clusters = c("1", "1", "2"))
  )
  
  compute_consensus <- MultiK:::.compute_consensus
  consensus <- compute_consensus(entries, all_cells)
  
  # A and B always co-cluster when co-sampled (2 times together, 2 times same cluster)
  expect_equal(consensus["A", "B"], 1)
  expect_equal(consensus["B", "A"], 1)
  
  # C and D: never sampled together -> co_sample=0, result=0
  expect_equal(consensus["C", "D"], 0)
  
  # Matrix should be symmetric
  expect_true(all(consensus == t(consensus)))
})
