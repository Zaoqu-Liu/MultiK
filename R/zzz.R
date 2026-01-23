# Global variable declarations for R CMD check
# These are column names used in ggplot2 aes() calls

utils::globalVariables(c(
  "x", "y", "xend", "yend", "label",
  "Cluster1", "Cluster2", "pvalue",
  "Freq", "rpac", "one_minus_rpac", "ks"
))
