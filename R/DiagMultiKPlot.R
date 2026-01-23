#' Diagnostic plots for optimal K selection
#'
#' Generates three diagnostic plots from MultiK results:
#' (1) Frequency distribution of K values
#' (2) rPAC scores across K
#' (3) Stability vs frequency trade-off plot
#'
#' @param ks Vector of K values from MultiK output
#' @param consensus List of consensus matrices from MultiK output
#'
#' @return Combined ggplot object with 3 panels. Also prints optimal K to console.
#'
#' @export
DiagMultiKPlot <- function(ks, consensus) {

  # Input validation
  if (length(ks) == 0) {
    stop("'ks' cannot be empty")
  }
  if (!is.list(consensus)) {
    stop("'consensus' must be a list of consensus matrices")
  }

  # Filter K values appearing more than once
  k_freq <- table(ks)
  k_freq <- k_freq[k_freq > 1]

  if (length(k_freq) == 0) {
    stop("No K values appear more than once. Increase the number of iterations.")
  }

  df <- data.frame(
    ks = factor(names(k_freq), levels = names(k_freq)),
    Freq = as.integer(k_freq),
    stringsAsFactors = FALSE
  )

  # Calculate PAC metrics
  pac <- .calc_pac(lower = 0.1, upper = 0.9,
                   kvec = names(k_freq), consensus_list = consensus)
  df$rpac <- pac$rpac
  df$one_minus_rpac <- 1 - df$rpac

  # Remove rows with NA rPAC
  df <- df[!is.na(df$rpac), ]
  if (nrow(df) == 0) {
    stop("No valid consensus matrices found for K values with freq > 1.")
  }

  # Plot 1: Frequency bar plot
  p1 <- ggplot2::ggplot(df, ggplot2::aes(x = ks, y = Freq)) +
    ggplot2::geom_bar(stat = "identity", fill = "steelblue", color = "black") +
    ggplot2::geom_text(ggplot2::aes(label = Freq), vjust = -0.3, size = 3.5) +
    ggplot2::geom_hline(yintercept = 100, linetype = "dashed", color = "red") +
    ggplot2::labs(x = "K", y = "Frequency") +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(axis.text = ggplot2::element_text(color = "black"))

  # Plot 2: rPAC line plot
  p2 <- ggplot2::ggplot(df, ggplot2::aes(x = ks, y = rpac, group = 1)) +
    ggplot2::geom_point(size = 2) +
    ggplot2::geom_line() +
    ggplot2::labs(x = "K", y = "rPAC") +
    ggplot2::ylim(0, 1) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(axis.text = ggplot2::element_text(color = "black"))

  # Plot 3: Stability vs Frequency scatter plot
  opt_k <- .find_optimal_k(df)
  message("Optimal K: ", paste(opt_k, collapse = ", "))

  p3 <- ggplot2::ggplot(df, ggplot2::aes(x = one_minus_rpac, y = Freq)) +
    ggplot2::geom_point(size = 2) +
    ggplot2::geom_path(color = "grey60", linetype = 2, alpha = 0.7) +
    ggplot2::geom_hline(yintercept = 100, linetype = "dashed", color = "red") +
    ggrepel::geom_label_repel(ggplot2::aes(label = ks),
                              segment.color = "grey50", size = 3,
                              max.overlaps = 20) +
    ggplot2::labs(x = "1 - rPAC (Stability)", y = "Frequency") +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(axis.text = ggplot2::element_text(color = "black"))

  # Highlight optimal K points
  opt_df <- df[df$ks %in% opt_k, , drop = FALSE]
  if (nrow(opt_df) > 0) {
    p3 <- p3 + ggplot2::geom_point(
      data = opt_df,
      ggplot2::aes(x = one_minus_rpac, y = Freq),
      color = "red", size = 3
    )
  }

  # Combine plots
  cowplot::plot_grid(p1, p2, p3, ncol = 3)
}
