pheatmap <- function(mat,
                     color = NULL,
                     kmeans_k = NA,
                     breaks = NA,
                     border_color = "grey60",
                     cellwidth = NA,
                     cellheight = NA,
                     scale = "none",
                     cluster_rows = TRUE,
                     cluster_cols = TRUE,
                     clustering_distance_rows = "euclidean",
                     clustering_distance_cols = "euclidean",
                     clustering_method = "complete",
                     cutree_rows = NA,
                     cutree_cols = NA,
                     treeheight_row = ifelse(cluster_rows, 50, 0),
                     treeheight_col = ifelse(cluster_cols, 50, 0),
                     legend = TRUE,
                     legend_breaks = NA,
                     legend_labels = NA,
                     annotation_row = NA,
                     annotation_col = NA,
                     annotation = NA,
                     annotation_colors = NA,
                     annotation_legend = TRUE,
                     annotation_names_row = TRUE,
                     annotation_names_col = TRUE,
                     drop_levels = TRUE,
                     show_rownames = TRUE,
                     show_colnames = TRUE,
                     main = NA,
                     fontsize = 10,
                     fontsize_row = fontsize,
                     fontsize_col = fontsize,
                     angle_col = c("270", "0", "45", "90", "315"),
                     display_numbers = FALSE,
                     number_format = "%.2f",
                     number_color = "grey30",
                     fontsize_number = 0.8 * fontsize,
                     gaps_row = NULL,
                     gaps_col = NULL,
                     labels_row = NULL,
                     labels_col = NULL,
                     filename = NA,
                     width = NA,
                     height = NA,
                     silent = FALSE,
                     na_col = "#DDDDDD",
                     ...) {
  mat <- as.matrix(mat)
  explicit <- !(length(breaks) == 1L && is.na(breaks))
  if (explicit) {
    grid_breaks <- as.numeric(breaks)
  } else {
    # Mirrors pheatmap's default range-based breaks; duplicate breaks are the
    # failure mode on all-equal distance matrices.
    grid_breaks <- seq(min(mat), max(mat), length.out = 101L)
  }
  unique_ok <- !anyDuplicated(grid_breaks)
  covers <- length(grid_breaks) > 1L &&
    min(mat) >= min(grid_breaks) &&
    max(mat) <= max(grid_breaks)
  log_path <- Sys.getenv("DESEQ2_STUB_PHEATMAP_LOG", "")
  if (nzchar(log_path)) {
    cat(sprintf("explicit=%s unique=%s covers=%s n=%d min=%.12g max=%.12g\n",
                explicit, unique_ok, covers, length(grid_breaks),
                min(mat), max(mat)),
        file = log_path, append = TRUE)
  }
  if (!unique_ok) {
    stop("'breaks' values must be unique")
  }
  if (!covers) {
    stop("breaks do not cover the range of the matrix")
  }
  graphics::plot.new()
  graphics::title(main = if (is.na(main)) "stub pheatmap" else main)
  invisible(list(tree_row = NULL, tree_col = NULL, gtable = NULL))
}
