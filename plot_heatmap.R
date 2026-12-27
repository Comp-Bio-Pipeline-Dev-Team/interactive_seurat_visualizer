# ============================================================================
# Heatmap Plot Module
# ============================================================================
# Custom ggplot2-based per-cell heatmap for Seurat objects (v3, v4, v5).
# Supports gene Z-scoring across all cells, manual gene/group ordering,
# row/column gaps with editable block labels, Min/Mid/Max diverging color
# scales with configurable midpoint, group annotation bar, and optional
# per-group cell downsampling.
# ============================================================================

#' Plot per-cell expression heatmap
#'
#' @param obj Seurat object
#' @param features Character vector of gene names to plot
#' @param group_by Metadata column name for grouping cells (or NULL/"Default" for active Idents)
#' @param assay Assay name (default: "RNA")
#' @param layer Data layer name (default: "data")
#' @param scaling "row" (Z-score across all cells per gene) or "none"
#' @param gene_order Optional character vector specifying gene display order
#' @param group_order Optional character vector specifying group display order
#' @param max_cells_per_group Optional positive integer to downsample each group (NULL/NA = all cells)
#' @param color_source "Default", "Palette", or "Manual"
#' @param palette_name Palette name when color_source == "Palette"
#' @param reverse_palette Logical, reverse palette order
#' @param manual_colors Character vector of length 3: c(min_col, mid_col, max_col)
#' @param midpoint Numeric midpoint for diverging color scale (default: 0)
#' @param row_gaps_after Character vector of gene names after which to insert a row gap
#' @param col_gaps_after Character vector of group names after which to insert a column gap
#' @param row_block_labels Optional character vector of labels for row blocks
#' @param col_block_labels Optional character vector of labels for column blocks
#' @param gap_size Numeric gap spacing in mm (default: 2)
#' @param show_anno_bar Logical, show top group color annotation bar (default: TRUE)
#' @param anno_colors Optional named character vector of colors for groups
#' @param gene_font_size Numeric font size for gene labels (default: 10)
#' @param group_font_size Numeric font size for group labels (default: 10)
#' @param legend_font_size Numeric font size for legend text/titles (default: 10)
#'
#' @return ggplot / patchwork object
#' @export
plot_heatmap <- function(obj,
                         features,
                         group_by = NULL,
                         assay = "RNA",
                         layer = "data",
                         scaling = "row",
                         gene_order = NULL,
                         group_order = NULL,
                         max_cells_per_group = NULL,
                         color_source = "Default",
                         palette_name = "RdBu",
                         reverse_palette = FALSE,
                         manual_colors = c("#2166AC", "#FFFFFF", "#B2182B"),
                         midpoint = 0,
                         row_gaps_after = NULL,
                         col_gaps_after = NULL,
                         row_block_labels = NULL,
                         col_block_labels = NULL,
                         gap_size = 2,
                         show_anno_bar = TRUE,
                         anno_colors = NULL,
                         gene_font_size = 10,
                         group_font_size = 10,
                         legend_font_size = 10) {

  if (!inherits(obj, "Seurat")) {
    stop("obj must be a Seurat object")
  }
  if (!assay %in% names(obj@assays)) {
    stop(paste("Assay", assay, "not found in object"))
  }

  expr_data <- tryCatch(
    Seurat::GetAssayData(obj, assay = assay, layer = layer),
    error = function(e) stop(paste("Could not extract data from assay", assay, "layer", layer, ":", e$message))
  )

  # Keep only valid gene features (metadata columns are not supported in heatmap)
  gene_feats <- unique(features[features %in% rownames(expr_data)])
  if (length(gene_feats) == 0) {
    stop("Heatmap supports gene features from the selected assay/layer (metadata columns are not supported)")
  }

  # Resolve gene order: chosen order first, any remaining appended at the end
  if (!is.null(gene_order) && length(gene_order) > 0) {
    ordered_genes <- c(gene_order[gene_order %in% gene_feats], setdiff(gene_feats, gene_order))
  } else {
    ordered_genes <- gene_feats
  }

  # Extract expression matrix for selected genes across all cells
  mat <- as.matrix(expr_data[ordered_genes, , drop = FALSE])

  # Apply per-gene Z-score across ALL cells before any optional downsampling
  legend_title <- if (identical(scaling, "row")) "Z-score" else "Expression"
  if (identical(scaling, "row")) {
    mat <- t(apply(mat, 1, function(x) {
      s <- stats::sd(x, na.rm = TRUE)
      if (is.na(s) || s == 0) return(rep(0, length(x)))
      (x - mean(x, na.rm = TRUE)) / s
    }))
    rownames(mat) <- ordered_genes
    colnames(mat) <- colnames(expr_data)
  }

  # Get cell grouping vector and resolve group order
  if (is.null(group_by) || group_by %in% c("Default", "None")) {
    grp_vec <- Seurat::Idents(obj)
    grp_label <- "Identity"
  } else {
    if (!group_by %in% colnames(obj@meta.data)) {
      stop(paste("group_by column", group_by, "not found in metadata"))
    }
    grp_vec <- obj@meta.data[[group_by]]
    grp_label <- group_by
  }

  grp_chr <- as.character(grp_vec)
  orig_lvls <- if (is.factor(grp_vec)) levels(grp_vec) else sort(unique(grp_chr))
  present_lvls <- orig_lvls[orig_lvls %in% grp_chr]

  if (!is.null(group_order) && length(group_order) > 0) {
    ordered_groups <- c(group_order[group_order %in% present_lvls], setdiff(present_lvls, group_order))
  } else {
    ordered_groups <- present_lvls
  }

  # Order cells by group (preserving original cell order within each group)
  # Optional downsampling per group with a fixed seed
  downsample <- !is.null(max_cells_per_group) && !is.na(max_cells_per_group) &&
                is.numeric(max_cells_per_group) && max_cells_per_group >= 1
  if (downsample) set.seed(42)

  cell_indices_list <- lapply(ordered_groups, function(g) {
    idx <- which(grp_chr == g)
    if (downsample && length(idx) > max_cells_per_group) {
      idx <- sort(sample(idx, as.integer(max_cells_per_group)))
    }
    idx
  })

  group_counts <- vapply(cell_indices_list, length, integer(1))
  selected_idx <- unlist(cell_indices_list, use.names = FALSE)
  n_cells <- length(selected_idx)
  n_genes <- length(ordered_genes)

  if (n_cells == 0) {
    stop("No cells available to plot")
  }

  # Compute row block assignments from row_gaps_after
  row_block_id <- integer(n_genes)
  cur_rb <- 1L
  for (i in seq_len(n_genes)) {
    row_block_id[i] <- cur_rb
    if (i < n_genes && !is.null(row_gaps_after) && ordered_genes[i] %in% row_gaps_after) {
      cur_rb <- cur_rb + 1L
    }
  }
  n_row_blocks <- cur_rb

  # Compute column block assignments from col_gaps_after
  col_block_by_grp <- integer(length(ordered_groups))
  cur_cb <- 1L
  for (i in seq_along(ordered_groups)) {
    col_block_by_grp[i] <- cur_cb
    if (i < length(ordered_groups) && !is.null(col_gaps_after) && ordered_groups[i] %in% col_gaps_after) {
      cur_cb <- cur_cb + 1L
    }
  }
  n_col_blocks <- cur_cb

  # Resolve block labels (using internal IDs + labeller so duplicate/blank labels never merge facets)
  resolve_labels <- function(user_labels, n_blocks, prefix) {
    if (!is.null(user_labels) && length(user_labels) == n_blocks) {
      lbls <- as.character(user_labels)
    } else if (n_blocks > 1) {
      lbls <- paste(prefix, seq_len(n_blocks))
    } else {
      lbls <- ""
    }
    stats::setNames(lbls, as.character(seq_len(n_blocks)))
  }

  row_lbl_map <- resolve_labels(row_block_labels, n_row_blocks, "Gene Block")
  col_lbl_map <- resolve_labels(col_block_labels, n_col_blocks, "Group Block")

  has_row_strips <- n_row_blocks > 1 || any(nzchar(trimws(row_lbl_map)))
  has_col_strips <- n_col_blocks > 1 || any(nzchar(trimws(col_lbl_map)))

  # Map each selected cell to its group and column block
  cell_groups <- factor(rep(ordered_groups, times = group_counts), levels = ordered_groups)
  cell_col_block <- factor(rep(col_block_by_grp, times = group_counts),
                           levels = as.character(seq_len(n_col_blocks)))

  # Compute x-axis midpoint for each group (used for group labels along the x-axis)
  cum_ends <- cumsum(group_counts)
  cum_starts <- c(1L, head(cum_ends, -1L) + 1L)
  group_mids <- (cum_starts + cum_ends) / 2

  # Build long data frame for heatmap tiles
  sub_mat <- mat[, selected_idx, drop = FALSE]
  df <- data.frame(
    gene = factor(rep(ordered_genes, times = n_cells), levels = rev(ordered_genes)),
    cell_pos = rep(seq_len(n_cells), each = n_genes),
    value = as.numeric(sub_mat),
    row_block = factor(rep(row_block_id, times = n_cells), levels = as.character(seq_len(n_row_blocks))),
    col_block = factor(rep(as.character(cell_col_block), each = n_genes),
                       levels = as.character(seq_len(n_col_blocks)))
  )

  # Safe midpoint & gap_size
  if (is.null(midpoint) || is.na(midpoint)) midpoint <- 0
  if (is.null(gap_size) || is.na(gap_size) || gap_size < 0) gap_size <- 2

  # Build expression fill scale
  fill_scale <- NULL
  if (identical(color_source, "Manual") && length(manual_colors) >= 3) {
    fill_scale <- ggplot2::scale_fill_gradient2(
      low = manual_colors[1],
      mid = manual_colors[2],
      high = manual_colors[3],
      midpoint = midpoint,
      name = legend_title
    )
  } else if (identical(color_source, "Palette") && !is.null(palette_name)) {
    diverging_pals <- c("RdBu", "RdYlBu", "RdYlGn", "Spectral")
    if (palette_name %in% diverging_pals) {
      # RColorBrewer diverging palettes go red->blue by default; flip so blue=low, red=high unless reversed
      cols <- get_palette_colors(palette_name, 11, reverse = !isTRUE(reverse_palette))
      fill_scale <- ggplot2::scale_fill_gradient2(
        low = cols[1],
        mid = cols[6],
        high = cols[11],
        midpoint = midpoint,
        name = legend_title
      )
    } else {
      cols <- get_palette_colors(palette_name, 256, reverse = isTRUE(reverse_palette))
      if (!is.null(cols)) {
        fill_scale <- ggplot2::scale_fill_gradientn(colors = cols, name = legend_title)
      }
    }
  }

  if (is.null(fill_scale)) {
    if (identical(scaling, "row")) {
      fill_scale <- ggplot2::scale_fill_gradient2(
        low = "#2166AC",
        mid = "#FFFFFF",
        high = "#B2182B",
        midpoint = midpoint,
        name = legend_title
      )
    } else {
      fill_scale <- ggplot2::scale_fill_viridis_c(option = "D", name = legend_title)
    }
  }

  # Main heatmap plot
  p_heat <- ggplot2::ggplot(df, ggplot2::aes(x = cell_pos, y = gene, fill = value)) +
    ggplot2::geom_raster() +
    fill_scale +
    ggplot2::scale_x_continuous(
      breaks = group_mids,
      labels = ordered_groups,
      expand = c(0, 0)
    ) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::facet_grid(
      row_block ~ col_block,
      scales = "free",
      space = "free",
      labeller = ggplot2::labeller(row_block = row_lbl_map, col_block = col_lbl_map)
    ) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.spacing = ggplot2::unit(gap_size, "mm"),
      axis.text.y = ggplot2::element_text(size = gene_font_size, color = "black"),
      axis.text.x = ggplot2::element_text(size = group_font_size, color = "black", angle = 45, hjust = 1),
      axis.ticks.x = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = legend_font_size),
      legend.title = ggplot2::element_text(size = legend_font_size, face = "bold"),
      strip.background = ggplot2::element_rect(fill = "#ecf0f1", colour = NA),
      strip.text.y = if (has_row_strips) ggplot2::element_text(size = gene_font_size, face = "bold", angle = 0) else ggplot2::element_blank(),
      strip.text.x = if (!isTRUE(show_anno_bar) && has_col_strips) ggplot2::element_text(size = group_font_size, face = "bold") else ggplot2::element_blank()
    )

  if (!has_row_strips) {
    p_heat <- p_heat + ggplot2::theme(strip.background.y = ggplot2::element_blank())
  }
  if (isTRUE(show_anno_bar) || !has_col_strips) {
    p_heat <- p_heat + ggplot2::theme(strip.background.x = ggplot2::element_blank())
  }

  if (!isTRUE(show_anno_bar)) {
    return(p_heat)
  }

  # Top group annotation color bar aligned to the same column blocks & gaps
  anno_df <- data.frame(
    cell_pos = seq_len(n_cells),
    y = 1,
    group = cell_groups,
    col_block = cell_col_block
  )

  p_anno <- ggplot2::ggplot(anno_df, ggplot2::aes(x = cell_pos, y = y, fill = group)) +
    ggplot2::geom_raster() +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::facet_grid(
      . ~ col_block,
      scales = "free_x",
      space = "free_x",
      labeller = ggplot2::labeller(col_block = col_lbl_map)
    ) +
    ggplot2::labs(x = NULL, y = NULL, fill = grp_label) +
    ggplot2::theme_void() +
    ggplot2::theme(
      panel.spacing.x = ggplot2::unit(gap_size, "mm"),
      plot.margin = ggplot2::margin(t = 2, r = 5, b = 1, l = 5),
      legend.text = ggplot2::element_text(size = legend_font_size),
      legend.title = ggplot2::element_text(size = legend_font_size, face = "bold"),
      strip.background.x = if (has_col_strips) ggplot2::element_rect(fill = "#ecf0f1", colour = NA) else ggplot2::element_blank(),
      strip.text.x = if (has_col_strips) ggplot2::element_text(size = group_font_size, face = "bold", margin = ggplot2::margin(b = 3, t = 3)) else ggplot2::element_blank()
    )

  if (!is.null(anno_colors)) {
    p_anno <- p_anno + ggplot2::scale_fill_manual(values = anno_colors, name = grp_label)
  }

  # Combine annotation bar and heatmap with aligned panels and collected legends
  p_heat <- p_heat + ggplot2::theme(plot.margin = ggplot2::margin(t = 1, r = 5, b = 5, l = 5))
  combined <- patchwork::wrap_plots(p_anno, p_heat, ncol = 1, heights = c(0.05, 0.95)) +
    patchwork::plot_layout(guides = "collect")

  return(combined)
}
