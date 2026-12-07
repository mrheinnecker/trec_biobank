## Heatmap of the organelle clustering (cells x features, cluster tree on top, metadata tracks,
## taxo_class below, prevalence bars on the right). Used by tem/06_organelle_clustering.R and by
## fig3/fig3.R (which draws it again at the size of the paper figure).
##
## d: list saved by step 06 as <run>/objects/clust_heatmap_data.rds
##    mat (cells x features, 0/1), hc (hclust of the cells), k, cells (cluster, site, size_frac,
##    sampling_time), cell_taxo (taxo_class per cell, NA = not shown), taxo_pal (colours of the shown
##    classes), feat_group (group per feature, factor), cluster_cols
## fs: font size factor (1 = sizes of the step 06 figure); the other arguments are absolute sizes;
## legend_ncol: columns of the site and sampling_time legends (2 = more compact legend column)
build_clust_heatmap <- function(d, fs = 1, anno_size = unit(4.5, "mm"), row_h = unit(3.6, "mm"),
                                dend_h = unit(2, "cm"), bar_w = unit(2, "cm"), gap = unit(1, "mm"),
                                legend_ncol = 1) {
  meta_palette <- function(x, pal) {
    lv <- sort(unique(na.omit(x)))
    setNames(scales::brewer_pal(palette = pal)(max(length(lv), 3))[seq_along(lv)], lv)
  }
  lgd <- list(title_gp = gpar(fontsize = 10 * fs, fontface = "bold"), labels_gp = gpar(fontsize = 10 * fs),
              grid_height = unit(4 * fs, "mm"), grid_width = unit(4 * fs, "mm"))
  cells <- d$cells
  ## cluster: one block per cluster with its name in it (no cluster legend, no titles above the tree);
  ## the slices of column_split follow the tree from left to right = C1..Ck
  top_anno <- HeatmapAnnotation(
    cluster       = anno_block(gp = gpar(fill = unname(d$cluster_cols), col = NA), labels = levels(cells$cluster),
                               labels_gp = gpar(col = "white", fontsize = 8 * fs, fontface = "bold"),
                               height = anno_size),
    site          = cells$site,
    size_frac     = cells$size_frac,
    sampling_time = cells$sampling_time,
    col = list(site          = meta_palette(cells$site, "Set2"),
               size_frac     = meta_palette(cells$size_frac, "Pastel1"),
               sampling_time = meta_palette(cells$sampling_time, "Accent")),
    na_col = "white", annotation_name_side = "left", simple_anno_size = anno_size,
    annotation_name_gp = gpar(fontsize = 10 * fs),
    annotation_legend_param = list(site = c(lgd, list(ncol = legend_ncol)), size_frac = lgd,
                                   sampling_time = c(lgd, list(ncol = legend_ncol)))
  )
  ## taxonomic class (where annotated) below the organelles, as in the tree figure of step 10
  bottom_anno <- HeatmapAnnotation(
    taxo_class = d$cell_taxo, col = list(taxo_class = d$taxo_pal),
    na_col = "grey95", annotation_name_side = "left", simple_anno_size = anno_size,
    annotation_name_gp = gpar(fontsize = 10 * fs),
    annotation_legend_param = list(taxo_class = c(list(title = "taxo_class"), lgd))
  )
  ## prevalence of each feature on the right
  right_anno <- rowAnnotation(
    `% cells` = anno_barplot(colMeans(d$mat) * 100, width = bar_w, gp = gpar(fill = "grey60", col = NA),
                             axis_param = list(gp = gpar(fontsize = 8 * fs))),
    annotation_name_gp = gpar(fontsize = 10 * fs)
  )
  Heatmap(t(d$mat), name = "organelle",
          col = c(`0` = "grey95", `1` = "#2b2b2b"),
          heatmap_legend_param = c(list(at = c(0, 1), labels = c("absent", "present")), lgd),
          cluster_columns = as.dendrogram(d$hc), column_split = d$k,
          column_title = NULL, column_gap = gap,
          column_dend_height = dend_h,
          ## rows clustered within their group (same order as in the tree figure), dendrogram not shown
          cluster_rows = TRUE, clustering_distance_rows = "binary", show_row_dend = FALSE,
          row_split = d$feat_group,
          row_title_rot = 0, row_title_gp = gpar(fontsize = 8 * fs), row_names_gp = gpar(fontsize = 7 * fs),
          ## undescribed_<n> shown as UDO_<n>
          row_labels = sub("^undescribed_", "UDO_", colnames(d$mat)),
          show_column_names = FALSE, height = ncol(d$mat) * row_h,
          top_annotation = top_anno, bottom_annotation = bottom_anno, right_annotation = right_anno)
}

## height (inch) of the drawn heatmap at the current device width (all components have absolute sizes)
clust_heatmap_height <- function(ht, ...) {
  pdf(NULL, width = 20, height = 20)
  on.exit(invisible(dev.off()))
  drawn <- draw(ht, ...)
  convertHeight(ComplexHeatmap:::height(drawn), "inch", valueOnly = TRUE)
}
