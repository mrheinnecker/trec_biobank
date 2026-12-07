# Figure 3 (A4 portrait): TEM detail images + organelle clustering.
#
#   A  three whole cells (panel 14 of Marco_biobank.ai)
#   B  12 TEM detail images in a 3 x 4 grid, right of A (panels 1-13; 7 and 8 = one image)
#   C  clustering heatmap of tem step 06 (drawn again at the figure size)
#   D  significant organelle x organelle co-occurrences (assoc_organelles_heatmap of tem step 05;
#      corr_plot below can switch to the full phi matrix clust_feature_correlation of step 06)
#   E  organelles per site with the site tests (orgs_per_site of tem step 03), right of D
#
# Inputs:  <images>/panelNN_*.png and panel07_08_combined_*.png (tem: extracted from the .ai)
#          <tem run>/objects/*.rds (written by tem steps 03, 05 and 06)
# Output:  <data_root>/analysis/fig3/<YYYYmmdd_HHMMSS>[_<note>]/fig3.pdf, fig3.png, fig3_inputs.tsv
#          (laid out on A4, then cropped to the content)
# env:     FIG3_TEM_RUN (tem run folder; empty = newest run with the step 06 objects),
#          FIG3_IMAGE_DIR, FIG3_RUN_NOTE, TREC_DATA_ROOT (see analysis/launcher.sh)

## hard-coded for running line by line (RStudio); with Rscript the script's own folder is used
default_script_dir <- "C:/repos/trec_biobank/analysis/fig3"
script_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
script_dir  <- if (is.na(script_file)) default_script_dir else dirname(normalizePath(sub("^--file=", "", script_file)))
source(file.path(script_dir, "..", "paths.R"))
source(file.path(script_dir, "..", "tem", "clust_heatmap_fun.R"))
suppressPackageStartupMessages({
  library(grid)
  library(ggplot2)
  library(ComplexHeatmap)
})

# ---- settings ----------------------------------------------------------------
corr_plot <- "assoc_organelles_heatmap"    # significant co-occurrences (step 05); or "clust_feature_correlation" (step 06)
## page and layout (mm)
page_w <- 210; page_h <- 297
margin <- 10
tile_gap <- 1          # between the detail images
block_gap <- 3         # between A and B
row_gap <- 6           # between the figure rows (A/B, C, D)
label_size <- 11       # panel letters (pt)
## image order of the grid: row by row, "07_08" = the combined diagonal image
grid_panels <- c("01", "02", "03", "04",
                 "05", "06", "07_08", "09",
                 "10", "11", "12", "13")
whole_cells_panel <- "14"
## sub-panel labels (i, ii, ...): in every detail image (B), and in the whole-cell image (A) at these positions (top-left corner of
## each cell, as fraction of the image width / height from the top-left)
sub_label_size <- 7
b_sub_pos <- list(c(0, 0), c(0.562, 0), c(0.562, 0.482))
crop_pad <- 0.5        # mm of white kept around the content when the figure is cropped
## heatmap C at the figure size
heat_fs <- 0.7                  # font size factor (1 = step 06 figure)
heat_anno <- unit(3, "mm")      # metadata / taxo_class tracks
heat_row <- unit(2.6, "mm")     # organelle rows
heat_dend <- unit(12, "mm")
heat_bar <- unit(12, "mm")
heat_legend_ncol <- 2           # columns of the site / sampling_time legends
## D: width as share of the text width, height = width * corr_aspect
corr_w_frac <- 0.46
corr_aspect <- 1.1
corr_base_size <- 7
## E: right of D, same height as D (rows about as high as in D)
de_gap <- 4            # between D and E
sites_base_size <- 6

# ---- inputs ------------------------------------------------------------------
img_dir <- trec_paths$fig3_images
tem_run <- trec_env("FIG3_TEM_RUN", trec_latest_run(trec_paths$tem_runs, "objects/clust_heatmap_data.rds"))
if (is.na(tem_run) || !dir.exists(tem_run)) stop("no tem run with objects/clust_heatmap_data.rds (rerun tem step 06)")
corr_file <- file.path(tem_run, "objects", paste0(corr_plot, ".rds"))
if (!file.exists(corr_file)) stop("missing ", corr_file, " (rerun tem step ", if (grepl("^assoc", corr_plot)) "05" else "06", ")")

panel_file <- function(id) {
  pat <- if (id == "07_08") "^panel07_08_combined_.*\\.png$" else paste0("^panel", id, "_.*\\.png$")
  f <- list.files(img_dir, pat, full.names = TRUE)
  if (length(f) != 1) stop("image of panel ", id, " not found (or not unique) in ", img_dir)
  f
}
grid_files <- vapply(grid_panels, panel_file, "")
cells_file <- panel_file(whole_cells_panel)

sites_file <- file.path(tem_run, "objects", "orgs_per_site.rds")
if (!file.exists(sites_file)) stop("missing ", sites_file, " (rerun tem step 03)")

heat_data <- readRDS(file.path(tem_run, "objects", "clust_heatmap_data.rds"))
p_corr <- readRDS(corr_file)
p_sites <- readRDS(sites_file)

run_note <- Sys.getenv("FIG3_RUN_NOTE")
out_dir <- file.path(trec_paths$fig3_runs, paste0(format(Sys.time(), "%Y%m%d_%H%M%S"),
                                                  if (nzchar(run_note)) paste0("_", run_note)))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cat("tem run:", tem_run, "\nimages: ", img_dir, "\noutput: ", out_dir, "\n")

# ---- helpers -----------------------------------------------------------------
mm <- function(x) unit(x, "mm")
read_img <- function(f, square = FALSE) {
  img <- png::readPNG(f)
  if (square) {                                  # centre crop to a square
    h <- dim(img)[1]; w <- dim(img)[2]; s <- min(h, w)
    r0 <- (h - s) %/% 2; c0 <- (w - s) %/% 2
    img <- if (length(dim(img)) == 3) img[r0 + seq_len(s), c0 + seq_len(s), , drop = FALSE]
           else img[r0 + seq_len(s), c0 + seq_len(s)]
  }
  img
}
## viewport in page mm, x/y = top-left corner
page_vp <- function(x, y, w, h) viewport(x = mm(x), y = mm(page_h - y), width = mm(w), height = mm(h),
                                         just = c("left", "top"))
panel_label <- function(lab, x, y) grid.text(lab, x = mm(x - 1), y = mm(page_h - y + 1), just = c("right", "bottom"),
                                              gp = gpar(fontsize = label_size, fontface = "bold"))

## text layers (geom_text) of a ggplot or of every plot of a patchwork scaled by f
## (layers without a size get the ggplot default 3.88 mm)
scale_text_layers <- function(p, f) {
  scale_one <- function(q) {
    for (i in seq_along(q$layers))
      if (inherits(q$layers[[i]]$geom, "GeomText"))
        q$layers[[i]]$aes_params$size <- (q$layers[[i]]$aes_params$size %||% 3.88) * f
    q
  }
  if (!inherits(p, "patchwork")) return(scale_one(p))
  for (i in seq_along(p)) p[[i]] <- scale_one(p[[i]])
  p
}

# ---- layout ------------------------------------------------------------------
text_w <- page_w - 2 * margin
cells_img <- read_img(cells_file)
cells_asp <- dim(cells_img)[2] / dim(cells_img)[1]          # width / height
## A (4 tiles wide, 3 high) and B (height = 3 tiles) together fill the text width
tile <- (text_w - 3 * tile_gap - block_gap - 2 * tile_gap * cells_asp) / (4 + 3 * cells_asp)
a_h <- 3 * tile + 2 * tile_gap
a_w <- 4 * tile + 3 * tile_gap
b_w <- a_h * cells_asp
top_y <- margin + 4                                         # room for the panel letters

## C: height of the heatmap drawn at the figure size
ht <- build_clust_heatmap(heat_data, fs = heat_fs, anno_size = heat_anno, row_h = heat_row,
                          dend_h = heat_dend, bar_w = heat_bar, gap = unit(0.6, "mm"),
                          legend_ncol = heat_legend_ncol)
c_h <- clust_heatmap_height(ht, merge_legend = TRUE) * 25.4 + 2
c_y <- top_y + a_h + row_gap

## D
p_corr <- p_corr + labs(title = NULL, subtitle = NULL) +
  ## all text scaled down by the same factor, so the proportions of the step 05 / 06 plot stay
  theme(text = element_text(size = corr_base_size),
        ## phi colour bar below the plot
        legend.position = "bottom", legend.direction = "horizontal", legend.title.position = "left",
        legend.title = element_text(vjust = 0.8),
        legend.key.height = unit(2.5, "mm"), legend.key.width = unit(8, "mm"),
        ## top margin: room for the cell counts drawn above the panels
        legend.box.spacing = unit(2, "pt"), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(10, 2, 0, 0),
        plot.subtitle = element_blank())
p_corr <- scale_text_layers(p_corr, corr_base_size / 11)   # stars / values / counts: same factor
d_w <- text_w * corr_w_frac
d_h <- d_w * corr_aspect
d_y <- c_y + c_h + row_gap
if (d_y + d_h > page_h - margin)
  warning(sprintf("figure is %.0f mm high, %.0f mm available", d_y + d_h - margin, page_h - 2 * margin))

## E: all text of the step 03 plot scaled by the same factor
p_sites <- scale_text_layers(p_sites, sites_base_size / 11) &
  theme(text = element_text(size = sites_base_size),
        legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = sites_base_size - 1),
        legend.box.spacing = unit(2, "pt"), legend.spacing.y = unit(2, "mm"))
e_x <- margin + d_w + de_gap
e_w <- page_w - margin - e_x
e_h <- d_h

## sub-panel label (roman numeral) in a small white box at the top-left corner x, y (page mm)
sub_label <- function(i, x, y) {
  lab <- tolower(as.character(as.roman(i)))
  gp <- gpar(fontsize = sub_label_size, fontface = "bold")
  w <- convertWidth(grobWidth(textGrob(lab, gp = gp)), "mm", valueOnly = TRUE) + 1.2
  h <- sub_label_size * 0.3528 + 1           # pt -> mm, plus padding
  grid.rect(x = mm(x), y = mm(page_h - y), width = mm(w), height = mm(h), just = c("left", "top"),
            gp = gpar(fill = "white", col = NA))
  grid.text(lab, x = mm(x + w / 2), y = mm(page_h - y - h / 2), gp = gp)
}

## draws the figure in the current viewport (= the A4 page, positions in mm from its top-left)
draw_figure <- function() {
  ## A: whole cells, left
  pushViewport(page_vp(margin, top_y, b_w, a_h))
  grid.raster(cells_img, interpolate = TRUE)
  popViewport()
  for (i in seq_along(b_sub_pos)) sub_label(i, margin + b_sub_pos[[i]][1] * b_w, top_y + b_sub_pos[[i]][2] * a_h)
  panel_label("A", margin, top_y)
  ## B: detail images, right of A
  grid_x <- margin + b_w + block_gap
  for (i in seq_along(grid_files)) {
    r <- (i - 1) %/% 4; cc <- (i - 1) %% 4
    x <- grid_x + cc * (tile + tile_gap); y <- top_y + r * (tile + tile_gap)
    pushViewport(page_vp(x, y, tile, tile))
    grid.raster(read_img(grid_files[i], square = TRUE), interpolate = TRUE)
    popViewport()
    sub_label(i, x, y)
  }
  panel_label("B", grid_x, top_y)
  ## C
  pushViewport(page_vp(margin, c_y, text_w, c_h))
  draw(ht, merge_legend = TRUE, newpage = FALSE)
  popViewport()
  panel_label("C", margin, c_y)
  ## D
  pushViewport(page_vp(margin, d_y, d_w, d_h))
  grid.draw(ggplotGrob(p_corr))
  popViewport()
  panel_label("D", margin, d_y)
  ## E
  pushViewport(page_vp(e_x, d_y, e_w, e_h))
  grid.draw(patchwork::patchworkGrob(p_sites))
  popViewport()
  panel_label("E", e_x, d_y)
}

# ---- write -------------------------------------------------------------------
## crop: draw the A4 page once at low resolution, find the box around everything that is not white,
## then write the figure with exactly that size (+ crop_pad), the page shifted into it
tmp_png <- tempfile(fileext = ".png")
png(tmp_png, width = page_w / 25.4, height = page_h / 25.4, units = "in", res = 100)
grid.newpage(); draw_figure(); invisible(dev.off())
px <- png::readPNG(tmp_png)
ink <- apply(px[, , 1:3, drop = FALSE], c(1, 2), min) < 0.97
mm_per_px <- 25.4 / 100
rows <- range(which(rowSums(ink) > 0)); cols <- range(which(colSums(ink) > 0))
crop <- c(x0 = max((cols[1] - 1) * mm_per_px - crop_pad, 0), x1 = min(cols[2] * mm_per_px + crop_pad, page_w),
          y0 = max((rows[1] - 1) * mm_per_px - crop_pad, 0), y1 = min(rows[2] * mm_per_px + crop_pad, page_h))
fig_w <- unname(crop["x1"] - crop["x0"]); fig_h <- unname(crop["y1"] - crop["y0"])

draw_cropped <- function() {
  grid.newpage()
  pushViewport(viewport(x = mm(-crop[["x0"]]), y = mm(crop[["y1"]] - page_h), width = mm(page_w), height = mm(page_h),
                        just = c("left", "bottom")))
  draw_figure()
  popViewport()
}
pdf_dev <- if (capabilities("cairo")) cairo_pdf else pdf
pdf_dev(file.path(out_dir, "fig3.pdf"), width = fig_w / 25.4, height = fig_h / 25.4)
draw_cropped(); invisible(dev.off())
png(file.path(out_dir, "fig3.png"), width = fig_w / 25.4, height = fig_h / 25.4, units = "in", res = 300)
draw_cropped(); invisible(dev.off())

write.table(data.frame(item = c("tem_run", "corr_plot", "orgs_per_site", paste0("A_", grid_panels), "B"),
                       source = c(tem_run, corr_file, sites_file, grid_files, cells_file)),
            file.path(out_dir, "fig3_inputs.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("A/B: tiles %.1f mm, B %.0f x %.0f mm | C: %.0f mm high | D: %.0f x %.0f mm | E: %.0f x %.0f mm | cropped figure: %.0f x %.0f mm\n",
            tile, b_w, a_h, c_h, d_w, d_h, e_w, e_h, fig_w, fig_h))
cat("written to", out_dir, "\n")
