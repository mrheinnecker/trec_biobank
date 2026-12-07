# Map of Europe with one stacked bar per site x size fraction, for 06_ and 07_.
# Same map as trec_biobank/analysis/tem/12_chloro_foodvac_map.R (orthographic projection,
# Natural Earth countries). The bars of a site stand side by side on the site's position
# (size fractions small to large); sites that are too close to each other are moved by
# `dx` / `dy` (map units, m) with a line to the real position.
# Source after common.R.

suppressPackageStartupMessages({
  library(sf)
  library(rnaturalearth)
})

# ---- settings ----------------------------------------------------------------
# site (as in sample_mapping.tsv) -> coordinates (WGS84); dx / dy move the bars (m)
site_coords <- tribble(
  ~site,                       ~short, ~lon,     ~lat,     ~dx,    ~dy,
  "Athens",                    "ATH",  23.7275,  37.9838,  0,      0,
  "Barcelona",                 "BAR",   2.1734,  41.3851,  2e5,    -5e5,
  "Bilbao",                    "BIL",  -2.9349,  43.2630,  0,      0,
  "Iceland 2022",              "ICE", -21.8277,  64.1283,  0,      0,
  "Kristineberg",              "KRI",  11.4394,  58.2375,  0,      0,
  "Naples",                    "NAP",  14.2681,  40.8522,  1.5e5,  0,
  "Porto",                     "POR",  -8.6110,  41.1496,  -3e5,   -5.5e5,
  "Roscoff",                   "ROS",  -3.9833,  48.7269,  0,      2e5,
  "Tallinn",                   "TAL",  24.7536,  59.4370,  0,      0,
  "Vigo",                      "VIG",  -8.7207,  42.2406,  -4e5,   1.2e5,
  "Villefranche-sur-Mer 2021", "VIL",   7.3120,  43.7040,  0,      0
)
# names shown on the map where they differ from the site name in the data
site_labels <- c("Villefranche-sur-Mer 2021" = "Villefranche", "Iceland 2022" = "Reykjavik")
map_crs <- "+proj=ortho +lat_0=52 +lon_0=5"
bar_w   <- 0.9e5    # width of one bar (m)
bar_gap <- 0.15e5   # gap between the bars of a site
bar_h   <- 4e5      # bar height (100 %)
bar_len_h <- 3.5e5  # bar length (100 %) of the horizontal bars
# crop: the map ends this far (m) beyond the outermost bars, labels and site points
crop_pad    <- 0.6e5
label_depth <- 1.3e5  # space under vertical bars for the size fraction symbol + number of samples
name_height <- 1.0e5  # space above the bars for the site names
# title + subtitle above the map; FALSE for figure panels (the legend stays)
map_titles  <- FALSE
# size fraction (um) -> symbol under (vertical) / left of (horizontal) every bar, explained in
# the legend; fractions not listed get a spare symbol
# (16 filled circle, 15 filled square, 17 filled triangle, 18 filled diamond, 1 hollow circle,
#  0 hollow square, 5 hollow diamond)
fraction_shapes <- c("10-40" = 16, "20-200" = 15, "5-40" = 1, "10-200" = 0,
                     "5-20" = 17, "10-20" = 18, "5-200" = 5)
show_n <- FALSE                 # number of samples next to the symbol (+ "number: samples" in the legend)
# factor on all text and symbols (site names, sample numbers, size fraction symbols, legend);
# the space for them around the bars grows with it
text_scale <- 1.7
# legend inside the map (0-1 from the bottom left corner of the map; the empty land east of
# Germany); NULL = below the map
legend_inside <- c(0.72, 0.50)

# ---- helpers -----------------------------------------------------------------
check_site_coords <- function(sites_in_data) {
  unknown <- setdiff(unique(sites_in_data), site_coords$site)
  if (length(unknown) > 0) stop("No coordinates for site(s): ", paste(unknown, collapse = ", "), " -> add them to site_coords in map_common.R")
}

# numeric bounds of "10-40" etc., to order the size fractions
add_fraction_bounds <- function(d) {
  d %>% mutate(lower = as.numeric(str_extract(size_fraction, "^[\\d.]+")),
               upper = as.numeric(str_extract(size_fraction, "[\\d.]+$")))
}

## site positions in the map projection (+ moved bar position)
site_positions <- function(sites_in_data) {
  s <- site_coords %>%
    filter(site %in% sites_in_data) %>%
    st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) %>%
    st_transform(map_crs)
  bind_cols(st_drop_geometry(s), as_tibble(st_coordinates(s))) %>%
    mutate(bx = X + dx, by = Y + dy)
}

base_map <- function() {
  sf_use_s2(FALSE)
  on.exit(sf_use_s2(TRUE))
  ne_countries(scale = "medium", returnclass = "sf") %>%
    st_make_valid() %>%
    suppressMessages(st_crop(., xmin = -35, xmax = 45, ymin = 28, ymax = 72)) %>%
    st_transform(map_crs)
}

# ---- plot --------------------------------------------------------------------
# d: one row per site x size_fraction x fill level, with columns site, size_fraction,
#    n_samples, share and the column named in `fill` (a factor)
# orientation "vertical":   bars side by side on the site (size fractions small to large from
#                           left to right), first fill level on top
# orientation "horizontal": bars stacked above the site (smallest size fraction on top),
#                           first fill level on the left; bar length bar_len_h
# bar_scale: factor on all bar dimensions (e.g. 1.25 = 25 % larger bars)
bar_map <- function(d, fill, colours, legend_title, title,
                    subtitle = "one bar per size fraction (um; number of samples): mean share of the reads over the samples",
                    world = base_map(), legend_nrow = NULL, orientation = c("vertical", "horizontal"), bar_scale = 1) {
  ## bar_scale enlarges all bar dimensions (width, gap, length) by this factor
  bar_w <- bar_w * bar_scale; bar_gap <- bar_gap * bar_scale
  bar_h <- bar_h * bar_scale; bar_len_h <- bar_len_h * bar_scale
  ts <- text_scale
  ## without the sample numbers only the symbol needs space under / left of the bars
  if (!show_n) label_depth <- label_depth * 0.6
  label_depth <- label_depth * ts; name_height <- name_height * ts
  orientation <- match.arg(orientation)
  d <- add_fraction_bounds(d) %>% rename(fill_level = all_of(fill))
  sites <- site_positions(unique(d$site))
  step <- bar_w + bar_gap
  slots <- d %>%
    distinct(site, size_fraction, lower, upper, n_samples) %>%
    arrange(site, lower, upper) %>%
    group_by(site) %>%
    mutate(i = row_number(), k = n()) %>%
    ungroup() %>%
    left_join(sites %>% select(site, bx, by), by = "site")

  if (orientation == "vertical") {
    ## one slot per site x size fraction, centred on the (moved) site position
    slots <- slots %>% mutate(xc = bx + (i - (k + 1) / 2) * step)
    bars <- d %>%
      left_join(slots %>% select(site, size_fraction, xc, by), by = c("site", "size_fraction")) %>%
      arrange(site, size_fraction, desc(fill_level)) %>%        # first level on top
      group_by(site, size_fraction) %>%
      mutate(top = cumsum(share), bottom = lag(top, default = 0)) %>%
      ungroup() %>%
      mutate(xmin = xc - bar_w / 2, xmax = xc + bar_w / 2, ymin = by + bottom * bar_h, ymax = by + top * bar_h)
    groups <- slots %>% group_by(site) %>%
      summarise(xmin = min(xc) - bar_w / 2, xmax = max(xc) + bar_w / 2, .groups = "drop") %>%
      left_join(sites, by = "site") %>%
      mutate(top = by + bar_h, base_x = xmin, base_xend = xmax, base_y = by, base_yend = by,
             name_x = (xmin + xmax) / 2)
    labels <- slots %>% mutate(sx = xc, sy = by - 0.45e5 * ts, nx = xc, ny = by - 0.8e5 * ts, n_hjust = 0.5, n_vjust = 1)
  } else {
    ## rows above the (moved) site position, smallest size fraction on top; bars centred on bx
    slots <- slots %>% mutate(yc = by + (k - i + 0.5) * step, x0 = bx - bar_len_h / 2)
    bars <- d %>%
      left_join(slots %>% select(site, size_fraction, yc, x0), by = c("site", "size_fraction")) %>%
      arrange(site, size_fraction, fill_level) %>%              # first level on the left
      group_by(site, size_fraction) %>%
      mutate(right = cumsum(share), left = lag(right, default = 0)) %>%
      ungroup() %>%
      mutate(xmin = x0 + left * bar_len_h, xmax = x0 + right * bar_len_h, ymin = yc - bar_w / 2, ymax = yc + bar_w / 2)
    groups <- slots %>% group_by(site) %>%
      summarise(x0 = first(x0), k = first(k), .groups = "drop") %>%
      left_join(sites, by = "site") %>%
      mutate(xmin = x0 - (if (show_n) 1.4e5 else 0.8e5) * ts, xmax = x0 + bar_len_h, top = by + k * step,
             base_x = x0, base_xend = x0, base_y = by + bar_gap / 2, base_yend = top - bar_gap / 2,
             name_x = bx)
    labels <- slots %>% mutate(sx = x0 - 0.45e5 * ts, sy = yc, nx = x0 - 0.85e5 * ts, ny = yc, n_hjust = 1, n_vjust = 0.5)
  }
  ## size fraction symbols, fractions ordered small to large
  fr <- slots %>% distinct(size_fraction, lower, upper) %>% arrange(lower, upper) %>% pull(size_fraction)
  shapes <- fraction_shapes[fr]
  spare <- setdiff(c(2, 6, 10, 3, 4, 8), fraction_shapes)
  shapes[is.na(shapes)] <- spare[seq_len(sum(is.na(shapes)))]
  names(shapes) <- fr
  labels <- labels %>% mutate(size_fraction = factor(size_fraction, fr))

  ## connector from the real position to the bars: sites moved to the left get it on the right
  ## edge of their bars (middle), others at the top (moved down) or at the base of the bars
  moved <- groups %>% filter(dx != 0 | dy != 0) %>%
    mutate(end_x = case_when(dx < 0 ~ xmax, orientation == "vertical" ~ bx, TRUE ~ base_x),
           end_y = case_when(dx < 0 ~ (by + top) / 2, dy < 0 ~ top, TRUE ~ by))

  ## crop to the content: bars, labels (under vertical bars, left of horizontal ones) and site points
  xlim <- range(c(sites$X, groups$xmin, groups$xmax)) + c(-1, 1) * crop_pad
  below <- if (orientation == "vertical") label_depth else 0
  ylim <- c(min(c(sites$Y, sites$by - below)) - crop_pad, max(groups$top) + name_height + crop_pad)

  ggplot() +
    geom_sf(data = world, fill = "#E4E4E0", colour = "white", linewidth = 0.25) +
    geom_segment(data = moved, aes(x = X, y = Y, xend = end_x, yend = end_y),
                 colour = "grey35", linewidth = 0.3) +   # to the top of the bars if they were moved down
    geom_segment(data = groups, aes(x = base_x, xend = base_xend, y = base_y, yend = base_yend),
                 colour = "grey35", linewidth = 0.3) +
    geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill_level),
              colour = "white", linewidth = 0.15) +
    ## size fraction symbol (+ number of samples) under / left of every bar
    geom_point(data = labels, aes(sx, sy, shape = size_fraction), size = 1.6 * ts, colour = "grey15", stroke = 0.5 * ts) +
    { if (show_n) geom_text(data = labels, aes(nx, ny, label = n_samples, hjust = n_hjust, vjust = n_vjust),
                            size = 1.7 * ts, colour = "grey30") } +
    geom_point(data = sites, aes(X, Y), shape = 21, fill = "black", colour = "white", size = 1.6, stroke = 0.4) +
    geom_text(data = groups, aes(name_x, top, label = coalesce(unname(site_labels[site]), site)),
              vjust = -0.5, size = 2.6 * ts) +
    scale_fill_manual(values = colours, name = legend_title, drop = FALSE,
                      guide = if (is.null(legend_inside)) guide_legend(nrow = legend_nrow, order = 1)
                              else guide_legend(ncol = 1, order = 1)) +
    scale_shape_manual(values = shapes, drop = TRUE,
                       name = paste0("Size fraction (\u00b5m)", if (show_n) "\nnumber: samples"),
                       guide = guide_legend(order = 2, ncol = if (is.null(legend_inside)) NULL else 1,
                                            override.aes = list(size = 2.4 * ts, stroke = 0.5 * ts))) +
    coord_sf(crs = map_crs, xlim = xlim, ylim = ylim, expand = FALSE, datum = NA) +
    labs(title = if (map_titles) title, subtitle = if (map_titles) subtitle, x = NULL, y = NULL) +
    theme_void(base_size = 11) +
    theme(panel.background = element_rect(fill = "#F3F7FA", colour = NA),
          plot.background = element_rect(fill = "white", colour = NA),
          legend.position = if (is.null(legend_inside)) "bottom" else "inside",
          legend.position.inside = legend_inside,
          legend.box = "horizontal",                 # colours and size fractions side by side
          legend.box.just = "top", legend.spacing.x = unit(4 * ts, "pt"),
          legend.title = element_text(size = 9 * ts), legend.text = element_text(size = 8 * ts),
          legend.key.size = unit(10 * ts, "pt"),
          legend.key = element_rect(fill = NA, colour = NA),
          legend.background = element_rect(fill = NA, colour = NA),
          plot.title.position = "plot",
          plot.subtitle = element_text(colour = "grey30", size = 9),
          legend.margin = margin(2, 0, 0, 0),
          plot.margin = margin(if (map_titles) 8 else 2, 2, 2, 2))
}

save_map <- function(p, name, width = 11) {
  b <- ggplot_build(p)$layout$panel_params[[1]]
  asp <- diff(b$y_range) / diff(b$x_range)
  extra <- (if (map_titles) 0.6 else 0) + (if (is.null(legend_inside)) 0.6 else 0.05)
  save_plot(p, name, width = width, height = width * asp + extra)
}
