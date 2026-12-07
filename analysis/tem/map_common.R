## Shared map code of 13_trophic_map_combined.R and 14_tem_feature_maps.R:
## site coordinates (with bar shifts), base map of Europe, stacked bars on the map, legends,
## date formatting and the sampling-date timeline. Needs tidyverse, sf, rnaturalearth, patchwork.

## metab site name, TEM site code, coordinates (WGS84), bar shift dx / dy (m)
site_coords <- tribble(
  ~site,                       ~tem,  ~lon,     ~lat,     ~dx,    ~dy,
  "Athens",                    "ATH", 23.7275,  37.9838,  1.2e5,  0,
  "Barcelona",                 "BAR",  2.1734,  41.3851,  3.5e5,  -4.5e5,
  "Bilbao",                    "BIL", -2.9349,  43.2630,  0,      0,
  "Iceland 2022",              NA,   -21.8277,  64.1283,  0,      0,
  "Kristineberg",              "KRI", 11.4394,  58.2375,  0,      0,
  "Naples",                    "NAP", 14.2681,  40.8522,  1.5e5,  0,
  "Porto",                     "POR", -8.6110,  41.1496,  -3.5e5, -6.5e5,
  "Roscoff",                   NA,    -3.9833,  48.7269,  -4e5,   1e5,
  "Tallinn",                   "TAL", 24.7536,  59.4370,  0,      0,
  "Vigo",                      NA,    -8.7207,  42.2406,  -4e5,   1.5e5,
  "Villefranche-sur-Mer 2021", NA,     7.3120,  43.7040,  0,      0
)


## names shown on the map where they differ from the site name in the data
site_display <- c("Villefranche-sur-Mer 2021" = "Villefranche", "Iceland 2022" = "Reykjavik")
map_crs <- "+proj=ortho +lat_0=52 +lon_0=5"
bar_w   <- 0.9e5    # width of one bar (m)
bar_gap <- 0.15e5   # gap between bars; between the TEM bar and the metaB bars 3x
bar_h   <- 4e5      # bar height (100 %)
bar_w_frac   <- 0.7e5    # by-fraction version: narrower bars (more bars per site)
bar_gap_frac <- 0.08e5
bar_h_frac   <- 3.3e5    # lower bars, so that the labels of neighbouring sites do not collide
bar_len_h <- 3.5e5  # horizontal bars: bar length (100 %)
margin  <- 3.5e5    # map margin around the sites

## ---- figure-panel style (map_with_bars(..., panel = panel_style(...))) ----
## no title / subtitle, map cropped to the content, size fraction symbols instead of the bar labels
## (no numbers), larger text, legends side by side inside the map (same style as analysis/metab/map_common.R)
panel_crop_pad    <- 0.6e5    # the map ends this far (m) beyond the outermost bars, symbols and site points
panel_name_height <- 1.0e5    # space above the bars per line of the site name (x text_scale)
panel_text_scale  <- 1.7      # factor on all text and symbols (site names, size fraction symbols, legend)
## legend positions inside the map (0-1 from the bottom left corner of the map):
## colour legends (one per bar source, stacked) with their top left corner here (sea west of the British Isles)
panel_fill_legend_inside  <- c(0.01, 0.84)
## size fraction legend centred here (land east of Germany)
panel_shape_legend_inside <- c(0.72, 0.55)
## size fraction (um) -> symbol left of (horizontal) / under (vertical) every bar; fractions not listed get
## a spare symbol (16 filled circle, 15 filled square, 17 filled triangle, 18 filled diamond, 1 hollow circle,
## 0 hollow square, 5 hollow diamond); same symbols as in analysis/metab/map_common.R
fraction_shapes <- c("10-40" = 16, "20-200" = 15, "5-40" = 1, "10-200" = 0,
                     "5-20" = 17, "10-20" = 18, "5-200" = 5)
## legends: list of list(source, levels, cols, title, outline); one fill legend per bar source
## (outline = TRUE: legend keys with the black outline of the TEM bars)
panel_style <- function(legends, text_scale = panel_text_scale, fill_legend_inside = panel_fill_legend_inside,
                        shape_legend_inside = panel_shape_legend_inside, shape_title = "Size fraction (\u00b5m)") {
  list(legends = legends, ts = text_scale, fill_legend_inside = fill_legend_inside,
       shape_legend_inside = shape_legend_inside, shape_title = shape_title)
}

tem_site_name <- function(code) {
  out <- site_coords$site[match(code, site_coords$tem)]
  if (any(is.na(out))) stop("TEM site(s) without coordinates: ", paste(unique(code[is.na(out)]), collapse = ", "))
  out
}
frac_label <- function(x) str_replace(x, "to", "-")          # TEM "10to40" -> "10-40"
frac_order <- function(x) {                                  # by lower, then upper bound
  lo <- as.numeric(str_extract(x, "^[\\d.]+")); hi <- as.numeric(str_extract(x, "[\\d.]+$"))
  rank(lo * 1e4 + hi, ties.method = "min")
}

## ---- base map ----
sf_use_s2(FALSE)
world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  st_make_valid() %>%
  suppressMessages(st_crop(., xmin = -35, xmax = 45, ymin = 28, ymax = 72)) %>%
  st_transform(map_crs)
sf_use_s2(TRUE)

sites_all <- site_coords %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) %>%
  st_transform(map_crs)
sites_all <- bind_cols(st_drop_geometry(sites_all), as_tibble(st_coordinates(sites_all))) %>%
  mutate(bx = X + dx, by = Y + dy)

## ---- map with bars ----
## bars_long: site, source, bar (id within the site), pair (bars of one pair stand closer together),
##            bar_order, label, n, cat (factor), share; bars with source "TEM" get a black outline
##            (and a bold label) -> use another source name if no outline is wanted
## orientation "vertical":   bars side by side on the site, first category on top
## orientation "horizontal": one row per bar above the site (first bar on top), first category on the
##                           left, bar length bar_len_h; label left of every row
## bar_scale: factor on all bar dimensions (e.g. 1.25 = 25 % larger bars)
## panel: NULL (labels + title, legend added by the caller) or panel_style(...) for figure panels;
##        then bars_long needs a column frac (size fraction; NA = no symbol, e.g. the TEM bar of all fractions)
map_with_bars <- function(bars_long, title, subtitle, site_labels, fill_values, w = bar_w, gap = bar_gap,
                          bar_h = get("bar_h", envir = globalenv()), orientation = c("vertical", "horizontal"),
                          bar_scale = 1, panel = NULL) {
  orientation <- match.arg(orientation)
  w <- w * bar_scale; gap <- gap * bar_scale; bar_h <- bar_h * bar_scale; len_h <- bar_len_h * bar_scale
  ts <- if (is.null(panel)) 1 else panel$ts
  if (!"frac" %in% names(bars_long)) bars_long$frac <- NA_character_
  sites <- sites_all %>% filter(site %in% bars_long$site)
  slots <- bars_long %>%
    distinct(site, bar, pair, source, label, bar_order, frac) %>%
    arrange(site, bar_order) %>%
    group_by(site) %>%
    mutate(step = w + gap + if_else(lag(pair, default = first(pair)) != pair, 2 * gap, 0),
           pos = cumsum(step) - first(step)) %>%
    ungroup() %>%
    left_join(sites %>% select(site, bx, by), by = "site")

  if (orientation == "vertical") {
    slots <- slots %>%
      group_by(site) %>% mutate(pos = pos - (min(pos) + max(pos)) / 2) %>% ungroup() %>%
      mutate(xc = bx + pos)
    bars <- bars_long %>%
      left_join(slots %>% select(site, bar, xc, by), by = c("site", "bar")) %>%
      arrange(site, bar, desc(cat)) %>%                         # first category on top
      group_by(site, bar) %>%
      mutate(top = cumsum(share), bottom = lag(top, default = 0)) %>%
      ungroup() %>%
      mutate(xmin = xc - w / 2, xmax = xc + w / 2, ymin = by + bottom * bar_h, ymax = by + top * bar_h)
    groups <- slots %>% group_by(site) %>%
      summarise(xmin = min(xc) - w / 2, xmax = max(xc) + w / 2, .groups = "drop") %>%
      left_join(sites, by = "site") %>%
      mutate(top = by + bar_h, name_x = (xmin + xmax) / 2,
             base_x = xmin, base_xend = xmax, base_y = by, base_yend = by,
             ## line from the real position to the nearest corner of the moved bar group
             end_x = case_when(dx < 0 ~ xmax, dx > 0 ~ xmin, TRUE ~ bx),
             end_y = if_else(dy < 0, top, by))
    labels <- slots %>% mutate(lx = xc, ly = by - 3.5e4, angle = 90, sx = xc, sy = by - 0.45e5 * ts)
  } else {
    slots <- slots %>%
      group_by(site) %>% mutate(yc = by + gap / 2 + (max(pos) - pos) + w / 2, top = by + gap + max(pos) + w) %>%
      ungroup() %>%
      mutate(x0 = bx - len_h / 2)
    bars <- bars_long %>%
      left_join(slots %>% select(site, bar, yc, x0), by = c("site", "bar")) %>%
      arrange(site, bar, cat) %>%                               # first category on the left
      group_by(site, bar) %>%
      mutate(right = cumsum(share), left = lag(right, default = 0)) %>%
      ungroup() %>%
      mutate(xmin = x0 + left * len_h, xmax = x0 + right * len_h, ymin = yc - w / 2, ymax = yc + w / 2)
    groups <- slots %>% group_by(site) %>%
      summarise(x0 = first(x0), top = first(top), .groups = "drop") %>%
      left_join(sites, by = "site") %>%
      mutate(xmin = x0 - (if (is.null(panel)) 1.9e5 else 0.8e5 * ts), xmax = x0 + len_h, name_x = bx,
             base_x = x0, base_xend = x0, base_y = by + gap / 2, base_yend = top - gap / 2,
             ## moved to the left: line to the middle of the right edge; otherwise to the left edge
             end_x = if_else(dx < 0, xmax, x0),
             end_y = case_when(dx < 0 ~ (by + top) / 2, dy < 0 ~ top, TRUE ~ by))
    labels <- slots %>% mutate(lx = x0 - 1.5e4, ly = yc, angle = 0, sx = x0 - 0.45e5 * ts, sy = yc)
  }
  groups <- groups %>%
    mutate(label = reduce2(names(site_display), site_display, \(l, a, b) str_replace(l, fixed(a), b),
                           .init = unname(site_labels[site])))
  tem_frames <- bars %>% filter(source == "TEM") %>% group_by(site, bar) %>%
    summarise(xmin = min(xmin), xmax = max(xmax), ymin = min(ymin), ymax = max(ymax), .groups = "drop")
  moved <- groups %>% filter(dx != 0 | dy != 0)
  if (is.null(panel)) {
    xlim <- range(c(sites$X, groups$xmin, groups$xmax)) + c(-1, 1) * margin
    ylim <- c(min(c(sites$Y, sites$by)) - margin, max(groups$top) + margin * 0.6)
  } else {
    ## crop to the content: bars, symbols, site points and site names (per line of the name)
    name_lines <- max(str_count(groups$label, "\n") + 1)
    below <- if (orientation == "vertical") 0.8e5 * ts else 0
    xlim <- range(c(sites$X, groups$xmin, groups$xmax)) + c(-1, 1) * panel_crop_pad
    ylim <- c(min(c(sites$Y, sites$by - below)) - panel_crop_pad,
              max(groups$top) + panel_name_height * ts * (0.6 + 0.4 * name_lines) + panel_crop_pad)
  }

  p <- ggplot() +
    geom_sf(data = world, fill = "#E4E4E0", colour = "white", linewidth = 0.25) +
    geom_segment(data = moved, aes(x = X, y = Y, xend = end_x, yend = end_y), colour = "grey35", linewidth = 0.3) +
    geom_segment(data = groups, aes(x = base_x, xend = base_xend, y = base_y, yend = base_yend),
                 colour = "grey35", linewidth = 0.3)
  if (is.null(panel)) {
    p <- p +
      geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = cat),
                colour = "white", linewidth = 0.15) +
      scale_fill_manual(values = fill_values, guide = "none")
  } else {
    ## one fill scale + legend per bar source (TEM cells / metaB reads), legend keys only for used levels
    for (i in seq_along(panel$legends)) {
      lg <- panel$legends[[i]]
      b <- bars %>% filter(source == lg$source)
      used <- intersect(lg$levels, as.character(unique(b$cat[b$share > 0])))
      if (i > 1) p <- p + ggnewscale::new_scale_fill()
      p <- p +
        geom_rect(data = b, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = cat),
                  colour = "white", linewidth = 0.15) +
        scale_fill_manual(values = lg$cols, breaks = used, name = lg$title,
                          guide = guide_legend(ncol = 1, order = i, override.aes = if (isTRUE(lg$outline))
                            list(colour = "black", linewidth = 0.45) else list(colour = NA)))
    }
  }
  p <- p +
    geom_rect(data = tem_frames, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = NA, colour = "black", linewidth = 0.45)
  if (is.null(panel)) {
    p <- p + geom_text(data = labels, aes(lx, ly, label = label, angle = angle,
                                          fontface = if_else(source == "TEM", "bold", "plain")),
                       hjust = 1, size = 1.9, colour = "grey15")
  } else {
    ## size fraction symbol left of / under every bar (bars without a size fraction: none)
    sym <- labels %>% filter(!is.na(frac))
    fr <- sym %>% distinct(frac) %>% pull(frac)
    fr <- fr[order(frac_order(fr))]
    shapes <- fraction_shapes[fr]
    spare <- setdiff(c(2, 6, 10, 3, 4, 8), fraction_shapes)
    shapes[is.na(shapes)] <- spare[seq_len(sum(is.na(shapes)))]
    names(shapes) <- fr
    p <- p +
      geom_point(data = sym %>% mutate(frac = factor(frac, fr)), aes(sx, sy, shape = frac),
                 size = 1.6 * ts, colour = "grey15", stroke = 0.5 * ts) +
      scale_shape_manual(values = shapes, guide = "none")
    ## the size fraction legend stands apart from the colour legends: legend of a dummy plot, placed as
    ## annotation (centred on panel$shape_legend_inside); added after the coordinate limits are known
    shape_legend <- cowplot::get_plot_component(
      ggplot(tibble(frac = factor(fr, fr)), aes(1, 1, shape = frac)) +
        geom_point(size = 2.4 * ts, stroke = 0.5 * ts, colour = "grey15") +
        scale_shape_manual(values = shapes, name = panel$shape_title) +
        theme_void(base_size = 11) +
        theme(legend.title = element_text(size = 9 * ts), legend.text = element_text(size = 8 * ts),
              legend.key.size = unit(10 * ts, "pt"), legend.key = element_rect(fill = NA, colour = NA),
              legend.background = element_rect(fill = NA, colour = NA)),
      "guide-box-right")
    sx <- xlim[1] + panel$shape_legend_inside[1] * diff(xlim)
    sy <- ylim[1] + panel$shape_legend_inside[2] * diff(ylim)
    p <- p + annotation_custom(shape_legend, xmin = sx, xmax = sx, ymin = sy, ymax = sy)
  }
  p <- p +
    geom_point(data = sites, aes(X, Y), shape = 21, fill = "black", colour = "white", size = 1.6, stroke = 0.4) +
    geom_text(data = groups, aes(name_x, top, label = label), vjust = if (is.null(panel)) -0.3 else -0.4,
              size = 2.6 * ts, lineheight = 0.9) +
    coord_sf(crs = map_crs, xlim = xlim, ylim = ylim, expand = FALSE, datum = NA) +
    labs(title = if (is.null(panel)) title, subtitle = if (is.null(panel)) subtitle, x = NULL, y = NULL) +
    theme_void(base_size = 11) +
    theme(panel.background = element_rect(fill = "#F3F7FA", colour = NA),
          plot.title.position = "plot",
          plot.subtitle = element_text(colour = "grey30", size = 8))
  if (!is.null(panel)) {
    p <- p + theme(plot.background = element_rect(fill = "white", colour = NA),
                   legend.position = "inside", legend.position.inside = panel$fill_legend_inside,
                   legend.justification.inside = c(0, 1),      # top left corner at the position
                   legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(4 * ts, "pt"),
                   legend.title = element_text(size = 9 * ts), legend.text = element_text(size = 8 * ts),
                   legend.key.size = unit(10 * ts, "pt"),
                   legend.key = element_rect(fill = NA, colour = NA),
                   legend.background = element_rect(fill = NA, colour = NA),
                   legend.margin = margin(2, 0, 0, 0), plot.margin = margin(2, 2, 2, 2))
  }
  list(plot = p, bars = bars, asp = diff(ylim) / diff(xlim))
}

## legend of the used categories (levels -> colours) from a dummy plot
legend_of <- function(bars, levels, cols, title, nrow) {
  used <- intersect(levels, as.character(unique(bars$cat[bars$share > 0])))
  p <- ggplot(tibble(cat = factor(used, used)), aes(cat, fill = cat)) + geom_bar() +
    scale_fill_manual(values = cols[used], name = title) +
    guides(fill = guide_legend(nrow = nrow, byrow = TRUE)) +
    theme_void(base_size = 11) + theme(legend.position = "bottom", legend.title.position = "top",
                                       legend.key.spacing.x = unit(14, "pt"))
  cowplot::get_plot_component(p, "guide-box-bottom")
}
white_bg <- theme(plot.background = element_rect(fill = "white", colour = NA))

## ---- dates ----
fmt_span <- function(d) {
  a <- min(d); b <- max(d)
  if (format(a, "%Y%m") == format(b, "%Y%m")) {
    if (a == b) format(a, "%-d %b %Y") else paste0(format(a, "%-d"), "-", format(b, "%-d %b %Y"))
  } else if (format(a, "%Y") == format(b, "%Y")) paste0(format(a, "%-d %b"), " - ", format(b, "%-d %b %Y"))
  else paste0(format(a, "%-d %b %Y"), " - ", format(b, "%-d %b %Y"))
}
fmt_months <- function(d) {
  a <- min(d); b <- max(d)
  if (format(a, "%Y%m") == format(b, "%Y%m")) format(a, "%b %Y")
  else if (format(a, "%Y") == format(b, "%Y")) paste0(format(a, "%b"), "-", format(b, "%b %Y"))
  else paste0(format(a, "%b %Y"), " - ", format(b, "%b %Y"))
}

## timeline: one panel per site (sorted by sampling date), one line per source (TEM / metaB);
## all panels cover the same number of days (one day = same length in every panel),
## starting 1 day before the first sampling day of the site; panel label = site + month(s) + year
timeline_plot <- function(dates, subtitle_sources = "black = TEM (annotated cells), grey = metaB (shown size fractions)") {
site_order <- dates %>% group_by(site) %>%
  summarise(first = min(date), last = max(date), months = fmt_months(date), .groups = "drop") %>%
  arrange(first) %>%
  mutate(year = format(first, "%Y"),
         months = if_else(str_detect(site, year), str_trim(str_remove(months, year)), months),
         panel = paste0(site, "  ", months))
n_days <- as.numeric(max(site_order$last - site_order$first)) + 2     # longest campaign + 1 day each side
panel_limits <- site_order %>%
  transmute(site, date = first - 1) %>%
  bind_rows(site_order %>% transmute(site, date = first - 1 + n_days))
spans <- dates %>%
  group_by(site, source) %>%
  summarise(start = min(date), end = max(date), n_dates = n_distinct(date), .groups = "drop")
time_data <- function(d) d %>%
  left_join(site_order %>% select(site, panel), by = "site") %>%
  mutate(panel = factor(panel, site_order$panel))
day_labels <- function(x) {                                  # day; month added at the first break / month start
  x <- as.Date(x); ok <- !is.na(x)
  first <- ok & (x == min(x[ok]) | format(x, "%d") %in% c("01", "02"))
  ifelse(first, format(x, "%d\n%b"), format(x, "%d"))
}
src_cols <- c(TEM = "black", metaB = "grey50")
ggplot(time_data(spans)) +
  geom_blank(data = time_data(panel_limits) %>% mutate(source = "TEM"), aes(date, source)) +
  geom_segment(aes(x = start, xend = end, y = source, yend = source, colour = source), linewidth = 2.6, alpha = 0.25, lineend = "round") +
  geom_point(data = time_data(dates), aes(date, source, colour = source), size = 1.8) +
  geom_text(aes(x = end, y = source, label = n_dates, colour = source), nudge_y = 0.38, size = 2.1) +
  facet_wrap(~ panel, ncol = 1, scales = "free_x", strip.position = "top") +
  scale_colour_manual(values = src_cols, guide = "none") +
  scale_x_date(breaks = scales::breaks_width("2 days"), labels = day_labels, expand = expansion(0)) +
  scale_y_discrete(limits = intersect(c("metaB", "TEM"), unique(dates$source)), expand = expansion(add = 0.7)) +
  labs(x = NULL, y = NULL, title = "Sampling dates",
       subtitle = sprintf("%s\nnumber = sampling days; same time scale in all panels (%d days)", subtitle_sources, n_days)) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.background = element_rect(fill = "grey97", colour = NA),
        strip.text = element_text(hjust = 0, face = "bold", size = 8.5),
        axis.text.x = element_text(size = 6.5, lineheight = 0.85), panel.spacing.y = unit(3, "pt"),
        plot.title.position = "plot", plot.subtitle = element_text(colour = "grey30", size = 7.5))
}
