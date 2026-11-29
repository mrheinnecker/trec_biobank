## Biobank overview, step 2: figure (radial chain split by site).
## Input: a data snapshot of biobank_overview.R (<overview_root>/data/<timestamp>/, default the newest).
## Every run writes into a new folder <overview_root>/runs/<YYYYmmdd_HHMMSS>/ with the plot, a copy of
## this script (to compare the settings of two runs) and run_info.txt (data snapshot, git commit).

library(tidyverse)

## ---- run folder ----
## data locations: analysis/paths.R (<data_root>/analysis/overview)
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
  dir <- if (is.na(f)) file.path(if (.Platform$OS.type == "windows") "C:/repos" else "/mnt/c/repos", "trec_biobank/analysis/overview") else dirname(normalizePath(f))
  source(file.path(dir, "..", "paths.R"), local=globalenv())
})
overview_root <- trec_paths$overview

## data snapshot to use (folder name in <overview_root>/data); NA = the newest
## (env OVERVIEW_DATA_SNAPSHOT, set by analysis/launcher.sh, overrides this)
data_snapshot <- NA
if (Sys.getenv("OVERVIEW_DATA_SNAPSHOT") != "") data_snapshot <- Sys.getenv("OVERVIEW_DATA_SNAPSHOT")
ov_dir <- if (is.na(data_snapshot)) {
  sort(list.dirs(file.path(overview_root, "data"), recursive=FALSE), decreasing=TRUE)[1]
} else {
  file.path(overview_root, "data", data_snapshot)
}
if (is.na(ov_dir) || !file.exists(file.path(ov_dir, "event_coverage.tsv"))) {
  stop("No data snapshot with event_coverage.tsv found (run biobank_overview.R first): ", ov_dir)
}

## optional note appended to the run folder name, e.g. "new_colours" -> 20261118_170000_new_colours
## (env OVERVIEW_RUN_NOTE overrides this)
run_note <- ""
if (Sys.getenv("OVERVIEW_RUN_NOTE") != "") run_note <- Sys.getenv("OVERVIEW_RUN_NOTE")
plot_dir <- file.path(overview_root, "runs", paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), if (nzchar(run_note)) paste0("_", run_note)))
dir.create(plot_dir, recursive=TRUE)
message("Data: ", ov_dir, "\nOutput: ", plot_dir)

## run info + a copy of this script (Rscript, source() or the open file in RStudio)
script_file <- tryCatch(
  normalizePath(sys.frame(1)$ofile),
  error=function(e) {
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
    if (is.na(f)) NA_character_ else normalizePath(f)
  }
)
if (is.na(script_file) && requireNamespace("rstudioapi", quietly=TRUE) && rstudioapi::isAvailable()) {
  script_file <- rstudioapi::getSourceEditorContext()$path
}
git_commit <- tryCatch(
  system2("git", c("-C", dirname(script_file), "rev-parse", "--short", "HEAD"), stdout=TRUE, stderr=FALSE),
  error=function(e) NA_character_, warning=function(w) NA_character_
)
writeLines(c(
  paste("time:", format(Sys.time())),
  paste("data snapshot:", ov_dir),
  paste("script:", script_file),
  paste("git commit:", paste(git_commit, collapse=""))
), file.path(plot_dir, "run_info.txt"))
if (!is.na(script_file) && file.exists(script_file)) file.copy(script_file, plot_dir)

## a PDF that is open in a viewer cannot be overwritten on Windows: warn instead of stopping
ggsave_pdf <- function(filename, plot, ...) {
  tryCatch(
    ggsave(filename, plot, ...),
    error=function(e) warning(basename(filename), " not written (open in a viewer?)")
  )
}

## =================================================================================================
## ---- COLOURS AND LEGEND LABELS: edit here -------------------------------------------------------
## =================================================================================================
## One row per element: key = name in the data (do not change), color = fill colour,
## label = text in the legend (NA = left out of the legend). The legend lists the entries in row
## order. Two entries with the same colour share one legend entry.

## sites: site ring and site-coloured flows of all figures; the row order is the site order
site_palette <- tribble(
  ~key,           ~color,    ~label,
  "Villefranche", "#DDCC77", NA,
  "Iceland",      "#882255", NA,
  "Roscoff",      "#332288", NA,
  "Tallinn",      "#4477AA", NA,
  "Kristineberg", "#66CCEE", NA,
  "Bilbao",       "#228833", NA,
  "Vigo",         "#44AA99", NA,
  "Porto",        "#AA9933", NA,
  "Barcelona",    "#EE7733", NA,
  "Naples",       "#CC6677", NA,
  "Athens",       "#AA3377", NA
)

## blocks of rings 2-5 (key = block name in the data, do not change);
## ring = legend block the entry is listed in (titles in radial_chain_ring_titles);
## repository = where the samples / data end up, shown as symbol(s) next to the legend entry
## (several separated by ";", NA = no symbol; symbols in repository_palette)
radial_chain_palette <- tribble(
  ~ring, ~key,       ~color,    ~label,                      ~repository,
  2,     "HPF",      "#2166AC", "HPF",                       "BioSamples",
  2,     "PF",       "#4393C3", "plunge frozen (PF + WM)",   "BioSamples",   # only used with e_split_pf <- FALSE
  2,     "cryo PF",  "#4393C3", "plunge frozen (PF)",        "BioSamples",
  2,     "cryo WM",  "#92C5DE", "waffle method (WM)",        "BioSamples",
  2,     "MetaB",    "#5AAE61", "metabarcoding",             "BioSamples",
  2,     "Chem fix", "#9970AB", "chemically fixed",          "BioSamples",
  3,     "Epon",     "#B2182B", "Epon",                      "BioSamples",
  3,     "Lowicryl", "#EF8A62", "Lowicryl",                  "BioSamples",
  4,     "V4V5 rRNA sequencing", "#1B7837", "V4V5 rRNA sequencing", "ENA",   # ring = e_metab_sequencing_ring
  4,     "HiTT",     "#D94801", "HiTT (X-ray)",              "BioImageArchive",
  4,     "resin LM", "#FD8D3C", "resin LM",                  "BioImageArchive",
  4,     "cryo LM",  "#FDAE6B", "cryo LM",                   "BioImageArchive",
  5,     "TEM",      "#7F2704", "TEM",                       "BioImageArchive",
  5,     "SEM",      "#8C6D31", "SEM",                       "BioImageArchive",
  5,     "ExM",      "#35978F", "ExM",                       "BioImageArchive"
)
## repositories: symbol (filled point shape: 21 circle, 22 square, 23 diamond, 24 triangle up,
## 25 triangle down), colour and the text in the repository key; the key lists them in row order
repository_palette <- tribble(
  ~repository,       ~shape, ~color,    ~label,
  "BioSamples",      21,     "#4D4D4D", "BioSamples",
  "ENA",             24,     "#E69F00", "ENA",
  "BioImageArchive", 22,     "#0072B2", "BioImageArchive"
)
repository_legend_title <- "repository"
## legend: one block per ring, from inside to outside, with these titles
radial_chain_ring_titles <- c(
  `2`="raw sample",
  `3`="resin blocks",
  `4`="overview scan/dataset",
  `5`="images"
)
## legend: "right" (drawn next to the circle, with the repository symbols) or "none"; whether the
## sites are listed too (as a first block with this title)
radial_chain_legend_position <- "right"
radial_chain_legend_sites <- FALSE
radial_chain_sites_title <- "site"

## =================================================================================================

palette_colors <- function(pal) deframe(select(pal, key, color))

site_colors <- palette_colors(site_palette)

coverage <-read_tsv(file.path(ov_dir, "event_coverage.tsv"), show_col_types=FALSE)
hpf_events <- read_tsv(file.path(ov_dir, "hpf_event_map.tsv"), col_types=cols(.default=col_character()))
imaging_map <- read_tsv(file.path(ov_dir, "imaging_map.tsv"), col_types=cols(.default=col_character()))

## ---- data: sites, samples, images ----------------------------------------------------------------
site_levels <- names(site_colors)

sample_maps <- c(
  HPF="hpf_event_map.tsv",
  `cryo PF`="cryo_pf_event_map.tsv",
  `cryo WM`="cryo_wm_event_map.tsv",
  MetaB="metab_event_map.tsv",
  `Chem fix`="chemfix_event_map.tsv"
)

## sites sized by sampling events
ring1_nodes <- coverage %>%
  filter(site %in% site_levels) %>%
  count(site, name="size") %>%
  mutate(site=factor(site, levels=site_levels)) %>%
  arrange(site)

samples_per_type <- imap_dfr(sample_maps, function(file, sample_type) {
  read_tsv(file.path(ov_dir, file), col_types=cols(.default=col_character())) %>%
    ## as in the circle: samples with a sampling event
    filter(site %in% site_levels, !is.na(event_id)) %>%
    count(site, name="size") %>%
    mutate(sample_type=sample_type)
})

## ---- geometry helpers --------------------------------------------------------------------------
## angles in degrees, clockwise from the top; ring 1 (sites): gaps between the sites
site_gap <- 3
node_gap <- 0.6

layout_ring <- function(nodes) {
  n_nodes <- nrow(nodes)
  n_sites <- n_distinct(nodes$site)
  span <- 360 - n_sites * site_gap - (n_nodes - n_sites) * node_gap
  nodes %>%
    mutate(
      width=size / sum(size) * span,
      new_site=site != lag(site, default=first(site)) | row_number() == 1,
      gap=if_else(new_site, site_gap, node_gap),
      ## half a site gap before the first site, so the circle is symmetric around the top
      gap=if_else(row_number() == 1, site_gap / 2, gap),
      start=cumsum(gap) + lag(cumsum(width), default=0),
      end=start + width
    ) %>%
    select(-new_site, -gap)
}

ring1 <- layout_ring(ring1_nodes)

## pieces of a node for its flows (in node order), widths in node units, filled from the start
split_node <- function(start, end, size, widths) {
  scale <- (end - start) / max(size, sum(widths))
  ends <- start + cumsum(widths) * scale
  tibble(from=c(start, head(ends, -1)), to=ends)
}

to_xy <- function(angle, r) {
  tibble(x=r * sin(angle * pi / 180), y=r * cos(angle * pi / 180))
}
arc_xy <- function(a1, a2, r, n=40) {
  to_xy(seq(a1, a2, length.out=n), r)
}
block_poly <- function(a1, a2, radii) {
  bind_rows(arc_xy(a1, a2, radii[1]), arc_xy(a2, a1, radii[2]))
}
## shortest signed angle from a to b
ang_diff <- function(a, b) ((b - a + 180) %% 360) - 180

## text along the circle (tangential) or pointing outwards (radial), flipped to stay readable
tangential_angle <- function(mid) if_else(mid > 90 & mid < 270, 180 - mid, -mid)
radial_angle <- function(mid) if_else(mid < 180, 90 - mid, 270 - mid)

## mean angle of pieces (weights), robust to crossing 0 degrees
circular_center <- function(angles, weights) {
  angles[1] + weighted.mean(ang_diff(angles[1], angles), weights)
}

## dark fill: white text
is_dark <- function(colors) {
  rgb <- col2rgb(colors)
  (0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]) < 150
}

## ---- paths: sites -> samples -> resin blocks -> imaging -> cells -----------------------------------
## ring 1: sites (sized by events)
## ring 2: sample types (samples)
## ring 3: HPF samples embedded in resin, Epon / Lowicryl from the block name (_epo / _low) (samples)
## ring 4: imaging of the physical sample: HiTT, resin LM, cryo LM (images)
## ring 5: "cells": TEM, SEM and ExM (usually one cell per image)
## Paths that skip a ring (PF -> cryo LM, chem fix -> SEM, resin block -> TEM without HiTT) run through
## an invisible pass-through block of that ring, drawn as one continuous flow.
## TEM comes from HiTT when the same HPF sample (block) has HiTT images.

## blocks without _epo / _low in the name (block?, a few without suffix) count as Epon
resin_of <- function(x) {
  if_else(str_detect(x, regex("_low", ignore_case=TRUE)), "Lowicryl", "Epon")
}
pass_prefix <- "pass:"
is_pass <- function(x) str_starts(x, fixed(pass_prefix))

merge_sample_type <- function(x) {
  ## plunge frozen: cryo PF and WM together
  recode(x, `cryo PF`="PF", `cryo WM`="PF", `Chem fixation`="Chem fix")
}

chain_samples <- samples_per_type %>%
  mutate(sample_type=merge_sample_type(sample_type)) %>%
  count(site, sample_type, wt=size, name="size")

chain_images <- imaging_map %>%
  filter(!is.na(event_id), !is.na(sample_layer)) %>%
  inner_join(coverage %>% select(event_id, site), by="event_id") %>%
  filter(site %in% site_levels) %>%
  mutate(
    sample_type=merge_sample_type(sample_layer),
    imaging=recode(imaging, `cryo LM PF`="cryo LM", `cryo LM WM`="cryo LM", `cryo LM HPF`="cryo LM"),
    sample_key=coalesce(sample_key, image_id)
  )

## the ExM images come from chemically fixed FA2 aliquots, which are not in the chem fixation sheet:
## they are added to the chem fix samples
chain_samples <- bind_rows(
  chain_samples,
  chain_images %>%
    filter(imaging == "ExM") %>%
    distinct(site, sample_key) %>%
    count(site, name="size") %>%
    mutate(sample_type="Chem fix")
) %>%
  count(site, sample_type, wt=size, name="size")

## resin per HPF sample: block name in the HPF sheet, else the block / image name of its images
## resin blocks not in the HPF sheet, linked to the event only (Vigo log; written by biobank_overview.R)
blocks_extra_file <- file.path(ov_dir, "resin_blocks_extra.tsv")
blocks_extra <- if (file.exists(blocks_extra_file)) {
  read_tsv(blocks_extra_file, col_types=cols(.default=col_character())) %>% filter(!is.na(event_id))
} else {
  tibble(site=character(), event_id=character(), resin=character(), sample_key=character())
}

key_resin <- bind_rows(
  blocks_extra %>% transmute(sample_key, resin),
  hpf_events %>%
    filter(!is.na(block_name), block_name != "discarded") %>%
    transmute(sample_key=barcode, resin=resin_of(block_name)),
  chain_images %>%
    filter(sample_type == "HPF", imaging %in% c("TEM", "HiTT", "resin LM")) %>%
    transmute(sample_key, resin=resin_of(coalesce(block_name, image_id)))
) %>%
  distinct(sample_key, .keep_all=TRUE)

chain_images <- chain_images %>%
  left_join(key_resin, by="sample_key")

## HPF samples in resin: blocks in the HPF sheet and blocks only known from TEM / HiTT / resin LM images
embedded <- bind_rows(
  hpf_events %>%
    filter(!is.na(event_id), site %in% site_levels, !is.na(block_name), block_name != "discarded") %>%
    transmute(site, sample_key=barcode),
  chain_images %>%
    filter(sample_type == "HPF", imaging %in% c("TEM", "HiTT", "resin LM")) %>%
    distinct(site, sample_key),
  blocks_extra %>% filter(site %in% site_levels) %>% transmute(site, sample_key)
) %>%
  distinct(site, sample_key) %>%
  left_join(key_resin, by="sample_key") %>%
  mutate(resin=coalesce(resin, "Epon"))

keys_with <- function(img) {
  chain_images %>% filter(imaging == img) %>% distinct(sample_key) %>% pull()
}
hitt_keys <- keys_with("HiTT")
tem_keys <- keys_with("TEM")

images_of <- function(img, keys=NULL) {
  out <- chain_images %>% filter(imaging == img)
  if (!is.null(keys)) out <- out %>% filter(sample_key %in% keys)
  out
}
## per site (and resin): samples (distinct keys) and images; "{resin}" in from / to is the resin type
per_site <- function(img_rows, from, to, w_from, w_to) {
  img_rows %>%
    group_by(site, resin) %>%
    summarise(n_keys=n_distinct(sample_key), n_img=n(), .groups="drop") %>%
    transmute(
      site,
      from=str_replace(from, fixed("{resin}"), coalesce(resin, "")),
      to=str_replace(to, fixed("{resin}"), coalesce(resin, "")),
      w_from={{ w_from }},
      w_to={{ w_to }}
    )
}
pass_tem <- paste(pass_prefix, "TEM {resin}")

## segments between ring k and k + 1, widths in the units of both rings
segments_site <- list(
  `1`=chain_samples %>% transmute(site, from=site, to=sample_type, w_from=size, w_to=size),
  `2`=bind_rows(
    embedded %>% count(site, resin, name="n") %>% transmute(site, from="HPF", to=resin, w_from=n, w_to=n),
    per_site(images_of("cryo LM") %>% filter(sample_type == "PF"), "PF", paste(pass_prefix, "PF"), n_keys, n_keys),
    ## HPF carriers kept in cryo and screened with cryo LM
    per_site(images_of("cryo LM") %>% filter(sample_type == "HPF"), "HPF", paste(pass_prefix, "HPF cryo"), n_keys, n_keys),
    per_site(images_of("SEM"), "Chem fix", paste(pass_prefix, "Chem fix"), n_keys, n_keys),
    per_site(images_of("ExM"), "Chem fix", paste(pass_prefix, "Chem fix ExM"), n_keys, n_keys)
  ),
  `3`=bind_rows(
    per_site(images_of("HiTT"), "{resin}", "HiTT", n_keys, n_img),
    per_site(images_of("resin LM"), "{resin}", "resin LM", n_keys, n_img),
    per_site(images_of("TEM", setdiff(tem_keys, hitt_keys)), "{resin}", pass_tem, n_keys, n_img),
    per_site(images_of("cryo LM") %>% filter(sample_type == "PF"), paste(pass_prefix, "PF"), "cryo LM", n_keys, n_img),
    per_site(images_of("cryo LM") %>% filter(sample_type == "HPF"), paste(pass_prefix, "HPF cryo"), "cryo LM", n_keys, n_img),
    per_site(images_of("SEM"), paste(pass_prefix, "Chem fix"), paste(pass_prefix, "SEM"), n_keys, n_img),
    per_site(images_of("ExM"), paste(pass_prefix, "Chem fix ExM"), paste(pass_prefix, "ExM"), n_keys, n_img)
  ),
  `4`=bind_rows(
    images_of("HiTT", tem_keys) %>%
      count(site, name="n_hitt") %>%
      inner_join(images_of("TEM", hitt_keys) %>% count(site, name="n_tem"), by="site") %>%
      transmute(site, from="HiTT", to="TEM", w_from=n_hitt, w_to=n_tem),
    per_site(images_of("TEM", setdiff(tem_keys, hitt_keys)), pass_tem, "TEM", n_img, n_img),
    per_site(images_of("SEM"), paste(pass_prefix, "SEM"), "SEM", n_img, n_img),
    per_site(images_of("ExM"), paste(pass_prefix, "ExM"), "ExM", n_img, n_img)
  )
) %>%
  imap(~mutate(.x, seg=as.integer(.y), w_from=as.numeric(w_from), w_to=as.numeric(w_to))) %>%
  map(~filter(.x, w_from > 0, w_to > 0))

## ---- E: radial chain split by site ------------------------------------------------------------------
## ring 1: sites (events), ring 2: sample types (samples), ring 3: resin blocks (samples),
## ring 4: imaging of the sample (images), ring 5: cells (images); paths as in segments_site.
## Every ring is split by site; the blocks of one site sit together, the site group is centred over its
## sources in the ring below (then pushed apart where groups overlap). Inside a site group the blocks are
## ordered by the position of their sources (ring 2: e_ring2_order). Paths that skip a ring run through
## an invisible pass-through gap of that ring. Rings 2 / 3 share one scale (degrees per sample),
## rings 4 / 5 one scale (degrees per image); the larger ring of each pair fills the circle.
## Flows are coloured by site.

## ---- settings E ----
e_site_gap <- 3       # gap between site groups (degrees)
e_node_gap <- 0.6     # gap between the blocks of one site (degrees)
## ring radii: site ring from e_inner_radius, all rings separated by the same gap, so that the outer
## edge of ring 5 is at e_outer_radius
e_inner_radius <- 0.19
e_outer_radius <- 0.71
e_ring_widths <- c(0.06, 0.05, 0.05, 0.05, 0.05)   # rings 1-5
e_ring_gap <- (e_outer_radius - e_inner_radius - sum(e_ring_widths)) / (length(e_ring_widths) - 1)
e_radii <- map(seq_along(e_ring_widths), function(k) {
  r0 <- e_inner_radius + sum(head(e_ring_widths, k - 1)) + (k - 1) * e_ring_gap
  c(r0, r0 + e_ring_widths[k])
})
## ring 3: one derived sample per MetaB sample (block name = key in radial_chain_palette)
## one derived sample per MetaB sample (block name = key in radial_chain_palette), in ring 3 or 4
## (ring 4: the flow passes ring 3 in an invisible gap)
e_metab_sequencing <- TRUE
e_metab_sequencing_block <- "V4V5 rRNA sequencing"
e_metab_sequencing_ring <- 4
## ring 2: plunge frozen split into cryo PF and cryo WM (FALSE: one PF block)
e_split_pf <- TRUE
## order of the sample types inside a site (NULL: by source position)
e_ring2_order <- if (e_split_pf) c("MetaB", "HPF", "cryo PF", "cryo WM", "Chem fix") else c("MetaB", "HPF", "PF", "Chem fix")
e_flow_alpha <- 0.5
e_label_min <- c(`2`=4, `3`=4, `4`=4, `5`=4)  # rings 2-5: count inside blocks at least this wide (degrees)
e_site_label_min <- 20                 # ring 1: name + event count inside sites at least this wide, else inside the ring (towards the centre)
e_site_label_count <- TRUE             # ring 1: show the number of events under the site name
e_margin <- 0.04                       # space around the outer ring (no labels outside any more)
e_legend_position <- radial_chain_legend_position
## colours and legend: radial_chain_palette / radial_chain_ring_titles in the colour section at the top
e_block_colors <- palette_colors(radial_chain_palette)
radial_chain_palette <- radial_chain_palette %>%
  mutate(ring=if_else(key == e_metab_sequencing_block, e_metab_sequencing_ring, ring)) %>%
  filter(!(key == "PF" & e_split_pf), !(key %in% c("cryo PF", "cryo WM") & !e_split_pf))
## legend blocks: list of (title, entries with color + label), sites first if wanted, then ring 2-5
e_legend_blocks <- c(
  if (radial_chain_legend_sites) list(list(title=radial_chain_sites_title, pal=site_palette)),
  map(names(radial_chain_ring_titles), function(r) {
    list(title=radial_chain_ring_titles[[r]], pal=filter(radial_chain_palette, ring == as.numeric(r)))
  })
) %>%
  map(function(b) {
    b$pal <- b$pal %>% filter(!is.na(label)) %>% distinct(color, .keep_all=TRUE)
    if (!"repository" %in% names(b$pal)) b$pal$repository <- NA_character_
    b
  }) %>%
  keep(~nrow(.x$pal) > 0)

## ---- layout E ----
e_segments <- map(segments_site, ~mutate(filter(.x, site %in% site_levels), site=as.character(site)))

## plunge frozen split into cryo PF and cryo WM: samples per type (ring 2) and their cryo LM images
## (through the pass-through of ring 3 to cryo LM in ring 4), from the unmerged sample layer
if (e_split_pf) {
  pf_types <- c(`cryo PF`="cryo PF", `cryo WM`="cryo WM")
  pf_samples <- samples_per_type %>%
    filter(sample_type %in% pf_types, site %in% site_levels) %>%
    transmute(site=as.character(site), from=site, to=sample_type, w_from=as.numeric(size), w_to=as.numeric(size), seg=1L)
  pf_images <- imap(pf_types, ~images_of("cryo LM") %>% filter(sample_layer == .x, site %in% site_levels))
  e_segments[[1]] <- bind_rows(filter(e_segments[[1]], to != "PF"), pf_samples)
  e_segments[[2]] <- bind_rows(
    filter(e_segments[[2]], from != "PF"),
    imap_dfr(pf_images, ~per_site(.x, .y, paste(pass_prefix, .y), n_keys, n_keys))
  ) %>% mutate(seg=2L)
  e_segments[[3]] <- bind_rows(
    filter(e_segments[[3]], from != paste(pass_prefix, "PF")),
    imap_dfr(pf_images, ~per_site(.x, paste(pass_prefix, .y), "cryo LM", n_keys, n_img))
  ) %>% mutate(seg=3L)
  e_segments[1:3] <- map(e_segments[1:3], ~mutate(filter(.x, w_from > 0, w_to > 0), site=as.character(site), w_from=as.numeric(w_from), w_to=as.numeric(w_to)))
}

## derived samples outside the HPF / PF / chem fix paths: one sequencing library per MetaB sample, in ring 3, or in ring 4
## through a pass-through of ring 3
if (e_metab_sequencing) {
  metab_n <- e_segments[[1]] %>% filter(to == "MetaB") %>% select(site, n=w_to)
  if (e_metab_sequencing_ring == 3) {
    e_segments[[2]] <- bind_rows(e_segments[[2]], transmute(metab_n, site, from="MetaB", to=e_metab_sequencing_block, w_from=n, w_to=n, seg=2L))
  } else {
    seq_pass <- paste(pass_prefix, "MetaB sequencing")
    e_segments[[2]] <- bind_rows(e_segments[[2]], transmute(metab_n, site, from="MetaB", to=seq_pass, w_from=n, w_to=n, seg=2L))
    e_segments[[3]] <- bind_rows(e_segments[[3]], transmute(metab_n, site, from=seq_pass, to=e_metab_sequencing_block, w_from=n, w_to=n, seg=3L))
  }
}

## ring sizes from the flows ending there
e_sizes <- map(e_segments, ~summarise(group_by(.x, site, block=to), size=sum(w_to), .groups="drop"))
e_gaps <- function(sizes) n_distinct(sizes$site) * e_site_gap + (nrow(sizes) - n_distinct(sizes$site)) * e_node_gap
e_deg <- function(a, b) min((360 - e_gaps(a)) / sum(a$size), (360 - e_gaps(b)) / sum(b$size))
e_deg_sample <- e_deg(e_sizes[[1]], e_sizes[[2]])
e_deg_image <- e_deg(e_sizes[[3]], e_sizes[[4]])

## centres pushed apart (circularly) until neighbours are at least (w_i + w_j) / 2 + gap apart
e_push_apart <- function(center, width, gap, iterations=5000) {
  o <- order(center %% 360)
  cen <- (center %% 360)[o]
  w <- width[o]
  n <- length(cen)
  if (n >= 2) {
    for (it in seq_len(iterations)) {
      moved <- FALSE
      for (i in seq_len(n)) {
        j <- if (i == n) 1 else i + 1
        need <- (w[i] + w[j]) / 2 + gap
        have <- (cen[j] - cen[i]) %% 360
        if (have < need - 1e-4) {
          push <- (need - have) / 2
          cen[i] <- cen[i] - push
          cen[j] <- cen[j] + push
          moved <- TRUE
        }
      }
      if (!moved) break
    }
  }
  out <- numeric(n)
  out[o] <- cen
  out
}

## blocks of a ring (site, block, size, center = centre of its sources) -> start / end
e_place_ring <- function(nodes, deg, fixed_order=NULL) {
  nodes <- nodes %>%
    mutate(width=size * deg) %>%
    group_by(site) %>%
    mutate(
      site_center=circular_center(center, size),
      rank=if (!is.null(fixed_order)) coalesce(match(block, fixed_order), 99L) + rank(ang_diff(site_center, center)) / 100
           else rank(ang_diff(site_center, center), ties.method="first")
    ) %>%
    arrange(site, rank) %>%
    ungroup()
  groups <- nodes %>%
    group_by(site) %>%
    summarise(center=first(site_center), width=sum(width) + (n() - 1) * e_node_gap, .groups="drop") %>%
    mutate(center=e_push_apart(center, width, e_site_gap), g_start=center - width / 2)
  nodes %>%
    left_join(groups %>% select(site, g_start), by="site") %>%
    group_by(site) %>%
    mutate(
      start=g_start + lag(cumsum(width + e_node_gap), default=0),
      end=start + width
    ) %>%
    ungroup() %>%
    select(site, block, size, start, end)
}

## pieces of the blocks of one side for their flows, ordered by the angle of `other` (relative to the
## block centre); fill = the flows fill the block (site ring: events vs samples)
e_allocate <- function(seg, ring, node_col, prefix, fill=FALSE) {
  width_col <- if (prefix == "a") "w_from" else "w_to"
  seg %>%
    left_join(ring %>% select(site, block, n_start=start, n_end=end, n_size=size), by=c("site", setNames("block", node_col))) %>%
    mutate(rel=ang_diff((n_start + n_end) / 2, other)) %>%
    arrange(site, .data[[node_col]], rel, to) %>%
    group_by(across(all_of(c("site", node_col)))) %>%
    group_modify(function(f, key) {
      size <- if (fill) sum(f[[width_col]]) else f$n_size[1]
      pieces <- split_node(f$n_start[1], f$n_end[1], size, f[[width_col]])
      f[[paste0(prefix, "1")]] <- pieces$from
      f[[paste0(prefix, "2")]] <- pieces$to
      f
    }) %>%
    ungroup() %>%
    select(-n_start, -n_end, -n_size, -rel)
}

e_rings <- list(ring1 %>% transmute(site=as.character(site), block=as.character(site), size, start, end))
for (k in 1:4) {
  seg <- e_segments[[k]]
  src <- e_rings[[k]]
  ## pass 1: source side in a provisional order -> centres of the target blocks -> target ring
  provisional <- seg %>%
    left_join(src %>% transmute(site, from=block, other=(start + end) / 2), by=c("site", "from")) %>%
    e_allocate(src, "from", "a", fill=(k == 1))
  nodes <- provisional %>%
    mutate(mid=(a1 + a2) / 2) %>%
    group_by(site, block=to) %>%
    summarise(size=sum(w_to), center=circular_center(mid, w_to), .groups="drop")
  e_rings[[k + 1]] <- e_place_ring(nodes, if (k <= 2) e_deg_sample else e_deg_image, if (k == 1) e_ring2_order)
  ## pass 2: source side ordered by the target blocks, target side by the source pieces
  e_segments[[k]] <- seg %>%
    left_join(e_rings[[k + 1]] %>% transmute(site, to=block, other=(start + end) / 2), by=c("site", "to")) %>%
    e_allocate(src, "from", "a", fill=(k == 1)) %>%
    mutate(other=(a1 + a2) / 2) %>%
    e_allocate(e_rings[[k + 1]], "to", "b") %>%
    select(-other)
}

## ---- drawing E ----
e_all <- bind_rows(e_segments)

## flows: from a visible block through pass-through gaps to the next visible block, one smooth curve
e_flow_polygons <- e_all %>%
  filter(!is_pass(from) | seg == 1) %>%
  mutate(flow_id=row_number()) %>%
  pmap_dfr(function(...) {
    flow <- list(...)
    r_from <- e_radii[[flow$seg]][2]
    left <- c(flow$a1, flow$b1)
    right <- c(flow$a2, flow$b2)
    current <- flow
    while (is_pass(current$to)) {
      nxt <- e_all %>% filter(seg == current$seg + 1, from == current$to, site == current$site)
      if (nrow(nxt) == 0) break
      nxt <- as.list(nxt[1, ])
      left <- c(left, nxt$a1, nxt$b1)
      right <- c(right, nxt$a2, nxt$b2)
      current <- nxt
    }
    r_to <- e_radii[[current$seg + 1]][1]
    ## first and last position only; the shorter way around the circle
    left <- left[c(1, length(left))]
    right <- right[c(1, length(right))]
    shift <- (left[1] + right[1]) / 2 + ang_diff((left[1] + right[1]) / 2, (left[2] + right[2]) / 2) - (left[2] + right[2]) / 2
    left[2] <- left[2] + shift
    right[2] <- right[2] + shift
    t <- seq(0, 1, length.out=40)
    s <- 3 * t^2 - 2 * t^3
    r <- r_from + (r_to - r_from) * t
    bind_rows(
      to_xy(left[1] + (left[2] - left[1]) * s, r),
      arc_xy(left[2], right[2], r_to),
      to_xy(rev(right[1] + (right[2] - right[1]) * s), rev(r)),
      arc_xy(right[1], left[1], r_from)
    ) %>%
      mutate(id=paste("e", flow$flow_id), fill=site_colors[flow$site])
  })

e_blocks <- imap_dfr(e_rings, function(blocks, k) {
  blocks %>%
    filter(!is_pass(block)) %>%
    mutate(
      ring=k,
      fill=if (k == 1) site_colors[block] else e_block_colors[block],
      r_inner=e_radii[[k]][1],
      r_outer=e_radii[[k]][2]
    )
}) %>%
  mutate(id=paste("eb", row_number()))

e_block_polygons <- e_blocks %>%
  rowwise() %>%
  reframe(id, fill, block_poly(start, end, c(r_inner, r_outer)))

e_labels <- bind_rows(
  ## sites: name (+ number of events) inside wide blocks (along the circle), "name (n)" inside the ring
  ## next to narrow ones
  e_blocks %>%
    filter(ring == 1) %>%
    mutate(
      wide=end - start >= e_site_label_min,
      label=case_when(
        !e_site_label_count ~ block,
        wide ~ paste0(block, "\n", size),
        TRUE ~ paste0(block, " (", size, ")")
      ),
      ## narrow sites: label on the inner side of the ring, pointing to the centre
      r_text=if_else(wide, (r_inner + r_outer) / 2, r_inner - 0.012), radial=!wide, inward=!wide
    ) %>%
    select(-wide),
  ## rings 2-5: count inside wide blocks
  e_blocks %>%
    filter(ring %in% 2:5, end - start >= e_label_min[as.character(ring)]) %>%
    mutate(label=prettyNum(round(size), big.mark=","), r_text=(r_inner + r_outer) / 2, radial=FALSE)
) %>%
  mutate(
    mid=((start + end) / 2) %% 360,
    x=to_xy(mid, r_text)$x,
    y=to_xy(mid, r_text)$y,
    angle=if_else(radial, radial_angle(mid), tangential_angle(mid)),
    inward=coalesce(inward, FALSE),
    hjust=case_when(!radial ~ 0.5, inward ~ if_else(mid < 180, 1, 0), TRUE ~ if_else(mid < 180, 0, 1)),
    color=if_else(!radial & is_dark(fill), "white", "black"),
    size=if_else(ring == 1, 1.8, 1.6),
    fontface="plain"
  )

e_plot <- ggplot() +
  geom_polygon(data=e_flow_polygons, aes(x, y, group=id, fill=fill), alpha=e_flow_alpha, color=NA) +
  geom_polygon(data=e_block_polygons, aes(x, y, group=id, fill=fill), color="white", linewidth=0.15) +
  geom_text(
    data=e_labels,
    aes(x, y, label=label, angle=angle, hjust=hjust, color=color, size=size, fontface=fontface),
    lineheight=0.85
  ) +
  annotate(
    "text", 0, 0, size=2.2, lineheight=0.95,
    label=paste0(
      sum(ring1$size), " events\n",
      format(sum(e_sizes[[1]]$size), big.mark=","), " samples\n",
      format(nrow(chain_images), big.mark=","), " images"
    )
  ) +
  scale_fill_identity() +
  scale_color_identity() +
  scale_size_identity() +
  coord_equal(
    xlim=c(-1, 1) * (e_radii[[5]][2] + e_margin),
    ylim=c(-1, 1) * (e_radii[[5]][2] + e_margin)
  ) +
  theme_void() +
  theme(
    plot.background=element_rect(fill="white", color=NA),
    legend.position="none",
    legend.key.size=unit(3.5, "mm"),
    legend.text=element_text(size=7),
    legend.title=element_text(size=8, face="bold"),
    legend.box="vertical",
    legend.box.just="left",
    legend.justification="left",
    legend.spacing.y=unit(3, "mm")
  )

## ---- legend E: drawn as its own panel next to the circle ----
## per entry: colour box, label and the repository symbol(s) in an aligned column; below the blocks the
## repository key. Coordinates in inches (the panel is as high as the figure, 7 in).
e_fig_height <- 7
e_text_pt <- 7
e_title_pt <- 8
e_row_h <- 0.17          # height of one legend row (in)
e_block_gap <- 0.12      # space between the legend blocks (in)
e_symbol_gap <- 0.15     # distance between two repository symbols of one entry (in)

## width of texts in inches (measured on an off-screen device)
text_width_in <- function(x, size_pt, bold=FALSE) {
  if (length(x) == 0) return(0)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  vapply(x, function(s) {
    grid::convertWidth(
      grid::grobWidth(grid::textGrob(s, gp=grid::gpar(fontsize=size_pt, fontface=if (bold) "bold" else "plain"))),
      "inches", valueOnly=TRUE
    )
  }, numeric(1))
}

e_legend_rows <- imap_dfr(e_legend_blocks, function(b, i) {
  bind_rows(
    tibble(block=i, kind="title", label=b$title),
    b$pal %>% transmute(block=i, kind="entry", label, color, repository)
  )
})
e_repositories <- repository_palette %>%
  filter(repository %in% unlist(str_split(na.omit(e_legend_rows$repository), "\\s*;\\s*")))
e_legend_rows <- bind_rows(
  e_legend_rows,
  if (nrow(e_repositories) > 0) bind_rows(
    tibble(block=length(e_legend_blocks) + 1, kind="title", label=repository_legend_title),
    e_repositories %>% transmute(block=length(e_legend_blocks) + 1, kind="repository", label, repository, shape, color)
  )
) %>%
  mutate(
    row=row_number(),
    ## y from the top: one row per line, a gap before every block but the first
    y_top=(row - 1) * e_row_h + (block - 1) * e_block_gap
  )

x_box <- c(0, 0.13)
x_label <- 0.2
label_w <- max(text_width_in(e_legend_rows$label[e_legend_rows$kind == "entry"], e_text_pt), 0)
x_symbol <- x_label + label_w * 1.08 + 0.15   # measured widths are a bit smaller than in the png
max_symbols <- max(c(0, lengths(str_split(na.omit(e_legend_rows$repository[e_legend_rows$kind == "entry"]), ";"))))
e_legend_width <- max(
  x_symbol + max(max_symbols - 1, 0) * e_symbol_gap + 0.15,
  x_label + max(text_width_in(e_legend_rows$label[e_legend_rows$kind == "title"], e_title_pt, bold=TRUE), 0) + 0.05,
  x_label + max(text_width_in(e_legend_rows$label[e_legend_rows$kind == "repository"], e_text_pt), 0) + 0.1
)
## vertically centred
legend_h <- max(e_legend_rows$y_top) + e_row_h
e_legend_rows <- e_legend_rows %>% mutate(y=(e_fig_height + legend_h) / 2 - y_top - e_row_h / 2)

legend_symbols <- bind_rows(
  ## entries: symbols in the repository column
  e_legend_rows %>%
    filter(kind == "entry", !is.na(repository)) %>%
    select(y, repository_list=repository) %>%
    mutate(repository=str_split(repository_list, "\\s*;\\s*")) %>%
    unnest(repository) %>%
    group_by(y) %>%
    mutate(x=x_symbol + (row_number() - 1) * e_symbol_gap) %>%
    ungroup() %>%
    inner_join(repository_palette %>% select(repository, shape, color), by="repository"),
  ## repository key: symbol in the place of the colour box
  e_legend_rows %>% filter(kind == "repository") %>% transmute(y, repository, x=mean(x_box), shape, color)
)
unknown_repositories <- setdiff(
  unlist(str_split(na.omit(e_legend_rows$repository[e_legend_rows$kind == "entry"]), "\\s*;\\s*")),
  repository_palette$repository
)
if (length(unknown_repositories) > 0) warning("repositories not in repository_palette: ", paste(unknown_repositories, collapse=", "))

e_legend_plot <- ggplot() +
  geom_rect(
    data=filter(e_legend_rows, kind == "entry"),
    aes(xmin=x_box[1], xmax=x_box[2], ymin=y - e_row_h * 0.36, ymax=y + e_row_h * 0.36, fill=color)
  ) +
  geom_text(
    data=filter(e_legend_rows, kind == "title"),
    aes(x=x_box[1], y=y, label=label), hjust=0, size=e_title_pt / .pt, fontface="bold"
  ) +
  geom_text(
    data=filter(e_legend_rows, kind != "title"),
    aes(x=x_label, y=y, label=label), hjust=0, size=e_text_pt / .pt
  ) +
  geom_point(data=legend_symbols, aes(x, y, shape=shape, fill=color), color="white", size=2.4, stroke=0.3) +
  scale_fill_identity() +
  scale_shape_identity() +
  coord_cartesian(xlim=c(0, e_legend_width), ylim=c(0, e_fig_height), expand=FALSE) +
  theme_void() +
  theme(plot.margin=margin(0, 0, 0, 0), plot.background=element_rect(fill="white", color=NA))

if (e_legend_position != "none" && length(e_legend_blocks) > 0) {
  e_width <- e_fig_height + e_legend_width + 0.1
  e_figure <- patchwork::wrap_plots(e_plot, e_legend_plot, widths=c(e_fig_height, e_legend_width + 0.1))
} else {
  e_width <- e_fig_height
  e_figure <- e_plot
}

ggsave(file.path(plot_dir, "biobank_overview_radial_chain.png"), e_figure, width=e_width, height=e_fig_height, dpi=400, bg="white")
ggsave_pdf(file.path(plot_dir, "biobank_overview_radial_chain.pdf"), e_figure, width=e_width, height=e_fig_height)
