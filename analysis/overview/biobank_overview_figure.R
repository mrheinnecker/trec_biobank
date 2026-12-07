## Biobank overview figure: radial chain split by site.
## Input: a snapshot of the main_data_connections sheet, downloaded with download_sheet_snapshot.R
## (<overview_root>/input/<timestamp>/<tab>.tsv, default the newest).
## Every run writes into a new folder <overview_root>/runs/<YYYYmmdd_HHMMSS>/ with the plot, a copy of
## this script (to compare the settings of two runs), run_info.txt (input snapshot, git commit) and
## unlinked_rows.tsv (rows left out because their parent is not in the tables).

library(tidyverse)

## =================================================================================================
## ---- COLOURS AND LEGEND LABELS: edit here -------------------------------------------------------
## =================================================================================================
## Everything you see in the figure (colours, legend texts, titles, site names) is set in this section.
## Columns: key = name in the data (do not change), color = fill colour, label = text in the legend
## (NA = left out of the legend). The legend lists the entries in row order; two entries with the same
## colour share one legend entry.

## -- sites: code = name written in the site ring; colour of the site ring and of the flows coming out
## of a site; lat / lon = approximate position of the site, used by site_order "geographic"
## site_order (order around the circle, clockwise from 12:00):
##   "geographic":    by compass direction as seen from site_order_centre (north at the top, east right)
##   "chronological": in the order the sites were sampled
##   "palette":       row order of site_palette (now: the geographic order with Bilbao moved between
##                    Vigo and Roscoff, i.e. along the coast)
site_order <- "palette"
site_order_centre <- c(lat=48.5, lon=6)   # centre of the "map" (eastern France / SW Germany)
site_palette <- tribble(
  ~key,           ~code, ~color,    ~label, ~lat,  ~lon,
  ## North Sea / Baltic
  "Kristineberg", "KRI", "#4F8F80", NA,     58.25,  11.44,
  "Tallinn",      "TAL", "#2F6B5E", NA,     59.44,  24.75,
  ## Mediterranean (east to west)
  "Athens",       "ATH", "#9E3D22", NA,     37.94,  23.65,
  "Naples",       "NAP", "#C0582D", NA,     40.85,  14.27,
  "Villefranche", "VSM", "#D9822B", NA,     43.70,   7.31,
  "Barcelona",    "BAR", "#E3B23C", NA,     41.39,   2.17,
  ## NE Atlantic (south to north)
  "Porto",        "POR", "#93B8D8", NA,     41.15,  -8.61,
  "Vigo",         "VIG", "#6C9BC2", NA,     42.24,  -8.72,
  "Bilbao",       "BIL", "#4A7BA7", NA,     43.26,  -2.93,
  "Roscoff",      "ROS", "#2E5A87", NA,     48.73,  -3.98,
  ## North Atlantic
  "Reykjavik",    "REY", "#8A9BA8", NA,     64.15, -21.94
)
## site names as written in the sheet (1_samplings, Country) -> name in the figure, e.g.
## c(Reykjavik="Iceland"); a new name also needs a row in site_palette. Empty = names as in the sheet.
site_rename <- c()

## -- blocks of rings 2-5: colour, legend text, legend block (ring) and repository symbol(s)
## (repository: several separated by ";", NA = no symbol; symbols in repository_palette below)
radial_chain_palette <- tribble(
  ~ring, ~key,                   ~color,    ~label,                 ~repository,
  2,     "HPF",                  "#5585B5", "HPF carrier",                  "BioSamples",
  2,     "cryo PF",              "#79C2D0", "PF / WM", "BioSamples",   # PF + WM (sample_groups)
  2,     "MetaB",                "#044A42", "snap-frozen PC-membrane",        "BioSamples",
  2,     "Chem fix",             "#BBE4E9", "chemically fixed",     "BioSamples",   # PFA/GA + ethanol (sample_groups)
  3,     "Epon",                 "gray30", "Epon",                 NA,             # repository still open
  3,     "Lowicryl",             "gray70", "Lowicryl",             NA,
  4,     "V4V5 rDNA sequencing", "#FF9898", "V4V5 rDNA sequencing", "ENA",
  4,     "HiTT",                 "#971549", "HiTT (X-ray)",         "BioImageArchive",
  4,     "resin LM",             "#CF455C", "resin LM",             "BioImageArchive",
  4,     "cryo LM",              "#470031", "cryo LM",              "BioImageArchive",
  5,     "TEM",                  "#CF56A1", "TEM",                  "BioImageArchive",
  5,     "SEM",                  "#511E7B", "SEM",                  "BioImageArchive",
  5,     "ExM",                  "#FCB2BF", "ExM",                  "BioImageArchive"
)

## -- sample types drawn together as one ring-2 block: c(<sample type>="<block key above>")
sample_groups <- c(EtOH="Chem fix", `cryo WM`="cryo PF")

## -- legend titles: one legend block per ring (key = ring number)
radial_chain_ring_titles <- c(
  `2`="specimen (ring 2)",
  `3`="resin blocks (ring 3)",
  `4`="overview scan/dataset (ring 4)",
  `5`="high-res imaging (ring 5)"
)

## -- repositories: symbol (filled point shape: 21 circle, 22 square, 23 diamond, 24 triangle up,
## 25 triangle down), colour and text in the repository key (listed in row order)
repository_palette <- tribble(
  ~repository,       ~shape, ~color,    ~label,
  "BioSamples",      21,     "#4D4D4D", "BioSamples",
  "ENA",             24,     "#E69F00", "ENA",
  "BioImageArchive", 22,     "#0072B2", "BioImageArchive"
)
repository_legend_title <- "repository"

## -- legend options
radial_chain_legend_position <- "right"   # "right" (next to the circle), "bottom" (below it, blocks side by side) or "none"
radial_chain_legend_sites <- FALSE        # list the sites as a first legend block (with this title)
radial_chain_sites_title <- "site"
e_legend_totals <- TRUE                   # total number per entry next to the legend labels

## -- centre of the circle: totals (events, samples, images, sequencing datasets) or empty
e_centre_totals <- FALSE

## =================================================================================================
## ---- end of the edit section ----------------------------------------------------------------------
## =================================================================================================

## ---- run folder ----
## data locations: analysis/paths.R (<data_root>/analysis/overview)
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
  dir <- if (is.na(f)) file.path(if (.Platform$OS.type == "windows") "C:/repos" else "/mnt/c/repos", "trec_biobank/analysis/overview") else dirname(normalizePath(f))
  source(file.path(dir, "..", "paths.R"), local=globalenv())
})
overview_root <- trec_paths$overview

## input snapshot to use (folder name in <overview_root>/input); NA = the newest
## (env OVERVIEW_INPUT_SNAPSHOT, set by analysis/launcher.sh, overrides this)
input_snapshot <- NA
if (Sys.getenv("OVERVIEW_INPUT_SNAPSHOT") != "") input_snapshot <- Sys.getenv("OVERVIEW_INPUT_SNAPSHOT")
in_dir <- if (is.na(input_snapshot)) {
  sort(list.dirs(file.path(overview_root, "input"), recursive=FALSE), decreasing=TRUE)[1]
} else {
  file.path(overview_root, "input", input_snapshot)
}
if (is.na(in_dir) || !file.exists(file.path(in_dir, "1_samplings.tsv"))) {
  stop("No input snapshot with 1_samplings.tsv found (run download_sheet_snapshot.R first): ", in_dir)
}

## optional note appended to the run folder name, e.g. "new_colours" -> 20261118_170000_new_colours
## (env OVERVIEW_RUN_NOTE overrides this)
run_note <- ""
if (Sys.getenv("OVERVIEW_RUN_NOTE") != "") run_note <- Sys.getenv("OVERVIEW_RUN_NOTE")
plot_dir <- file.path(overview_root, "runs", paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), if (nzchar(run_note)) paste0("_", run_note)))
dir.create(plot_dir, recursive=TRUE)
message("Input: ", in_dir, "\nOutput: ", plot_dir)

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
  paste("input snapshot:", in_dir),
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


## ---- optional: alternative colour schemes (for trying out colours, not needed otherwise) ----------
## One column per scheme; a scheme replaces the colours of the edit section at the top for the keys it
## lists. colour_scheme / site_colour_scheme = scheme used for the figure ("default" = the colours at
## the top; env OVERVIEW_COLOUR_SCHEME / OVERVIEW_SITE_SCHEME override them).
## *_previews: schemes that are additionally drawn into the run folder to compare them (all
## combinations, biobank_overview_radial_chain_<block scheme>__sites_<site scheme>.png; character(0) =
## no previews).
##   rings:     one colour family per ring: samples blue, blocks red, scans orange-yellow, images green
##   rings_alt: samples teal-green, blocks purple, scans pink, images blue
##   pastel:    samples blue, blocks magenta, scans green, images red
##   lineage:   one family per sample line, dark (sample) to light (images) (= the colours at the top)
##   geo / geo_pastel / geo_muted: sites grouped by sea (geo_muted = the site colours at the top)
colour_scheme <- "default"
if (Sys.getenv("OVERVIEW_COLOUR_SCHEME") != "") colour_scheme <- Sys.getenv("OVERVIEW_COLOUR_SCHEME")
colour_scheme_previews <- character(0)
colour_schemes <- tribble(
  ~key,                   ~rings,    ~rings_alt, ~pastel,   ~lineage,
  "HPF",                  "#156b8a", "#1c7873",  "#5585B5", "#08306B",
  "cryo PF",              "#1887ab", "#27958f",  "#53A8B6", "#1c7873",
  "cryo WM",              "#5d9db9", "#4eaaa6",  "#79C2D0", "#4eaaa6",
  "MetaB",                "#3f5d82", "#237f5d",  "#769FCD", "#237f5d",
  "Chem fix",             "#4f73a1", "#359d73",  "#878ECD", "#704776",
  "EtOH",                 "#728fb4", "#6fb293",  "#B9BBDF", "#f0be39",
  "Epon",                 "#ac1917", "#704776",  "#8B2F97", "#2171B5",
  "Lowicryl",             "#e54a50", "#926ca0",  "#CF56A1", "#4292C6",
  "V4V5 rDNA sequencing", "#c0982b", "#aa3653",  "#3B5F41", "#93ae55",
  "HiTT",                 "#b75420", "#a15284",  "#66A96B", "#6BAED6",
  "resin LM",             "#e46828", "#c867a5",  "#709053", "#9ECAE1",
  "cryo LM",              "#ea8553", "#d386b7",  "#98E19A", "#6fb293",
  "TEM",                  "#237f5d", "#156b8a",  "#971549", "#C6DBEF",
  "SEM",                  "#768b45", "#1887ab",  "#CF455C", "#8c5792",
  "ExM",                  "#27958f", "#5d9db9",  "#FF9898", "#b881b1"
)
site_colour_scheme <- "default"
if (Sys.getenv("OVERVIEW_SITE_SCHEME") != "") site_colour_scheme <- Sys.getenv("OVERVIEW_SITE_SCHEME")
site_scheme_previews <- character(0)
site_colour_schemes <- tribble(
  ~key,           ~geo,      ~geo_pastel, ~geo_muted,
  "Villefranche", "#e46828", "#CF455C",   "#D9822B",
  "Barcelona",    "#f0be39", "#FF9898",   "#E3B23C",
  "Naples",       "#d70e17", "#971549",   "#C0582D",
  "Athens",       "#ac1917", "#8B2F97",   "#9E3D22",
  "Roscoff",      "#3f5d82", "#5585B5",   "#2E5A87",
  "Bilbao",       "#4f73a1", "#769FCD",   "#4A7BA7",
  "Vigo",         "#156b8a", "#53A8B6",   "#6C9BC2",
  "Porto",        "#5d9db9", "#79C2D0",   "#93B8D8",
  "Kristineberg", "#359d73", "#66A96B",   "#4F8F80",
  "Tallinn",      "#237f5d", "#3B5F41",   "#2F6B5E",
  "Reykjavik",    "#704776", "#52616B",   "#8A9BA8"
)

palette_colors <- function(pal) deframe(select(pal, key, color))

site_colors <- palette_colors(site_palette)
site_levels <- names(site_colors)

## ---- input tables ------------------------------------------------------------------------------
## Tabs of the snapshot (one tsv per tab; CHECK is not used):
##   1_samplings                         sampling events (event_id, site = Country)
##   2_hpf, 2_pf_wm, 2_metab, 2_cf, 2_etoh   raw samples (sample_id -> event_id)
##   3_epon, 3_lowicryl                  resin blocks (block_id -> HPF sample_id)
##   4_hitt (block_id -> epon / lowicryl block_id), 4_resin_lm (block_id -> block_id),
##   4_cryo_lm (sample_id -> PF / WM sample_id or HPF sample_name), 4_seq (Samples -> MetaB sample_id)
##   5_tem (block_id -> non_remounted_block_id of the blocks), 5_sem / 5_exm (sample_id -> chem fix
##   sample_id)
## Every row is one sample / block / image, except 4_seq: the forward and reverse read files of a run
## (ERR..._1 / _2) are one sequencing dataset.
## Rows with a cell "trashed" or "missing" are left out; rows whose parent is not in the tables are left
## out too (with everything below them) and listed in unlinked_rows.tsv of the run folder.

drop_markers <- c("trashed", "missing")
## block name of the sequencing datasets (key in radial_chain_palette)
seq_block <- "V4V5 rDNA sequencing"

read_tab <- function(tab) {
  t <- read_tsv(file.path(in_dir, paste0(tab, ".tsv")), col_types=cols(.default=col_character()),
                name_repair="unique_quiet", show_col_types=FALSE)
  bad <- apply(t, 1, function(x) any(tolower(str_trim(x)) %in% drop_markers, na.rm=TRUE))
  if (any(bad)) message(sprintf("%-12s %4d rows trashed / missing left out", tab, sum(bad)))
  t[!bad, ]
}

## rows whose key is not among the parent keys are left out and collected in `unlinked`
unlinked <- list()
keep_linked <- function(child, key, parent_keys, label, id=key) {
  ok <- !is.na(child[[key]]) & child[[key]] %in% parent_keys
  if (any(!ok)) {
    message(sprintf("%-12s %4d of %4d rows without parent left out", label, sum(!ok), length(ok)))
    unlinked[[length(unlinked) + 1]] <<- tibble(table=label, id=child[[id]][!ok], parent_key=child[[key]][!ok])
  }
  child[ok, ]
}

## events (ring 1)
## date of an event from its id (event_2023-03-27T..., Vigo_central_2025-07-08_..., VSM_20200914_MD)
event_date <- function(id) {
  coalesce(
    as.Date(str_extract(id, "\\d{4}-\\d{2}-\\d{2}")),
    as.Date(str_extract(id, "(?<!\\d)(19|20)\\d{6}(?!\\d)"), format="%Y%m%d")
  )
}
events <- read_tab("1_samplings") %>%
  filter(!is.na(event_id)) %>%
  transmute(event_id, site=if (length(site_rename)) recode(Country, !!!site_rename) else Country, date=event_date(event_id))
if (any(is.na(events$date))) warning("events without a date in the id: ", paste(events$event_id[is.na(events$date)], collapse=", "))
unknown_sites <- setdiff(events$site, site_levels)
if (length(unknown_sites) > 0) warning("sites not in site_palette (left out): ", paste(unknown_sites, collapse=", "))
events <- filter(events, site %in% site_levels)
if (site_order == "chronological") {
  first_date <- events %>% group_by(site) %>% summarise(first=min(date, na.rm=TRUE), .groups="drop")
  site_levels <- first_date$site[order(first_date$first)]
} else if (site_order == "geographic") {
  ## compass bearing from the centre (flat map, longitude scaled by cos(latitude)), clockwise from north
  bearing <- site_palette %>%
    mutate(deg=(atan2((lon - site_order_centre[["lon"]]) * cos(site_order_centre[["lat"]] * pi / 180),
                      lat - site_order_centre[["lat"]]) * 180 / pi) %% 360)
  site_levels <- intersect(bearing$key[order(bearing$deg)], site_levels)
}
message("site order: ", paste(site_levels, collapse=", "))

## raw samples (ring 2): uid = one per row; alt_id = second name the layers below may use
## (HPF: sample_name, used by cryo LM; chem fix: barcode)
samples <- bind_rows(
  read_tab("2_hpf") %>% transmute(sample_type="HPF", sample_id, alt_id=sample_name, event_id) %>%
    keep_linked("event_id", events$event_id, "2_hpf", "sample_id"),
  read_tab("2_pf_wm") %>% transmute(sample_type, sample_id, event_id) %>%
    keep_linked("event_id", events$event_id, "2_pf_wm", "sample_id"),
  read_tab("2_metab") %>% transmute(sample_type="MetaB", sample_id, event_id) %>%
    keep_linked("event_id", events$event_id, "2_metab", "sample_id"),
  read_tab("2_cf") %>% transmute(sample_type="Chem fix", sample_id, alt_id=barcode, event_id) %>%
    keep_linked("event_id", events$event_id, "2_cf", "sample_id"),
  read_tab("2_etoh") %>% transmute(sample_type="EtOH", sample_id, event_id) %>%
    keep_linked("event_id", events$event_id, "2_etoh", "sample_id")
) %>%
  left_join(events, by="event_id") %>%
  mutate(uid=row_number())

## sample_id / alt_id -> sample (first row of a name that occurs twice)
sample_lookup <- function(types) {
  s <- filter(samples, sample_type %in% types)
  bind_rows(transmute(s, key=sample_id, uid), transmute(s, key=alt_id, uid)) %>%
    filter(!is.na(key)) %>%
    distinct(key, .keep_all=TRUE)
}
with_sample <- function(child, key, types, label, id=key) {
  lk <- sample_lookup(types)
  child %>%
    keep_linked(key, lk$key, label, id) %>%
    ## own columns with these names (e.g. site in 4_cryo_lm) are replaced by the sample's
    select(-any_of(c("uid", "site", "sample_type"))) %>%
    left_join(lk, by=setNames("key", key)) %>%
    left_join(samples %>% select(uid, site, sample_type), by="uid")
}

## resin blocks (ring 3): key of a block = non_remounted_block_id (the pieces _P1, _P2 ... of a
## remounted block count as one block)
blocks <- bind_rows(
  read_tab("3_epon") %>% transmute(resin="Epon", block_id, block_key=coalesce(non_remounted_block_id, block_id), sample_id),
  read_tab("3_lowicryl") %>% transmute(resin="Lowicryl", block_id, block_key=block_id, sample_id)
) %>%
  with_sample("sample_id", "HPF", "3_blocks", "block_id")

## images / datasets (rings 4 and 5): site, imaging, key (sample uid or block_key), resin
block_cols <- blocks %>% distinct(block_id, .keep_all=TRUE) %>% select(block_id, block_key, resin, uid, site)
hitt <- read_tab("4_hitt") %>%
  keep_linked("block_id", blocks$block_id, "4_hitt") %>%
  left_join(block_cols, by="block_id") %>%
  transmute(site, imaging="HiTT", key=block_key, resin)
resin_lm <- read_tab("4_resin_lm") %>%
  keep_linked("block_id", blocks$block_id, "4_resin_lm") %>%
  left_join(block_cols, by="block_id") %>%
  transmute(site, imaging="resin LM", key=block_key, resin)
tem <- read_tab("5_tem") %>%
  keep_linked("block_id", blocks$block_key, "5_tem", "path") %>%
  left_join(block_cols %>% distinct(block_key, .keep_all=TRUE) %>% select(-block_id), by=c("block_id"="block_key")) %>%
  transmute(site, imaging="TEM", key=block_id, resin)
cryo_lm <- read_tab("4_cryo_lm") %>%
  with_sample("sample_id", c("HPF", "cryo PF", "cryo WM"), "4_cryo_lm", "path") %>%
  transmute(site, imaging="cryo LM", key=as.character(uid), parent=sample_type)
seq_runs <- read_tab("4_seq") %>%
  transmute(run=str_extract(Name, "^[^_.]+"), sample_id=str_extract(Samples, "SAMEA[0-9]+")) %>%
  distinct(run, .keep_all=TRUE) %>%
  with_sample("sample_id", "MetaB", "4_seq", "run") %>%
  transmute(site, imaging=seq_block, key=as.character(uid))
sem <- read_tab("5_sem") %>%
  with_sample("sample_id", "Chem fix", "5_sem", "file") %>%
  transmute(site, imaging="SEM", key=as.character(uid))
exm <- read_tab("5_exm") %>%
  with_sample("sample_id", "Chem fix", "5_exm", "image_id") %>%
  transmute(site, imaging="ExM", key=as.character(uid))

unlinked <- bind_rows(unlinked)

## sites sized by sampling events
ring1_nodes <- events %>%
  count(site, name="size") %>%
  mutate(site=factor(site, levels=site_levels)) %>%
  arrange(site)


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
## ring 2: raw samples per type (samples)
## ring 3: resin blocks, Epon / Lowicryl (blocks; remounted pieces count as one block)
## ring 4: imaging of the physical sample (HiTT, resin LM, cryo LM) and the sequencing datasets
## ring 5: "cells": TEM, SEM and ExM (images)
## Paths that skip a ring (PF -> cryo LM, MetaB -> sequencing, chem fix -> SEM / ExM, resin block -> TEM
## without HiTT) run through an invisible pass-through block of that ring, drawn as one continuous flow.
## TEM comes from HiTT when the same block (block_key) has HiTT scans.
## Widths: w_from in the unit of the ring the flow starts in, w_to in the unit of the ring it ends in.

pass_prefix <- "pass:"
is_pass <- function(x) str_starts(x, fixed(pass_prefix))
pass <- function(x) paste(pass_prefix, x)

## per site (and resin): distinct keys (samples / blocks) and rows (images / datasets);
## "{resin}" in from / to is replaced by the resin type
per_site <- function(rows, from, to, w_from, w_to) {
  if (!"resin" %in% names(rows)) rows$resin <- NA_character_
  rows %>%
    group_by(site, resin) %>%
    summarise(n_keys=n_distinct(key), n_img=n(), .groups="drop") %>%
    transmute(
      site,
      from=str_replace(from, fixed("{resin}"), coalesce(resin, "")),
      to=str_replace(to, fixed("{resin}"), coalesce(resin, "")),
      w_from={{ w_from }},
      w_to={{ w_to }}
    )
}

hitt_blocks <- unique(hitt$key)
tem_from_hitt <- filter(tem, key %in% hitt_blocks)
tem_direct <- filter(tem, !key %in% hitt_blocks)
cryo_of <- function(type) filter(cryo_lm, parent == type)
pass_tem <- pass("TEM {resin}")

## segments between ring k and k + 1
segments_site <- list(
  `1`=samples %>% count(site, sample_type, name="n") %>% transmute(site, from=site, to=sample_type, w_from=n, w_to=n),
  `2`=bind_rows(
    ## HPF samples -> resin blocks
    blocks %>% group_by(site, resin) %>%
      summarise(w_from=n_distinct(uid), w_to=n_distinct(block_key), .groups="drop") %>%
      transmute(site, from="HPF", to=resin, w_from, w_to),
    ## HPF carriers kept in cryo, PF and WM grids -> cryo LM
    per_site(cryo_of("HPF"), "HPF", pass("HPF cryo"), n_keys, n_keys),
    per_site(cryo_of("cryo PF"), "cryo PF", pass("cryo PF"), n_keys, n_keys),
    per_site(cryo_of("cryo WM"), "cryo WM", pass("cryo WM"), n_keys, n_keys),
    per_site(seq_runs, "MetaB", pass("MetaB"), n_keys, n_keys),
    per_site(sem, "Chem fix", pass("Chem fix"), n_keys, n_keys),
    per_site(exm, "Chem fix", pass("Chem fix ExM"), n_keys, n_keys)
  ),
  `3`=bind_rows(
    per_site(hitt, "{resin}", "HiTT", n_keys, n_img),
    per_site(resin_lm, "{resin}", "resin LM", n_keys, n_img),
    per_site(tem_direct, "{resin}", pass_tem, n_keys, n_img),
    per_site(cryo_of("HPF"), pass("HPF cryo"), "cryo LM", n_keys, n_img),
    per_site(cryo_of("cryo PF"), pass("cryo PF"), "cryo LM", n_keys, n_img),
    per_site(cryo_of("cryo WM"), pass("cryo WM"), "cryo LM", n_keys, n_img),
    per_site(seq_runs, pass("MetaB"), seq_block, n_keys, n_img),
    per_site(sem, pass("Chem fix"), pass("SEM"), n_keys, n_img),
    per_site(exm, pass("Chem fix ExM"), pass("ExM"), n_keys, n_img)
  ),
  `4`=bind_rows(
    ## HiTT scans of the blocks with TEM -> their TEM images
    hitt %>% filter(key %in% tem_from_hitt$key) %>% count(site, name="w_from") %>%
      inner_join(tem_from_hitt %>% count(site, name="w_to"), by="site") %>%
      transmute(site, from="HiTT", to="TEM", w_from, w_to),
    per_site(tem_direct, pass_tem, "TEM", n_img, n_img),
    per_site(sem, pass("SEM"), "SEM", n_img, n_img),
    per_site(exm, pass("ExM"), "ExM", n_img, n_img)
  )
) %>%
  ## grouped sample types (sample_groups) drawn as one block
  map(~.x %>%
    mutate(across(c(from, to), ~if_else(.x %in% names(sample_groups), unname(sample_groups[.x]), .x))) %>%
    group_by(site, from, to) %>%
    summarise(w_from=sum(w_from), w_to=sum(w_to), .groups="drop")) %>%
  imap(~mutate(.x, seg=as.integer(.y), w_from=as.numeric(w_from), w_to=as.numeric(w_to))) %>%
  map(~filter(.x, w_from > 0, w_to > 0))

## totals for the centre of the figure
n_images <- nrow(hitt) + nrow(resin_lm) + nrow(cryo_lm) + nrow(tem) + nrow(sem) + nrow(exm)
n_seq <- nrow(seq_runs)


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
## order of the sample types inside a site (NULL: by source position)
e_ring2_order <- c("MetaB", "HPF", "cryo PF", "Chem fix")
e_flow_alpha <- 0.5
e_label_min <- c(`2`=4, `3`=4, `4`=4, `5`=4)  # rings 2-5: count inside blocks at least this wide (degrees)
e_site_label_min <- 20                 # ring 1: sites narrower than this (degrees) get a smaller site label
e_site_label_flip <- c("ATH", "VIG")   # ring 1: site labels (codes) turned by 180 degrees
e_site_label_count <- TRUE             # ring 1: show the number of events under the site name
e_margin <- 0.04                       # space around the outer ring (no labels outside any more)
e_legend_position <- radial_chain_legend_position
if (Sys.getenv("OVERVIEW_LEGEND_POSITION") != "") e_legend_position <- Sys.getenv("OVERVIEW_LEGEND_POSITION")
stopifnot(e_legend_position %in% c("right", "bottom", "none"))
## colours, legend labels: edit section at the top
## palette of a scheme: the color column replaced by the scheme's column
scheme_palette <- function(scheme) {
  if (scheme == "default") return(radial_chain_palette)
  if (!scheme %in% names(colour_schemes)) stop("colour scheme not in colour_schemes: ", scheme)
  radial_chain_palette %>%
    left_join(colour_schemes %>% select(key, scheme_color=all_of(scheme)), by="key") %>%
    mutate(color=coalesce(scheme_color, color)) %>%
    select(-scheme_color)
}
## legend blocks: list of (title, entries with color + label), sites first if wanted, then ring 2-5
## site palette of a scheme: the color column of site_palette replaced by the scheme's column
site_scheme_palette <- function(scheme) {
  if (scheme == "default") return(site_palette)
  if (!scheme %in% names(site_colour_schemes)) stop("site colour scheme not in site_colour_schemes: ", scheme)
  site_palette %>%
    left_join(site_colour_schemes %>% select(key, scheme_color=all_of(scheme)), by="key") %>%
    mutate(color=coalesce(scheme_color, color)) %>%
    select(-scheme_color)
}
legend_blocks_of <- function(pal, site_pal=site_palette) {
  c(
    if (radial_chain_legend_sites) list(list(title=radial_chain_sites_title, pal=site_pal)),
    map(names(radial_chain_ring_titles), function(r) {
      list(title=radial_chain_ring_titles[[r]], pal=filter(pal, ring == as.numeric(r)))
    })
  ) %>%
    map(function(b) {
      b$pal <- b$pal %>% filter(!is.na(label))
      ## total per legend entry (rings 2-5: sum of the block sizes over all sites; entries with the
      ## same colour summed), shown as a number column in the legend when e_legend_totals is TRUE
      b$pal$n <- if ("key" %in% names(b$pal)) {
        e_totals$n[match(b$pal$key, e_totals$key)]
      } else NA_real_
      b$pal <- b$pal %>%
        group_by(color) %>% mutate(n=if (all(is.na(n))) NA_real_ else sum(n, na.rm=TRUE)) %>% ungroup() %>%
        distinct(color, .keep_all=TRUE)
      if (!"repository" %in% names(b$pal)) b$pal$repository <- NA_character_
      b
    }) %>%
    keep(~nrow(.x$pal) > 0)
}

## ---- layout E ----
e_segments <- map(segments_site, ~mutate(filter(.x, site %in% site_levels), site=as.character(site)))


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

## totals per block (key) for the legend
e_totals <- bind_rows(e_rings[-1]) %>%
  filter(!is_pass(block)) %>%
  group_by(key=block) %>%
  summarise(n=sum(size), .groups="drop")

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
      mutate(id=paste("e", flow$flow_id), site=flow$site)
  })

## blocks, labels and legend in the colours of one scheme, saved as <file_stem>.png / .pdf
draw_e <- function(e_block_colors, e_legend_blocks, file_stem, site_colors) {
e_flow_polygons <- mutate(e_flow_polygons, fill=site_colors[site])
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
  ## sites: code (+ number of events) inside the site block, along the circle (smaller in narrow blocks)
  e_blocks %>%
    filter(ring == 1) %>%
    mutate(
      wide=end - start >= e_site_label_min,
      code=coalesce(site_palette$code[match(block, site_palette$key)], block),
      label=case_when(
        !e_site_label_count ~ code,
        TRUE ~ paste0(code, "\n", size)
      ),
      r_text=(r_inner + r_outer) / 2,
      radial=FALSE, narrow=!wide, flip=code %in% e_site_label_flip
    ) %>%
    select(-wide, -code),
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
    angle=if_else(coalesce(flip, FALSE), angle + 180, angle),
    hjust=case_when(!radial ~ 0.5, TRUE ~ if_else(mid < 180, 0, 1)),
    color=if_else(!radial & is_dark(fill), "white", "black"),
    size=case_when(ring == 1 & coalesce(narrow, FALSE) ~ 1.5, ring == 1 ~ 1.8, TRUE ~ 1.6),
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
  {if (e_centre_totals) annotate(
    "text", 0, 0, size=2.2, lineheight=0.95,
    label=paste0(
      sum(ring1$size), " events\n",
      format(sum(e_sizes[[1]]$size), big.mark=","), " samples\n",
      format(n_images, big.mark=","), " images\n",
      format(n_seq, big.mark=","), " sequencing datasets"
    )
  )} +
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

## ---- legend E: drawn as its own panel next to (right) or below (bottom) the circle ----
## per entry: colour box, label and the repository symbol(s) in an aligned column; after the blocks the
## repository key. Coordinates in inches. right: all blocks in one column, panel as high as the figure;
## bottom: one column per block, side by side (wrapped into a new line when wider than the figure).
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

e_col_gap <- 0.3          # bottom: space between two legend columns (in)
e_line_gap <- 0.15        # bottom: space between two lines of legend columns (in)
e_bottom_pad <- 0.1       # bottom: space above and below the legend (in)

e_legend_rows <- imap_dfr(e_legend_blocks, function(b, i) {
  bind_rows(
    tibble(block=i, kind="title", label=b$title),
    b$pal %>% transmute(block=i, kind="entry", label, color, repository, n)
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
    ## totals: right-aligned number column between the labels and the repository symbols
    n_label=if_else(kind == "entry" & !is.na(n) & e_legend_totals, prettyNum(round(n), big.mark=","), NA_character_),
    ## legend column: right = one column for all blocks, bottom = one column per block
    col=if (e_legend_position == "bottom") block else 1L
  ) %>%
  group_by(col) %>%
  mutate(
    ## y from the top of the column: one row per line, a gap before every block but the first
    y_top=(row_number() - 1) * e_row_h + (block - min(block)) * e_block_gap
  ) %>%
  ungroup()

x_box <- c(0, 0.13)
x_label <- 0.2
## widths of the columns (labels, totals and symbols aligned within a column)
e_cols <- e_legend_rows %>%
  group_by(col) %>%
  summarise(
    label_w=max(c(0, text_width_in(label[kind == "entry"], e_text_pt))),
    count_w=max(c(0, text_width_in(na.omit(n_label), e_text_pt))),
    title_w=max(c(0, text_width_in(label[kind == "title"], e_title_pt, bold=TRUE))),
    repo_w=max(c(0, text_width_in(label[kind == "repository"], e_text_pt))),
    max_symbols=max(c(0, lengths(str_split(na.omit(repository[kind == "entry"]), ";")))),
    height=max(y_top) + e_row_h,
    .groups="drop"
  ) %>%
  mutate(
    x_count=x_label + label_w * 1.08 + if_else(count_w > 0, 0.15 + count_w * 1.08, 0),
    x_symbol=x_count + 0.15,   # measured widths are a bit smaller than in the png
    width=pmax(
      if_else(max_symbols > 0, x_symbol + pmax(max_symbols - 1, 0) * e_symbol_gap + 0.15, x_count + 0.05),
      x_label + title_w + 0.05,
      x_label + repo_w + 0.1
    )
  )

if (e_legend_position == "bottom") {
  ## columns side by side, a new line when the figure width (= e_fig_height) is reached; lines centred
  line <- integer(nrow(e_cols)); used <- 0; cur <- 1L
  for (k in seq_len(nrow(e_cols))) {
    if (used > 0 && used + e_col_gap + e_cols$width[k] > e_fig_height) { cur <- cur + 1L; used <- 0 }
    used <- used + (if (used > 0) e_col_gap else 0) + e_cols$width[k]
    line[k] <- cur
  }
  e_cols <- e_cols %>%
    mutate(line=line) %>%
    group_by(line) %>%
    mutate(
      x0=cumsum(lag(width + e_col_gap, default=0)),
      x0=x0 + (e_fig_height - (sum(width) + (n() - 1) * e_col_gap)) / 2,
      line_h=max(height)
    ) %>%
    ungroup()
  e_lines <- e_cols %>% distinct(line, line_h) %>% arrange(line) %>%
    mutate(y0=cumsum(lag(line_h + e_line_gap, default=0)))
  e_cols <- e_cols %>% left_join(select(e_lines, line, y0), by="line")
  e_legend_width <- e_fig_height
  e_legend_height <- sum(e_lines$line_h) + (nrow(e_lines) - 1) * e_line_gap + 2 * e_bottom_pad
  e_legend_rows <- e_legend_rows %>%
    left_join(select(e_cols, col, x0, y0, x_count, x_symbol), by="col") %>%
    mutate(y=e_legend_height - e_bottom_pad - y0 - y_top - e_row_h / 2)
} else {
  ## one column, vertically centred in a panel as high as the figure
  e_legend_width <- e_cols$width[1]
  e_legend_height <- e_fig_height
  legend_h <- e_cols$height[1]
  e_legend_rows <- e_legend_rows %>%
    mutate(x0=0, x_count=e_cols$x_count[1], x_symbol=e_cols$x_symbol[1],
           y=(e_fig_height + legend_h) / 2 - y_top - e_row_h / 2)
}

legend_symbols <- bind_rows(
  ## entries: symbols in the repository column
  e_legend_rows %>%
    filter(kind == "entry", !is.na(repository)) %>%
    mutate(row_id=row_number()) %>%
    select(row_id, x0, x_symbol, y, repository_list=repository) %>%
    mutate(repository=str_split(repository_list, "\\s*;\\s*")) %>%
    unnest(repository) %>%
    group_by(row_id) %>%
    mutate(x=x0 + x_symbol + (row_number() - 1) * e_symbol_gap) %>%
    ungroup() %>%
    inner_join(repository_palette %>% select(repository, shape, color), by="repository"),
  ## repository key: symbol in the place of the colour box
  e_legend_rows %>% filter(kind == "repository") %>% transmute(y, repository, x=x0 + mean(x_box), shape, color)
)
unknown_repositories <- setdiff(
  unlist(str_split(na.omit(e_legend_rows$repository[e_legend_rows$kind == "entry"]), "\\s*;\\s*")),
  repository_palette$repository
)
if (length(unknown_repositories) > 0) warning("repositories not in repository_palette: ", paste(unknown_repositories, collapse=", "))

e_legend_plot <- ggplot() +
  geom_rect(
    data=filter(e_legend_rows, kind == "entry"),
    aes(xmin=x0 + x_box[1], xmax=x0 + x_box[2], ymin=y - e_row_h * 0.36, ymax=y + e_row_h * 0.36, fill=color)
  ) +
  geom_text(
    data=filter(e_legend_rows, kind == "title"),
    aes(x=x0 + x_box[1], y=y, label=label), hjust=0, size=e_title_pt / .pt, fontface="bold"
  ) +
  geom_text(
    data=filter(e_legend_rows, kind != "title"),
    aes(x=x0 + x_label, y=y, label=label), hjust=0, size=e_text_pt / .pt
  ) +
  geom_text(
    data=filter(e_legend_rows, !is.na(n_label)),
    aes(x=x0 + x_count, y=y, label=n_label), hjust=1, size=e_text_pt / .pt, color="grey25"
  ) +
  geom_point(data=legend_symbols, aes(x, y, shape=shape, fill=color), color="white", size=2.4, stroke=0.3) +
  scale_fill_identity() +
  scale_shape_identity() +
  coord_cartesian(xlim=c(0, e_legend_width), ylim=c(0, e_legend_height), expand=FALSE) +
  theme_void() +
  theme(plot.margin=margin(0, 0, 0, 0), plot.background=element_rect(fill="white", color=NA))

e_width <- e_fig_height
e_height <- e_fig_height
e_figure <- e_plot
if (e_legend_position == "right" && length(e_legend_blocks) > 0) {
  e_width <- e_fig_height + e_legend_width + 0.1
  e_figure <- patchwork::wrap_plots(e_plot, e_legend_plot, widths=c(e_fig_height, e_legend_width + 0.1))
} else if (e_legend_position == "bottom" && length(e_legend_blocks) > 0) {
  e_height <- e_fig_height + e_legend_height
  e_figure <- patchwork::wrap_plots(e_plot, e_legend_plot, ncol=1, heights=c(e_fig_height, e_legend_height))
}

ggsave(file.path(plot_dir, paste0(file_stem, ".png")), e_figure, width=e_width, height=e_height, dpi=400, bg="white")
ggsave_pdf(file.path(plot_dir, paste0(file_stem, ".pdf")), e_figure, width=e_width, height=e_height)
}

## the figure in colour_scheme / site_colour_scheme, and every combination of colour_scheme_previews
## and site_scheme_previews for comparison
draw_scheme <- function(block_scheme, site_scheme, file_stem) {
  pal <- scheme_palette(block_scheme)
  site_pal <- site_scheme_palette(site_scheme)
  draw_e(palette_colors(pal), legend_blocks_of(pal, site_pal), file_stem, palette_colors(site_pal))
}
draw_scheme(colour_scheme, site_colour_scheme, "biobank_overview_radial_chain")
previews <- expand_grid(block=colour_scheme_previews, site=site_scheme_previews) %>%
  filter(!(block == colour_scheme & site == site_colour_scheme))
pwalk(previews, function(block, site) {
  draw_scheme(block, site, paste0("biobank_overview_radial_chain_", block, "__sites_", site))
})

## rows left out (no parent) and the flows of the figure (counts per site and path)
write_tsv(unlinked, file.path(plot_dir, "unlinked_rows.tsv"), na="")
write_tsv(bind_rows(segments_site) %>% select(seg, site, from, to, w_from, w_to), file.path(plot_dir, "figure_flows.tsv"))
