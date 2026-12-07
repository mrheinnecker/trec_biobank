# Biobank overview (`analysis/overview/`)

The circular overview figure of the TREC biobank: from the sampling sites and events, through the raw
samples and resin blocks, to every overview scan, sequencing dataset and image, all linked to each
other. Plus the scripts that collect and map the data the figure is built from.

Contents

1. [Overview](#1-overview)
2. [How to run](#2-how-to-run)
3. [Tools and packages](#3-tools-and-packages)
4. [The figure (`biobank_overview_figure.R`)](#4-the-figure-biobank_overview_figurer)
   - 4.1 Input: the `main_data_connections` snapshot
   - 4.2 Cleaning and linking rules
   - 4.3 What every ring counts
   - 4.4 Layout method
   - 4.5 Settings: colours, labels, order
   - 4.6 Outputs
5. [Download a snapshot (`download_sheet_snapshot.R`)](#5-download-a-snapshot-download_sheet_snapshotr)
6. [Data collection and event mapping (`biobank_overview.R`)](#6-data-collection-and-event-mapping-biobank_overviewr)
7. [Mapping sheet (`export_mapping_sheet.R`)](#7-mapping-sheet-export_mapping_sheetr)
8. [Collection table overview (`collection_table_overview.R`)](#8-collection-table-overview-collection_table_overviewr)
9. [Caveats](#9-caveats)

---

## 1. Overview

```
 source sheets (Event, HPF, cryo, MetaB, Chem fixation, Vigo log, pilots log, collection tables, ...)
        |  biobank_overview.R            ("data" step: export + automatic event matching)
        v
 <overview_root>/data/<ts>/              tsv exports, *_event_map.tsv, imaging_map.tsv, mapping_review.tsv
        |  export_mapping_sheet.R        ("sheet" step)
        v
 mapping sheet (OVERVIEW_MAPPING_SHEET)  one tab per link, checked by hand
        :
        :  curated by hand into one clean table structure
        v
 Google sheet "main_data_connections"   1_samplings, 2_*, 3_*, 4_*, 5_*   <- the source of truth now
        |  download_sheet_snapshot.R
        v
 <overview_root>/input/<ts>/<tab>.tsv
        |  biobank_overview_figure.R     ("figure" step)
        v
 <overview_root>/runs/<ts>[_<note>]/     biobank_overview_radial_chain.png / .pdf, tables
```

`<overview_root>` = `<data_root>/analysis/overview` (`analysis/paths.R`, default
`C:/projects/trec_biobank/analysis/overview`).

| Script | What | Step |
|---|---|---|
| `biobank_overview_figure.R` | the radial figure, from the newest `input/` snapshot | `figure` |
| `download_sheet_snapshot.R` | every tab of a Google sheet → one tsv per tab | (by hand) |
| `biobank_overview.R` | exports the source sheets, maps every sample / image to its sampling event | `data` |
| `export_mapping_sheet.R` | writes all links of a data snapshot as tabs into the mapping sheet | `sheet` |
| `collection_table_overview.R` (+ `run_collection_table_overview.sh`) | counts of the processed imaging datasets per modality, site, size fraction, time | separate |
| `run_overview.sh` | runs the steps `data`, `figure`, `sheet` in the container | |

The figure no longer reads the `data/` snapshots: since the links were curated in
`main_data_connections`, that sheet is its only input. `biobank_overview.R` and
`export_mapping_sheet.R` are kept for building / checking the links.

---

## 2. How to run

**Figure** (WSL terminal):

```bash
cd /mnt/c/repos/trec_biobank
bash analysis/overview/run_overview.sh figure
OVERVIEW_RUN_NOTE=my_test bash analysis/overview/run_overview.sh figure   # folder name ..._my_test
```

**New snapshot after editing `main_data_connections`** (the figure always uses the newest one):

```bash
cd /mnt/c/repos/trec_biobank/analysis/overview
apptainer exec -B /mnt/c,/tmp /mnt/c/container/r_analysis.sif Rscript download_sheet_snapshot.R \
  "https://docs.google.com/spreadsheets/d/1r9dufsXrR4yfEFNfWoPcTMaBES57SUrJHa4ipRLzaB4"
```

(`TREC_GOOGLE_KEY=<key json>` in front if the key is not found.) Always pass the URL: without it the
script falls back to `OVERVIEW_MAPPING_SHEET`, which is the older mapping sheet.

**Launcher:** `MODULES="overview"`, `OVERVIEW_STEPS="figure"` (or `data`, `sheet`) in
`analysis/launcher.sh`, then `bash analysis/launcher.sh`.

**RStudio:** open `biobank_overview_figure.R` and source it (needs tidyverse locally).

Environment variables:

| Variable | Meaning | Default |
|---|---|---|
| `OVERVIEW_INPUT_SNAPSHOT` | figure: folder name in `input/` | newest |
| `OVERVIEW_RUN_NOTE` | figure: suffix of the run folder | none |
| `OVERVIEW_COLOUR_SCHEME`, `OVERVIEW_SITE_SCHEME` | figure: alternative colour schemes | `default` |
| `OVERVIEW_LEGEND_POSITION` | figure: legend `right`, `bottom` or `none` (overrides `radial_chain_legend_position`) | setting in the script (`right`) |
| `OVERVIEW_REFRESH` | data: `TRUE` = export the source sheets again, `FALSE` = reuse the previous snapshot | `TRUE` |
| `OVERVIEW_DATA_SNAPSHOT` | sheet: folder name in `data/` | newest |
| `OVERVIEW_MAPPING_SHEET` | sheet: target sheet; download: default source | mapping sheet |
| `TREC_GOOGLE_KEY` | Google service-account key | key in the repo |
| `R_SIF`, `BINDS` | container, bind paths | `/mnt/c/container/r_analysis.sif`, `/mnt/c,/tmp` |

---

## 3. Tools and packages

| Tool / package | Used for |
|---|---|
| R in the container `/mnt/c/container/r_analysis.sif`, apptainer | all scripts |
| tidyverse (dplyr, tidyr, readr, purrr, stringr, ggplot2) | data handling, the figure (drawn as polygons with `geom_polygon` in `coord_equal`) |
| googlesheets4 | reading the sheets, writing the mapping sheet |
| patchwork | figure + legend side by side |
| grid, grDevices (base R) | measuring text widths for the legend layout |
| git | commit id in `run_info.txt` |

No statistics: the overview is purely descriptive (counts and links).

---

## 4. The figure (`biobank_overview_figure.R`)

A radial chain ("sunburst with flows"): five rings from the centre outwards, every ring split by site,
flows between the rings coloured by site.

| Ring | Content | Unit of the block size |
|---|---|---|
| 1 | sampling sites | sampling events |
| 2 | raw samples: HPF, PF/WM (cryo plunge frozen + waffle), MetaB, chemically fixed (PFA/GA + ethanol) | samples |
| 3 | resin blocks: Epon, Lowicryl | blocks |
| 4 | overview scans / datasets: HiTT (X-ray), resin LM, cryo LM, V4V5 rDNA sequencing | datasets |
| 5 | advanced imaging: TEM, SEM, ExM | images |

### 4.1 Input: the `main_data_connections` snapshot

Folder `<overview_root>/input/<ts>/`, one tsv per tab (all columns text). Used tabs (`CHECK` is not
read):

| Tab | Rows are | Key | Parent link |
|---|---|---|---|
| `1_samplings` | sampling events | `event_id` | site = `Country` |
| `2_hpf` | HPF carriers | `sample_id` (+ `sample_name` as second name) | `event_id` |
| `2_pf_wm` | cryo plunge-frozen / waffle grids | `sample_id`, `sample_type` | `event_id` |
| `2_metab` | metabarcoding samples | `sample_id` (SAMEA…) | `event_id` |
| `2_cf` | chemically fixed samples | `sample_id` (+ `barcode`) | `event_id` |
| `2_etoh` | ethanol-fixed samples | `sample_id` | `event_id` |
| `3_epon` | Epon blocks | `block_id`, `non_remounted_block_id` | `sample_id` → HPF |
| `3_lowicryl` | Lowicryl blocks | `block_id` | `sample_id` → HPF |
| `4_hitt` | HiTT scans | – | `block_id` → block `block_id` |
| `4_resin_lm` | resin LM datasets | – | `block_id` → block `block_id` |
| `4_cryo_lm` | cryo LM datasets | – | `sample_id` → PF/WM `sample_id` or HPF `sample_name` |
| `4_seq` | sequencing read files (forward + reverse) | run = prefix of `Name` | `Samples` (SAMEA…) → MetaB |
| `5_tem` | TEM images | – | `block_id` → Epon `non_remounted_block_id` |
| `5_sem` | SEM images | – | `sample_id` → chem fix `sample_id` |
| `5_exm` | ExM images | – | `sample_id` → chem fix `sample_id` |

### 4.2 Cleaning and linking rules

1. **Dropped markers:** a row with any cell that is exactly `trashed` or `missing` (case-insensitive,
   whole cell) is left out (logged per tab).
2. **Site names** come from `Country` of `1_samplings` (`site_rename` can rename them); sites not in
   `site_palette` are left out with a warning.
3. **Only rows with a parent:** every row must link to an existing row of its parent table (table
   above). Rows without a parent are left out, and everything below them as well (cascade). All
   left-out rows are written to `unlinked_rows.tsv` with tab, id and the missing key.
4. **Lookups:** samples are found by `sample_id`, and by the second name (`alt_id`: HPF `sample_name`,
   chem fix `barcode`) where a layer uses that; HiTT and resin LM by `block_id`; TEM by
   `non_remounted_block_id`.
5. **Sequencing:** forward and reverse read file of a run (`ERR…_1` / `_2`) are one dataset (run =
   prefix of the file name).
6. **Remounted blocks count once:** the block key is `non_remounted_block_id` (the pieces `_P1`,
   `_P2` … of a remounted block are one block); Lowicryl blocks use `block_id`.
7. **Grouped sample types** (`sample_groups`): `EtOH` is drawn as part of chemically fixed, `cryo WM`
   as part of `cryo PF` (one block each).

### 4.3 What every ring counts and how the flows run

- Ring 1 block size = number of sampling events of the site.
- Ring 2 = number of samples per type. The ring-2 blocks of a site are in the order `e_ring2_order`.
- Ring 3 = number of blocks (HPF → Epon / Lowicryl; the flow width at the HPF side = HPF samples that
  went into blocks).
- Ring 4 = number of datasets: HiTT and resin LM from the blocks; cryo LM from HPF carriers kept in
  cryo and from PF/WM grids; sequencing from MetaB.
- Ring 5 = number of images: TEM from the HiTT scans of the same block if the block has a HiTT scan,
  otherwise directly from the block; SEM and ExM from the chemically fixed samples.
- **Pass-through:** a flow that skips a ring (e.g. MetaB → sequencing skips ring 3, chem fix → SEM
  skips rings 3 and 4) runs through an invisible gap of the skipped rings and is drawn as one smooth
  curve.
- Legend totals = sum of the block sizes per modality over all sites (`e_legend_totals`).

### 4.4 Layout method

- **Angles:** clockwise from 12:00. Sites in the order `site_order`: `palette` (row order of
  `site_palette`, currently pseudo-geographic: north at the top, Mediterranean below, Atlantic coast on
  the left), `geographic` (compass bearing of every site seen from `site_order_centre`, computed on a
  flat map with longitude × cos(latitude)), or `chronological` (date of the first sampling event, read
  from the event id).
- **Scales:** ring 1 is sized by events over the full circle (gap `site_gap` = 3° between sites).
  Rings 2 and 3 share one scale (degrees per sample), rings 4 and 5 another (degrees per dataset /
  image); the larger ring of each pair fills the circle.
- **Placement** (`e_place_ring`): two passes per ring. The blocks of one site form a group; the group
  is centred over its sources in the ring below (weighted mean of the source angles, measured as angle differences so it works across 0°), then
  neighbouring groups are pushed apart until they keep a gap of `e_site_gap` (iterative push-apart on
  the circle). Inside a group the blocks are ordered by the position of their sources, so flows cross
  as little as possible; gap `e_node_gap` = 0.6° between blocks.
- **Flows:** each flow takes its share of the source and target block (`split_node`), ordered by the
  position of the other end; drawn as a band with a smoothstep curve (3t² − 2t³) between the rings,
  alpha `e_flow_alpha` = 0.5.
- **Radii:** site ring from `e_inner_radius` 0.19 to the outer edge of ring 5 at `e_outer_radius`
  0.71, ring widths `e_ring_widths`, equal gaps between the rings.
- **Labels:** counts inside blocks wider than `e_label_min` (4°); site name + number of events inside
  sites wider than `e_site_label_min` (20°), narrow sites as "name (n)" inside the circle pointing to
  the centre. White text on dark fills (luminance 0.299 R + 0.587 G + 0.114 B < 150).
- **Legend:** drawn as its own panel (`patchwork`), to the right (all blocks in one column) or at the bottom (`radial_chain_legend_position = "bottom"`: one column per block side by side, wrapped into a new line when wider than the circle): one block per ring with the titles of
  `radial_chain_ring_titles`, a number column (totals) and the repository symbols (BioSamples, ENA,
  BioImageArchive) per entry.

### 4.5 Settings: colours, labels, order

Everything visible is set in **one edit section at the top of the script** ("COLOURS AND LEGEND
LABELS: edit here"):

| Setting | Content |
|---|---|
| `site_order`, `site_order_centre` | order of the sites (see 4.4) |
| `site_palette` | site colours, `lat` / `lon` (for `geographic`); row order = order for `palette` |
| `site_rename` | site names in the figure (sheet name → figure name) |
| `radial_chain_palette` | per block: ring (legend block), key (do not change), colour, legend label, repository symbol(s) |
| `sample_groups` | sample types drawn as one block |
| `radial_chain_ring_titles` | legend block titles |
| `repository_palette`, `repository_legend_title` | repository symbols and their key |
| `radial_chain_legend_position`, `radial_chain_legend_sites`, `radial_chain_sites_title`, `e_legend_totals` | legend options |
| `e_centre_totals` | totals text in the centre of the circle |

Below it, optional: alternative colour schemes (`colour_schemes`, `site_colour_schemes`;
`colour_scheme` / `site_colour_scheme` = `default` uses the colours of the edit section;
`*_previews` draw extra versions into the run folder for comparison). Layout settings (radii, gaps,
label thresholds, `e_ring2_order`) are in the "settings E" block.

### 4.6 Outputs

Every run writes `<overview_root>/runs/<YYYYmmdd_HHMMSS>[_<note>]/`:

| File | Content |
|---|---|
| `biobank_overview_radial_chain.png` / `.pdf` | the figure |
| `figure_flows.tsv` | every flow: segment, site, from, to, widths |
| `unlinked_rows.tsv` | rows left out because their parent is missing |
| `run_info.txt` | time, input snapshot, script path, git commit |
| `biobank_overview_figure.R` | copy of the script (to compare settings between runs) |

---

## 5. Download a snapshot (`download_sheet_snapshot.R`)

`Rscript download_sheet_snapshot.R [sheet_url] [out_root]` (defaults: `OVERVIEW_MAPPING_SHEET`,
`<overview_root>/input`). Reads every tab with googlesheets4 (all columns as text, empty cells stay
empty) and writes `<out_root>/<YYYYmmdd_HHMMSS>/<tab>.tsv` (characters not allowed in file names →
`_`), `snapshot_info.tsv` (tab, file, rows, columns) and `source.txt` (sheet name, URL, id, time).
Waits 1 s between tabs to stay below the Sheets API read quota (60 reads per minute).

---

## 6. Data collection and event mapping (`biobank_overview.R`)

The `data` step. Every run writes a snapshot `<overview_root>/data/<YYYYmmdd_HHMMSS>/`; parts that are
not refreshed (`OVERVIEW_REFRESH=FALSE`) are copied from the previous snapshot.

1. **Exports** (googlesheets4 → tsv): Event sheet (sampling events), HPF, cryo PF, cryo WM, MetaB,
   Chem fixation, all MoBIE collection tables of the imaging workflows, all tabs of the ExM annotation
   sheet, the Vigo / CellBloom log and the pilots log (Villefranche 2020/2021, Iceland 2022).
2. **Samples → sampling events.** There is no shared id, so samples are matched by **site and date**
   (sample "Site" = event "Country"); on days with several events also by the time of day (AM / MID /
   PM). `match_quality` records how:

   | value | meaning |
   |---|---|
   | `date` | only one event at the site that day |
   | `date_ampm` | several events, exactly one in the same half day (MID = 10–14 h) |
   | `untimed_event` | several events, none in the same half day, exactly one without a time |
   | `nearest_time` | still ambiguous: the event closest to AM 09:00 / MID 12:00 / PM 15:00 (check) |
   | `no_sample_time` | several events, the sample has no time of day: not assigned |
   | `no_event` | no event at the site that day |

   Vigo samples carry explicit event ids (with a list of known typos); pilot samples are matched to the
   pilot events by site, date and time-of-day code.
3. **Manual overrides:** `<overview_root>/event_overrides.tsv` (table, id, event_id or `none`, note),
   applied after the automatic matching; overrides typed into the mapping sheet are added to it.
4. **Images → samples / events**, in this order: 9-digit **barcode** in the image name → sample of any
   layer; **resin block name** in the image name → HPF sample of that block; **site, date and time of
   day** parsed from the name → event only; else none. Special rules for cryo confocal screens
   (barcode in `source_name`), ExM (sample from the ExM annotation tab), SEM (site, date, time and size
   fraction of the chem fixed tube).
5. **Outputs:** `*_event_map.tsv` per layer, `imaging_map.tsv`, `resin_blocks_extra.tsv` (Vigo blocks),
   `mapping_review.tsv` (every link that is a guess or missing, with candidate event ids),
   `event_coverage.tsv` (samples / images per event and layer).

---

## 7. Mapping sheet (`export_mapping_sheet.R`)

The `sheet` step. Reads a data snapshot (`OVERVIEW_DATA_SNAPSHOT`, default newest) and writes every
link between the layers as one tab into `OVERVIEW_MAPPING_SHEET` (and as tsv into
`<snapshot>/mapping_sheet/`):

| Tab | Link |
|---|---|
| `1a_event_to_HPF`, `1b_event_to_PF_WM`, `1c_event_to_MetaB`, `1d_event_to_chemfix` | event → raw sample; column `override_event_id` for manual fixes |
| `2_raw_sample_to_derived` | HPF → resin block / kept in cryo / discarded; MetaB → sequencing |
| `3_to_overview_scan` | HiTT / resin LM / cryo LM → sample or block |
| `4_to_images` | TEM → HiTT scan or block, SEM / ExM → chem fixed sample |
| `summary` | rows per tab and status |

Every tab is split into main campaign and `_pilots`; Vigo is left out (own log). `status`: manual,
clear (unique match), guessed (rule picked one of several: check), dropped (no match). Old generated
tabs are removed.

---

## 8. Collection table overview (`collection_table_overview.R`)

Separate tool (`run_collection_table_overview.sh --outdir <dir> [--modalities TEM,HITT,CRYO]
[--authenticated --google_key <key>]`): reads the MoBIE collection table of every imaging workflow
(anonymous or authenticated googlesheets4), takes one row per dataset and counts the processed datasets
per modality, site, size fraction and sampling time. Outputs `<prefix>_*.tsv` (collection rows, dataset
metadata, summary / site / size fraction / sampling time counts, read status) and bar plots.

---

## 9. Caveats

- **The sheet is the truth.** The figure shows exactly what `main_data_connections` links; a typo in
  an id (e.g. a HiTT `block_id` that is not in `3_epon`) removes that row and everything below it.
  Check `unlinked_rows.tsv` after every new snapshot.
- **Download without URL** uses `OVERVIEW_MAPPING_SHEET` (the older mapping sheet), not
  `main_data_connections` – always pass the URL.
- **Ring 3 counts blocks, rings 2 and 4/5 count samples / datasets / images,** and rings 2/3 and 4/5
  each share one angular scale – block sizes are comparable within a pair of rings, not between pairs.
- **Sampling dates** for `site_order = "chronological"` are read from the event ids (the date column is
  empty for pilots and Vigo).
