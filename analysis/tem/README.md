# TEM annotation analysis (`analysis/tem/`)

Downstream analysis of the manual annotations of the TEM overview images: which organelles /
structures were seen in which cell, at which site, in which size fraction. One script per step
(`00`–`14`), all run on the same snapshot of the annotation sheet.

Contents

1. [Overview](#1-overview)
2. [How to run](#2-how-to-run)
3. [Tools and packages](#3-tools-and-packages)
4. [Input data and data preparation (common.R)](#4-input-data-and-data-preparation-commonr)
5. [Feature selection (assoc_common.R)](#5-feature-selection-assoc_commonr)
6. [Statistical tests used (overview)](#6-statistical-tests-used-overview)
7. [The steps](#7-the-steps) – `00` … `14`
8. [Output folder](#8-output-folder)
9. [Caveats](#9-caveats)

---

## 1. Overview

| Step | Script | What | Data | Needs |
|---|---|---|---|---|
| 00 | `00_download_annotations.R` | snapshot of the annotation sheet | all cells, all rounds | – |
| 01 | `01_annotator_qc.R` | annotator QC: beauty, uncertain entries, annotation vs validation | all cells | – |
| 02 | `02_site_overview.R` | annotated cells per site and major group | all cells, round 1 | – |
| 03 | `03_site_features.R` | frequency of every organelle per site + site tests | dinoflagellates | – |
| 04 | `04_organelle_associations.R` | organelle × organelle association tests (co-occurrence) | dinoflagellates | – |
| 05 | `05_organelle_association_plots.R` | plots of the significant pairs of 04 | dinoflagellates | 04 |
| 06 | `06_organelle_clustering.R` | clustering of the cells by organelle composition | dinoflagellates | – |
| 07 | `07_metadata_associations.R` | organelle × metadata association tests | dinoflagellates | – |
| 08 | `08_metadata_association_plots.R` | plots of 07 | dinoflagellates | 07 |
| 09 | `09_negative_pair_collections.R` | MoBIE collection tables of the negative pairs of 04 | dinoflagellates | 04 |
| 10 | `10_collection_montages.py` | image montages of the collections of 06 / 09 | images | 06, 09 |
| 11 | `11_chloro_foodvac_sites.R` | chloroplast / food vacuole groups per site + tests | dinoflagellates | – |
| 12 | `12_chloro_foodvac_map.R` | groups of 11 on a map of Europe | – | 11 |
| 13 | `13_trophic_map_combined.R` | TEM groups of 11 + metabarcoding trophic modes on one map | – | 11, metab run |
| 14 | `14_tem_feature_maps.R` | maps of other organelle groupings per site and size fraction | dinoflagellates | – |

Shared code (sourced by the steps, not run on their own):

| File | Content |
|---|---|
| `common.R` | command line, reading the sheet, cleaning of uncertain entries, round selection, `undescribed` columns, dinoflagellate data set, `save_plot()` |
| `assoc_common.R` | feature selection (`use_features`, `exclude_pairs`, …), the association test `test_pair()`, Bonferroni, plot helpers, MoBIE collection helpers |
| `map_common.R` | site coordinates, base map of Europe, stacked bars on the map, legends, date helpers (13, 14) |
| `run_analysis.sh` | runs the steps in a container, one output folder per run |

---

## 2. How to run

**Launcher (recommended).** In `analysis/launcher.sh` set `MODULES="tem"` and `TEM_STEPS` (e.g.
`"04 05"`), then

```bash
bash /mnt/c/repos/trec_biobank/analysis/launcher.sh
```

The launcher sets the container, the Google key, the data root and the `TEM_*` settings (see the
`tem settings` block in the launcher).

**Directly.**

```bash
bash analysis/tem/run_analysis.sh <outdir> [step ...]      # e.g. ... /mnt/c/projects/trec_biobank/analysis/tem 04 05
```

- Every run creates `<outdir>/<YYYYmmdd_HHMMSS>_round<ROUNDS>/` with `plots/` and `tables/`.
- First `00` downloads the sheet into `tables/annotations_main.tsv` of that folder; every step then gets
  `--input <that file>`, so all steps of a run use identical data.
- Steps that need another step (see the table above) must be in the same run.

Environment variables of `run_analysis.sh`:

| Variable | Meaning | Default |
|---|---|---|
| `ROUNDS` | annotation rounds: `1` = first annotation only, `1,2` = also the validations | `1` |
| `INPUT` | use this tsv snapshot instead of downloading | download |
| `TEM_GOOGLE_KEY` | Google service-account key | – |
| `R_SIF`, `BINDS` | container and apptainer bind paths | see script |
| `TEM_CLUSTER_K`, `TEM_CLUSTER_BOOT`, `TEM_CLUSTER_AXES` | step 06 (k, resamples, PCoA axes) | automatic / 200 / all |
| `TEM_COLLECTION_SHEET_URL` | spreadsheet for the collection tables (06, 09) | none = only local files |
| `TEM_PNG_DIR`, `TEM_THUMB_DIR`, `TEM_SCALE_FACTOR`, `TEM_TREE_PLOT_SCALE`, `TEM_TREE_IMAGE_SCALE`, `TEM_MONTAGE_TABLES` | step 10 | see step 10 |
| `TEM_METAB_TROPHIC_TABLE`, `TEM_METAB_SAMPLE_TABLE` | step 13: metabarcoding tables | newest metab run |

**Line by line in RStudio.** Every script has hard-coded defaults at the top (`default_input`,
`default_outdir` = `C:/projects/trec_biobank/analysis/tem/rstudio`, `default_script_dir`). Without
`--input` the sheet is read directly from Google Sheets.

**Command line of every R script:** `--outdir` (required), `--input`, `--rounds`, `--sheet_url`,
`--sheet` (default `main`), `--google_key`. Precedence: command line > environment
(`TEM_ANNOT_INPUT`, `TEM_ANNOT_OUTDIR`, `TEM_ANNOT_SHEET_URL`, `TEM_ANNOT_SHEET`, `TEM_GOOGLE_KEY`,
`TEM_ANNOT_ROUNDS`) > defaults in the script.

---

## 3. Tools and packages

| Tool / package | Used for | Steps |
|---|---|---|
| R (container `/mnt/c/container/r_analysis.sif`, `container/r_analysis.def`) | all R steps | all |
| apptainer | runs the container | `run_analysis.sh` |
| tidyverse (dplyr, tidyr, readr, purrr, stringr, forcats, ggplot2) | data handling, all plots | all |
| googlesheets4 | reading the annotation sheet, writing the collection sheet | 00, 06, 09 |
| stats (base R) | `fisher.test`, `chisq.test`, `kruskal.test`, `cor`, `cor.test` (Spearman), `p.adjust` (Bonferroni, BH), `dist` (Jaccard), `hclust` (Ward), `cmdscale` (PCoA), `cutree` | 03–08, 11 |
| lme4 | binomial generalised linear mixed models (`glmer`, optimizer bobyqa) | 03, 11 |
| cluster | silhouette widths | 06 |
| ComplexHeatmap | clustering heatmap with annotation tracks | 06 |
| patchwork | combining plot panels | 03, 06, 11, 13, 14 |
| scales | colour palettes, percent axes | several |
| sf, rnaturalearth | maps: Natural Earth countries (scale `medium`), orthographic projection | 12, 13, 14 |
| Python 3 + Pillow (PIL) | image montages; `multiprocessing` for parallel thumbnails | 10 |

Random numbers (simulated Fisher p-values, resampling in 06) use `set.seed(42)`, so runs on the same
data give the same results.

---

## 4. Input data and data preparation (`common.R`)

**Input:** tab `main` of the annotation spreadsheet (round format: one row per finished annotation
round of a cell, columns `name`, `round`, `annotated_by`, metadata and one column per structure).
`00` saves it as `tables/annotations_main.tsv` (plus a timestamped copy).

Preparation, in this order (`load_annotations()`, `load_dino_data()`):

1. **Round selection** (`--rounds`, default `1`): rows of the selected rounds with a `name`.
2. **Uncertain entries count as absent** (`clean_uncertain()`):
   - 0/1 structure columns (all organelle columns + `thecal_struc`, `peduncle`): `?`, `??`, `1?` → `0`
   - `undescribed`: numbers marked with `?` are removed (`"16, 18?"` → `"16"`), if nothing certain
     is left → `"0"`
   - categorical columns (`major_group`, `taxo_class`) are not changed
   - every change is logged (table and figure in `01`).
3. **Column types** guessed (`type_convert`).
4. **First annotation per cell** (`first_annotation()`: `round == 1`) – used by all analyses except
   the agreement part of `01`.
5. **Dinoflagellates only** (`major_group == 1`) – for steps 03–09, 11, 14.
6. **Undescribed structures** (`add_undescribed_cols()`): the free-text `undescribed` column
   (e.g. `"9,17,"`, `"7or8"`) → every number becomes its own 0/1 column `undescribed_<n>`;
   `0` = nothing undescribed; a missing value stays missing in all these columns.
7. **Correction `retic_net`:** `retic_net` was also annotated when the reticulate network was the
   crystalline one, so `retic_net` is set to `0` in every cell with `cryst_rich_RN == 1`.

**Samples** (03, 11, 14): the sample = the 9-digit barcode in `source_name`
(`..._<barcode>_<SITE>_..._<YYYYmmdd>_...`), i.e. one sampling date + size fraction at a site; the
sampling date is read from the same name.

**Feature groups** (used for ordering / facets in plots): `chloroplast` = chloropl, plastoglob,
pyrenoid; `common` = mito, ER, golgi, nucleus, nucleolus, lysosome, lipid_drop; `undescribed` =
`undescribed_<n>`; everything else = `specific`.

---

## 5. Feature selection (`assoc_common.R`)

Shared by 03 (organelles), 04/05, 06, 07/08 and 09.

- **`use_features`**: the organelles that are analysed. Features that are hard to judge with this
  study design are commented out, with the reason next to them (fewer tests → fewer false positives).
  Currently used: `cell_cover`, `pyrenoid`, `tricho`, `chloropl`, `plastoglob`, `retic_net`,
  `electr_sheets`, `tubul_net`, `food_vac`, `starch`, `cryst_rich_RN`, `rhabdo`, `lipid_drop`.
  Left out: nucleus, ER, mito, golgi (every cell has them); nucleolus, pusule, flagell_app, eyespot
  (unlikely to be in the section); symbiosis (too rare); lysosome, fibrous_body (noisy / annotator
  bias); put_division, SDV, SER_whorls; `core_vesic` (does not tell us much).
- **`include_undescribed`** (`TRUE`): also use the `undescribed_<n>` structures.
- **`min_feature_cells`** (`10`): features present in fewer than 10 cells are dropped before all
  analyses (04–09) – too rare to trust (`assoc_features()`, the dropped ones are listed in the log).
- **`exclude_pairs`**: organelle pairs that are not tested in 04 (and so not plotted in 05, not used
  by 09 and not counted in the Bonferroni correction), because the association comes from the way we
  annotate, not from the cells. Currently `retic_net` × `cryst_rich_RN` (by the correction in 4.7 they
  can never both be 1).

---

## 6. Statistical tests used (overview)

| Question | Test | Effect size | Multiple testing | Steps |
|---|---|---|---|---|
| two 0/1 features (organelle × organelle) | Fisher's exact test, 2×2, two-sided | phi coefficient (−1…1) + conditional MLE odds ratio with 95 % CI | Bonferroni over all pairs of the step | 04 |
| 0/1 feature × categorical metadata | Fisher's exact test R×C, p simulated (Monte Carlo, B = 10 000) | Cramér's V (0…1) | Bonferroni over all pairs of the step | 07 |
| 0/1 feature × beauty (ordinal) | Spearman rank correlation (`exact = FALSE`) | rho (−1…1) | Bonferroni (together with the above) | 07 |
| feature frequency differs between sites | Kruskal–Wallis; χ² test of the site × present table; binomial GLMM `present ~ site + (1 \| sample)` vs `present ~ 1 + (1 \| sample)`, likelihood-ratio test | – | Benjamini–Hochberg over the features, per test | 03 |
| which site has more / fewer | binomial GLMM `present ~ this site vs rest + (1 \| sample)`, Wald z test | log-odds estimate | none (only for features with significant site GLMM) | 03 |
| clusters × metadata | Fisher's exact test R×C, simulated p (B = 100 000) | Cramér's V | BH over the 4 variables | 06 |
| chloroplast / food vacuole groups × site | Fisher's exact test R×C, simulated p (B = 100 000); per group binomial GLMM with sample as random effect, LRT | Cramér's V | BH over the 3 groups (GLMM) | 11 |

Definitions:
- **phi** = Pearson correlation of the two 0/1 vectors (`cor()`), the correlation coefficient of a 2×2 table.
- **odds ratio** = the conditional maximum-likelihood estimate of `fisher.test()` with its exact 95 % CI;
  roughly (a/b)/(c/d) of the 2×2 table. 0 or ∞ when a cell of the table is empty.
- **Cramér's V** = sqrt(χ² / (N · (min(rows, cols) − 1))), χ² without continuity correction.
- **Significance** everywhere: adjusted p < 0.05; stars `*` < 0.05, `**` < 0.01, `***` < 0.001.
- Missing values are dropped per pair / per feature (not per cell for the whole analysis), except in 06.

---

## 7. The steps

### 00 – Download annotations (`00_download_annotations.R`)

Reads the `main` tab with googlesheets4 (all columns as text) and writes
`tables/annotations_main.tsv` (+ `annotations_main_<timestamp>.tsv`). All rounds are kept; the steps
select the rounds themselves. Stops if the sheet is not in the round format (`name`, `round`,
`annotated_by`).

### 01 – Annotator QC (`01_annotator_qc.R`)

Data: all annotation rows of the selected rounds (all major groups).

- **Beauty per annotator** (`plots/beauty`): distribution of the beauty score per annotator (stacked to 100 %).
- **Uncertain entries** (`plots/uncertain_entries`, `tables/uncertain_entries.tsv`): every `?` entry
  that was set to absent (section 4.2), counts per column and annotator; the table lists cell,
  site, round, annotator, original and used value.
- **Annotation vs validation** (only with `--rounds 1,2`; `plots/acceptance`,
  `tables/validation_agreement.tsv`): for every cell with both rounds and every feature, the value of
  round 1 vs round 2; features ordered by number of disagreements. Descriptive, no test.

### 02 – Site overview (`02_site_overview.R`)

Data: first annotation of every cell, all major groups. Number of annotated cells per site, split by
major group (1 Dinoflagellates, 2 Diatoms, 3 Ciliates, 4 Flagellates, 5 Coccolithophores,
6 Dictyocha, 7 Others, 8 Haptophytes). Output `plots/ov_site_major_group`,
`tables/site_major_group_counts.tsv`. Descriptive.

### 03 – Features per site (`03_site_features.R`)

Data: dinoflagellates; organelles = `use_features` (section 5; not filtered by `min_feature_cells`),
and separately every `undescribed_<n>`.

For every feature (missing values dropped):

- **Counts:** number and fraction of cells with the feature per site.
- **Three site tests**, each BH-corrected over the features:
  - **KW:** Kruskal–Wallis test of the 0/1 values across sites. For 0/1 data this is equivalent to the
    χ² test (H = (N−1)/N · χ²), so KW and χ² give nearly the same p.
  - **χ²:** Pearson χ² test of the site × present/absent table.
  - **GLMM:** binomial generalised linear mixed model (lme4 `glmer`, logit link, optimizer bobyqa)
    `present ~ site + (1 | sample)` compared with `present ~ 1 + (1 | sample)` by a likelihood-ratio
    test (`anova`). The random intercept per sample (barcode) absorbs that cells of one sample are more
    alike than cells of different samples, so site is tested against the sample-to-sample variation.
    KW and χ² treat every cell as independent and are therefore optimistic; the GLMM is the test to
    trust.
- **Site effects** (outlines in the plot): only for features with a significant GLMM site test, one
  GLMM per site `present ~ this_site + (1 | sample)` (this site vs all others), Wald z test of the
  site term; p < 0.05 and estimate > 0 → solid outline (more cells with the feature), estimate < 0 →
  dashed outline (fewer).

Figure (`plots/orgs_per_site`, `plots/udos_per_site`): heatmap feature × site (colour = fraction,
number = cells, viridis inferno), next to it the BH-adjusted p of the three tests, the total per
feature on the right, and on top the cells per site split into the samples. Site labels give
`samples / sampling dates`.

Tables: `tables/site_samples.tsv` (every sample with date, size fraction, time, number of cells),
and per figure `<prefix>_counts.tsv`, `<prefix>_site_tests.tsv`, `<prefix>_glmm_site_effects.tsv`.

### 04 – Organelle co-occurrence tests (`04_organelle_associations.R`)

Data: dinoflagellates, features = `assoc_features()` (= `use_features` + `undescribed_<n>`, minus
features in < 10 cells).

1. All pairs of two features (`combn`), minus `exclude_pairs`.
2. Per pair, cells with a missing value in either feature are dropped.
3. **Fisher's exact test** on the 2×2 table (feature A present/absent × feature B present/absent),
   two-sided. Pairs where one feature has only one value in the remaining cells are not tested.
4. Effect sizes: **phi** and the **odds ratio** with exact 95 % CI (section 6). The counts behind
   the odds ratio are stored as `var1_present` / `var1_absent` = "B present / B absent" among the
   cells with / without A.
5. **Bonferroni** correction over all tested pairs of this step (`p_adj`).

Output: `tables/assoc_organelles_results.tsv` (+ `.rds` for 05 and 09), one row per pair: `n`,
`n1`, `n2` (cells with A / with B), the four table cells, `estimate` (phi), odds ratio + CI,
`p_value`, `p_adj`. The log reports the number of tested and significant pairs.

### 05 – Co-occurrence plots (`05_organelle_association_plots.R`)

Only the significant pairs of 04 (`p_adj < 0.05`).

1. **Heatmap** (`plots/assoc_organelles_heatmap`): lower triangle, colour = phi (blue negative = the two
   are found together less often than expected, red positive = more often), stars = adjusted p.
   Feature order: chloroplast group, common organelles, the specific ones (order from hierarchical
   clustering of the phi matrix, `hclust` with Euclidean distance, complete linkage), undescribed last;
   faceted into these groups. Numbers on top / right = cells with the feature.
2. **Odds ratios** (`plots/assoc_organelles_odds_ratios`): forest plot of log2 odds ratio with 95 % CI
   per pair, axis capped at ±6 (OR = 0 / ∞ drawn at the cap as ×); text = the counts behind the OR.
3. **Frequency shift** (`plots/assoc_organelles_frequency_shift`): per pair the fraction of cells with
   B among cells without A vs with A (dumbbell plot).
4. **Contingency tables** (`plots/assoc_organelles_contingency_tables`): the 2×2 table of every
   significant pair, numbers = cells, colour = distribution within each column.

### 06 – Clustering of the cells (`06_organelle_clustering.R`)

Data: dinoflagellates; every cell = 0/1 vector of the features of `assoc_features()`.

**Feature filter** (`clust_features.tsv`): drop features in fewer than `min_cells` = 10 cells, in
more than `max_prevalence` = 95 % of the cells, and `drop_from_clustering` = pyrenoid, plastoglob
(nearly redundant with chloropl, phi 0.72–0.78; otherwise the chloroplast would count ~3× in the
distance). Cells with a missing value in any feature are dropped, and cells without any of the used
features (Jaccard undefined).

**Distance:** Jaccard distance (`dist(method = "binary")`): only shared presences count as
similarity, shared absences are ignored ("both lack a pyrenoid" says less than "both have one").

**Clustering:** agglomerative hierarchical clustering, **Ward linkage** (`hclust(method = "ward.D2")`),
which gives compact clusters of similar size. Ward needs Euclidean distances; Jaccard is not
Euclidean but sqrt(Jaccard) is (Gower & Legendre 1986), so Ward runs on **sqrt(Jaccard)**. Optional
`n_axes` (env `TEM_CLUSTER_AXES`): Ward on only the first n axes of the PCoA of sqrt(Jaccard)
(drops small, noisy axes).

**Number of clusters k** (candidates `k_range` = 2–10; fixed with `k_fixed` / env `TEM_CLUSTER_K`):

- `k_method = "stability"` (default): **subsampling stability** after Hennig (`clusterboot` idea).
  `n_boot` = 200 times a random 80 % of the cells (without replacement – with replacement duplicate
  cells at distance 0 would be merged first) is clustered again. For every original cluster the
  best-matching cluster of the subsample is found and their overlap measured as **Jaccard similarity**
  of the cell sets; mean over the resamples per cluster (≥ 0.75 stable, 0.6–0.75 a pattern, < 0.5
  dissolves). The agreement of the whole partition is measured as **adjusted Rand index (ARI)** (mean
  and 95 % range). Chosen k = the largest k in which every cluster has mean Jaccard ≥ `stab_min` = 0.6
  (the most detail that still reproduces); if no k qualifies, the k with the highest mean ARI.
- `k_method = "silhouette"`: the k with the highest mean **silhouette width** (`cluster::silhouette`).

Clusters are named C1…Ck from left to right along the dendrogram.

Analyses and outputs:

| Output | Content |
|---|---|
| `plots/clust_stability`, `tables/clust_stability_by_k.tsv`, `clust_stability_clusters.tsv` | ARI and cluster Jaccard per k, stability per cluster |
| `plots/clust_silhouette`, `tables/clust_silhouette_by_k.tsv` | mean silhouette per k; silhouette of every cell (negative = closer to another cluster) |
| `plots/clust_heatmap` | ComplexHeatmap: cells × features, dendrogram, split by cluster, metadata tracks on top (cluster, site, size fraction, sampling time; life status is tested but not shown), `taxo_class` below (only the classes in `heat_taxo_keep`, currently Dinophysis and Prorocentrum, the others grey), prevalence per feature on the right; features grouped (chloroplast / common / specific), rows clustered (binary distance) within their group |
| `plots/clust_pcoa`, `plots/clust_pcoa_scree`, `tables/clust_pcoa_scree.tsv` | **PCoA** (classical multidimensional scaling, `cmdscale`) of sqrt(Jaccard), coloured by cluster and by site; variation per axis |
| `plots/clust_feature_correlation`, `tables/clust_feature_correlation.tsv` | phi between the used features (pairs with \|phi\| > 0.5 flagged in the log; correlated features weigh more in the distance); order by average-linkage clustering of 1 − \|phi\| |
| `plots/clust_profiles`, `tables/clust_profiles.tsv` | fraction of cells with each feature per cluster (all features, also the unused ones) vs overall |
| `plots/clust_metadata`, `tables/clust_metadata_tests.tsv` | cluster composition per site, size fraction, sampling time, life status; Fisher R×C (simulated p, B = 100 000), Cramér's V, BH over the 4 variables. Cells are treated as independent → optimistic |
| `plots/clust_taxo_class`, `tables/clust_taxo_class_*.tsv` | taxonomic class (`taxo_class`, where filled) per cluster |
| `tables/clust_assignments.tsv` | cluster and silhouette width of every cell |
| `tables/collections/clusters_k<k>.tsv` | MoBIE collection table, one view/grid per cluster (also tab `clusters_k<k>` in the collection sheet) |
| `tables/clust_tree_k<k>_*.tsv` | tree (leaves, merges), annotation tracks and row order for the tree figure of step 10 |

### 07 – Organelle × metadata tests (`07_metadata_associations.R`)

Data: dinoflagellates; features = `assoc_features()`; metadata = site, size fraction, sampling time,
life status, beauty (columns with only one value dropped).

Every feature × every metadata variable (`test_pair()`, missing values dropped per pair):
- feature × categorical metadata (site, size fraction, sampling time, life status — treated as
  nominal even if coded as numbers): **Fisher's exact test R×C with simulated p** (B = 10 000),
  effect = **Cramér's V**
- feature × beauty (ordinal): **Spearman** rank correlation, effect = rho

**Bonferroni** over all pairs of this step (separate from 04). Output
`tables/assoc_metadata_results.tsv` (+ `.rds`).

### 08 – Organelle × metadata plots (`08_metadata_association_plots.R`)

1. **Heatmap** (`plots/assoc_metadata_heatmap`): all tested pairs, colour = Cramér's V / rho,
   stars = significant.
2. **Overview** (`plots/assoc_metadata_overview`, `tables/assoc_metadata_prevalence.tsv`): rows =
   organelles, columns = every category of every metadata variable except site (site has its own
   figure in 03); number = % of the cells of the category with the organelle, colour = difference to
   the overall prevalence in percentage points (categories with < 5 cells not coloured); per variable a
   `test` column (Cramér's V / rho + stars) and a `p_adj` column. Shows the direction of the
   associations.
3. **Composition plots** (`plots/assoc_metadata_composition*`): per significant pair the share of
   cells with the organelle per category.
4. **Contingency tables** of the significant pairs.

### 09 – Collections of the negative pairs (`09_negative_pair_collections.R`)

For every significant **negative** pair of 04 (Fisher 2×2, `p_adj < 0.05`, phi < 0) all
dinoflagellate cells with both features annotated are split into `<A>_only`, `<B>_only`, `both`,
`none`; each group is its own view/grid, so MoBIE opens each group as a separate grid view. Output
`tables/collections/<A>_vs_<B>.tsv`, `tables/collections/overview.tsv` (pairs with the cell counts per
group) and, with `TEM_COLLECTION_SHEET_URL`, one tab per pair + `overview` in that spreadsheet (the
service account needs edit access; tabs of earlier runs are not deleted). For looking at the cells,
no statistics.

### 10 – Collection montages (`10_collection_montages.py`)

Python 3 + Pillow. One JPEG per collection table of 06 (`clusters_k<k>`) and 09 (`<A>_vs_<B>`) in
`montages_f<factor>/`:

- **True to scale:** all overview PNGs of the TEM workflow have the same pixel size (MRC pixel
  1.766 nm × preview factor 4 = 7.064 nm); all are reduced by the same `TEM_SCALE_FACTOR` (default 4 →
  28.3 nm per pixel), so big cells stay big and the burned-in scale bars have the same length;
  10 µm scale bar in the title.
- **Layout:** the groups stacked under header bands; within a group the cells are packed with the
  **skyline bottom-left heuristic** (tallest first, each at the lowest position on the skyline where
  it fits); the common width is found by bisection so that the figure is about square. Every cell is
  labelled with its name.
- **Images:** `TEM_PNG_DIR/<site>/<source_name>.png`, reduced once to grayscale JPEG thumbnails cached
  in `TEM_THUMB_DIR/f<factor>/` (parallel, `--workers` 6). Missing PNGs → `missing_pngs.tsv`.
- **Clusters additionally `clusters_k<k>_tree.jpg`:** the dendrogram of 06 on top (branches coloured
  by cluster), below it the metadata tracks and organelle presence/absence per cell as in the heatmap,
  and one column of cells per cluster aligned with its branch; column width proportional to the number
  of cells; cells with a `taxo_class` get a coloured frame. Sizes: `TEM_TREE_PLOT_SCALE`,
  `TEM_TREE_IMAGE_SCALE`.

### 11 – Chloroplast / food vacuole groups (`11_chloro_foodvac_sites.R`)

Data: dinoflagellates with `chloropl` and `food_vac` annotated. Three groups: **chloroplast + food
vacuole** (1/1), **chloroplast only** (1/0), **no chloroplast** (0, with or without food vacuole).

- Plots (`plots/chloro_foodvac_sites`): A) fraction of the groups per site, B) the same per sample
  (date order within the site) – to see whether a site pattern holds in all its samples.
- Tests:
  - site × group: **Fisher's exact test R×C, simulated p** (B = 100 000), **Cramér's V** (cells
    independent → optimistic)
  - per group: **binomial GLMM** `in_group ~ site + (1 | sample)` vs `in_group ~ 1 + (1 | sample)`,
    **likelihood-ratio test**, **BH** over the three groups
- Tables: `tables/chloro_foodvac_{cells,site_counts,sample_counts,tests}.tsv`.

### 12 – Map of the groups (`12_chloro_foodvac_map.R`)

The site counts of 11 as one stacked bar per site on a map of Europe: Natural Earth countries
(rnaturalearth, scale `medium`), cut to a box around Europe and projected orthographically
(`+proj=ortho +lat_0=50 +lon_0=10`) with sf; each bar stands on the site's coordinates (`site_coords`
in the script). Output `plots/chloro_foodvac_map`. Descriptive.

### 13 – TEM + metabarcoding trophic map (`13_trophic_map_combined.R`)

Imaging and sequencing on one map (projection `+proj=ortho +lat_0=52 +lon_0=5`, `map_common.R`):

- **TEM** (black outline): the groups of 11 (chloroplast + food vacuole / chloroplast only / no
  chloroplast).
- **metaB:** one bar per size fraction (`metab_fractions` = 5-40, 10-40, 10-200, 20-200): mean share
  of the trophic modes (phototroph, photosymbiosis, heterotroph, Metazoa, not annotated; Tara W4
  assignment via PR2 genus) of the dinoflagellate reads over the samples, from
  `analysis/metab/06_trophic_modes_map.R` (`TEM_METAB_TROPHIC_TABLE`, default: metab run of the same
  launch, otherwise the newest one that has it). The two NA modes are merged into "not annotated".
- Sites close to each other are shifted (`dx`, `dy` in `map_common.R`) with a line to the real position.
- Second figure `trophic_map_combined_by_fraction`: TEM also per size fraction (pairs TEM | metaB),
  site labels with the sampling months; dates in `tables/trophic_map_sampling_dates.tsv` (TEM: dates
  of the annotated cells, metaB: dates of the samples, `TEM_METAB_SAMPLE_TABLE`).
- `figure_panel = TRUE` (default): style for figure panels, as the metab maps (06/07): no title, map
  cropped to the content, size fraction symbols (`fraction_shapes`) instead of the bar labels and
  numbers, larger text; colour legends (TEM, metaB) stacked in the upper left, size fraction legend
  east of Germany (`panel_*` settings in `map_common.R`); no sampling months under the site names
  (`show_months`). In the first figure the TEM bar (all size fractions) has no symbol. `FALSE` = old style.

Descriptive, no test.

### 14 – TEM feature maps (`14_tem_feature_maps.R`)

Same layout as the by-fraction figure of 13, TEM only (one bar per site × size fraction, share of the
cells, number of cells under the bar, sampling month under the site), for the groupings in the
`groupings` list:

- `cryst_rich_RN`: crystalline reticulate network present / absent (`plots/tem_map_cryst_rich_RN`)
- `starch_lipid`: starch + lipid droplets / starch only / lipid droplets only / none
  (`plots/tem_map_starch_lipid`)

Cells with a missing value in a grouping column are left out of that map. Tables
`tables/tem_map_groups_cells.tsv`, `tables/tem_map_groups_counts.tsv`. Descriptive.

---

## 8. Output folder

```
<data_root>/analysis/tem/<YYYYmmdd_HHMMSS>_round<ROUNDS>/
+-- plots/                 every plot as .pdf and .png (300 dpi)
+-- tables/
|   +-- annotations_main.tsv          the snapshot all steps used
|   +-- assoc_*_results.tsv / .rds    test results (04, 07)
|   +-- collections/                  MoBIE collection tables (06, 09)
|   +-- ...                           tables of the single steps (see above)
+-- montages_f<factor>/    step 10
```

Runs from RStudio go to `C:/projects/trec_biobank/analysis/tem/rstudio/`.

---

## 9. Caveats

- **Cells of one sample are not independent.** Fisher, χ² and Kruskal–Wallis treat every cell as
  independent and give optimistic p-values for site / metadata questions. Where it matters (03, 11) a
  binomial GLMM with the sample as random effect is reported as well; the cluster × metadata tests of
  06 and the metadata tests of 07 have no such correction.
- **Uncertain = absent.** Every `?` is counted as absent (section 4.2), which slightly lowers the
  prevalences; the log and `01` show how many entries this affects.
- **Presence in a section, not in a cell.** The annotations come from one TEM section per cell, so
  "absent" means "not seen in this section"; small or polar structures are underestimated.
- **Annotation-driven associations.** Pairs that are linked by the annotation rules are excluded
  (`exclude_pairs`); `retic_net` is corrected for `cryst_rich_RN` (section 4.7).
- **Correlated features in the clustering.** Strongly correlated features carry the same information
  twice; see `clust_feature_correlation` and `drop_from_clustering`.
- **Bonferroni is conservative** (04, 07): with ~135 pairs a pair needs raw p < 0.00037.
