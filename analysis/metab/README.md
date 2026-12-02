# Metabarcoding analysis (`analysis/metab/`)

Downstream analysis of the 16S/18S V4-V5 metabarcoding data of the TREC samples: sample QC,
community composition, diversity, trophic modes and maps. Input is the output of the upstream
pipeline (nf-core/ampliseq + the taxonomy workflow in `metab/`) and the sample mapping table.

Contents

1. [Overview](#1-overview)
2. [How to run](#2-how-to-run)
3. [Tools and packages](#3-tools-and-packages)
4. [Upstream: where the input comes from](#4-upstream-where-the-input-comes-from)
5. [Settings (common.R)](#5-settings-commonr)
6. [Which samples go into which step](#6-which-samples-go-into-which-step)
7. [The steps](#7-the-steps) – `01` … `07`
8. [Output folder](#8-output-folder)
9. [Caveats](#9-caveats)

---

## 1. Overview

| Step | Script | What | Needs |
|---|---|---|---|
| 01 | `01_prepare_data.R` | read taxonomy + counts + sample mapping, organelle reclassification, plotting groups → `data/*.rds` | – |
| 02 | `02_sample_qc.R` | read depth, read categories per sample, negative controls, missing samples | 01 |
| 03 | `03_composition.R` | community composition per sample (18S, 16S, plastids), coarse and fine level | 01 |
| 04 | `04_diversity.R` | alpha diversity, Bray–Curtis PCoA, PERMANOVA (18S and 16S) | 01 |
| 05 | `05_trophic_modes.R` | trophic mode of every 18S ASV (PR2 names → Tara W4), share per sample | 01 |
| 06 | `06_trophic_modes_map.R` | trophic modes per site and size fraction on a map of Europe | 01, 05 |
| 07 | `07_tem_groups_map.R` | 18S reads grouped into the major groups of the TEM screen, on a map | 01 |

Shared code:

| File | Content |
|---|---|
| `common.R` | paths (from `analysis/paths.R`), output folders, analysis settings, `save_plot()`, `lump_top()`, category colours |
| `map_common.R` | site coordinates, base map of Europe, stacked bars on the map (06, 07) |
| `run_analysis.sh` | runs the steps in the container, one output folder per run |
| `fncts.R`, `ov_map_plot.R` | **legacy** code of the earlier `trec_metaB` repository (interactive exploration, hard-coded cluster paths); not used by any step |

Two results feed the TEM analysis: `tables/06_trophic_modes_site_fraction.tsv` and
`tables/05_trophic_mode_per_sample.tsv` are read by `analysis/tem/13_trophic_map_combined.R`.

---

## 2. How to run

**Launcher (recommended).** In `analysis/launcher.sh` set `MODULES="metab"` and `METAB_STEPS`
(empty = all), check `METAB_TAXONOMY_DIR` and `METAB_MAPPING`, then

```bash
bash /mnt/c/repos/trec_biobank/analysis/launcher.sh
```

**Directly.**

```bash
bash analysis/metab/run_analysis.sh <outdir> <taxonomy_dir> [step ...]
# e.g. ... /mnt/c/projects/trec_biobank/analysis/metab /mnt/c/projects/trec_biobank/metab/ampliseq_2026-11-19/taxonomy
```

- Every run creates `<outdir>/<YYYYmmdd_HHMMSS>_<ampliseq run>/` (the ampliseq run name is the
  folder above `taxonomy/`) with `data/`, `plots/`, `tables/`, `run_info.txt` (date, inputs, steps,
  container, git commit, flag for uncommitted changes) and `run.log`.
- Every step needs `data/` of `01` from the same run (so `01` must be in every run); `06` also needs
  the table of `05`.

Environment variables:

| Variable | Meaning | Default |
|---|---|---|
| `METAB_TAXONOMY_DIR` | output folder of the taxonomy workflow | set by `run_analysis.sh` |
| `METAB_OUTDIR` | output folder of the run | set by `run_analysis.sh` |
| `METAB_MAPPING` | `sample_mapping.tsv` | `<data_root>/metab/sample_mapping.tsv` |
| `METAB_W4_DB` | Tara W4 barcode database (step 05) | `<data_root>/analysis/databases/Database_W4_barcode_occurences.tsv` |
| `R_SIF`, `BINDS` | container and bind paths | `/mnt/c/container/r_analysis.sif`, `/mnt/c,/tmp` |

**In RStudio:** every script can be run line by line; without the env variables the outputs go to
`<data_root>/analysis/metab/rstudio/`.

---

## 3. Tools and packages

| Tool / package | Used for | Steps |
|---|---|---|
| R in the container `/mnt/c/container/r_analysis.sif` (`container/r_analysis.def`), apptainer | all steps | all |
| tidyverse (dplyr, tidyr, readr, purrr, stringr, ggplot2) | data handling, plots | all |
| data.table | fast reading / melting of the large count table and the W4 database (`fread`, `melt`) | 01, 05 |
| vegan | rarefaction (`rrarefy`), Shannon index (`diversity`), Bray–Curtis (`vegdist`), PERMANOVA (`adonis2`) | 04 |
| stats (base R) | PCoA (`cmdscale`) | 04 |
| patchwork | multi-panel figures | 04 |
| scales | axis labels, palettes | several |
| sf, rnaturalearth | maps: Natural Earth countries (scale `medium`), orthographic projection | 06, 07 |

Upstream (not run here, see section 4): nf-core/ampliseq 2.18.0 (Cutadapt 5.2, DADA2), barrnap,
DADA2 1.38 `assignTaxonomy`, SILVA 138.2, PR2 5.1.1.

Random numbers: `set.seed(1)` in 04 (rarefaction, PERMANOVA permutations).

---

## 4. Upstream: where the input comes from

Documented in detail in the main `README.md` (section Metabarcoding) and `metab/AMPLISEQ_SETUP.md`;
in short:

1. **Amplicon:** primers 515F-Y / 926R (16S V4-V5), which amplify prokaryotic and organellar 16S
   **and** eukaryotic 18S in one mixed library.
2. **nf-core/ampliseq 2.18.0:** primer removal with Cutadapt (`--revcomp`, because the library has
   both read orientations), DADA2 denoising with one error model per sequencing run (flowcell) →
   ASVs and the ASV × sample count table. Taxonomy is skipped in ampliseq.
3. **Taxonomy workflow (`metab/taxonomy/wfTAXONOMY.nf`):**
   - `SPLITASVS`: barrnap assigns every ASV a kingdom; the kingdom with the lowest e-value wins:
     bacteria / archaea / mitochondria → 16S set, eukaryotes → 18S set, no hit → both sets.
   - `ASSIGNTAXONOMY`: DADA2 `assignTaxonomy` (naive Bayesian classifier, minBoot 50): 16S against
     SILVA 138.2 (to genus), 18S against PR2 5.1.1 (to species).
   - `SELECTORGANELLES` / `ASSIGNORGANELLES`: ASVs that SILVA calls Chloroplast or Mitochondria are
     classified again against PR2, whose organelle 16S references are labelled with the eukaryotic
     host → host lineage of plastids / mitochondria.
   - `MERGETAXONOMY`: `asv_taxonomy.tsv` (lineage, lowest rank, bootstrap, `category` = prokaryote /
     plastid / mitochondrion / eukaryote_nuclear / unassigned, all SILVA and PR2 columns, organelle
     host lineage) and `asv_table_taxonomy.tsv` (counts per sample).
4. **Sample mapping (`metab/make_sample_mapping.R`):** joins the ENA file list (run accession ERR…,
   BioSample SAMEA…) with the sampling sheet (barcode = BioSample number without `SAMEA`) →
   `sample_mapping.tsv`, one row per sequencing run with site, date, time of day, size fraction,
   replicate, sample type (environmental / control), sequencing batch, flowcell, TARA flag.

---

## 5. Settings (`common.R`)

| Setting | Value | Meaning |
|---|---|---|
| `min_sample_reads` | 10 000 | environmental samples with fewer reads in the ASV table fail QC (`pass_qc = FALSE`) |
| `top_n_groups` | 12 | taxa shown individually in the composition plots, the rest as "other" (`lump_top()`: the n groups with most reads) |
| `category_colours` | | colours of prokaryote / plastid / mitochondrion / eukaryote_nuclear / nucleomorph / unassigned |

Settings of single steps are at the top of the scripts (e.g. `min_category_reads` in 04,
`w4_synonyms` in 05, `group_rules` in 07).

---

## 6. Which samples go into which step

`pass_qc` (set in 01) = environmental sample **and** metadata present **and** ≥ `min_sample_reads`
reads in the ASV table.

| Step | Samples |
|---|---|
| 02 | all environmental samples in the count table (QC is shown, not applied); controls for part 3 |
| 03, 04, 07 | `pass_qc` only |
| 05 | every sample in the count table (environmental and controls, no QC filter) |
| 06 | environmental samples with site and size fraction (from the table of 05) |

---

## 7. The steps

### 01 – Prepare data (`01_prepare_data.R`)

1. **ASV taxonomy** (`asv_taxonomy.tsv`). If the taxonomy run has no organelle host columns
   (older runs), they are added empty.
2. **Organelle hits in PR2 moved out of the 18S eukaryotes.** PR2 contains organelle references tagged
   in their names: `:plas`, `:apic`, `:chro` (plastid, apicoplast, chromatophore 16S), `:mito`
   (mitochondrial 16S), `:nucl` (nucleomorph 18S of cryptophytes and chlorarachniophytes). The taxonomy
   workflow calls every PR2-classified ASV `eukaryote_nuclear`, also when its best hit is such a
   reference. These ASVs are moved to `plastid`, `mitochondrion` or `nucleomorph`, and their host
   lineage = the PR2 lineage without the tags. Reason: nucleomorph reads would count cryptophyte /
   chlorarachniophyte cells twice, and organelle reads are not nuclear 18S.
3. **Host lineage** split into the PR2 ranks (`host_Domain` … `host_Species`).
4. **Plotting groups** per ASV, from the reference that fits its category:

   | category | `group_coarse` | `group_fine` |
   |---|---|---|
   | eukaryote_nuclear | PR2 Subdivision (else Division, Supergroup) | PR2 Class |
   | prokaryote | SILVA Phylum (else Kingdom) | SILVA Class |
   | plastid / mitochondrion / nucleomorph | host Subdivision (else Division) | host Class |

   Missing levels are filled with "… (class unknown)" / "unclassified …" / "host unknown".
5. **Counts:** only the columns of runs in the sample mapping are read (`data.table::fread`), melted
   to long format, zero counts dropped.
6. **Samples:** sample mapping + total reads, number of ASVs and reads per category; `label` for plots;
   `in_count_table`; `pass_qc` (section 6).

Output: `data/asv_info.rds`, `data/counts_long.rds`, `data/samples.rds`,
`tables/samples_with_read_totals.tsv`.

### 02 – Sample QC (`02_sample_qc.R`)

1. **Read depth** (`plots/02_read_depth`): reads per environmental sample (log scale), per site,
   coloured by sequencing batch, line at `min_sample_reads`. Failing samples are printed to the log.
2. **Read categories** (`plots/02_read_categories`, `tables/02_category_share_median_per_site.tsv`):
   share of prokaryote / plastid / mitochondrion / eukaryote 18S / nucleomorph / unassigned reads per
   sample, per site and size fraction; median share per site.
3. **Negative controls** (`tables/02_control_asvs.tsv`): every ASV found in a blank, with its reads in
   the blanks and its mean relative abundance and prevalence (fraction of samples where present) in
   the QC-passing 2024 samples (the blanks were sequenced in the 2024 run). Descriptive – no
   decontamination is applied.
4. **Samples without data** (`tables/02_samples_not_in_count_table.tsv`): samples of the mapping that
   are not in the count table.

### 03 – Composition (`03_composition.R`)

16S and 18S come from one mixed amplicon, so their read numbers are not comparable with each other.
Relative abundances are therefore computed **within each category separately**:

| Set | Reads | Groups |
|---|---|---|
| Eukaryotes (18S, PR2) | share of the `eukaryote_nuclear` reads | coarse = PR2 Subdivision, fine = PR2 Class |
| Prokaryotes (16S, SILVA) | share of the `prokaryote` reads | coarse = Phylum, fine = Class |
| Plastids (16S, PR2 host) | share of the `plastid` reads | host Subdivision / host Class |

Per set and level: the 12 groups with most reads are shown, the rest = "other"; stacked bars per
sample (ordered by date), faceted by site and size fraction (`plots/03_composition_<set>_<level>`).
Table `tables/03_mean_share_<set>_<level>.tsv`: mean share per site and size fraction, every sample
weighted equally. Descriptive.

### 04 – Diversity (`04_diversity.R`)

Separately for **18S eukaryotes** and **16S prokaryotes**. A sample needs ≥ `min_category_reads` =
2 000 reads in the category.

1. **Alpha diversity** (`plots/04_alpha_<set>`, `tables/04_alpha_diversity.tsv`): every sample is
   **rarefied once** (random subsampling without replacement, `vegan::rrarefy`) to the read number of
   the smallest sample of the set; then **observed ASVs** (richness) and the **Shannon index**
   (`vegan::diversity`, natural log). Box plots per site and size fraction. No test.
2. **Beta diversity:** **Bray–Curtis** dissimilarity (`vegan::vegdist`) on **relative abundances**
   (not rarefied); **PCoA** (classical multidimensional scaling, `cmdscale`, 3 axes; % variation =
   eigenvalue / sum of the positive eigenvalues). Plots:
   - `04_pcoa_<set>`: axes 1–2, colour = site, shape = size fraction
   - `04_pcoa3_<set>`: axes 1–2, shape = site, colour = axis 3
   - `04_pcoa3_by_fraction_shared_axes_<set>`: the same ordination, one panel per size fraction
   - `04_pcoa3_by_fraction_separate_<set>`: a separate PCoA per size fraction (only fractions with
     ≥ 5 samples), own axes
   - coordinates in `tables/04_pcoa_coordinates_<set>.tsv`
3. **PERMANOVA** (`tables/04_permanova.tsv`): `vegan::adonis2(bray_curtis ~ site + size_fraction,
   by = "margin", permutations = 999)`: permutational multivariate analysis of variance; marginal
   tests (each term after accounting for the other); R² = share of the variation explained, p from
   999 permutations.

### 05 – Trophic modes (`05_trophic_modes.R`)

Trophic mode of the 18S ASVs from the **Tara Oceans W4 database** (de Vargas et al. 2015).

- W4 is 18S **V9**, our amplicon is 18S **V4-V5**, so ASVs cannot be matched by sequence. W4 gives one
  trophic mode per taxon, so the ASVs are matched **by their PR2 names**:
  1. PR2 species (`genus_epithet`) against the W4 species, else
  2. PR2 genus against the W4 genus.
  No match above genus level (modes differ within families), no manual corrections.
- **W4 lookup** (cached as `data/w4_trophic_lookup.rds`, rebuilt when the database is newer): from
  the W4 lineages (`lineage`, `trophism`) every genus token (capitalised, optional clade number) and
  genus + lower-case epithet (species) is extracted; names normalised (lower case, clade numbers like
  `Gyrodinium_05` removed, old names translated via `w4_synonyms`, e.g. Neoceratium → Tripos). Per
  taxon the **majority mode** of its W4 barcodes is taken; `purity` = share of the taxon's barcodes
  with that mode, `w4_barcodes` = number of barcodes.
- **Modes:** phototroph (has a plastid, mixotrophs included), heterotroph, photosymbiosis (hosts of
  photosymbionts / kleptoplastidy), Metazoa. ASVs without a mode: "NA: genus not in W4" (PR2 genus
  known, W4 has no mode for it) or "NA: no genus (PR2)" (no genus, or only a placeholder like
  `Dinophyceae_XXX`).
- **Shares per sample** within the 18S (`eukaryote_nuclear`) reads, for all eukaryotes and for the
  dinoflagellates only (PR2 Class Dinophyceae).

Output: `tables/05_asv_trophic_modes.tsv` (one row per 18S ASV: taxonomy, reads, match rank and
taxon, mode, purity), `tables/05_trophic_mode_per_sample.tsv`, `plots/05_trophic_modes_eukaryotes`,
`plots/05_trophic_modes_dinoflagellates` (stacked bars per sample; subtitle = median share without a
mode). Descriptive.

### 06 – Trophic mode map (`06_trophic_modes_map.R`)

From the table of 05 (environmental samples with site and size fraction): **mean share** of each
mode per site × size fraction, every sample weighted equally (`tables/06_trophic_modes_site_fraction.tsv`,
also used by `analysis/tem/13`). One stacked bar per size fraction, standing on the site on a map of
Europe (`map_common.R`: Natural Earth countries, orthographic projection `+proj=ortho +lat_0=52
+lon_0=5`; sites too close to each other are moved by `dx` / `dy` with a line to the real position).
Output `plots/06_trophic_modes_map_dinoflagellates`, `plots/06_trophic_modes_map_eukaryotes`.

### 07 – TEM major groups map (`07_tem_groups_map.R`)

The 18S reads grouped like the major groups of the TEM annotation, to compare sequencing with the
imaged cells.

- Every 18S ASV is put into a group by `group_rules`: one PR2 rank and the names at that rank, checked
  from top to bottom, first match wins (narrow groups before their parents); no match → "Others".
  Current rules: Metazoa (Subdivision), Land plants (Class Embryophyceae), Haptophytes (Division
  Haptophyta), Dinoflagellates (Subdivision Dinoflagellata, incl. Syndiniales and Noctilucophyceae),
  Diatoms (Classes Mediophyceae, Coscinodiscophyceae, Bacillariophyceae, Diatomeae_X), Ciliates
  (Subdivision Ciliophora), Rhizaria (Division). Dictyocha and Flagellates rules are present but
  commented out.
- `exclude_metazoa` and `exclude_land_plants` (both `TRUE`): Metazoa (~half of the 18S reads, not
  single cells in the TEM screen) and land plants (pollen / terrestrial input) are left out of the
  total, so the shares are shares of the non-metazoan, non-plant 18S reads.
- Mean share per site × size fraction over the QC-passing samples (every sample weighted equally).
- Eight map versions: all size fractions / only `selected_fractions` (10-40, 20-200, 5-40, 5-200,
  10-200) × vertical / horizontal bars × normal / large bars (`large_bar_scale` 1.25).

Output: `plots/07_tem_groups_map*`, `tables/07_tem_group_per_sample.tsv`,
`tables/07_tem_groups_site_fraction.tsv`, `tables/07_tem_group_lineages.tsv` (which PR2 lineages went
into which group, to check the rules). Descriptive.

---

## 8. Output folder

```
<data_root>/analysis/metab/<YYYYmmdd_HHMMSS>_<ampliseq run>/
+-- run_info.txt, run.log
+-- data/        asv_info.rds, counts_long.rds, samples.rds, w4_trophic_lookup.rds
+-- tables/      <step>_*.tsv
+-- plots/       <step>_*.pdf / .png (150 dpi)
```

---

## 9. Caveats

- **Site and sequencing batch are confounded:** every site was sequenced in exactly one batch (2023 or
  2024), so site effects (PCoA, PERMANOVA) include any batch effect.
- **16S and 18S share one amplicon:** their read numbers are not comparable; shares are always within
  one category.
- **Read shares are not cell numbers:** 18S copy numbers differ strongly between taxa (dinoflagellates
  have very many), so read shares overestimate some groups compared with cell counts (relevant for the
  comparison with TEM in 07 and in `analysis/tem/13`).
- **PERMANOVA** is sensitive to differences in dispersion between groups as well as in location; no
  dispersion test (`betadisper`) is run.
- **One rarefaction draw:** alpha diversity uses a single random subsample per sample.
- **Trophic modes by name:** one mode per genus from a V9 database; genera with mixed modes get the
  majority mode (see `purity`); unmatched reads are shown as NA.
- **No decontamination:** the blank ASVs are listed (02) but not removed.
