## Downloads every tab of a Google sheet as a tsv into a new snapshot folder
## <overview_root>/input/<YYYYmmdd_HHMMSS>/ (one <tab>.tsv per tab, all columns as text) plus
## snapshot_info.tsv (tab name, file, rows, columns) and source.txt (sheet URL, title, time).
##
## usage: Rscript download_sheet_snapshot.R [sheet_url] [out_root]
##   sheet_url  default: env OVERVIEW_MAPPING_SHEET
##   out_root   default: <overview_root>/input (analysis/paths.R)
## env:   TREC_GOOGLE_KEY = service-account key (the sheet must be shared with it), otherwise
##        interactive Google login

library(tidyverse)
library(googlesheets4)

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
  dir <- if (is.na(f)) file.path(if (.Platform$OS.type == "windows") "C:/repos" else "/mnt/c/repos", "trec_biobank/analysis/overview") else dirname(normalizePath(f))
  source(file.path(dir, "..", "paths.R"), local=globalenv())
})

args <- commandArgs(trailingOnly=TRUE)
sheet_url <- if (length(args) >= 1 && nzchar(args[1])) args[1] else Sys.getenv("OVERVIEW_MAPPING_SHEET")
out_root <- if (length(args) >= 2 && nzchar(args[2])) args[2] else file.path(trec_paths$overview, "input")
if (!nzchar(sheet_url)) stop("No sheet URL: pass it as first argument or set OVERVIEW_MAPPING_SHEET")

if (file.exists(trec_paths$google_key)) gs4_auth(path=trec_paths$google_key)

meta <- gs4_get(sheet_url)
tabs <- meta$sheets$name
out_dir <- file.path(out_root, format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(out_dir, recursive=TRUE)
message("Sheet: ", meta$name, " (", length(tabs), " tabs)\nOutput: ", out_dir)

## file name from the tab name: characters that are not allowed in file names replaced by "_"
file_of <- function(tab) paste0(str_replace_all(tab, "[^A-Za-z0-9._-]+", "_"), ".tsv")
stopifnot(!anyDuplicated(file_of(tabs)))

info <- map_dfr(tabs, function(tab) {
  ## all as text, empty cells stay empty (no NA strings in the tsv)
  t <- read_sheet(meta, sheet=tab, col_types="c", .name_repair="minimal")
  write_tsv(t, file.path(out_dir, file_of(tab)), na="")
  message(sprintf("  %-40s %6d rows %4d cols", tab, nrow(t), ncol(t)))
  Sys.sleep(1)   # stay below the read quota of the Sheets API (60 reads / min)
  tibble(tab=tab, file=file_of(tab), rows=nrow(t), cols=ncol(t))
})

write_tsv(info, file.path(out_dir, "snapshot_info.tsv"))
writeLines(c(
  paste("sheet:", meta$name),
  paste("url:", sheet_url),
  paste("id:", meta$spreadsheet_id),
  paste("time:", format(Sys.time()))
), file.path(out_dir, "source.txt"))
message("Done: ", nrow(info), " tabs")
