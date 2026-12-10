# paths.R — where outputs live. Sourced by the analysis scripts; run everything from the repository root.
#   output/results  model-level results (CSV)
#   output/figures  figure PNGs
#   output/tables   Tables 1 and 2 (CSV, Markdown, Word)
#   output/logs     run logs and sessionInfo
#   supplement/build   supplement sources: locked figure PNGs, captions, checksum lock file
#   supplement/tables  supplementary tables and the full multiverse results
out_path <- function(f) {
  sub <- if (grepl("^table[0-9]", f)) "tables" else
    switch(tolower(tools::file_ext(f)), png = "figures", txt = "logs", "results")
  d <- file.path("output", sub)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  file.path(d, f)
}
SUP_BUILD  <- "supplement/build"
SUP_TABLES <- "supplement/tables"
