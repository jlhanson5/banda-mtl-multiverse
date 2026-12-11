# paths.R — where outputs live. Sourced by the analysis scripts; run everything from the repository root.
#   output/results  model-level results (CSV)
#   output/figures  figure PNGs
#   output/tables   Table 1, and the clinical-status table (Supplementary Table S1)
#   output/logs     run logs and sessionInfo
#   supplement/build   supplement sources: Supplementary Results text, captions, locked figure PNGs,
#                      checksum lock file and the generated supplement_final.md
#   supplement/tables  supplementary tables (Markdown, Word) and the provisional-to-final number map
out_path <- function(f) {
  sub <- if (grepl("^table[0-9]", f)) "tables" else
    switch(tolower(tools::file_ext(f)), png = , pdf = "figures", txt = "logs", "results")
  d <- file.path("output", sub)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  file.path(d, f)
}
SUP_BUILD  <- "supplement/build"
SUP_TABLES <- "supplement/tables"

# Vector PDF device for figure exports: macOS's Quartz PDF on a Mac (no XQuartz/Cairo needed),
# cairo_pdf elsewhere. Both embed fonts and keep Unicode such as the "≥" sign.
pdf_device <- function(filename, width, height, bg = "white", ...) {
  if (isTRUE(capabilities("aqua"))) grDevices::quartz(type = "pdf", file = filename, width = width, height = height, bg = bg)
  else grDevices::cairo_pdf(filename, width = width, height = height, bg = bg)
}
