#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# render_report.R - render the report next to its .Rmd, with the runs in the
# file name, so a report with LK9 does not replace the one without it.
# ---------------------------------------------------------------------------
source("00.config.R")
out <- Sys.getenv("INTEGRATION_HTML_DIR", getwd())
f <- rmarkdown::render("08.integration_report.Rmd", output_file = paste0("integration_report_", TAG, ".html"), output_dir = out,
                       envir = new.env(parent = globalenv()), quiet = TRUE)
message("Report: ", f)
