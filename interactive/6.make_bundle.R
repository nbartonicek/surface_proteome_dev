#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 6.make_bundle.R
#
# Turn the local `app/` into a portable bundle for containerised deployment.
#
# The container model (from the package's own Dockerfile and
# dev/shinyproxy-portable-design.md) is:
#
#   ONE image with all R packages baked in
#   + the DATASET mounted at runtime as a volume
#
# So the bundle produced here is data, not code-in-an-image. It gets mounted at
# /data (SCMODULAR_DATA_DIR) by docker/Kubernetes.
#
# makeShinyCellModularPortable() rewrites app.R to read its settings from
# app_config.yml at runtime instead of baked-in literals, and records the
# ShinyCellModular version it was built with. The app compares that against the
# installed version at startup, so the IMAGE MUST CARRY THE SAME VERSION or the
# bundle will be rejected. See Dockerfile.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(ShinyCellModular)
})

APP_DIR    <- Sys.getenv("SCM_APP_DIR", "app")
BUNDLE_DIR <- Sys.getenv("SCM_BUNDLE_DIR", "bundle")

stopifnot("Run 4.launch_app.R (or 2.build_app.R) first" =
            file.exists(file.path(APP_DIR, "app.R")))

# IMPORTANT: makeShinyCellModularPortable() REWRITES out_dir/app.R in place,
# turning it into a skeleton that reads app_config.yml at runtime. Since
# app_config.yml is written into bundle_dir and not into out_dir, that leaves
# the local app/ broken ("Modules dir not found").
#
# So run it against a throwaway COPY of app/, and leave app/ untouched.
work_dir <- file.path(tempdir(), paste0("scm_portable_", Sys.getpid()))
unlink(work_dir, recursive = TRUE, force = TRUE)
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(work_dir, recursive = TRUE, force = TRUE), add = TRUE)

file.copy(list.files(APP_DIR, full.names = TRUE, all.files = TRUE,
                     no.. = TRUE),
          work_dir, recursive = TRUE)
message("Working on a copy of ", APP_DIR, " (local app/ is left untouched)")

makeShinyCellModularPortable(
  out_dir    = work_dir,
  bundle_dir = BUNDLE_DIR,
  overwrite  = TRUE
)

# --- carry across what the portable step does not know about ----------------
# Our chat tab reads app/parquet/. That is not a ShinyCell assay directory, so
# makeShinyCellModularPortable() has no reason to copy it.
pq_src <- file.path(APP_DIR, "parquet")
if (dir.exists(pq_src)) {
  file.copy(pq_src, BUNDLE_DIR, recursive = TRUE, overwrite = TRUE)
  message("Copied parquet/ into the bundle (",
          length(list.files(file.path(BUNDLE_DIR, "parquet"))), " files)")
} else {
  warning("No app/parquet - the chat tab will have nothing to query. ",
          "Run 3.build_duckdb.R.", call. = FALSE, immediate. = TRUE)
}

# --- record the version the bundle expects, so the image can match ----------
scm_ver <- as.character(packageVersion("ShinyCellModular"))
writeLines(scm_ver, file.path(BUNDLE_DIR, "SCM_VERSION"))

cfg <- file.path(BUNDLE_DIR, "app_config.yml")
if (file.exists(cfg)) {
  message("\n--- app_config.yml ---")
  writeLines(readLines(cfg))
}

sz <- sum(file.info(list.files(BUNDLE_DIR, recursive = TRUE,
                               full.names = TRUE))$size, na.rm = TRUE)
message("\nBundle: ", normalizePath(BUNDLE_DIR))
message("Contents: ", paste(list.files(BUNDLE_DIR), collapse = ", "))
message(sprintf("Size: %.1f MB", sz / 1e6))
message("\nBuilt against ShinyCellModular ", scm_ver,
        " - the image MUST install this same version.")
message("\nTest it the way the container will run it:")
message("  R -e \"shiny::runApp('", BUNDLE_DIR,
        "', host='127.0.0.1', port=3838)\"")
