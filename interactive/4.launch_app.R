#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 4.launch_app.R
#
# Rebuild the app with our custom chat tab included, then launch it.
#
# ShinyCellModular discovers tabs by listing a modules directory, so the
# supported way to add one is to point `shinycellmodular.dir.src` at our own
# copy: the installed package's modules plus chat_llm.R. Nothing in the
# installed package is modified.
#
# Needs an API key in the environment BEFORE launching:
#   export ANTHROPIC_API_KEY=...      # or OPENAI_API_KEY
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(ShinyCellModular)
})

# --- network: auto-configure the HTTPS proxy --------------------------------
# This network only allows outbound HTTPS via a PAC-advertised proxy. A shell
# inherits HTTPS_PROXY from the profile; RStudio and containers do not. Probe
# first, and only fall back to PAC discovery if the probe fails, so this is a
# no-op wherever the network already works.
scm_ensure_proxy <- function(probe_url = "https://api.openai.com/v1/models",
                             verbose = TRUE) {
  say <- function(...) if (verbose) message(...)

  reachable <- function() {
    tryCatch({
      h <- curl::new_handle(timeout = 12, connecttimeout = 8)
      !is.null(curl::curl_fetch_memory(probe_url, handle = h))
    }, error = function(e) FALSE)
  }

  # Already working (shell already had the vars, or K8s injected them)?
  if (reachable()) {
    say("network: ", sub("^https://([^/]+).*", "\\1", probe_url),
        " reachable", if (nzchar(Sys.getenv("HTTPS_PROXY")))
          paste0(" via ", Sys.getenv("HTTPS_PROXY")) else " directly")
    return(invisible(TRUE))
  }

  # Discover candidates from the macOS PAC (wpad) config.
  cands <- character()
  pac_url <- tryCatch({
    s <- paste(system2("scutil", "--proxy", stdout = TRUE, stderr = FALSE),
               collapse = " ")
    u <- sub(".*ProxyAutoConfigURLString\\s*:\\s*(\\S+).*", "\\1", s)
    if (grepl("^https?://", u)) u else NA_character_
  }, error = function(e) NA_character_)

  if (!is.na(pac_url)) {
    say("reading PAC: ", pac_url)
    txt <- tryCatch(paste(readLines(pac_url, warn = FALSE), collapse = "\n"),
                    error = function(e) "")
    m <- regmatches(txt, gregexpr("PROXY\\s+[A-Za-z0-9._-]+:[0-9]+", txt))[[1]]
    cands <- unique(sub("^PROXY\\s+", "", m))
  }

  if (!length(cands)) {
    say("no proxy candidates found")
    return(invisible(FALSE))
  }
  say("proxy candidates: ", paste(cands, collapse = ", "))

  old <- Sys.getenv(c("HTTPS_PROXY", "HTTP_PROXY", "NO_PROXY"), unset = NA)
  for (p in cands) {
    Sys.setenv(HTTPS_PROXY = paste0("http://", p),
               HTTP_PROXY  = paste0("http://", p),
               # never proxy the Shiny server itself
               NO_PROXY    = "localhost,127.0.0.1,::1,.local")
    if (reachable()) {
      say("proxy: using ", p)
      return(invisible(TRUE))
    }
    say("proxy: ", p, " did not work")
  }

  # restore whatever was there
  for (k in names(old)) {
    if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, setNames(list(old[[k]]), k))
  }
  invisible(FALSE)
}

APP_DIR  <- Sys.getenv("SCM_APP_DIR", "app")
SRC_DIR  <- "modules_src"
PORT     <- as.integer(Sys.getenv("SCM_PORT", "7788"))
LAUNCH   <- !identical(Sys.getenv("SCM_NO_LAUNCH"), "1")

# A previous run (or anything else) may still hold the port. Rather than dying
# with "createTcpServer: address already in use", walk up until we find a free
# one and say which we picked.
scm_free_port <- function(from, tries = 20) {
  for (p in seq(from, from + tries)) {
    con <- suppressWarnings(try(
      socketConnection("127.0.0.1", port = p, server = FALSE,
                       blocking = FALSE, open = "r+", timeout = 1),
      silent = TRUE))
    if (inherits(con, "try-error")) return(p)   # nothing listening -> free
    close(con)
    message("port ", p, " is in use")
  }
  stop("No free port in ", from, "..", from + tries, call. = FALSE)
}

pkg_mod <- file.path(system.file(package = "ShinyCellModular"), "modules")
stopifnot("Cannot find installed ShinyCellModular modules" = dir.exists(pkg_mod))

# --- assemble modules_src: package modules + ours ---------------------------
# Our files win; everything else is refreshed from the installed package.
for (dt in list.dirs(pkg_mod, full.names = FALSE, recursive = FALSE)) {
  dest <- file.path(SRC_DIR, "modules", dt)
  dir.create(dest, showWarnings = FALSE, recursive = TRUE)
  for (f in list.files(file.path(pkg_mod, dt), pattern = "\\.R$", full.names = TRUE)) {
    tgt <- file.path(dest, basename(f))
    if (!file.exists(tgt) || !startsWith(basename(f), "chat_")) {
      file.copy(f, tgt, overwrite = TRUE)
    }
  }
}

custom <- list.files(file.path(SRC_DIR, "modules", "RNA"),
                     pattern = "^chat_.*\\.R$")
message("Custom tabs found: ", paste(sub("\\.R$", "", custom), collapse = ", "))

STOCK_TABS <- c("cellinfo_cellinfo", "cellinfo_geneexpr", "cellinfo3D_cellinfo3D",
                "genecoex", "violin_boxplot", "proportions", "bubble_heatmap",
                "pseudobulk", "genexpr_waffle", "split_violin")
ENABLED <- c(STOCK_TABS, sub("\\.R$", "", custom))

# --- warn early about the things that make the chat tab inert ---------------
pq_dir <- file.path(APP_DIR, "parquet")
if (!dir.exists(pq_dir) || !length(list.files(pq_dir, pattern = "\\.parquet$"))) {
  warning("No parquet/ summaries - run 3.build_duckdb.R or the chat tab cannot answer.",
          call. = FALSE, immediate. = TRUE)
}
if (!nzchar(Sys.getenv("ANTHROPIC_API_KEY")) && !nzchar(Sys.getenv("OPENAI_API_KEY"))) {
  warning("No ANTHROPIC_API_KEY / OPENAI_API_KEY set - the chat tab will load ",
          "but refuse to answer. Set one and restart R.",
          call. = FALSE, immediate. = TRUE)
} else {
  # Make the network work rather than telling the user to fix it.
  #
  # This network only allows outbound HTTPS through a proxy, advertised via a
  # PAC file (http://wpad/wpad.dat). A login shell inherits HTTPS_PROXY from the
  # profile; RStudio, being a GUI app, does NOT - so the chat used to fail at
  # question time with an opaque "SSL connect error".
  #
  # scm_ensure_proxy() probes the API, and only if that fails reads the PAC,
  # tries each advertised proxy, and keeps the first that works. Env vars set
  # here are inherited by the app's child R process (system2 below), so the
  # running app gets them too. No-ops on a network that already works, which
  # keeps it correct inside a container where K8s injects the proxy.
  api_host <- if (nzchar(Sys.getenv("ANTHROPIC_API_KEY")))
    "https://api.anthropic.com/v1/models" else "https://api.openai.com/v1/models"

  if (!scm_ensure_proxy(api_host)) {
    warning("Cannot reach ", sub("^https://([^/]+).*", "\\1", api_host),
            " even after trying every proxy the PAC advertises.\n",
            "  Check the VPN is connected, then retry.",
            call. = FALSE, immediate. = TRUE)
  }
}

# --- regenerate app.R with our tab list -------------------------------------
useShinyCellModular(
  out_dir                  = APP_DIR,
  shinycellmodular.dir.src = SRC_DIR,
  data_type                = "RNA",
  enabled_tabs             = ENABLED,
  overwrite_modules        = TRUE,
  app_title                = sprintf("%s explorer",
                                     Sys.getenv("SCM_DATASET", "pbmc5k"))
)

if (LAUNCH) {
  PORT <- scm_free_port(PORT)
  message("\nLaunching on http://127.0.0.1:", PORT)

  # Launch in a FRESH R process rather than calling shiny::runApp() here.
  #
  # The generated app.R resolves its own directory via get_app_dir(), which
  # prefers commandArgs()'s "--file=" over getwd(). Run from this wrapper,
  # "--file=" is 4.launch_app.R, so app_dir resolves to this directory and the
  # app dies with "Modules dir not found: <...>/interactive/modules".
  #
  # `R -e` sets no --file, so get_app_dir() falls through to getwd(), which
  # runApp() has already set to the app directory. This is also exactly how the
  # container starts it (see Dockerfile CMD), so local and deployed behaviour
  # match.
  code <- sprintf(
    "shiny::runApp('%s', port=%d, host='127.0.0.1', launch.browser=FALSE)",
    APP_DIR, PORT)
  status <- system2("R", c("-q", "-e", shQuote(code)))
  quit(status = status)
} else {
  message("\nBuilt only (SCM_NO_LAUNCH=1). Start with: shiny::runApp('", APP_DIR, "')")
}
