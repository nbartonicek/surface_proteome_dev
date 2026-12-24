#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 7.test_chat.R
#
# End-to-end test of the LLM loop, headless. Proves that the model actually
# calls the tools and grounds its answer in the data, without opening a browser.
#
#   export ANTHROPIC_API_KEY=...
#   Rscript 7.test_chat.R
#
# Scope: this smoke-tests the ellmer WIRING (tool registration, tool dispatch,
# grounded answers). 5.test_tools.R remains the authority on whether the SQL
# returns correct numbers - run that first; it needs no API key and no network.
#
# This script makes real, billable API calls. It asks 4 short questions.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(duckdb); library(DBI); library(ellmer)
})

APP_DIR <- Sys.getenv("SCM_APP_DIR", "app")
PQ_DIR  <- file.path(APP_DIR, "parquet")

if (!nzchar(Sys.getenv("ANTHROPIC_API_KEY")) &&
    !nzchar(Sys.getenv("OPENAI_API_KEY"))) {
  cat("No ANTHROPIC_API_KEY / OPENAI_API_KEY set - nothing to test.\n",
      "This script needs a key; 5.test_tools.R does not.\n")
  quit(status = 0)
}
stopifnot("Run 3.build_duckdb.R first" = dir.exists(PQ_DIR))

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

scm_ensure_proxy()

con <- dbConnect(duckdb::duckdb())
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
for (f in list.files(PQ_DIR, pattern = "\\.parquet$", full.names = TRUE)) {
  dbExecute(con, sprintf("CREATE VIEW %s AS SELECT * FROM read_parquet('%s')",
                         tools::file_path_sans_ext(basename(f)), normalizePath(f)))
}

# Record which tools the model actually invokes, so we can assert it used them
# rather than answering from its own pretraining.
called <- new.env(parent = emptyenv()); called$log <- character()

df_md <- function(d) paste(capture.output(print(d)), collapse = "\n")

tool_top <- ellmer::tool(
  function(feature, grouping = "cell_type", assay = "RNA", n = 5) {
    called$log <- c(called$log, "top_expressing_groups")
    tbl <- if (assay == "ADT") "adt_summary" else "expr_summary"
    d <- dbGetQuery(con, sprintf(
      "SELECT \"group\", round(mean_expr,3) AS mean_expr,
              round(pct_expr,1) AS pct_expr FROM %s
        WHERE lower(feature)=lower(?) AND grouping=?
        ORDER BY mean_expr DESC LIMIT ?", tbl), list(feature, grouping, n))
    if (!nrow(d)) sprintf("No feature '%s' in %s.", feature, assay) else df_md(d)
  },
  description = "Rank groups by mean expression of a feature. assay: RNA or ADT.",
  arguments = list(
    feature  = ellmer::type_string("Gene or protein name"),
    grouping = ellmer::type_string("Grouping column"),
    assay    = ellmer::type_enum(c("RNA", "ADT"), "Assay"),
    n        = ellmer::type_integer("How many groups")),
  name = "top_expressing_groups"
)

tool_desc <- ellmer::tool(
  function() {
    called$log <- c(called$log, "describe_dataset")
    df_md(dbGetQuery(con, "SELECT * FROM dataset_info"))
  },
  description = "Dataset facts: cells, genes, assays, groupings.",
  name = "describe_dataset"
)

tool_find <- ellmer::tool(
  function(pattern, assay = "RNA") {
    called$log <- c(called$log, "find_features")
    tbl <- if (assay == "ADT") "adt_summary" else "expr_summary"
    d <- dbGetQuery(con, sprintf(
      "SELECT DISTINCT feature FROM %s WHERE feature ILIKE ? LIMIT 25", tbl),
      list(paste0("%", pattern, "%")))
    if (!nrow(d)) "no match" else paste(d$feature, collapse = ", ")
  },
  description = "Find feature names matching a substring.",
  arguments = list(pattern = ellmer::type_string("Substring"),
                   assay = ellmer::type_enum(c("RNA", "ADT"), "Assay")),
  name = "find_features"
)

new_chat <- function() {
  sys <- paste(
    "You are analysing a single-cell dataset. Use the tools for every factual",
    "claim; never answer from prior knowledge. If a tool returns nothing, say",
    "so plainly. Be terse - two sentences maximum.")
  provider <- tolower(Sys.getenv("SCM_PROVIDER", ""))
  if (!nzchar(provider)) {
    provider <- if (nzchar(Sys.getenv("ANTHROPIC_API_KEY"))) "anthropic" else "openai"
  }
  cl <- if (identical(provider, "openai")) {
    ellmer::chat_openai(system_prompt = sys,
                        model = Sys.getenv("SCM_MODEL", "gpt-4o"))
  } else {
    ellmer::chat_anthropic(system_prompt = sys,
                           model = Sys.getenv("SCM_MODEL", "claude-sonnet-4-5"))
  }
  cl$register_tools(list(tool_desc, tool_top, tool_find))
  cl
}

# question, must-mention regex, must-have-called-a-tool
cases <- list(
  list(q = "Which cell type expresses MS4A1 most?",       expect = "\\bB\\b",     tool = TRUE),
  list(q = "How many cells are in this dataset?",          expect = "4184|4,184", tool = TRUE),
  list(q = "Which cell type has the highest CD19 protein?", expect = "\\bB\\b",   tool = TRUE),
  # The honesty check: platelets are absent. A grounded model says so.
  list(q = "How many platelets are there? Answer only from the data.",
       expect = "no|none|absent|not (present|detected|find)|zero", tool = TRUE)
)

pass <- 0L; fail <- 0L
for (i in seq_along(cases)) {
  cs <- cases[[i]]
  called$log <- character()
  cl <- new_chat()
  cat(sprintf("\n[%d] Q: %s\n", i, cs$q))
  ans <- tryCatch(cl$chat(cs$q, echo = "none"),
                  error = function(e) paste("ERROR:", conditionMessage(e)))
  cat("    A:", gsub("\n", " ", substr(ans, 1, 260)), "\n")
  cat("    tools called:",
      if (length(called$log)) paste(unique(called$log), collapse = ", ") else "(none)", "\n")

  ok_txt  <- grepl(cs$expect, ans, ignore.case = TRUE, perl = TRUE)
  ok_tool <- !cs$tool || length(called$log) > 0
  if (ok_txt && ok_tool) { pass <- pass + 1L; cat("    PASS\n") }
  else {
    fail <- fail + 1L
    cat("    FAIL:",
        if (!ok_tool) "answered without calling any tool (ungrounded). "
        else "", if (!ok_txt) sprintf("expected /%s/ in answer.", cs$expect) else "", "\n")
  }
}

cat(sprintf("\n%d passed, %d failed\n", pass, fail))
quit(status = if (fail > 0) 1 else 0)
