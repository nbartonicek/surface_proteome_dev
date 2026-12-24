# Ask questions about the dataset in plain language; the LLM answers by calling
# R functions that query the precomputed DuckDB summaries, and can drive the
# plot panel on the right.
#
# id     = "chat_llm"
# title  = "Ask the Data"
#
# Design rule: every tool below hits DuckDB, never the Seurat object. The only
# exception is single-feature expression for plotting, which reads one row from
# sc1counts.h5 via the sc1gene index - the same access pattern the other tabs use.
#
# Requires an API key in the environment before the app starts, e.g.
#   export ANTHROPIC_API_KEY=...     (or OPENAI_API_KEY)
# The tab degrades to an explanatory message if no key is present.

############################################### Functions ############################################

# base R only exports %||% from 4.4.0; define it locally so this module also
# works on older R in someone else's container.
if (!exists("%||%")) `%||%` <- function(x, y) if (is.null(x)) y else x

# Locate the parquet/ directory written by 3.build_duckdb.R. It sits beside the
# app, one level up from dir_inputs.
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

sc_find_parquet <- function(dir_inputs) {
  cand <- c(file.path(dir_inputs, "parquet"),
            file.path(dirname(dir_inputs), "parquet"),
            file.path(dirname(dirname(dir_inputs)), "parquet"))
  hit <- cand[dir.exists(cand)]
  if (length(hit) && length(list.files(hit[1], pattern = "\\.parquet$"))) {
    hit[1]
  } else NA_character_
}

# In-memory DuckDB with views over the parquet files.
#
# Deliberately NOT a persistent .duckdb file: this project lives on an SMB
# share that does not support the file locks DuckDB requires. In-memory + views
# avoids locking entirely and works on any filesystem.
sc_connect_parquet <- function(pq_dir) {
  con <- DBI::dbConnect(duckdb::duckdb())
  for (f in list.files(pq_dir, pattern = "\\.parquet$", full.names = TRUE)) {
    DBI::dbExecute(con, sprintf(
      "CREATE VIEW %s AS SELECT * FROM read_parquet('%s')",
      tools::file_path_sans_ext(basename(f)), normalizePath(f)))
  }
  con
}

# Read one feature's expression vector out of the H5, using the sc1gene index.
#
# There are TWO h5 files in the prep output and they have different layouts:
#   sc1gexpr.h5   grp/data           <- the one modules read (gene x cell)
#   sc1counts.h5  counts/{i,p,x,..}  <- sparse CSC, for the pseudobulk tab
# Reading the wrong one fails with "An object with name grp does not exist",
# which surfaces to the user as "I can't plot that". Fall back explicitly.
sc_read_feature <- function(inpH5, sc1gene, feature) {
  if (!feature %in% names(sc1gene)) return(NULL)

  cands <- unique(c(inpH5, file.path(dirname(inpH5), "sc1gexpr.h5")))
  for (f in cands) {
    if (!file.exists(f)) next
    v <- tryCatch({
      h5 <- hdf5r::H5File$new(f, mode = "r")
      on.exit(try(h5$close_all(), silent = TRUE), add = TRUE)
      if (!"grp" %in% names(h5)) return(NULL)
      h5[["grp"]][["data"]]$read(args = list(sc1gene[feature], quote(expr = )))
    }, error = function(e) NULL)
    if (!is.null(v)) { v[v < 0] <- 0; return(v) }
  }
  NULL
}

# Compact data.frame -> markdown, so tool results read well in the transcript
sc_df_md <- function(df, max_rows = 25) {
  if (!nrow(df)) return("(no rows)")
  df <- utils::head(df, max_rows)
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], function(x) signif(x, 4))
  paste(
    paste(names(df), collapse = " | "),
    paste(rep("---", ncol(df)), collapse = " | "),
    paste(apply(df, 1, paste, collapse = " | "), collapse = "\n"),
    sep = "\n"
  )
}

############################################### UI ###################################################

chat_llm_ui <- function(id, sc1conf, sc1def) {
  ns <- NS(id)

  fluidPage(
    # `%||%` is used in the server; base R only gained it in 4.4, and auto-scroll
    # needs a tiny handler since we are not using shinychat's widget.
    tags$head(tags$script(HTML(
      "Shiny.addCustomMessageHandler('scmScroll', function(id){
         var el = document.getElementById(id);
         if (el) el.scrollTop = el.scrollHeight;
       });"))),
    fluidRow(
      column(
        5,
        h4("Ask the data"),
        p(class = "text-muted",
          "Questions are answered from precomputed summaries, so they return ",
          "in milliseconds regardless of dataset size. Ask for a plot and it ",
          "appears on the right."),
        # NOTE: deliberately NOT shinychat::chat_ui().
        #
        # shinychat's web component hard-requires Bootstrap 5, and
        # ShinyCellModular is a Bootstrap 3 app (shinythemes/shinydashboard).
        # Mixing them logs "chat_ui requires Bootstrap version 5 but this page
        # is using version 3" and the widget never mounts. Forcing BS5 would
        # restyle every other tab, so this is a plain BS3 chat log instead.
        # ellmer still does all the LLM and tool-calling work.
        tags$div(
          id = ns("chatlog"),
          style = paste("height:480px; overflow-y:auto; border:1px solid #ddd;",
                        "border-radius:6px; padding:10px; background:#fafafa;",
                        "margin-bottom:8px;"),
          uiOutput(ns("messages"))
        ),
        textAreaInput(ns("user_input"), NULL, width = "100%", rows = 3,
                      placeholder = "e.g. which cell type expresses CD19 most?"),
        div(
          actionButton(ns("send"), "Send", class = "btn-primary"),
          actionButton(ns("clear"), "Clear"),
          tags$span(style = "margin-left:10px;", textOutput(ns("busy"), inline = TRUE))
        ),
        tags$details(
          style = "margin-top:10px;",
          tags$summary("Example questions"),
          tags$ul(
            tags$li("Which cell type expresses CD19 most?"),
            tags$li("What are the top markers of the NK cluster?"),
            tags$li("Compare CD8A between CD8 T and NK cells."),
            tags$li("Show me a UMAP coloured by cell type."),
            tags$li("Which protein separates the monocyte clusters?")
          )
        )
      ),
      column(
        7,
        h4("Plot"),
        uiOutput(ns("plot_caption")),
        plotOutput(ns("plot"), height = "560px"),
        downloadButton(ns("dl"), "Download plot (PDF)")
      )
    )
  )
}

############################################### Server ##############################################

chat_llm_server <- function(id, sc1conf, sc1def, sc1meta, sc1gene, inpH5, dir_inputs) {
  moduleServer(id, function(input, output, session) {

    # ---------------------------------------------------------------- setup --
    pq_dir  <- sc_find_parquet(dir_inputs)
    have_db <- !is.na(pq_dir)

    con <- NULL
    if (have_db) {
      con <- sc_connect_parquet(pq_dir)
      session$onSessionEnded(function() {
        try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE)
      })
    }

    q <- function(sql, ...) DBI::dbGetQuery(con, sql, list(...))

    # What groupings/assays actually exist, so the system prompt can be honest
    ctx <- reactiveValues(info = NULL)
    if (have_db) {
      info <- q("SELECT field, value FROM dataset_info")
      groupings <- q("SELECT DISTINCT grouping FROM expr_summary")$grouping
      has_adt <- "adt_summary" %in% DBI::dbListTables(con)
      grp_levels <- q(
        "SELECT grouping, string_agg(DISTINCT \"group\", ', ') AS levels
           FROM expr_summary GROUP BY grouping")
      ctx$info <- list(info = info, groupings = groupings,
                       has_adt = has_adt, grp_levels = grp_levels)
    }

    current_plot <- reactiveVal(NULL)
    plot_caption <- reactiveVal(NULL)

    # ----------------------------------------------------------- plot output --
    output$plot <- renderPlot({
      p <- current_plot()
      if (is.null(p)) {
        plot.new()
        text(0.5, 0.5, "Ask for a plot in the chat.\ne.g. \"UMAP coloured by cell type\"",
             cex = 1.1, col = "grey40")
      } else p
    })

    output$plot_caption <- renderUI({
      cap <- plot_caption()
      if (is.null(cap)) NULL else tags$p(tags$em(cap), class = "text-muted")
    })

    output$dl <- downloadHandler(
      filename = function() sprintf("chat_plot_%s.pdf", Sys.Date()),
      content = function(file) {
        p <- current_plot()
        if (is.null(p)) return(NULL)
        ggplot2::ggsave(file, p, width = 9, height = 7)
      }
    )

    # ------------------------------------------------------------- the tools --
    # Each returns a short markdown string for the LLM to read back.

    tool_describe <- ellmer::tool(
      function() {
        i <- ctx$info
        paste0(
          "Dataset facts:\n", sc_df_md(i$info), "\n\n",
          "Groupings and their levels:\n", sc_df_md(i$grp_levels), "\n\n",
          "ADT/protein assay available: ", i$has_adt
        )
      },
      description = paste(
        "Describe the dataset: cell counts, assays, which groupings exist and",
        "what levels each grouping has. Call this first if unsure what is",
        "available."),
      name = "describe_dataset"
    )

    tool_top_groups <- ellmer::tool(
      function(feature, grouping = "cell_type", assay = "RNA", n = 10) {
        tbl <- if (assay == "ADT") "adt_summary" else "expr_summary"
        d <- q(sprintf(
          "SELECT \"group\", mean_expr, pct_expr FROM %s
            WHERE lower(feature) = lower(?) AND grouping = ?
            ORDER BY mean_expr DESC LIMIT ?", tbl), feature, grouping, n)
        if (!nrow(d)) {
          return(sprintf("No feature '%s' in assay %s. Check spelling with find_features.",
                         feature, assay))
        }
        sprintf("%s (%s) by %s:\n%s", feature, assay, grouping, sc_df_md(d))
      },
      description = paste(
        "Rank the groups by mean expression of one feature. Use this for",
        "'which cell type expresses X most'. assay is 'RNA' for genes or",
        "'ADT' for surface proteins."),
      arguments = list(
        feature  = ellmer::type_string("Gene symbol or ADT/protein name"),
        grouping = ellmer::type_string("Grouping column, e.g. cell_type"),
        assay    = ellmer::type_enum(c("RNA", "ADT"), "Assay to query"),
        n        = ellmer::type_integer("How many groups to return")
      ),
      name = "top_expressing_groups"
    )

    tool_find <- ellmer::tool(
      function(pattern, assay = "RNA", n = 30) {
        tbl <- if (assay == "ADT") "adt_summary" else "expr_summary"
        d <- q(sprintf(
          "SELECT DISTINCT feature FROM %s WHERE feature ILIKE ? ORDER BY feature LIMIT ?",
          tbl), paste0("%", pattern, "%"), n)
        if (!nrow(d)) return(sprintf("No features matching '%s' in %s.", pattern, assay))
        paste0("Features matching '", pattern, "' in ", assay, ":\n",
               paste(d$feature, collapse = ", "))
      },
      description = "Find feature names matching a substring. Use to resolve spelling.",
      arguments = list(
        pattern = ellmer::type_string("Substring to search for"),
        assay   = ellmer::type_enum(c("RNA", "ADT"), "Assay"),
        n       = ellmer::type_integer("Max results")
      ),
      name = "find_features"
    )

    tool_compare <- ellmer::tool(
      function(feature, group_a, group_b, grouping = "cell_type", assay = "RNA") {
        tbl <- if (assay == "ADT") "adt_summary" else "expr_summary"
        d <- q(sprintf(
          "SELECT \"group\", mean_expr, pct_expr FROM %s
            WHERE lower(feature) = lower(?) AND grouping = ?
              AND \"group\" IN (?, ?)", tbl), feature, grouping, group_a, group_b)
        if (nrow(d) < 2) return("One or both groups not found; call describe_dataset.")
        a <- d[d$group == group_a, ]; b <- d[d$group == group_b, ]
        sprintf(
          "%s in %s vs %s:\n%s\n\nDifference in mean: %.3f (%s higher). NOTE: this is a descriptive difference in precomputed means, NOT a statistical test.",
          feature, group_a, group_b, sc_df_md(d),
          a$mean_expr - b$mean_expr,
          if (a$mean_expr > b$mean_expr) group_a else group_b)
      },
      description = paste(
        "Compare one feature between two groups. Returns descriptive means,",
        "not a significance test."),
      arguments = list(
        feature  = ellmer::type_string("Gene or protein name"),
        group_a  = ellmer::type_string("First group"),
        group_b  = ellmer::type_string("Second group"),
        grouping = ellmer::type_string("Grouping column"),
        assay    = ellmer::type_enum(c("RNA", "ADT"), "Assay")
      ),
      name = "compare_groups"
    )

    tool_markers <- ellmer::tool(
      function(group, n = 20) {
        if (!"markers" %in% DBI::dbListTables(con)) {
          return("No marker table; rebuild with do_markers = TRUE.")
        }
        cols <- DBI::dbListFields(con, "markers")
        gcol <- intersect(c("cluster", "group", "celltype", "gene_group"), cols)[1]
        if (is.na(gcol)) return(paste("Unexpected marker columns:", paste(cols, collapse = ", ")))
        d <- q(sprintf("SELECT * FROM markers WHERE CAST(\"%s\" AS VARCHAR) = ? LIMIT ?",
                       gcol), group, n)
        if (!nrow(d)) {
          avail <- q(sprintf("SELECT DISTINCT \"%s\" AS g FROM markers LIMIT 50", gcol))
          return(sprintf("No markers for '%s'. Available: %s",
                         group, paste(avail$g, collapse = ", ")))
        }
        sprintf("Markers for %s:\n%s", group, sc_df_md(d))
      },
      description = "Get precomputed marker genes for one cluster or cell type.",
      arguments = list(
        group = ellmer::type_string("Cluster or cell type name"),
        n     = ellmer::type_integer("How many markers")
      ),
      name = "top_markers"
    )

    tool_props <- ellmer::tool(
      function(grouping = "cell_type", split_by = "donor") {
        d <- q("SELECT \"group\", split, n_cells, pct FROM proportions
                 WHERE grouping = ? AND split_by = ?
                 ORDER BY split, pct DESC", grouping, split_by)
        if (!nrow(d)) return("No proportions for that combination.")
        sprintf("Composition of %s within %s:\n%s", grouping, split_by, sc_df_md(d, 40))
      },
      description = "Cell composition: counts and percentages of one grouping within another.",
      arguments = list(
        grouping = ellmer::type_string("Grouping to count, e.g. cell_type"),
        split_by = ellmer::type_string("Grouping to split by, e.g. donor")
      ),
      name = "cell_proportions"
    )

    # --- plotting tools: these drive the panel on the right -------------------

    tool_plot_umap <- ellmer::tool(
      function(color_by = "cell_type") {
        cn <- colnames(sc1meta)
        red <- grep("^umap_?1$|^UMAP_?1$", cn, value = TRUE)[1]
        if (is.na(red)) red <- grep("_1$", cn, value = TRUE)[1]
        if (is.na(red)) return("No embedding coordinates found in sc1meta.")
        red2 <- sub("1$", "2", red)
        if (!color_by %in% cn) {
          return(sprintf("'%s' is not a metadata column. Available: %s",
                         color_by, paste(cn, collapse = ", ")))
        }
        df <- data.frame(x = sc1meta[[red]], y = sc1meta[[red2]],
                         col = sc1meta[[color_by]])
        p <- ggplot2::ggplot(df, ggplot2::aes(x, y, colour = col)) +
          ggplot2::geom_point(size = 0.35, alpha = 0.7) +
          ggplot2::labs(x = red, y = red2, colour = color_by) +
          ggplot2::theme_classic(base_size = 14) +
          ggplot2::guides(colour = ggplot2::guide_legend(
            override.aes = list(size = 3)))
        current_plot(p)
        plot_caption(sprintf("UMAP coloured by %s (%d cells)", color_by, nrow(df)))
        sprintf("Rendered a UMAP coloured by %s. It is now shown in the plot panel.", color_by)
      },
      description = "Draw a UMAP coloured by a metadata column, shown in the app's plot panel.",
      arguments = list(color_by = ellmer::type_string("Metadata column to colour by")),
      name = "plot_umap"
    )

    tool_plot_violin <- ellmer::tool(
      function(feature, grouping = "cell_type") {
        # A "feature" may be a gene OR a numeric metadata column such as
        # nCount_RNA / percent.mt - users ask for both.
        if (feature %in% colnames(sc1meta) && is.numeric(sc1meta[[feature]])) {
          v <- sc1meta[[feature]]
        } else {
          v <- sc_read_feature(inpH5, sc1gene, feature)
        }
        if (is.null(v)) {
          return(sprintf(
            "'%s' is neither a gene in the matrix nor a numeric metadata column. Try find_features.",
            feature))
        }
        if (!grouping %in% colnames(sc1meta)) {
          return(sprintf("'%s' is not a metadata column.", grouping))
        }
        df <- data.frame(val = v, grp = sc1meta[[grouping]])
        p <- ggplot2::ggplot(df, ggplot2::aes(grp, val, fill = grp)) +
          ggplot2::geom_violin(scale = "width", trim = TRUE) +
          ggplot2::geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.6) +
          ggplot2::labs(x = grouping, y = sprintf("%s expression", feature)) +
          ggplot2::theme_classic(base_size = 14) +
          ggplot2::theme(legend.position = "none",
                         axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
        current_plot(p)
        plot_caption(sprintf("%s expression across %s", feature, grouping))
        sprintf("Rendered a violin plot of %s across %s in the plot panel.", feature, grouping)
      },
      description = "Draw a violin plot of one gene across a grouping, in the plot panel.",
      arguments = list(
        feature  = ellmer::type_string("Gene symbol"),
        grouping = ellmer::type_string("Metadata column for the x axis")
      ),
      name = "plot_violin"
    )

    # --- feature-coloured UMAP ------------------------------------------------
    tool_plot_feature_umap <- ellmer::tool(
      function(feature) {
        v <- if (feature %in% colnames(sc1meta) && is.numeric(sc1meta[[feature]]))
          sc1meta[[feature]] else sc_read_feature(inpH5, sc1gene, feature)
        if (is.null(v)) return(sprintf("'%s' not found. Try find_features.", feature))

        cn <- colnames(sc1meta)
        rx <- grep("^umap_?1$", cn, value = TRUE, ignore.case = TRUE)[1]
        if (is.na(rx)) rx <- grep("_1$", cn, value = TRUE)[1]
        if (is.na(rx)) return("No embedding coordinates in sc1meta.")
        ry <- sub("1$", "2", rx)

        df <- data.frame(x = sc1meta[[rx]], y = sc1meta[[ry]], val = v)
        df <- df[order(df$val), ]           # plot expressing cells on top
        p <- ggplot2::ggplot(df, ggplot2::aes(x, y, colour = val)) +
          ggplot2::geom_point(size = 0.35, alpha = 0.8) +
          ggplot2::scale_colour_gradientn(
            colours = c("grey85", "goldenrod1", "firebrick3")) +
          ggplot2::labs(x = rx, y = ry, colour = feature) +
          ggplot2::theme_classic(base_size = 14)
        current_plot(p)
        plot_caption(sprintf("%s expression on the embedding", feature))
        sprintf("Rendered a UMAP coloured by %s in the plot panel.", feature)
      },
      description = paste(
        "Draw the embedding coloured by ONE gene/protein's expression, or by a",
        "numeric metadata column. Use this for 'plot gene X on the UMAP'.",
        "For colouring by a categorical label use plot_umap instead."),
      arguments = list(feature = ellmer::type_string("Gene, protein, or numeric metadata column")),
      name = "plot_feature_umap"
    )

    # --- dot plot / bubble plot: many features x groups -----------------------
    tool_plot_dot <- ellmer::tool(
      function(features, grouping = "cell_type", assay = "RNA") {
        fs <- trimws(strsplit(features, "[,;[:space:]]+")[[1]])
        fs <- fs[nzchar(fs)]
        if (!length(fs)) return("Give at least one feature.")
        tbl <- if (assay == "ADT") "adt_summary" else "expr_summary"
        ph <- paste(rep("?", length(fs)), collapse = ",")
        d <- DBI::dbGetQuery(con, sprintf(
          "SELECT feature, \"group\", mean_expr, pct_expr FROM %s
            WHERE grouping = ? AND lower(feature) IN (%s)", tbl, ph),
          c(list(grouping), as.list(tolower(fs))))
        if (!nrow(d)) return(sprintf("None of [%s] found in %s.",
                                     paste(fs, collapse = ", "), assay))
        missing <- setdiff(tolower(fs), tolower(unique(d$feature)))

        p <- ggplot2::ggplot(d, ggplot2::aes(`group`, feature)) +
          ggplot2::geom_point(ggplot2::aes(size = pct_expr, colour = mean_expr)) +
          ggplot2::scale_colour_gradientn(
            colours = c("grey85", "goldenrod1", "firebrick3")) +
          ggplot2::scale_size_continuous(range = c(0, 9)) +
          ggplot2::labs(x = grouping, y = NULL, size = "% expressing",
                        colour = "mean expr") +
          ggplot2::theme_bw(base_size = 13) +
          ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
        current_plot(p)
        plot_caption(sprintf("Dot plot: %d features across %s",
                             length(unique(d$feature)), grouping))
        sprintf("Rendered a dot plot of %s across %s.%s",
                paste(unique(d$feature), collapse = ", "), grouping,
                if (length(missing))
                  paste0(" Not found: ", paste(missing, collapse = ", "), ".") else "")
      },
      description = paste(
        "Dot plot (bubble plot) of SEVERAL features across groups: dot size is",
        "percent expressing, colour is mean expression. Use for 'dot plot of",
        "X and Y' or comparing several genes at once."),
      arguments = list(
        features = ellmer::type_string("Feature names, comma separated"),
        grouping = ellmer::type_string("Grouping column, e.g. cell_type"),
        assay    = ellmer::type_enum(c("RNA", "ADT"), "Assay")),
      name = "plot_dotplot"
    )

    # --- bar chart of a summary statistic -------------------------------------
    tool_plot_bar <- ellmer::tool(
      function(feature = "", grouping = "cell_type", assay = "RNA",
               statistic = "mean_expr") {
        if (nzchar(feature)) {
          tbl <- if (assay == "ADT") "adt_summary" else "expr_summary"
          d <- DBI::dbGetQuery(con, sprintf(
            "SELECT \"group\", mean_expr, pct_expr FROM %s
              WHERE lower(feature)=lower(?) AND grouping=?", tbl),
            list(feature, grouping))
          if (!nrow(d)) return(sprintf("'%s' not found in %s.", feature, assay))
          d$value <- if (statistic == "pct_expr") d$pct_expr else d$mean_expr
          ylab <- sprintf("%s (%s)", feature, statistic)
        } else {
          d <- DBI::dbGetQuery(con,
            "SELECT \"group\", sum(n_cells) AS value FROM proportions
              WHERE grouping = ? GROUP BY \"group\"", list(grouping))
          if (!nrow(d)) return(sprintf("No counts for grouping '%s'.", grouping))
          ylab <- "number of cells"
        }
        d <- d[order(-d$value), ]
        d$group <- factor(d$group, levels = d$group)
        p <- ggplot2::ggplot(d, ggplot2::aes(`group`, value, fill = `group`)) +
          ggplot2::geom_col() +
          ggplot2::labs(x = grouping, y = ylab) +
          ggplot2::theme_classic(base_size = 14) +
          ggplot2::theme(legend.position = "none",
                         axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
        current_plot(p)
        plot_caption(ylab)
        sprintf("Rendered a bar chart of %s across %s.", ylab, grouping)
      },
      description = paste(
        "Bar chart across groups. With `feature`, bars are that feature's mean",
        "expression or percent expressing; leave `feature` empty for cell counts."),
      arguments = list(
        feature   = ellmer::type_string("Feature name, or empty for cell counts"),
        grouping  = ellmer::type_string("Grouping column"),
        assay     = ellmer::type_enum(c("RNA", "ADT"), "Assay"),
        statistic = ellmer::type_enum(c("mean_expr", "pct_expr"), "Which statistic")),
      name = "plot_bar"
    )

    # --- top expressed / most specific genes for a group ----------------------
    tool_top_features <- ellmer::tool(
      function(group, grouping = "cell_type", assay = "RNA", n = 15,
               mode = "specific") {
        tbl <- if (assay == "ADT") "adt_summary" else "expr_summary"
        d <- if (mode == "expressed") {
          DBI::dbGetQuery(con, sprintf(
            "SELECT feature, mean_expr, pct_expr FROM %s
              WHERE grouping=? AND \"group\"=? ORDER BY mean_expr DESC LIMIT ?",
            tbl), list(grouping, group, n))
        } else {
          # enriched relative to the mean of all other groups
          DBI::dbGetQuery(con, sprintf(
            "WITH g AS (SELECT feature, mean_expr, pct_expr FROM %s
                          WHERE grouping=? AND \"group\"=?),
                  o AS (SELECT feature, avg(mean_expr) AS other FROM %s
                          WHERE grouping=? AND \"group\"<>? GROUP BY feature)
             SELECT g.feature, round(g.mean_expr,3) AS mean_expr,
                    round(g.pct_expr,1) AS pct_expr,
                    round(g.mean_expr - o.other, 3) AS enrichment
               FROM g JOIN o USING (feature)
              WHERE g.pct_expr > 10
              ORDER BY enrichment DESC LIMIT ?", tbl, tbl),
            list(grouping, group, grouping, group, n))
        }
        if (!nrow(d)) {
          avail <- DBI::dbGetQuery(con, sprintf(
            "SELECT DISTINCT \"group\" AS g FROM %s WHERE grouping=?", tbl),
            list(grouping))
          return(sprintf("No group '%s' in %s. Available: %s", group, grouping,
                         paste(avail$g, collapse = ", ")))
        }
        sprintf("Top %s features for %s (%s):\n%s",
                mode, group, grouping, sc_df_md(d))
      },
      description = paste(
        "Top features for ONE group: mode='specific' ranks by enrichment over",
        "all other groups (use this for 'markers of X'); mode='expressed' ranks",
        "by raw mean expression. Works when top_markers has no entry for a cell",
        "type, because it is computed from the summaries directly."),
      arguments = list(
        group    = ellmer::type_string("Group name, e.g. a cell type"),
        grouping = ellmer::type_string("Grouping column"),
        assay    = ellmer::type_enum(c("RNA", "ADT"), "Assay"),
        n        = ellmer::type_integer("How many features"),
        mode     = ellmer::type_enum(c("specific", "expressed"), "Ranking mode")),
      name = "top_features"
    )

    # ------------------------------------------------------------- the chat --
    chat <- reactiveVal(NULL)

    observe({
      if (!have_db) return()
      # Ollama runs locally and needs no key; the hosted providers do.
      key_present <- nzchar(Sys.getenv("ANTHROPIC_API_KEY")) ||
                     nzchar(Sys.getenv("OPENAI_API_KEY")) ||
                     identical(tolower(Sys.getenv("SCM_PROVIDER")), "ollama")
      if (!key_present) return()

      i <- ctx$info
      sys <- paste0(
        "You are a data analyst embedded in a single-cell RNA-seq browser. ",
        "Answer questions about THIS dataset only, using the supplied tools. ",
        "Never invent numbers: if a tool did not return a value, say so.\n\n",
        "Dataset:\n", paste(utils::capture.output(print(i$info)), collapse = "\n"),
        "\n\nGroupings available: ", paste(i$groupings, collapse = ", "),
        "\nSurface protein (ADT) data available: ", i$has_adt, "\n\n",
        "Plotting tools, and which to use:\n",
        "- plot_umap            embedding coloured by a CATEGORICAL label\n",
        "- plot_feature_umap    embedding coloured by ONE gene/protein\n",
        "- plot_violin          one feature across groups (also numeric metadata)\n",
        "- plot_dotplot         SEVERAL features across groups\n",
        "- plot_bar             bar chart, or cell counts if no feature given\n",
        "You CAN draw all of these. Never tell the user to plot it themselves\n",
        "in Python or another tool - call the tool.\n\n",
        "Guidance:\n",
        "- Resolve feature names with find_features before giving up on a lookup.\n",
        "- For 'markers of X' use top_features(mode='specific'); top_markers only\n",
        "  covers numbered clusters, not cell types.\n",
        "- When the user asks to see something, call a plot_* tool.\n",
        "- Differences from compare_groups are descriptive, not significance ",
        "tests. Say so when reporting them.\n",
        "- Keep answers short. Prefer a small table over a paragraph."
      )

      # Provider choice: SCM_PROVIDER wins if set ("openai" or "anthropic"),
      # otherwise whichever key is present, preferring Anthropic.
      provider <- tolower(Sys.getenv("SCM_PROVIDER", ""))
      if (!nzchar(provider)) {
        provider <- if (nzchar(Sys.getenv("ANTHROPIC_API_KEY"))) "anthropic" else "openai"
      }

      # Configure the proxy here too, not just in 4.launch_app.R: the app can be
      # started directly (runApp on the bundle, or the container CMD) without
      # ever going through the launcher.
      scm_ensure_proxy(if (identical(provider, "anthropic"))
        "https://api.anthropic.com/v1/models" else "https://api.openai.com/v1/models")

      cl <- if (identical(provider, "ollama")) {
        # Local model: no API key, no cost, and nothing leaves the machine.
        # Needs a tool-calling-capable model (llama3.1, qwen2.5, mistral-nemo);
        # models without tool support will answer from pretraining and ignore
        # the data entirely, which is worse than failing.
        ellmer::chat_ollama(system_prompt = sys,
                            model = Sys.getenv("SCM_MODEL", "llama3.1:8b"))
      } else if (identical(provider, "openai")) {
        ellmer::chat_openai(system_prompt = sys,
                            model = Sys.getenv("SCM_MODEL", "gpt-4o"))
      } else {
        ellmer::chat_anthropic(system_prompt = sys,
                               model = Sys.getenv("SCM_MODEL", "claude-sonnet-4-5"))
      }
      message("chat provider: ", provider, "  model: ", cl$get_model())

      cl$register_tools(list(
        tool_describe, tool_top_groups, tool_find, tool_compare,
        tool_markers, tool_props, tool_top_features,
        tool_plot_umap, tool_plot_feature_umap, tool_plot_violin,
        tool_plot_dot, tool_plot_bar
      ))
      chat(cl)
    })

    # ------------------------------------------------------ conversation log --
    msgs <- reactiveVal(list(list(
      role = "assistant",
      content = paste(
        "Ask me about this dataset. Answers come from precomputed summaries,",
        "so they are fast regardless of dataset size."))))

    busy <- reactiveVal(FALSE)
    output$busy <- renderText(if (busy()) "thinking..." else "")

    output$messages <- renderUI({
      lapply(msgs(), function(m) {
        is_user <- identical(m$role, "user")
        div(
          style = paste0(
            "margin-bottom:10px; padding:8px 10px; border-radius:6px;",
            if (is_user) "background:#e8f6f8; margin-left:40px;"
            else "background:#fff; border:1px solid #eee; margin-right:20px;"),
          tags$strong(if (is_user) "You" else "Assistant"),
          tags$div(style = "white-space:pre-wrap; margin-top:4px;", m$content)
        )
      })
    })

    say <- function(role, content) {
      msgs(c(msgs(), list(list(role = role, content = content))))
      # keep the log scrolled to the newest message
      session$sendCustomMessage("scmScroll", session$ns("chatlog"))
    }

    observeEvent(input$clear, {
      msgs(list(list(role = "assistant", content = "Cleared. Ask away.")))
    })

    observeEvent(input$send, {
      qtext <- trimws(input$user_input %||% "")
      if (!nzchar(qtext)) return()
      say("user", qtext)
      updateTextAreaInput(session, "user_input", value = "")

      if (!have_db) {
        say("assistant", "No parquet/ summaries found. Run 3.build_duckdb.R first.")
        return()
      }
      cl <- chat()
      if (is.null(cl)) {
        say("assistant", paste(
          "No API key found. Set ANTHROPIC_API_KEY (or OPENAI_API_KEY) in the",
          "environment BEFORE starting the app, then restart it."))
        return()
      }

      # Synchronous: one container per user session, so blocking this R process
      # only blocks the asker. Revisit with ExtendedTask if ever multi-tenant.
      busy(TRUE)
      on.exit(busy(FALSE), add = TRUE)
      ans <- tryCatch(cl$chat(qtext, echo = "none"),
                      error = function(e) paste("Error:", conditionMessage(e)))
      say("assistant", ans)
    })
  })
}

############################################### Registration #########################################

register_tab(
  id          = "chat_llm",
  title       = "Ask the Data",
  ui          = chat_llm_ui,
  server      = chat_llm_server,
  author      = "Nenad Bartonicek",
  description = paste(
    "Natural-language querying of the dataset via ellmer tool calling over",
    "precomputed DuckDB summaries, with LLM-driven plotting."),
  version     = "1.0",
  date        = format(Sys.Date(), "%b %Y"),
  source      = "amgen/scripts/interactive",
  contact     = "nbartonicek@gmail.com"
)
