# Interactive single-cell browser + LLM chat

ShinyCellModular app with an added **"Ask the Data"** tab: natural-language
questions answered by an LLM that calls R functions over precomputed Parquet
summaries (`ellmer` tool calling + `shinychat` UI).

## Run it

```bash
export ANTHROPIC_API_KEY=...      # or OPENAI_API_KEY

Rscript 1.prepare_data.R          # Seurat object  (downloads pbmc5k CITE-seq)
Rscript 2.build_app.R             # ShinyCell prep artifacts + app.R
Rscript 3.build_duckdb.R          # Parquet summaries for the chat layer
Rscript 5.test_tools.R            # verify the query layer (no LLM needed)
Rscript 4.launch_app.R            # rebuild with chat tab + launch
```

Then open <http://127.0.0.1:7788>.

## Switching to LK1

Nothing downstream changes:

```bash
export SCM_DATASET=LK1
export SCM_LK1_RDS=/path/to/LK1.rds
export SCM_GROUPINGS=cell_type,sample,condition   # your metadata columns
Rscript 1.prepare_data.R && Rscript 2.build_app.R && Rscript 3.build_duckdb.R
```

At 748k cells, run steps 1–3 on a compute node (`sinteractive`), not a login
node. `do_markers = TRUE` in step 2 is the expensive part.

## Testing, in three levels

Run them in this order — each needs more than the last.

**1. Query layer (no API key, no network, no Docker)** — the one that matters:

```bash
Rscript 5.test_tools.R
```

Asserts marker genes land in the right cell types, ADT agrees, proportions sum
to 100%, and platelets are *absent*. If this fails, no prompt tuning will help.

**2. LLM loop (needs an API key, makes ~4 billable calls)**:

```bash
export ANTHROPIC_API_KEY=...
Rscript 7.test_chat.R
```

Checks the model actually *calls the tools* rather than answering from memory,
including an honesty case ("how many platelets?" → must say none).

**3. In the browser**:

```bash
export ANTHROPIC_API_KEY=...
Rscript 4.launch_app.R      # http://127.0.0.1:7788
```

Open the "Ask the Data" tab and try "which cell type expresses CD19 most?" and
"show me a UMAP coloured by cell type".

## Containerising (OKD / Kubernetes)

The model, taken from the package's own `Dockerfile` and
`dev/shinyproxy-portable-design.md`:

> **one image with the packages, dataset mounted at runtime.**

The dataset is *not* baked in. That keeps the image ~1 GB and stable while
bundles (125 MB for pbmc5k, far larger for LK1) change independently.

```bash
Rscript 6.make_bundle.R            # app/ -> bundle/  (mountable dataset)

docker build -t harbor.example.org/nbartonicek/shinycell-chat:0.1.0 .

# run exactly as Kubernetes will
docker run --rm -p 3838:3838 \
  -v "$(pwd)/bundle:/data:ro" \
  -e ANTHROPIC_API_KEY="$ANTHROPIC_API_KEY" \
  harbor.example.org/nbartonicek/shinycell-chat:0.1.0
```

Then deploy with Helm:

```bash
kubectl create secret generic shinycell-llm \
  --from-literal=ANTHROPIC_API_KEY=sk-ant-...

helm upgrade --install pbmc5k helm/shinycell-chat \
  --set image.repository=harbor.example.org/nbartonicek/shinycell-chat \
  --set image.tag=0.1.0 \
  --set data.existingClaim=shinycell-bundles \
  --set data.subPath=pbmc5k
```

### Things that will bite on OKD specifically

- **Random UID.** OKD's restricted SCC ignores the image's `USER` and runs as an
  arbitrary UID with GID 0. Anything writable must be group-writable, and `HOME`
  must point somewhere writable or R, `duckdb` (`~/.duckdb`) and `arrow` fail.
  The Dockerfile sets `HOME=/tmp` and `chmod -R g=u`.
- **Sticky sessions.** Shiny holds a websocket per session. Round-robin across
  replicas breaks it. The Route sets `balance: source` and a 1 h timeout.
- **Version lock.** The bundle records `scm_version` in `app_config.yml` and the
  app checks it against the installed package at startup. The upstream base
  image ships 1.0.1.73; our bundles are built with 1.0.1.90. The Dockerfile
  reinstalls to match — keep `--build-arg SCM_REF=` in step with what
  `6.make_bundle.R` prints.
- **Never bake the API key.** It would persist in image layers and in Harbor.
  It comes from a Secret; if the Secret is missing the pod fails at deploy time
  rather than at a user's first question.

## Files

| File | Role |
|---|---|
| `1.prepare_data.R` | Build/load the Seurat object. Heuristic cell-type labels for the demo. |
| `2.build_app.R` | `prepShinyCellModular()` + `useShinyCellModular()` → `app/` |
| `3.build_duckdb.R` | Precompute Parquet summaries → `app/parquet/` |
| `4.launch_app.R` | Rebuild app with `modules_src/` (stock tabs + our chat tab), launch |
| `5.test_tools.R` | Test the chat's query layer without an LLM |
| `6.make_bundle.R` | `app/` → portable `bundle/` for mounting into a container |
| `7.test_chat.R` | Headless end-to-end LLM test (needs an API key) |
| `Dockerfile` | Image: packages only, dataset mounted at `/data` |
| `helm/shinycell-chat/` | Helm chart for OKD/Kubernetes |
| `modules_src/modules/RNA/chat_llm.R` | The chat tab |

## The network proxy is handled automatically

Peter Mac only allows outbound HTTPS through a proxy, advertised by a PAC file
(`http://wpad/wpad.dat`). A login shell picks `HTTPS_PROXY` up from your
profile; **RStudio does not** — macOS GUI apps never see shell profile
variables. That produced an opaque failure at question time:

    SSL connect error [api.openai.com]: TLS connect error

You do not need to configure anything. `scm_ensure_proxy()` (in
`4.launch_app.R`, `7.test_chat.R`, and the chat module itself) probes the API
first, and only if that fails reads the PAC, tries each advertised proxy, and
keeps the first that works:

    reading PAC: http://wpad/wpad.dat
    proxy candidates: wwwproxy.petermac.org.au:8080, 10.126.19.253:8080
    proxy: using wwwproxy.petermac.org.au:8080

It is a no-op wherever the network already works, so it stays correct in a
container where Kubernetes injects the proxy instead. `NO_PROXY` always
includes localhost so the Shiny server itself is never proxied.

It lives in the module too, not only the launcher, because the app can be
started without the launcher (`runApp()` on the bundle, or the container CMD).

## Ports are chosen, not assumed

If 7788 is busy — usually a previous run still holding it — the launcher walks
up to the next free port and prints which it took, rather than dying with
`createTcpServer: address already in use`. A just-closed port can still read as
busy for a few seconds (TCP `TIME_WAIT`), so you may land on 7789.

## Why the chat tab is not built on `shinychat::chat_ui()`

`shinychat`'s widget hard-requires **Bootstrap 5**; ShinyCellModular is a
**Bootstrap 3** app. Together they log

    chat_ui requires Bootstrap version 5 but this page is using version 3

and the widget never mounts. Forcing BS5 app-wide would restyle every other
tab, so `chat_llm.R` uses a plain BS3 chat log (`textAreaInput` + `renderUI`).
`ellmer` still does all the LLM and tool-calling work — only the widget changed.

Consequence: replies arrive whole rather than streaming token by token, and the
call is synchronous. With one container per user session that only blocks the
asker. If it ever becomes multi-tenant, move to `shiny::ExtendedTask`.

## No plots on first load is normal

Plots are computed on demand — the bubble plot reads 10 genes out of the H5 —
so the panel is blank for a few seconds after the tab first opens. It fills in
by itself. If it is *still* blank after ~10 s, check the terminal for an error.

## Two upstream bugs worked around

Worth reporting to the ShinyCellModular maintainers:

1. `prepShinyCellModular()` calls `Embeddings()` unqualified while Seurat is
   only in `Suggests`, so it fails unless the caller attaches Seurat first.
   Worked around in `2.build_app.R`.
2. The generated `app.R`'s `get_app_dir()` prefers `commandArgs()`'s `--file=`
   over `getwd()`. Launching via any wrapper script makes `--file=` the
   *wrapper*, so the app looks for `modules/` next to the wrapper and dies with
   "Modules dir not found". `4.launch_app.R` therefore starts the app in a
   fresh `R -e` process, which sets no `--file`.

Also note `makeShinyCellModularPortable()` **rewrites `out_dir/app.R` in
place**, which breaks the local `app/`. `6.make_bundle.R` runs it against a
throwaway copy so `app/` survives.

## Why Parquet, not a .duckdb file

DuckDB needs file locks to open a database read-write; this SMB share does not
support them (`File locks are not supported for this file system`). The app
therefore opens an **in-memory** DuckDB and creates views over the Parquet
files. No lock file, works on any filesystem, and Parquet stays portable.

## Why this scales to 748k cells

Every summary table is sized by **(features × groups)**, not by cell count:

| table | rows | scales with |
|---|---|---|
| `expr_summary` | genes × cell types × groupings | genes, not cells |
| `adt_summary` | antibodies × cell types | antibodies, not cells |
| `proportions` | cell types × splits | tiny |
| `cells` | one row per cell | cells (only table that does) |

Going 5k → 748k cells makes step 3 slower to *build* once; it does not make the
queries slower. Only `plot_umap`/`plot_violin` touch per-cell data.

Measured: ~63 ms per lookup over Parquet on the share.

## Adding a chat tool

Tools live in `chat_llm_server()`. Each is an `ellmer::tool()` wrapping a SQL
query. Add one, append it to the `register_tools()` list, done. Keep them
querying Parquet — the moment a tool loads the Seurat object, the latency
guarantee is gone.

## Caveats

- **Cell-type labels are heuristic**, from marker z-scores with a detection
  veto — not a curated annotation. Cluster 5 comes out `Unclassified_5`: it is
  B-like (MS4A1 high, CD19 protein 98.8%) but did not win the B marker set.
  Replace with your own labels for anything real.
- This dataset has **no platelets** (PPBP < 1% everywhere). `5.test_tools.R`
  asserts their absence so a chat claim to the contrary is caught.
- `compare_groups` returns descriptive differences in precomputed means, **not
  a statistical test**. The system prompt tells the model to say so.
- The API key must be set **before** the app starts. Without it the tab loads
  and explains itself rather than failing.
