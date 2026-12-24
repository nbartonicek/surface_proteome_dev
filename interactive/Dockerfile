# ShinyCellModular + LLM chat tab, for OKD/Kubernetes.
#
# Model (same as the upstream package's own Dockerfile):
#   this image carries CODE AND PACKAGES ONLY.
#   the dataset bundle is MOUNTED at /data at runtime.
# So the image stays small and stable while datasets come and go, and one image
# serves every project.
#
# Build:
#   docker build -t harbor.example.org/nbartonicek/shinycell-chat:0.1.0 .
# Run locally, exactly as Kubernetes will:
#   docker run --rm -p 3838:3838 \
#     -v "$(pwd)/bundle:/data:ro" \
#     -e ANTHROPIC_API_KEY="$ANTHROPIC_API_KEY" \
#     harbor.example.org/nbartonicek/shinycell-chat:0.1.0
#
# NEVER bake an API key in with ENV/ARG: it persists in the image layers and in
# any registry that stores it. It is injected from a Kubernetes Secret instead.

# Upstream shared image: rocker/r-ver:4.5.1 + Seurat/Signac/ShinyCell/presto etc.
# Pinned by tag, not :latest, so rebuilds are reproducible.
FROM docker.io/lperlaza/shinycellmodular:1.0.1.73

LABEL org.opencontainers.image.title="shinycell-chat" \
      org.opencontainers.image.description="ShinyCellModular browser with an ellmer/shinychat LLM tab" \
      org.opencontainers.image.source="https://github.com/MonashBioinformaticsPlatform/ShinyCellModular"

# --- packages the chat tab needs, absent from the upstream image -------------
# duckdb + arrow: query the precomputed parquet summaries
# ellmer + shinychat: LLM tool-calling and the chat UI
# FlexDotPlot: required by the stock bubble_heatmap tab
RUN R -q -e "install.packages(c('duckdb','ellmer','shinychat'), \
      repos='https://cloud.r-project.org', Ncpus=4)" \
 && R -q -e "remotes::install_github('Simon-Leonard/FlexDotPlot', upgrade='never')"

# --- version lock ------------------------------------------------------------
# The portable bundle records scm_version in app_config.yml and the app checks
# it against the INSTALLED version at startup. The upstream image ships
# 1.0.1.73; our bundles are built with a newer one. Mismatch = the app refuses
# the bundle. Keep SCM_REF in step with what 6.make_bundle.R prints.
ARG SCM_REF=main
RUN R -q -e "remotes::install_github('MonashBioinformaticsPlatform/ShinyCellModular', \
      ref='${SCM_REF}', upgrade='never')" \
 && R -q -e "cat('ShinyCellModular', as.character(packageVersion('ShinyCellModular')), '\n')"

# --- verify everything loads at BUILD time, not on first user request --------
RUN R -q -e "invisible(lapply(c('Seurat','shiny','ShinyCellModular','duckdb', \
      'ellmer','shinychat','arrow','hdf5r','FlexDotPlot'), \
      function(p) library(p, character.only=TRUE))); cat('all packages load OK\n')"

# --- OpenShift/OKD compatibility --------------------------------------------
# OKD's restricted SCC runs the container as a RANDOM, unprivileged UID with
# GID 0 - not the UID in the image. Anything that must be writable therefore
# has to be group-writable, and HOME must point somewhere writable or R,
# duckdb (~/.duckdb) and arrow all fail with permission errors.
ENV HOME=/tmp \
    R_LIBS_USER=/tmp/R-libs \
    SCMODULAR_DATA_DIR=/data \
    SHINY_PORT=3838

RUN mkdir -p /data /tmp/R-libs \
 && chgrp -R 0 /data /tmp/R-libs /usr/local/lib/R/site-library \
 && chmod -R g=u /data /tmp/R-libs /usr/local/lib/R/site-library

# Non-root by default; OKD overrides this with its own random UID anyway.
USER 1001

EXPOSE 3838

# Fails loudly if the mount is missing, rather than serving an empty app.
CMD ["R", "-q", "-e", "d <- Sys.getenv('SCMODULAR_DATA_DIR','/data'); if (!file.exists(file.path(d,'app.R'))) stop('No app.R at ', d, ' - mount a bundle there (see 6.make_bundle.R)'); shiny::runApp(d, host='0.0.0.0', port=as.integer(Sys.getenv('SHINY_PORT','3838')), launch.browser=FALSE)"]
