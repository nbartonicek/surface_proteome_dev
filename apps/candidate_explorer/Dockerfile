# AML candidate explorer: container for the RCF ShinyProxy service.
# Research use only - no clinical application.
#
# Build from the amgen project root (the data lives outside this folder), for
# the x86 server, using the Dockerfile.dockerignore next to this file:
#   docker build --platform linux/amd64 -f scripts/apps/candidate_explorer/Dockerfile -t aml-candidate-explorer:<date> .
# See README.md for testing and pushing.

# Pinned R 4.5 base with Shiny Server's R setup; rocker images install CRAN
# packages as prebuilt Linux binaries from Posit Package Manager, so the
# build is fast. Bump the tag when rebuilding for security patches.
FROM rocker/shiny:4.5.3

# CRAN packages the app loads (app.R), plus commonmark for shiny::markdown()
# in the Methods tab. --error stops the build if any package fails.
RUN install2.r --error --skipinstalled \
      shiny bslib plotly DT dplyr tidyr tibble stringr purrr \
      ggplot2 scattermore patchwork scales Matrix commonmark \
 && rm -rf /tmp/downloaded_packages

# rhdf5 (Bioconductor) reads the per-cell counts file; it compiles its
# bundled HDF5 library, which takes a few minutes.
RUN R -q -e 'install.packages("BiocManager"); BiocManager::install("rhdf5", update = FALSE, ask = FALSE); stopifnot(requireNamespace("rhdf5", quietly = TRUE))'

# The app and its data (written by scripts/61.1.candidate_app_export.Rmd).
# To mount the data from a network share instead of copying it in, drop the
# second COPY and mount the folder at /srv/data (ShinyProxy container-volumes).
COPY scripts/apps/candidate_explorer/app.R /srv/app/app.R
COPY results/candidate_app/ /srv/data/
ENV CANDIDATE_APP_DATA=/srv/data

# ShinyProxy talks to the app on port 3838 and runs it as a non-root user.
USER shiny
EXPOSE 3838
CMD ["R", "-q", "-e", "shiny::runApp('/srv/app', host = '0.0.0.0', port = 3838)"]
