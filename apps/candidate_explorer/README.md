# AML candidate explorer

Interactive version of the candidate prioritisation score (`scripts/61.candidate_prioritisation.Rmd`).
**Research use only, no clinical application.** The data is patient-level (19 donors), so images go to a
private registry (the RCF onsite Harbor) only, never to a public one.

| File | What it is |
|---|---|
| `app.R` | The Shiny app. Reads only the files in `results/candidate_app/`. |
| `Dockerfile` | Container for the RCF ShinyProxy service (`rocker/shiny:4.5.3` + packages + app + data). |
| `Dockerfile.dockerignore` | Keeps the build context to the app and the data files. |
| `../../61.1.candidate_app_export.Rmd` | Writes `results/candidate_app/`. Re-render it after script 61 changes. |

## Run locally (share mounted, R installed)

```bash
Rscript -e 'shiny::runApp("/Volumes/bioinf_scratch/users/nbartonicek/projects/amgen/scripts/apps/candidate_explorer", launch.browser = TRUE)'
```

Needs the R packages in the Dockerfile (CRAN: shiny, bslib, plotly, DT, dplyr, tidyr, tibble, stringr, purrr,
ggplot2, scattermore, patchwork, scales, Matrix, commonmark; Bioconductor: rhdf5).

## Build the container

From the amgen project root. `--platform linux/amd64` because the server is x86 while the Mac is ARM
(slower: the first build compiles rhdf5 under emulation, ~20-30 min). Tag with the date of the data export.

```bash
cd /Volumes/bioinf_scratch/users/nbartonicek/projects/amgen
docker build --platform linux/amd64 -f scripts/apps/candidate_explorer/Dockerfile -t aml-candidate-explorer:2026-10-29 .
```

## Test it locally

```bash
docker run --rm --platform linux/amd64 -p 3838:3838 aml-candidate-explorer:2026-10-29
```

Then open <http://localhost:3838>. Under emulation start-up is slower than on the server.

## Push to Harbor

Host and project names come from RCF (Jason Ellul); replace the placeholders.

```bash
docker login <harbor-host>
docker tag aml-candidate-explorer:2026-10-29 <harbor-host>/<project>/aml-candidate-explorer:2026-10-29
docker push <harbor-host>/<project>/aml-candidate-explorer:2026-10-29
```

ShinyProxy spec for RCF:

```yaml
- id: aml-candidate-explorer
  display-name: AML candidate explorer (research use only)
  container-image: "<harbor-host>/<project>/aml-candidate-explorer:2026-10-29"
  access-groups: ["<project group>"]
```

## Updating

- **New data** (script 61 changed): re-render `61.1.candidate_app_export.Rmd`, rebuild with a new date tag, push,
  and ask RCF to point the spec at the new tag.
- **Security patches** (RCF requires images to be kept patched): bump the `rocker/shiny` tag in the Dockerfile
  every few months and rebuild.
- **Mounted data instead** (if ShinyProxy can mount bioinf_scratch): drop the `COPY results/candidate_app/` line
  and mount that folder at `/srv/data` (`container-volumes` in the spec). New exports then need no rebuild.
