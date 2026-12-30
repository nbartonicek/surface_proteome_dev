# Integration: all pipeline runs in one object and one report

Takes the finished Nextflow runs, merges them into one object, and renders one
HTML report with a tab per analysis.

## Run it

```bash
bash /scratch/users/nbartonicek/projects/amgen/scripts/integration/submit_integration.sh
```

It stops without submitting anything if a run is not finished.

## Add a run (for example LK9)

1. `annotation/integration_runs.csv`: fill in LK9's `run_folder`, set `include` to `yes`.
2. `annotation/integration_donors.csv`: add one row per donor, named exactly as in the final object.
3. Submit again. Finished extractions are reused; the merge, protein normalisation and maps are recalculated.

The result gets a new name (for example `LK1-11`), so the earlier object and report stay.

A donor sequenced in several runs may have `use = yes` in one run only.

## Steps

| File | What it does |
|---|---|
| `00.config.R` | settings, donor list, colours, checks; used by every step |
| `01.extract_run.R` | takes RNA, protein and annotation from one run |
| `02.integrate_rna.R` | merges all cells; Harmony on run and donor; UMAP; clusters |
| `03.joint_dsb.R` | protein normalisation over all runs, with two background versions |
| `04.stem_progenitor.R` | separate map and clusters of stem/progenitor cells |
| `05.finalise.R` | the one object, plus small tables for the report |
| `06.copy_number.R` | which donors' cancer and normal cells separate; subclones; where normal cells sit |
| `07.biotin.R` | biotin (surface sugars): groups, genes, pathways, antibodies |
| `08.integration_report.Rmd` | the report |
| `tune_maps.R`, `submit_tuning.sh` | by hand: scores map settings when runs are added |
| `render_report.R`, `submit_integration.sh` | render the report; submit everything |

To change only the report, edit the `.Rmd` and run `START_AT=08 bash submit_integration.sh`.

## Results

`results/integration/<runs>/integrated_<runs>.rds`, with `tables/` and `figures/` beside it.
The report is `integration_report_<runs>.html` in this folder.
