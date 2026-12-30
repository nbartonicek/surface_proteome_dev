# Keeping amgen/scripts clean

For every agent and person who adds, moves or deletes anything in this folder. The folder was sorted on 29-30 December 2026; these rules keep it that way. If the user says something different in your conversation, the user wins.

## Before you create a file

1. **Can it go in something that exists?** An analysis of all runs together is a new tab in `integration/`, not a new numbered script. A small addition belongs in the report it extends.
2. **If not, put it in the folder for its purpose** (table below), not at the top level.
3. **Give it the next free number.** Numbers are unique across all folders. This prints the highest one in use; take the next. Look every time, because other agents work here too:

   ```bash
   cd /scratch/users/nbartonicek/projects/amgen/scripts && ls -d *.* */*.* | grep -v -e ^logs/ -e ^retired/ -e ^backup/ | sed 's|.*/||' | grep -oE '^[0-9]{1,3}[a-z0-9]*\.' | grep -oE '^[0-9]+' | sort -n | tail -1
   ```

4. **Unsure which folder, or none fits? Ask the user.** Do not create a new top-level folder without a yes.

| Folder | What goes in it |
|---|---|
| `integration/` | All runs in one object and one report. Current work; see its README |
| `preprocessing/` | FASTQ, Cell Ranger, CellBender, antibody and hashtag counting |
| `demultiplexing_doublets/` | Which cell belongs to which donor; doublets |
| `cell_annotation_signatures/` | Cell types, reference maps, gene signatures |
| `cite_normalisation/` | Antibody (CITE) QC and normalisation |
| `cohort_maps/` | Joint UMAPs, clustering, stem/progenitor maps |
| `differential_expression/` | AML against normal, or group against group |
| `malignant_cells/` | CopyKAT, Numbat, mitochondrial clones |
| `biotin/` | Biotin-high against biotin-low |
| `isoforms_proteomics/` | Long-read isoforms, surfaceome, proteomics |
| `candidate_ranking/` | Target candidates and their scores |
| `oncoprints/` | Mutations per donor |
| `velocity/` | RNA velocity |
| `depth_benchmark/` | Sequencing-depth tests |
| `run_and_patient_reports/` | One report per run or per patient |
| `summary_reports/` | Reports that combine several analyses |
| `retired/` | Replaced or unused. Read it if you like, never build on it |
| `lab_archives/` | Lab archive reports. Folder numbers are fixed; do not move or rename |

The scripts still at the top level were in use when the folder was sorted. Leave them until the user says that work is finished. Two stay for good: `53_cite_assert.R` and this file. The `71.*` LRP2 scripts stay together at the top level while that work is running.

## What goes where

| Kind of file | Place |
|---|---|
| Code, and the HTML rendered from an `.Rmd` | together, in the same folder here |
| Tables, caches, objects | `amgen/results/<analysis>/` |
| PDF figures | `amgen/results/figures/pdfs/`, script number first |
| Lists that people edit | `amgen/annotation/` |
| Slurm logs | `scripts/logs/` |
| Tests, drafts, one-off checks | your session's scratch folder, not here |

Never write data, figures or tables into `scripts/`. Watch for files that tools leave behind: `Rplots.pdf`, `*_files/`, `figure/`, `__pycache__/`. Remove the ones your own run made.

## Names

- `<number>.<what_it_does>.<ext>`, for example `73.surface_markers_by_genotype.Rmd`. Steps of one analysis are `73.1`, `73.2`.
- No `_v2`, `_final`, `_backup`, `_new`, `.bak` or copies "just in case". Commit the old version, then edit the file itself.
- If a script really replaces another one, say so to the user and propose the old one for `retired/`.

## Paths

Run or render a script from its own folder. From a purpose folder, `scripts/` is `..` and the project is `../..`:

```r
results_dir <- "../../results/my_analysis"
source("../lab_archives/7.Benchmarking-cell_type_annotation/00.celltype_palette.R")
source("../53_cite_assert.R")
```

For Slurm, `#SBATCH -o ../logs/%x_%j.out`, submitted from the script's folder.

## Moving and deleting

- **Ask first.** Delete only files that you made in this session. Everything else goes to `retired/`, after a yes.
- Before moving a script, search for its name in all folders and check it is not running or being edited by another agent. Edited in the last two months means active: leave it.
- After moving it, fix `../` paths, move its HTML with it, and keep its file date (`touch -r`). The date is often the only record of when it was last worked on.
- Old locations in lab archive reports are a record of the past. Do not edit those reports to match.

## Git

- Commit or push only when the user asks. Never on `main`. No "Co-Authored-By" or "Generated with" lines.
- Never `git add .` or `git add -A`: there are large data files here. Add files by name, and commit by name (`git commit -m "..." -- file1 file2`), because another agent may have staged something.
- Never undo or tidy changes that you did not make.

## Before you say you are finished

- [ ] `git status --short` shows no file you cannot explain. Leave other agents' files alone.
- [ ] Every new script is in the right folder, with a number nobody else has.
- [ ] No data, figures, logs or test files of yours are left in `scripts/`.
- [ ] Each `.Rmd` you changed is re-rendered, or you told the user it is not.
- [ ] You told the user which files you added, which ones they replace, and what is not committed.
