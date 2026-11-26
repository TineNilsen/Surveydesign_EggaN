# CLAUDE.md — EggaNord Survey Design

This file provides guidance to Claude Code when working with code in this repository.

## Project summary

Randomised survey route generator for the **EggaNord** combined acoustic and bottom-trawl research vessel survey along Eggakanten (Norwegian shelf edge, 68–80°N) and Bjørnøyrenna (Bear Island Trench), departing and returning to Tromsø.

The design randomises:
- Acoustic transect turning points, snapped to smoothed 400 m and 1200/1500 m bathymetric contours with a random phase shift
- Trawl station positions, drawn from 192 candidate positions across 16 strata (latitude × depth band)
- Route order, optimised by simulated annealing to minimise total sailing distance

## Entry point

```bash
Rscript -e "quarto::quarto_render('run_survey.qmd')"
# or open in Positron/RStudio and run chunks in run_survey.qmd
```

`run_survey.qmd` sources all functions in `R/` in dependency order, then calls `enrunelvarfinal(newmode = 0)`.

Set `newmode = 1` for interactive parameter input (strata counts, ship speed, depth limits, etc.). An `!interactive()` guard in `enruninput.R` forces `newmode = 0` automatically when running non-interactively (e.g. during a Quarto render), so `newmode = 1` is safe to leave set in `run_survey.qmd`.

## Folder structure

```
R/          All R source functions (never run directly — sourced by run_survey.qmd)
data/       Static input files (never written by R scripts)
output/     Generated files (written during a run)
docs/       Documentation
archive/    Older versions and legacy MATLAB files
```

## Pipeline

All steps are executed inside `enrunelvarfinal()`.

| Step | Function | Purpose |
|------|----------|---------|
| 1 | `enruninput` | Interactive/default parameter input; saves 8 RData files to `output/` |
| 2 | `Trawlposcreate` | Random trawl station draw from `eggadata.RData`; saves `xytrawl.RData`, `lbdsind.RData` |
| 3 | `zigzagbatchrevx` | Calls `zigzagrevnewx` for 4 latitude bands (68–70.5, 70.5–73.5, 73.5–76, 76–80°N) |
| 4 | `substratcsvstore` | Writes per-zone acoustic substratum CSVs to `output/` |
| 5 | `stratcumnew` | Assembles strata + trawl positions; assigns trawl stations to substratum polygons via `inpolygon` |
| 6 | `mindist` | Shortest-route assembly; uses `indcreate` (exhaustive, m < 11) or `travsalesor19` in `travsalex` (SA, m ≥ 11) |
| 7 | `data2tablenew` | Captain-friendly waypoint table including Bjørnøyrenna; calls `subindout` (outlier detours) and `zigzagrectxrev` (Bjørnøyrenna zigzag) |
| 8 | classify + write | Assigns `trtype`/`pointmode`, computes cumulative distances and times, writes `rutetabell.csv` and all output CSVs (all in `enrunelvarfinal` body) |

`acstrat2csv` is a standalone utility (not called by `enrunelvarfinal`) that re-exports substratum boundaries in an alternative CSV format from `zigzagout.RData`.

## Coordinate system

Stereographic tangent-plane projection centred at lon=15°E, lat=75°N. Distances in nautical miles.

- `lb2xy(lon, lat, lonm, latm)` — geographic degrees → Cartesian nautical miles
- `xy2lb(x, y, lonm, latm)` — Cartesian nautical miles → geographic degrees

All internal computation uses Cartesian coordinates. Outputs are converted to geographic degrees before writing. Exception: Bjørnøyrenna coordinates in `zigzagrectxrev` use a local tangent point (lat=70°N) and are re-projected to lat=75°N in `data2tablenew` and `enrunelvarfinal`.

## Key data files

| File | Location | Description |
|------|----------|-------------|
| `eggadata.RData` | `data/` | 192 candidate trawl positions (pool for random draw) |
| `uvsmooth.RData` | `data/` | Smoothed 400/700/1200/1500 m bathymetric contour coordinates |
| `xylonlattromso.RData` | `data/` | Tromsø port coordinates |
| `bjrennainput.RData` | `data/` | Bjørnøyrenna survey polygon, rotation angle, bounding rectangle |
| `xiyi6880.RData` | `data/` | Latitude-band boundary coordinates (68–80°N) |
| `zigzagout.RData` | `output/` | Full zigzag result object (main intermediate) |
| `rutetabell.csv` | `output/` | Final waypoint table (captain's route) |

## Documentation files

| File | Contents |
|------|---------|
| `docs/code_description.qmd/.pdf` | Full code description for users — all scripts, pipeline order, algorithms |
| `docs/code_fixes_log.qmd/.pdf` | Log of stale code removal and bug fixes applied Nov 2026 |
| `docs/project_setup.qmd` | Project setup and configuration notes |

## Code state (as of Nov 2026)

All R scripts have been documented with English-language function-level headers and inline comments. Two bugs were fixed:

- `enrunelvarfinal.R` line 55: `tabdatax$ytrawlout.` → `tabdatax$ytrawlout` (trailing period removed)
- `zigzagbatchrevx.R`: four bare `load('*.RData')` calls changed to `here::here('output', '*.RData')`

Stale code (commented-out blocks, timing instrumentation, MATLAB artefacts) was removed from all scripts. See `docs/code_fixes_log.pdf` for the full record.

**Legacy CSV files moved to `archive/`:** `xyzl68.csv`, `xyzr68.csv`, `xyrnd68.csv`, `xyzl705.csv`, `xyzr705.csv`, `xyrnd705.csv`, `xyzl735.csv`, `xyzr735.csv`, `xyrnd735.csv`, `xyzl76.csv`, `xyzr76.csv`, `xyrnd76.csv`. These were written only by `archive/enrunnew.R` and are **not** produced by the current pipeline. `Survey_details/survey_details.qmd` reads zigzag data from `output/zigzagout.RData` (via `readRDS`) instead. Do not read from these legacy CSV files.

## Dependencies

- **`here`** (>= 1.0.0) — all file paths use `here::here()` anchored to the `.Rproj` file
- **`pracma`** (>= 2.4.0) — `inpolygon()` and `repmat()`

Managed by `renv`. To restore: `renv::restore()`. To add a package: `renv::install("pkg")` then `renv::snapshot()`.

Note: `knitr` and `rmarkdown` must also be present in the renv library for `run_survey.qmd` to render. Install once with `renv::install(c('knitr', 'rmarkdown'))` if they are missing.

## Conventions

- All file reads and writes use `here::here("subfolder", "filename")` — never bare filenames or `setwd()`
- Static inputs live in `data/`; generated outputs in `output/`
- `enrunelvarfinal.R` contains only a function definition — no `source()` calls
- The `.gitignore` excludes `output/`, `renv/library/`, `.RData`, `.Rhistory`
- IDE warnings "No symbol named X in scope" for variables loaded via `load()` (e.g. `xylonlattromso`, `vel`, `inpolygon`) are false positives from Positron's static analyser — ignore them
