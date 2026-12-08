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

`run_survey.qmd` sources all functions in `R/` in dependency order, then calls `run_pipeline(newmode = 0)`.

Set `newmode = 1` for interactive parameter input (strata counts, ship speed, depth limits, etc.). An `!interactive()` guard in `survey_parameters.R` forces `newmode = 0` automatically when running non-interactively (e.g. during a Quarto render), so `newmode = 1` is safe to leave set in `run_survey.qmd`.

## Folder structure

```
R/          All R source functions (never run directly — sourced by run_survey.qmd)
data/       Static input files (never written by R scripts)
output/     Generated files (written during a run)
docs/       Documentation
archive/    Older versions and legacy MATLAB files
```

## Pipeline

All steps are executed inside `run_pipeline()` (defined in `pipeline.R`).

| Step | File | Function | Purpose |
|------|------|----------|---------|
| 1 | `survey_parameters.R` | `survey_parameters` | Interactive/default parameter input; saves 8 RData files to `output/` |
| 2 | `sample_trawl_stations.R` | `sample_trawl_stations` | Random trawl station draw from `trawl_candidate_pool.RData`; saves `xytrawl.RData`, `lbdsind.RData` |
| 3 | `zigzag_all_bands.R` | `zigzag_all_bands` | Calls `zigzag_one_band` (`zigzag_one_band.R`) for 4 latitude bands |
| 4 | `export_substrata_csv.R` | `export_substrata_csv` | Writes per-zone acoustic substratum CSVs to `output/` |
| 5 | `assign_substrata.R` | `assign_substrata` | Assembles strata + trawl positions; assigns trawl stations to substratum polygons via `inpolygon` |
| 6 | `optimise_route.R` | `optimise_route` | Shortest-route assembly; uses `generate_permutations` (`permutations.R`, exhaustive, m < 11) or `simulated_annealing` (`travelling_salesman.R`, SA, m ≥ 11) |
| 7 | `build_route_table.R` | `build_route_table` | Captain-friendly waypoint table including Bjørnøyrenna; calls `insert_outlier_detours` (`insert_outlier_detours.R`) and `zigzag_bjornoya` (`zigzag_bjornoya.R`) |
| 8 | `pipeline.R` body | — | Assigns `trtype`/`pointmode`, computes cumulative distances and times, writes `route_table.csv` and all output CSVs |

`export_substrata_csv_alt.R` (`export_substrata_csv_alt`) is a standalone utility not called by the pipeline; it re-exports substratum boundaries in an alternative CSV format from `zigzagout.RData`.

## Coordinate system

Stereographic tangent-plane projection centred at lon=15°E, lat=75°N. Distances in nautical miles.

- `geo_to_cartesian(lon, lat, lonm, latm)` — geographic degrees → Cartesian nautical miles
- `cartesian_to_geo(x, y, lonm, latm)` — Cartesian nautical miles → geographic degrees

All internal computation uses Cartesian coordinates. Outputs are converted to geographic degrees before writing. Exception: Bjørnøyrenna coordinates in `zigzag_bjornoya.R` (`zigzag_bjornoya`) use a local tangent point (lat=70°N) and are re-projected to lat=75°N in `build_route_table.R` and `pipeline.R`.

## Key data files

### Static inputs (`data/`)

| File | Description |
|------|-------------|
| `trawl_candidate_pool.RData` | 192 candidate trawl positions (pool for random draw) |
| `bathymetry_contours.RData` | Smoothed 400/700/1200/1500 m bathymetric contour coordinates (earth radians) |
| `tromso_port.RData` | Tromsø port coordinates |
| `bjornoya_input.RData` | Bjørnøyrenna survey polygon, rotation angle `tet`, bounding rectangle `urect`/`vrect` (earth radians, rotated frame) |
| `latitude_boundaries.RData` | Latitude-band boundary coordinates (68–80°N) |

### Generated outputs (`output/`)

| File | Format | Description |
|------|--------|-------------|
| `zigzagout.RData` | RDS (`saveRDS`) | Full zigzag result object — use `readRDS()` |
| `strata.RData` | RDS (`saveRDS`) | Per-substratum strata structures from `assign_substrata` — use `readRDS()` |
| `bjrenna_zigzag.RData` | RDS (`saveRDS`) | Bjørnøyrenna zigzag result from `zigzag_bjornoya` — use `readRDS()` |
| `lbdsind.RData` | RData (`save`) | 97×5 matrix: lon, lat, depth, stratum (1–16), pool index — use `load()` |
| `xytrawl.RData` | RData (`save`) | n×2 Egga trawl station coordinates (nmi) — use `load()` |
| `route_table.csv` | CSV | Final captain's waypoint table |
| `zone_times.RData` | RData (`save`) | Per-zone time breakdown (8 segments) |
| `hauls_per_stratum.RData` | RData (`save`) | Length-16 trawl haul count per Egga stratum |

**Important:** `strata.RData` and `bjrenna_zigzag.RData` have `.RData` extensions but are saved with `saveRDS()`. Always use `readRDS()` for these two files; `load()` will fail silently or error.

## Documentation files

All QMD files are in the **project root** (there is no `docs/` subdirectory).

| File | Contents |
|------|---------|
| `survey_details.qmd` | Primary step-by-step documentation — all pipeline stages, algorithms, and figures with worked examples from a single fixed-seed run |
| `code_description.qmd` | Concise code description for users — scripts, pipeline order |
| `code_fixes_log.qmd` | Log of stale code removal and bug fixes applied Nov 2026 |
| `project_setup.qmd` | Project setup and configuration notes |
| `code_revisions.qmd` | Additional revision notes |

## Code state (as of Dec 2026)

All R scripts have been documented with English-language function-level headers and inline comments. Two bugs were fixed (Nov 2026):

- `pipeline.R` (was `enrunelvarfinal.R`) line 55: `tabdatax$ytrawlout.` → `tabdatax$ytrawlout` (trailing period removed)
- `zigzag_all_bands.R` (was `zigzagbatchrevx.R`): four bare `load('*.RData')` calls changed to `here::here('output', '*.RData')`

Stale code (commented-out blocks, timing instrumentation, MATLAB artefacts) was removed from all scripts. See `code_fixes_log.qmd` for the full record.

`survey_details.qmd` has been substantially extended (Dec 2026) to cover: the full 7-step `zigzag_one_band` algorithm with worked figures for all latitude bands; the route optimisation (`optimise_route`) step with the waypoint coordinate matrix and distance vector; the Bjørnøyrenna 7-step algorithm including bounding rectangle, transect spacing derivation, and both `bottmode` options; and the final route construction (trawl classification, outlier detours, Bjørnøyrenna splicing, `trtype` coding, cumulative distance/time output).

**Legacy CSV files moved to `archive/`:** `xyzl68.csv`, `xyzr68.csv`, `xyrnd68.csv`, `xyzl705.csv`, `xyzr705.csv`, `xyrnd705.csv`, `xyzl735.csv`, `xyzr735.csv`, `xyrnd735.csv`, `xyzl76.csv`, `xyzr76.csv`, `xyrnd76.csv`. These were written only by `archive/enrunnew.R` and are **not** produced by the current pipeline. `survey_details.qmd` reads zigzag data from `output/zigzagout.RData` via `readRDS()`. Do not read from the legacy CSV files.

## Dependencies

- **`here`** (>= 1.0.0) — all file paths use `here::here()` anchored to the `.Rproj` file
- **`pracma`** (>= 2.4.0) — `inpolygon()` and `repmat()`

Managed by `renv`. To restore: `renv::restore()`. To add a package: `renv::install("pkg")` then `renv::snapshot()`.

Note: `knitr` and `rmarkdown` must also be present in the renv library for `run_survey.qmd` to render. Install once with `renv::install(c('knitr', 'rmarkdown'))` if they are missing.

## Conventions

- All file reads and writes use `here::here("subfolder", "filename")` — never bare filenames or `setwd()`
- Static inputs live in `data/`; generated outputs in `output/`
- `pipeline.R` contains only a function definition — no `source()` calls
- The `.gitignore` excludes `output/`, `renv/library/`, `.RData`, `.Rhistory`
- IDE warnings "No symbol named X in scope" for variables loaded via `load()` (e.g. `xylonlattromso`, `vel`, `inpolygon`) are false positives from Positron's static analyser — ignore them
