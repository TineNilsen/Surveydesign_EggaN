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

Set `newmode = 1` for interactive parameter input (strata counts, ship speed, depth limits, etc.).

## Folder structure

```
R/          All R source functions (never run directly — sourced by run_survey.qmd)
data/       Static input files (never written by R scripts)
output/     Generated files (written during a run)
docs/       Documentation (project_setup.qmd / project_setup.pdf)
archive/    Older versions and legacy MATLAB files
```

## Pipeline

| Step | Function | Purpose |
|------|----------|---------|
| 1 | `enruninput` | Interactive/default parameter input; saves 8 RData files to `output/` |
| 2 | `Trawlposcreate` | Random trawl station draw from `eggadata.RData`; saves `xytrawl.RData`, `lbdsind.RData` |
| 3 | `zigzagbatchrevx` | Calls `zigzagrevnewx` for 4 latitude bands (68–70.5, 70.5–73.5, 73.5–76, 76–80°N) |
| 4 | `substratcsvstore` | Writes per-zone acoustic substratum CSVs to `output/` |
| 5 | `stratcumnew` | Assembles strata + trawl positions |
| 6 | `mindist` | Shortest-route assembly via simulated annealing (`travsalex`) |
| 7 | `data2tablenew` | Captain-friendly waypoint table including Bjørnøyrenna |
| 8 | classify | Assigns `pointmode` and `trawlstring` to each waypoint |
| 9 | write | `rutetabell.csv`, `zigzagout.RData`, all output CSVs |

## Coordinate system

Stereographic tangent-plane projection centred at lon=15°E, lat=75°N. Distances in nautical miles.

- `lb2xy(lon, lat, lonm, latm)` — geographic degrees → Cartesian nautical miles
- `xy2lb(x, y, lonm, latm)` — Cartesian nautical miles → geographic degrees

All internal computation uses Cartesian coordinates. Outputs are converted to geographic degrees before writing.

## Key data files

| File | Location | Description |
|------|----------|-------------|
| `eggadata.RData` | `data/` | 192 candidate trawl positions (pool for random draw) |
| `uvsmooth.RData` | `data/` | Smoothed bathymetric contour direction vectors |
| `xylonlattromso.RData` | `data/` | Tromsø port coordinates |
| `bjrennainput.RData` | `data/` | Bjørnøyrenna survey polygon and parameters |
| `xiyi6880.RData` | `data/` | Latitude-band boundary coordinates |
| `zigzagout.RData` | `output/` | Full zigzag result object (main intermediate) |
| `rutetabell.csv` | `output/` | Final waypoint table (captain's route) |

## Dependencies

- **`here`** (>= 1.0.0) — all file paths use `here::here()` anchored to the `.Rproj` file
- **`pracma`** (>= 2.4.0) — numerical routines ported from MATLAB (`repmat`, etc.)

Managed by `renv`. To restore: `renv::restore()`. To add a package: `renv::install("pkg")` then `renv::snapshot()`.

## Conventions

- All file reads and writes use `here::here("subfolder", "filename")` — never bare filenames or `setwd()`
- Static inputs live in `data/`; generated outputs in `output/`
- `enrunelvarfinal.R` contains only a function definition — no `source()` calls
- The `.gitignore` excludes `output/`, `renv/library/`, `.RData`, `.Rhistory`
