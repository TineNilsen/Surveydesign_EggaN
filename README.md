# EggaNord Survey Route Generator

**Authors:** Alf Harbitz and Tine Nilsen, Institute of Marine Research (IMR)

A Shiny app for generating randomised acoustic and bottom-trawl survey routes for the EggaNord survey along Eggakanten (Norwegian shelf edge, 68–80°N) and Bjørnøyrenna (Bear Island Trench), departing and returning to Tromsø.

Each run produces a fully randomised route: acoustic transect turning points are snapped to smoothed 400 m and 1200/1500 m bathymetric contours with a random phase shift; trawl station positions are drawn from 192 candidate positions across 16 strata; and the overall waypoint order is optimised to minimise total sailing distance.

---

## Requirements

- **R** ≥ 4.4 (4.5.2 was used to set up the shiny app)
- R packages: `shiny`, `here`, `pracma`, `leaflet`, `DT`

The project uses `renv` for package management. If `renv.lock` is present (it is), run this once after first opening the project to install all required packages:

```r
renv::restore()
```

---

## Getting started

1. Clone the project folder to your local machine.
2. Open the project in RStudio or Positron by opening any file and set the working directory to the project root.
3. If opening for the first time, run `renv::restore()` in the R console to install packages.
4. Launch the app by running this in the R console:

```r
shiny::runApp("shiny/app.R")
```

Or open `shiny/app.R` in RStudio/Positron and click **Run App**.

The app opens in your browser. Click **Generate route** to run the pipeline with default parameters.

---

## Interface

### Sidebar — parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| **Random seed** | Integer seed for reproducibility. Change to get a different route. | 1 |
| **Ship speed (knots)** | Used to compute cumulative travel times. | 10 |
| **Bjørnøyrenna trawl hauls** | Number of trawl stations in Bjørnøyrenna. | 10 |
| **Bjørnøyrenna survey time (hr)** | Available acoustic survey time for the Bjørnøyrenna leg. | 40 |
| **Hauls per stratum** | 16 comma-separated integers, one per stratum. Strata are ordered by latitude band (68–70.5, 70.5–73.5, 73.5–76, 76–80°N), each split into depth zones and direction. Stratum 16 must always be 0. | `3,10,10,3,3,10,10,3,3,13,11,3,3,6,6,0` |
| **Substratum spacing dsnm (nmi)** | 4 comma-separated values (one per latitude band): distance between successive acoustic transect reference points. | `30,30,30,30` |
| **Max depth dypmax (m)** | 4 comma-separated values: western depth boundary per band (1200 or 1500 m). | `1200,1500,1200,1200` |
| **Headline mode smode** | 4 comma-separated values: 1 = straight reference line, 2 = follows the smoothed 700 m contour. | `2,1,2,2` |

After adjusting parameters, click **Generate route**. A progress indicator appears while the pipeline runs (typically 10–30 seconds). On completion, a summary line shows the total waypoint count, distance, and duration.

### Main panel — output tabs

**Route map**
Interactive map showing the full route as a line and trawl stations as colour-coded markers:
- Blue — Egga inlier trawls (within the main survey polygon)
- Red — Egga outlier trawls (require a detour)
- Green — Bjørnøyrenna trawls
- Black/white circle — Tromsø port

Three base layers are available (gray canvas, Esri Ocean, GEBCO bathymetry). All layers can be toggled via the layer control in the top-right corner. Clicking a trawl marker shows depth, cumulative distance, and cumulative time.

**Route table**
Sortable and searchable table of all waypoints. Columns include waypoint type, latitude, longitude, depth, cumulative distance (nmi), and cumulative time (hr).

**Zone times**
Time breakdown by survey zone (8 segments), useful for cruise planning.

**Summary**
Plain-text summary: total waypoints, distance, duration, trawl counts, and geographic extent.

---

## Documentation

Detailed documentation is available in the `Docs/` folder:

| File | Contents |
|------|---------|
| `Docs/Design_methods.pdf` | Step-by-step description of the survey design algorithms with figures and worked examples |
| `Docs/Code_reference.pdf` | Function-by-function reference: script descriptions, pipeline order, inputs and outputs |

---

## Notes

-  The app is not served centrally — everyone opens the project folder on their own machine and starts their own R session.
- **Output files** (`output/`) are written locally during each run and are not committed to version control. They do not need to be shared.
- The same seed always produces the same route. To generate a new randomised route, change the seed.

---

## Contact

Tine Nilsen, Institute of Marine Research — tine.nilsen@hi.no
