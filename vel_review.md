# Review: `vel` (ship speed) in the EggaNord pipeline

## Summary

The user-specified ship speed (`vel`) flows correctly through most of the pipeline but is silently overwritten in `data2tablenew.R` before it reaches the Bjørnøyrenna transect design function. As a result, the Bjørnøyrenna leg always uses a hardcoded speed from the static data file `data/bjrennainput.RData`, regardless of the user's choice.

---

## Pipeline trace

### 1. `enruninput.R` — user input (line 111, 120)

`vel` is defined as a user-settable parameter (default: 10 knots). It is saved to `output/vel.RData` for use by downstream functions.

```r
vel <- katnum[1]
save(vel, file = here::here('output', 'vel.RData'))
```

### 2. `enrunelvarfinal.R` — loaded and used for Egga timing (lines 31, 130, 309)

`vel` is loaded from `output/vel.RData` and used in two timing calculations:

- **Line 130** — total survey duration estimate printed to console:
  ```r
  tid <- sum(sqrt(diff(x)^2+diff(y)^2))/vel/24 + ((length(xtrawl)+ntrawlbj)*1.5)/24
  ```
- **Line 309** — cumulative time column in `rutetabell.csv`:
  ```r
  hrcum <- distcum/vel + trawlcum*1.5
  ```

It is then passed to `data2tablenew()` as a function argument (line 98):

```r
output3 <- data2tablenew(xyl, vel, tidbjrenna, ntrawlbj, printmode, bottmode, zigzagout)
```

### 3. `data2tablenew.R` — parameter overwritten (lines 1, 211, 216)

`vel` is received as a function parameter but immediately overwritten with the value stored in `bjrennainput$vel` from the static data file, before it is ever read:

```r
# function signature — vel received here:
data2tablenew <- function(xyl, vel, tidbj, ntrawlbj, printmode, bottmode, zigzagout)

# ... vel is never read ...

# line 211 — vel overwritten with hardcoded value from data file:
vel <- bjrennainput$vel

# line 216 — this bjrennainput$vel is what reaches zigzagrectxrev:
output <- zigzagrectxrev(..., vel, tidbj, ...)
```

The parameter `vel` passed in from `enrunelvarfinal.R` is therefore dead.

### 4. `zigzagrectxrev.R` — used for Bjørnøyrenna transect design (lines 64, 243)

`vel` governs the Bjørnøyrenna transect spacing and acoustic time:

```r
# Transect spacing (line 64):
cc <- c(H / sqrt((((vel*tid)/f)/B)^2 - 1))

# Acoustic time (line 243):
tidac <- sum(sqrt(diff(xzb)^2 + diff(yzb)^2)) / vel
```

---

## Consequence

Two separate ship speeds are in effect:

| Calculation | Speed used | Source |
|---|---|---|
| Egga sailing time (`rutetabell.csv`) | User-specified `vel` | `output/vel.RData` |
| Bjørnøyrenna transect spacing and timing | `bjrennainput$vel` | `data/bjrennainput.RData` (static) |

If the user changes `vel` in `enruninput`, the Bjørnøyrenna transect design is unaffected.

---

## Origin of `bjrennainput.RData`

`data/bjrennainput.RData` is a static file added in the initial commit. No script in the current repository creates or updates it — it was almost certainly generated from MATLAB before the project was migrated to R (consistent with the `.mat` files in `archive/`). The file contains fixed geographic inputs for the Bjørnøyrenna survey area (polygon vertices, bounding rectangle, rotation angle, tangent-point coordinates) together with `vel = 10`.

Because it is a static file, `bjrennainput$vel` is permanently 10 knots. It will not change if the user adjusts `vel` in `enruninput`.

---

## Decision required

## Fix applied

`data2tablenew.R` line 211 (`vel <- bjrennainput$vel`) was removed. The `vel` parameter now flows through to `zigzagrectxrev` unchanged, so the user-specified ship speed governs both the Egga timing and the Bjørnøyrenna transect design consistently.
