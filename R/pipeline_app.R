run_pipeline_app <- function(
  hauls_per_stratum,
  dsnm,
  dypmax,
  smode,
  vel,
  dyext,
  ntrawlbj,
  tidbjrenna,
  bottmode = 1
) {
# In-memory pipeline for the Shiny app. Takes all survey parameters as
# arguments; returns a named results list. No file I/O except loading static
# data from data/ and writing the four parameter RData files that
# zigzag_all_bands() needs to load from output/.
#
# PARAMETERS
#   hauls_per_stratum : length-16 integer vector; trawl haul count per stratum
#   dsnm              : length-4 numeric; acoustic substratum spacing (nmi) per band
#   dypmax            : length-4 numeric; western depth limit (m) per band
#   smode             : length-4 integer; headline mode (1=straight, 2=curved)
#   vel               : numeric; ship speed (knots)
#   dyext             : numeric; latitude extension for transect end construction
#   ntrawlbj          : integer; trawl hauls in Bjørnøyrenna
#   tidbjrenna        : numeric; available acoustic survey time Bjørnøyrenna (hr)
#   bottmode          : 1 = fixed trawl count, 2 = equal coverage (Bjørnøyrenna)
#
# RETURNS named list with:
#   route_table, zone_times, tabdatax, trtype, j0–j4,
#   xytrawl, xydtrawl, lbdsind, xtr, ytr, dtr, ltr, btr, zigzagout

library(pracma)

lonm <- 15
latm <- 75

# Write parameter files to output/ so zigzag_all_bands() can load them.
# (zigzag_all_bands() reads these from files; a future refactor could pass
# them directly, but this keeps that function unchanged for now.)
dir.create(here::here('output'), showWarnings = FALSE)
save(dsnm,   file = here::here('output', 'dsnm.RData'))
save(dypmax, file = here::here('output', 'dypmax.RData'))
save(smode,  file = here::here('output', 'smode.RData'))
save(dyext,  file = here::here('output', 'dyext.RData'))

ntrawl <- sum(hauls_per_stratum)

# --- CHECK 1: input parameters ---
stopifnot(
  "hauls_per_stratum must have 16 elements"       = length(hauls_per_stratum) == 16,
  "hauls_per_stratum values must be non-negative" = all(hauls_per_stratum >= 0),
  "stratum 16 must have 0 stations"               = hauls_per_stratum[16] == 0,
  "dsnm must have 4 positive values"              = length(dsnm) == 4 && all(dsnm > 0),
  "dypmax values must be 1200 or 1500"            = all(dypmax %in% c(1200, 1500)),
  "smode values must be 1 or 2"                   = all(smode %in% c(1, 2)),
  "vel must be positive"                          = vel > 0,
  "ntrawlbj must be positive"                     = ntrawlbj > 0,
  "tidbjrenna must be positive"                   = tidbjrenna > 0
)

load(here::here('data', 'tromso_port.RData'))
xtromso   <- xylonlattromso$xtromso
ytromso   <- xylonlattromso$ytromso

message("[pipeline] drawing trawl stations")
output1  <- sample_trawl_stations(hauls_per_stratum)
xytrawl  <- output1$xytrawl
xydtrawl <- output1$xydtrawl
lbdsind  <- output1$lbdsind

# --- CHECK 2: trawl station draw ---
stopifnot(
  "xytrawl must have 2 columns"            = ncol(xytrawl) == 2,
  "xytrawl row count must equal ntrawl"    = nrow(xytrawl) == ntrawl,
  "xytrawl must contain no NAs"            = !any(is.na(xytrawl)),
  "lbdsind must have 5 columns"            = ncol(lbdsind) == 5,
  "lbdsind row count must equal ntrawl"    = nrow(lbdsind) == ntrawl,
  "trawl latitudes must be within 68–80°N" = all(lbdsind[,2] >= 68 & lbdsind[,2] <= 80),
  "trawl longitudes must be within 5–30°E" = all(lbdsind[,1] >= 5  & lbdsind[,1] <= 30)
)

message("[pipeline] running zigzag_all_bands")
zigzagout <- zigzag_all_bands()
message("[pipeline] assigning substrata")
strata    <- assign_substrata(zigzagout, xytrawl)
message("[pipeline] optimising route (SA — may take ~60 s)")
xyl       <- optimise_route(strata)

# --- CHECK 3: route optimisation ---
stopifnot(
  "xyl must have 3 columns"             = ncol(xyl) == 3,
  "xyl must have at least 1 row"        = nrow(xyl) > 0,
  "xyl must contain no NAs"             = !any(is.na(xyl)),
  "xyl band labels must be in 1:4"      = all(xyl[,3] %in% 1:4),
  "all 4 lat bands must be represented" = all(1:4 %in% xyl[,3])
)

message("[pipeline] building route table")
output3  <- build_route_table(xyl, vel, tidbjrenna, ntrawlbj, bottmode, zigzagout, ifig = 0)
tabdatax <- output3$tabdatax

# --- CHECK 4: full route table ---
stopifnot(
  "tabdatax$lon must exist"                = !is.null(tabdatax$lon),
  "tabdatax$lat must exist"                = !is.null(tabdatax$lat),
  "lon and lat must have equal length"     = length(tabdatax$lon) == length(tabdatax$lat),
  "tabdatax$lon must contain no NAs"       = !any(is.na(tabdatax$lon)),
  "tabdatax$lat must contain no NAs"       = !any(is.na(tabdatax$lat)),
  "route latitudes must be within 65–82°N" = all(tabdatax$lat >= 65 & tabdatax$lat <= 82),
  "route longitudes must be within 5–35°E" = all(tabdatax$lon >= 5  & tabdatax$lon <= 35),
  "tabdatax$xyl must exist"                = !is.null(tabdatax$xyl),
  "tabdatax$xyl must have at least 2 cols" = ncol(tabdatax$xyl) >= 2
)

xtrawl    <- xytrawl[,1]
ytrawl    <- xytrawl[,2]
xtrawlout <- tabdatax$xtrawlout
ytrawlout <- tabdatax$ytrawlout
dtrawlout <- tabdatax$dtrawlout

xyl <- tabdatax$xyl
x   <- c(xtromso, xyl[,1], xtromso)
y   <- c(ytromso, xyl[,2], ytromso)

tx      <- tabdatax
lon     <- tx$lon
lat     <- tx$lat
londeg  <- tx$londeg
lonmin  <- tx$lonmin
latdeg  <- tx$latdeg
latmin  <- tx$latmin
depth   <- tx$depth   # use directly — no depth.csv roundtrip needed

xtrawlout <- tx$xtrawlout
ytrawlout <- tx$ytrawlout
dtrawlout <- tx$dtrawlout
xcross    <- tx$xcross
ycross    <- tx$ycross
xbj       <- tx$xbott
ybj       <- tx$ybott

# Assign trtype codes and snap trawl positions to route
f    <- 6400 / 1.852
ntr  <- length(lon)
xytr <- geo_to_cartesian(lon, lat, lonm, latm)
xtr  <- xytr[,1]
ytr  <- xytr[,2]
dtr  <- rep(0, ntr)

neout    <- length(xtrawlout)
nein     <- length(xtrawl)
jtrawlout <- rep(0, neout)
dtrawl    <- lbdsind[,3]
for (j in 1:neout) {
  dj <- (xtrawl - xtrawlout[j])^2 + (ytrawl - ytrawlout[j])^2
  jtrawlout[j] <- which(dj == min(dj))
}
dtrawlout  <- dtrawl[jtrawlout]
jtrawlin   <- setdiff(1:nein, jtrawlout)
xtrawlin   <- xtrawl[jtrawlin]
ytrawlin   <- ytrawl[jtrawlin]
dtrawlin   <- dtrawl[jtrawlin]
nein       <- nein - neout

jtrout <- rep(0, neout)
for (j in 1:neout) {
  dj <- (xtr - xtrawlout[j])^2 + (ytr - ytrawlout[j])^2
  jtrout[j] <- which(dj == min(dj))
}
xtr[jtrout] <- xtrawlout
ytr[jtrout] <- ytrawlout
dtr[jtrout] <- dtrawlout

jtrin <- rep(0, nein)
for (j in 1:nein) {
  dj <- (xtr - xtrawlin[j])^2 + (ytr - ytrawlin[j])^2
  k  <- which(dj == min(dj))
  jtrin[j] <- k[1]
}
xtr[jtrin] <- xtrawlin
ytr[jtrin] <- ytrawlin
dtr[jtrin] <- dtrawlin

lb     <- cartesian_to_geo(xbj * f, ybj * f, lonm, 70)
xybj75 <- geo_to_cartesian(lb[,1], lb[,2], lonm, latm)
xbj75  <- xybj75[,1]
ybj75  <- xybj75[,2]
nbj75  <- length(xbj75)
dbj75  <- rep(400, nbj75)
jbj    <- rep(0, nbj75)
for (j in 1:nbj75) {
  dj     <- (xtr - xbj75[j])^2 + (ytr - ybj75[j])^2
  jbj[j] <- which(dj == min(dj))
}
xtr[jbj] <- xbj75
ytr[jbj] <- ybj75
dtr[jbj] <- 400

trtype        <- rep(1, ntr)
trtype[jtrin] <- 2
trtype[jtrout] <- 3
trtype[jbj]   <- 4
trtype[1]     <- 0
trtype[ntr]   <- 0
j0 <- which(trtype == 0)
j1 <- which(trtype == 1)
j2 <- which(trtype == 2)
j3 <- which(trtype == 3)
j4 <- which(trtype == 4)

# --- CHECK 5: point-type classification ---
stopifnot(
  "trtype values must be in 0:4"               = all(trtype %in% 0:4),
  "must be exactly 2 Tromsø waypoints"         = length(j0) == 2,
  "inlier + outlier trawls must equal ntrawl"  = length(j2) + length(j3) == ntrawl,
  "Bjørnøyrenna trawl count must equal ntrawlbj" = length(j4) == ntrawlbj,
  "point-type groups must not overlap"         = length(unique(c(j0,j1,j2,j3,j4))) == ntr
)

lbtr <- cartesian_to_geo(xtr, ytr, lonm, latm)
ltr  <- lbtr[,1]
btr  <- lbtr[,2]

# Cumulative distances and times
jtr       <- union(j2, union(j3, j4))
trawl     <- rep(0, ntr)
trawl[jtr] <- 1
xy        <- geo_to_cartesian(ltr, btr, lonm, latm)
x         <- xy[,1]
y         <- xy[,2]
dist      <- c(0, sqrt(diff(x)^2 + diff(y)^2))
distcum   <- cumsum(dist)
trawlcum  <- cumsum(trawl)
trawlhrcum <- trawlcum * 1.5
hrcum     <- distcum / vel + trawlcum * 1.5
achrcum   <- hrcum - trawlhrcum
hrj       <- c(0, diff(hrcum))
distj     <- c(0, diff(distcum))

# Per-zone time breakdown
soner  <- c('Tromsø–68°N', '68–70.5°N', '70.5–73.5°N', '73.5–76°N',
            '76–80°N', '80°N–Bjørnøyrenna', 'Bjørnøyrenna', 'Bjørnøyrenna–Tromsø')
tid1   <- hrcum[2] - hrcum[1]
tid705 <- hrcum[min(which(btr >= 70.5))]
tid735 <- hrcum[min(which(btr >= 73.5))]
tid76  <- hrcum[min(which(btr >= 76))]
ind80  <- max(which(seq_len(ntr) < min(j4) & ltr < 15))
tid80  <- hrcum[ind80]
tid2   <- tid705 - tid1
tid3   <- tid735 - tid705
tid4   <- tid76  - tid735
tid5   <- tid80  - tid76
tid6   <- hrcum[ind80 + 1] - hrcum[ind80]
tid7   <- hrcum[ntr - 1]   - hrcum[ind80 + 1]
tid8   <- hrcum[ntr]       - hrcum[ntr - 1]
zone_times <- data.frame(
  zone     = soner,
  hours    = c(tid1, tid2, tid3, tid4, tid5, tid6, tid7, tid8)
)

# Round for captain's table
lat     <- round(btr    * 1000) / 1000
lon     <- round(ltr    * 1000) / 1000
distcum <- round(distcum * 10)  / 10
distj   <- round(distj   * 10)  / 10
hrcum   <- round(hrcum   * 10)  / 10
hrj     <- round(hrj     * 10)  / 10

route_table <- data.frame(lat, lon, depth, trtype, trawl, distj, distcum,
                           hrj, hrcum, trawlcum, achrcum, trawlhrcum)

message("[pipeline] done")
list(
  route_table       = route_table,
  zone_times        = zone_times,
  tabdatax          = tabdatax,
  trtype            = trtype,
  j0 = j0, j1 = j1, j2 = j2, j3 = j3, j4 = j4,
  xytrawl           = xytrawl,
  xydtrawl          = xydtrawl,
  lbdsind           = lbdsind,
  xtr = xtr, ytr = ytr, dtr = dtr,
  ltr = ltr, btr = btr,
  zigzagout         = zigzagout,
  hauls_per_stratum = hauls_per_stratum
)
}
