assign_substrata <- function(zigzagout,xytrawl){
# Assembles per-substratum strata structures for all four EggaNord latitude
# bands. For each band and each zigzag direction (left/right), it steps through
# the acoustic substrata and records: southern/northern boundary points (xys,
# xyn), the random acoustic turning point (xyrnd), and the trawl stations that
# fall inside the substratum polygon (xyt, found via inpolygon).
#
# INPUT
#   zigzagout : list from zigzag_all_bands(); contains zigzag turning points,
#               substratum boundary polygons, and random waypoints for each band
#   xytrawl   : n×2 matrix; Cartesian trawl station coordinates (nmi)
#
# OUTPUT
#   strata : list of 8 per-band/per-direction sublists (strat68l, strat68r,
#            strat705l, strat705r, strat735l, strat735r, strat76l, strat76r).
#            Each element [[j]] is a substratum record with fields:
#              xys, xyn   : south/north boundary points (earth radians)
#              xyrnd      : random acoustic turning point (earth radians)
#              xyt        : trawl stations inside this substratum (earth radians)
#              xs, ys     : substratum polygon vertices (earth radians)
#              nj         : number of acoustic waypoints in substratum
#              inn        : indices into x97/y97 of trawl stations inside polygon
#            l = left (westward first transect), r = right (eastward first)

load(here::here('data', 'bathymetry_contours.RData'))
load(here::here('data', 'latitude_boundaries.RData'))

z   <- zigzagout
f   <- 6400/1.852
x97 <- xytrawl[,1]/f    # trawl positions in earth radians
y97 <- xytrawl[,2]/f

# Helper: build one per-direction strat list for a single latitude band.
# xyz        : zigzag turning-point matrix (left or right side)
# xyrnd      : random waypoint matrix for the band
# xys_corner : southern band-edge corner point
# xyn_corner : northern band-edge corner point
# njsub      : acoustic waypoint count per substratum
# xacstrat, yacstrat : substratum polygon vertex lists
build_strat <- function(xyz, xyrnd, xys_corner, xyn_corner, njsub,
                        xacstrat, yacstrat, x97, y97) {
  jsin   <- which(xyz[,2] > xys_corner[2] & xyz[,2] < xyn_corner[2])
  jstrat <- seq(jsin[1]-1, jsin[length(jsin)])
  strat  <- vector(mode = "list", length = length(jstrat))
  for (js in 1:length(jstrat)) {
    k   <- jstrat[js]
    xys <- if (js == 1)              xys_corner else xyz[k,]
    xyn <- if (js == length(jstrat)) xyn_corner else xyz[k+1,]
    xs  <- as.vector(xacstrat[[k]][,1])
    ys  <- as.vector(yacstrat[[k]][,1])
    inn <- which(inpolygon(x97, y97, xs, ys) == 1)
    strat[[js]] <- list(
      xys   = as.array(xys),
      xyn   = as.array(xyn),
      nj    = njsub[k],
      xyrnd = as.array(xyrnd[k,]),
      inn   = as.array(inn),
      xyt   = as.matrix(cbind(x97[inn], y97[inn])),
      xs    = as.array(xs),
      ys    = as.array(ys)
    )
  }
  strat
}

strat68l  <- build_strat(z$xyzl68,  z$xyrnd68,  z$xyls68,  z$xyln68,  z$njsub68,  z$xacstrat68,  z$yacstrat68,  x97, y97)
strat68r  <- build_strat(z$xyzr68,  z$xyrnd68,  z$xyrs68,  z$xyrn68,  z$njsub68,  z$xacstrat68,  z$yacstrat68,  x97, y97)
strat705l <- build_strat(z$xyzl705, z$xyrnd705, z$xyls705, z$xyln705, z$njsub705, z$xacstrat705, z$yacstrat705, x97, y97)
strat705r <- build_strat(z$xyzr705, z$xyrnd705, z$xyrs705, z$xyrn705, z$njsub705, z$xacstrat705, z$yacstrat705, x97, y97)
strat735l <- build_strat(z$xyzl735, z$xyrnd735, z$xyls735, z$xyln735, z$njsub735, z$xacstrat735, z$yacstrat735, x97, y97)
strat735r <- build_strat(z$xyzr735, z$xyrnd735, z$xyrs735, z$xyrn735, z$njsub735, z$xacstrat735, z$yacstrat735, x97, y97)
strat76l  <- build_strat(z$xyzl76,  z$xyrnd76,  z$xyls76,  z$xyln76,  z$njsub76,  z$xacstrat76,  z$yacstrat76,  x97, y97)
strat76r  <- build_strat(z$xyzr76,  z$xyrnd76,  z$xyrs76,  z$xyrn76,  z$njsub76,  z$xacstrat76,  z$yacstrat76,  x97, y97)

strata <- list(
  strat68l  = strat68l,  strat68r  = strat68r,
  strat705l = strat705l, strat705r = strat705r,
  strat735l = strat735l, strat735r = strat735r,
  strat76l  = strat76l,  strat76r  = strat76r
)
return(strata)
}
