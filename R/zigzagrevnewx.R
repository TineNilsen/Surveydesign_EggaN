zigzagrevnewx <- function(lat1,lat2,dsnm,dypmax,dyext,smode){
# Generates a randomised equal-probability acoustic zigzag survey design for
# one EggaNord latitude band [lat1, lat2].
#
# Algorithm:
#   1. Load smoothed 400m/700m/1200m/1500m bathymetric contours (uvsmooth.RData).
#   2. Extend all contours slightly south (by dyext) and north for clean transect
#      entry and exit at the band boundaries.
#   3. If smode==1, replace the 700m curve with a straight line.
#   4. Parameterise equidistant reference points along the 700m curve (s-axis),
#      spacing = dsnm nmi, with a uniform random phase shift.
#   5. At each reference point compute the perpendicular to the 700m curve and
#      find its intersections with the 400m contour (right/east turning points,
#      xcr/ycr) and the 1200m/1500m contour (left/west, xcl/ycl).
#   6. Interleave left/right turning points to build two complementary zigzag
#      transects (xzl/yzl and xzr/yzr).
#   7. For each zigzag lag call subxsys() to build the substratum polygon, then
#      draw one random turning point within it.
#
# INPUT
#   lat1, lat2 : southern and northern latitude limits (degrees)
#   dsnm       : spacing between successive reference points (nmi)
#   dypmax     : western depth boundary (1200 or 1500 m)
#   dyext      : south/north extension beyond band edge (earth radians, def 0.035)
#   smode      : 1 = straight headline; 2 = follows smoothed 700m contour
#
# OUTPUT (list)
#   xc, yc        : equidistant reference points on 700m curve (earth radians)
#   xcl/xcr, ycl/ycr : left (1200m) and right (400m) turning points (earth radians)
#   xzl/yzl, xzr/yzr : two complementary zigzag transects (earth radians)
#   xstrat, ystrat    : overall survey strata boundary (earth radians)
#   xacstrat, yacstrat: list of per-substratum boundary polygons; each element
#                       [[j]] is an n×2 matrix with columns (Cartesian, degrees)
#   xrnd, yrnd        : random turning point in each substratum (earth radians)
#   njsub             : number of waypoints per substratum
#   xyedge, xyls, xyln, xyrs, xyrn : band-edge corner coordinates (earth radians)

subxsys <- function(xcl,ycl,xcr,ycr,x4,y4,x12,y12,x15,y15,lat1,lat2,f,lonm,latm,dypmax,jstrat){
# Builds the boundary polygon for acoustic substratum jstrat (the band between
# zigzag turning points j and j+1). Clips the quadrilateral formed by
# (xcl[j], xcr[j], xcr[j+1], xcl[j+1]) against the band's depth contours and
# latitude limits. upmode flags the clipping case:
#   0 = substratum crosses the southern band boundary (lat1)
#   1 = substratum crosses the northern band boundary (lat2)
#   2 = substratum is fully interior
#   9 = substratum is fully outside [lat1,lat2] (clipped to zero area)
# Returns ls/bs (decimal degrees) and xs/ys (earth radians) polygon vertices.


# Coerce depth contour vectors to matrix so arithmetic below is unambiguous.
x4 <- as.matrix(x4)
y4 <- as.matrix(y4)
x12 <- as.matrix(x12)
y12 <- as.matrix(y12)
x15 <- as.matrix(x15)
y15 <- as.matrix(y15)

# If the deep limit is 1500m, alias x12/y12 to the 1500m contour so the
# rest of the function uses a single (x12, y12) pair throughout.
if (dypmax == 1500){
  x12 <- x15
  y12 <- y15
}

# Shorthand for the band latitude limits, used as thresholds below.
y1 <- lat1
y2 <- lat2

# Build the four corners of the raw (unclipped) quadrilateral for substratum jstrat.
# Corner order: SW → SE → NE → NW (counter-clockwise when viewed on a map).
#   SW = left  turning point at transect j   (1200/1500m side, southern)
#   SE = right turning point at transect j   (400m side,       southern)
#   NE = right turning point at transect j+1 (400m side,       northern)
#   NW = left  turning point at transect j+1 (1200/1500m side, northern)
xj <- c(xcl[jstrat], xcr[jstrat], xcr[jstrat+1], xcl[jstrat+1])
yj <- c(ycl[jstrat], ycr[jstrat], ycr[jstrat+1], ycl[jstrat+1])

# Name each corner explicitly for readability in the clipping logic below.
swx <- xj[1]  # south-west x
sex <- xj[2]  # south-east x
nex <- xj[3]  # north-east x
nwx <- xj[4]  # north-west x
swy <- yj[1]  # south-west y
sey <- yj[2]  # south-east y
ney <- yj[3]  # north-east y
nwy <- yj[4]  # north-west y

# Convert depth contour arrays to geographic degrees for polygon clipping.
lon4lat4 <- xy2lb(x4*f,y4*f,lonm,latm)
lon4 <- lon4lat4[,1]
lat4 <- lon4lat4[,2]
lon12lat12 <- xy2lb(x12*f,y12*f,lonm,latm)
lon12 <- lon12lat12[,1]
lat12 <- lon12lat12[,2]
lon15lat15 <- xy2lb(x15*f,y15*f,lonm,latm)
lon15 <- lon15lat15[,1]
lat15 <- lon15lat15[,2]

# Re-coerce after conversion (xy2lb can return a data frame on some paths).
x4 <- as.matrix(x4)
y4 <- as.matrix(y4)
x12 <- as.matrix(x12)
y12 <- as.matrix(y12)
x15 <- as.matrix(x15)
y15 <- as.matrix(y15)

# Convert the four quadrilateral corners to geographic degrees.
lonjlatj <- xy2lb(xj*f,yj*f,lonm,latm)
lonj <- lonjlatj[,1]
latj <- lonjlatj[,2]
# Convert each named corner from Cartesian earth radians to geographic degrees.
# Naming: l = longitude, b = latitude (breddegrad).
swlswb <- xy2lb(swx*f,swy*f,lonm,latm)
swl <- swlswb[,1]  # SW longitude
swb <- swlswb[,2]  # SW latitude
selseb <- xy2lb(sex*f,sey*f,lonm,latm)
sel <- selseb[,1]  # SE longitude
seb <- selseb[,2]  # SE latitude
nelneb <- xy2lb(nex*f,ney*f,lonm,latm)
nel <- nelneb[,1]  # NE longitude
neb <- nelneb[,2]  # NE latitude
nwlnwb <- xy2lb(nwx*f,nwy*f,lonm,latm)
nwl <- nwlnwb[,1]  # NW longitude
nwb <- nwlnwb[,2]  # NW latitude

# *** Coordinate-system switch ***
# From here on all working variables hold geographic degrees (lon/lat),
# not Cartesian earth radians. Overwrite xj/yj and the four named corners
# with their lon/lat equivalents so the clipping logic below works in degrees.
xj <- lonj
yj <- latj
swx <- swl
sex <- sel
nex <- nel
nwx <- nwl
swy <- swb
sey <- seb
ney <- neb
nwy <- nwb

# Same switch for the depth contour arrays.
x4 <- lon4
y4 <- lat4
x12 <- lon12
y12 <- lat12
x15 <- lon15
y15 <- lat15

# Re-apply the dypmax alias: x12/y12 were just overwritten, so point them
# at the 1500m contour again if that is the western depth limit.
if (dypmax == 1500){
  x12 <- x15
  y12 <- y15
}
# Recoerce to matrix so arithmetic below is unambiguous.
x4 <- as.matrix(x4)
y4 <- as.matrix(y4)
x12 <- as.matrix(x12)
y12 <- as.matrix(y12)
x15 <- as.matrix(x15)
y15 <- as.matrix(y15)

# Determine the clipping case (upmode) from the y-coordinates of the four corners.
# upmode 2 = default: all four corners lie strictly inside the band [y1, y2]
# upmode 0 = substratum straddles the SOUTHERN boundary (y1)
# upmode 1 = substratum straddles the NORTHERN boundary (y2)
# upmode 9 = substratum lies entirely outside the band (skip it)
upmode <- 2
if (min(yj) < y1 & max(yj) > y1){
  upmode <- 0
}
if (max(yj) > y2 & min(yj) < y2){
  upmode <- 1
}
if (max(yj)<y1 | min(yj)>y2 ){
  upmode <- 9
}

# upmode 0: substratum straddles the SOUTHERN boundary (lat1).
# nj = number of quadrilateral corners that lie above y1 (inside the band).
# In each sub-case the polygon is clipped to y >= y1 by:
#   (a) interpolating the crossing point on each edge that crosses y1
#       using the line equation  x = (y - a) / b
#   (b) inserting any contour vertices (400m or 1200m) that lie inside
#       the clipped region to follow the depth boundary accurately.
if (upmode == 0){
  nj <- length(which(yj > y1))

  if (nj == 1){
    # Only one corner is above y1. indj identifies which corner it is.
    indj <- which(yj > y1)

    if (indj == 3){
      # Only the NE corner (xj[3], yj[3]) is above y1.
      # Clip along the NE-NW edge and the 400m contour.
      # Interpolate crossing of the NE-NW edge at y = y1.
      bnenw <- diff(yj[3:4])/diff(xj[3:4])
      anenw <- yj[3] - bnenw*xj[3]
      xj1 <- (y1-anenw)/bnenw
      yj1 <- y1
      # Interpolate crossing of the 400m contour at y = y1.
      j4 <- which(y4 > y1 & y4 < yj[3])
      k <- min(which(y4 > y1))
      if (length(j4) > 0){
        k <- j4[1]
      }
      b4 <- (y4[k]-y4[k-1])/(x4[k]-x4[k-1])
      a4 <- y4[k] - b4*x4[k]
      xj2 <- (y1 - a4)/b4
      yj2 <- y1
      xj3 <- xj[3]
      yj3 <- yj[3]
      # Polygon: y1-crossing on NE-NW, y1-crossing on 400m, 400m vertices, NE corner.
      xsub <- c(xj1, xj2, x4[j4], xj3)
      ysub <- c(yj1, yj2, y4[j4], yj3)
    }

    if (indj == 4){
      # Only the NW corner (xj[4], yj[4]) is above y1.
      # Clip along the NE-NW edge and the 1200m contour.
      # Interpolate crossing of the 1200m contour at y = y1.
      j12 <- which(y12 > y1 & y12 < yj[4])
      k <- min(which(y12 > y1))
      if (length(j12) > 0){
        k <- j12[1]
      }
      b12 <- (y12[k]-y12[k-1])/(x12[k]-x12[k-1])
      a12 <- y12[k] - b12*x12[k]
      xj1 <- (y1 - a12)/b12
      yj1 <- y1
      # Interpolate crossing of the NE-NW edge at y = y1.
      bnenw <- diff(yj[3:4])/diff(xj[3:4])
      anenw <- yj[3] - bnenw*xj[3]
      xj2 <- (y1-anenw)/bnenw
      yj2 <- y1
      xj3 <- xj[4]
      yj3 <- yj[4]
      # Polygon: y1-crossing on 1200m, y1-crossing on NE-NW, NW corner, 1200m vertices.
      xsub <- c(xj1, xj2, xj3, rev(x12[j12]))
      ysub <- c(yj1, yj2, yj3, rev(y12[j12]))
    }
  }

  # nj == 2: two corners above y1. The three sub-cases differ by which pair is above.

  if (nj == 2 & sey < y1 & ney < y1){
    # SE and NE are below y1; SW and NW are above. East side is clipped.
    # Intersect the SW-SE edge and the NW-NE edge with y = y1.
    xj1 <- xj[1]
    yj1 <- yj[1]
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj2 <- (y1-aswse)/bswse  # crossing of SW-SE edge at y1
    yj2 <- y1
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj3 <- (y1-anenw)/bnenw  # crossing of NW-NE edge at y1
    yj3 <- y1
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- which(y12 < y1 & y12 < y4[j])
    xsub <- c(xj1, xj2, xj3, xj4)
    ysub <- c(yj1, yj2, yj3, yj4)
    if (length(j12) > 0){  # append any 1200m vertices below y1 if present
      xsub <- c(xsub, rev(x12[j12]))
      ysub <- c(ysub, rev(y12[j12]))
    }
  }

  if (nj == 2 & nwy < y1 & swy < y1){
    # NW and SW are below y1; SE and NE are above. West side is clipped.
    # Intersect the NW-NE edge and SW-SE edge with y = y1.
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj1 <- (y1-anenw)/bnenw  # crossing of NW-NE edge at y1
    yj1 <- y1
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj2 <- (y1-aswse)/bswse  # crossing of SW-SE edge at y1
    yj2 <- y1
    xj3 <- xj[2]
    yj3 <- yj[2]
    xj4 <- xj[3]
    yj4 <- yj[3]
    j4 <- which(y4 > yj[2] & y4 < yj[3])
    # Polygon: two y1 crossings, SE corner, 400m vertices between SE and NE, NE corner.
    xsub <- c(xj1, xj2, xj3, x4[j4], xj4)
    ysub <- c(yj1, yj2, yj3, y4[j4], yj4)
  }

  if (nj == 2 & swy < y1 & sey < y1){
    # SW and SE are below y1; NW and NE are above. Southern edge fully clipped.
    # Intersect 1200m and 400m contours with y = y1.
    j12 <- which(y12 > y1 & y12 < yj[4])
    k <- min(which(y12>y1))
    if (length(j12) > 0){
      k <- j12[1]
    }
    b12 <- (y12[k]-y12[k-1])/(x12[k]-x12[k-1])
    a12 <- y12[k] - b12*x12[k]
    xj1 <- (y1-a12)/b12  # 1200m contour crossing at y1
    yj1 <- y1
    j4 <- which(y4>y1 & y4 < yj[3])
    k <- min(which(y4 > y1))
    if (length(j4) > 0){
      k <- j4[1]
    }
    b4 <- (y4[k]-y4[k-1])/(x4[k]-x4[k-1])
    a4 <- y4[k] - b4*x4[k]
    xj2 <- (y1-a4)/b4  # 400m contour crossing at y1
    yj2 <- y1
    xj3 <- xj[3]
    yj3 <- yj[3]
    xj4 <- xj[4]
    yj4 <- yj[4]
    # Polygon: 1200m crossing, 400m crossing, 400m vertices, NE, NW, 1200m vertices.
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, rev(x12[j12]))
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, rev(y12[j12]))
  }

  # nj == 3: three corners above y1. Only one corner is clipped off.

  if (nj == 3 & sey < y1){
    # SE corner is below y1. Clip the SW-SE and NE-SE edges at y1.
    # Intersect SW-SE edge with y = y1.
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj1 <- (y1-aswse)/bswse
    yj1 <- y1
    j4 <- which(y4>y1 & y4<yj[3])
    k <- min(which(y4>y1))
    if (length(k) > 0){
      k <- k[1]
    }
    b4 <- (y4[k]-y4[k-1])/(x4[k]-x4[k-1])
    a4 <- y4[k] - b4*x4[k]
    xj2 <- (y1 - a4)/b4  # 400m contour crossing at y1
    yj2 <- y1
    xj3 <- xj[3]
    yj3 <- yj[3]
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- which(y12>yj[1] & y12<yj[4])
    xj5 <- xj[1]
    yj5 <- yj[1]
    # Polygon: two y1 crossings, 400m vertices, NE, NW, 1200m vertices, SW corner.
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, rev(x12[j12]), xj5)
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, rev(y12[j12]), yj5)
  }

  if (nj == 3 & swy < y1){
    # SW corner is below y1. Clip the SW-SE and SW-NW edges at y1.
    # Intersect SW-SE edge with y = y1.
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj1 <- (y1-aswse)/bswse
    yj1 <- y1
    xj2 <- xj[2]
    yj2 <- yj[2]
    j4 <- which(y4>yj[2] & y4<yj[3])
    k <- min(which(y4 > yj[2]))
    if (length(j4) > 0){
      k <- j4[1]
    }
    xj3 <- xj[3]
    yj3 <- yj[3]
    xj4 <- xj[4]
    yj4 <- yj[4]
    # Interpolate 1200m contour crossing at y = y1 for the SW-NW edge.
    j12 <- which(y12>y1 & y12<yj[4])
    k <- min(which(y12 > y1))
    if (length(j12) > 0){
      k <- j12[1]
    }
    b12 <- (y12[k]-y12[k-1])/(x12[k]-x12[k-1])
    a12 <- y12[k] - b12*x12[k]
    xj5 <- (y1 - a12)/b12  # 1200m contour crossing at y1
    yj5 <- y1
    # Polygon: SW-SE crossing, SE corner, 400m vertices, NE, NW, 1200m vertices, 1200m crossing.
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, rev(x12[j12]), xj5)
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, rev(y12[j12]), yj5)
  }
}
    
# upmode 1: substratum straddles the NORTHERN boundary (lat2).
# Mirror of upmode 0: nj = number of corners BELOW y2 (inside the band).
# Clipping uses  x = (y2 - a) / b  to find where edges cross y2.
if (upmode == 1){
  nj <- length(which(yj < y2))

  if (nj == 1){
    # Only one corner is below y2. indj identifies which corner it is.
    indj <- which(yj < y2)

    if (indj == 1){
      # Only the SW corner (xj[1], yj[1]) is below y2.
      # Clip along the SW-SE edge and the 1200m contour at y2.
      xj1 <- xj[1]
      yj1 <- yj[1]
      # Intersect the SW-SE edge with y = y2.
      bswse <- (swy-sey)/(swx-sex)
      aswse <- swy - bswse*swx
      xj2 <- (y2-aswse)/bswse
      yj2 <- y2
      # Intersect the 1200m contour with y = y2.
      j12 <- which(y12>yj[1] & y12<y2)
      k <- max(which(y12 < y2))
      if (length(j12) > 0){
        k <- j12[length(j12)]
      }
      b12 <- (y12[k+1]-y12[k])/(x12[k+1]-x12[k])
      a12 <- y12[k]-b12*x12[k]
      xj3 <- (y2 - a12)/b12
      yj3 <- y2
      # Polygon: SW corner, SW-SE crossing, 1200m crossing, 1200m vertices.
      xsub <- c(xj1, xj2, xj3, rev(x12[j12]))
      ysub <- c(yj1, yj2, yj3, rev(y12[j12]))
    }

    if (indj == 2){
      # Only the SE corner (xj[2], yj[2]) is below y2.
      # Clip along the SW-SE edge and the 400m contour at y2.
      # Intersect the SW-SE edge with y = y2.
      bsesw <- (sey-swy)/(sex-swx)
      asesw <- sey - bsesw*sex
      xj1 <- (y2-asesw)/bsesw
      yj1 <- y2
      xj2 <- xj[2]
      yj2 <- yj[2]
      # Intersect the 400m contour with y = y2.
      j4 <- which(y4>yj[2] & y4<y2)
      k <- max(which(y4<y2))
      if (length(j4) > 0){
        k <- j4[length(j4)]
      }
      b4 <- (y4[k+1]-y4[k])/(x4[k+1]-x4[k])
      a4 <- y4[k] - b4*x4[k]
      xj3 <- (y2-a4)/b4
      yj3 <- y2
      # Polygon: SW-SE crossing, SE corner, 400m vertices, 400m crossing.
      xsub <- c(xj1, xj2, x4[j4], xj3)
      ysub <- c(yj1, yj2, y4[j4], yj3)
    }
  }

  # nj == 2: two corners below y2. Three sub-cases by which pair is inside.

  if (nj == 2 & swy < y2 & nwy < y2){
    # SW and NW are below y2 (west side inside). Clip east side at y2.
    # Intersect SW-SE and NE-NW edges with y = y2.
    xj1 <- xj[1]
    yj1 <- yj[1]
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj2 <- (y2-aswse)/bswse  # crossing of SW-SE edge at y2
    yj2 <- y2
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj3 <- (y2-anenw)/bnenw  # crossing of NE-NW edge at y2
    yj3 <- y2
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- which(y12 > yj[1] & y12 < yj[4])
    # Polygon: SW corner, SW-SE crossing, NE-NW crossing, NW corner, 1200m vertices.
    xsub <- c(xj1, xj2, xj3, xj4, rev(x12[j12]))
    ysub <- c(yj1, yj2, yj3, yj4, rev(y12[j12]))
  }

  if (nj == 2 & nwy > y2 & swy > y2){
    # NW and SW are above y2 (east side inside). Clip west side at y2.
    xj1 <- xj[2]
    yj1 <- yj[2]
    j4 <- which(y4>yj[2] & y4 < yj[3])
    xj2 <- xj[3]
    yj2 <- yj[3]
    # Intersect NE-NW edge and SW-SE edge with y = y2.
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj3 <- (y2-anenw)/bnenw  # crossing of NE-NW edge at y2
    yj3 <- y2
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj4 <- (y2-aswse)/bswse  # crossing of SW-SE edge at y2
    yj4 <- y2
    # Polygon: SE corner, NE corner, 400m vertices, NE-NW crossing, SW-SE crossing.
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4)
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4)
  }

  if (nj == 2 & swy < y2 & sey < y2){
    # SW and SE are below y2 (south pair inside). Clip northern edge at y2.
    # Intersect 400m contour and 1200m contour with y = y2.
    xj1 <- xj[1]
    yj1 <- yj[1]
    xj2 <- xj[2]
    yj2 <- yj[2]
    j4 <- which(y4 > yj[2] & y4<y2)
    k <- max(which(y4<y2))
    if (length(j4) > 0){
      k <- j4[length(j4)]
    }
    b4 <- (y4[k+1]-y4[k])/(x4[k+1]-x4[k])
    a4 <- y4[k]-b4*x4[k]
    xj3 <- (y2-a4)/b4  # 400m contour crossing at y2
    yj3 <- y2
    j12 <- which(y12 > yj[1] & y12 < y2)
    k <- max(which(y12<y2))
    if (length(j12) > 0){
      k <- j12[length(j12)]
    }
    b12 <- (y12[k+1]-y12[k])/(x12[k+1]-x12[k])
    a12 <- y12[k]-b12*x12[k]
    xj4 <- (y2-a12)/b12  # 1200m contour crossing at y2
    yj4 <- y2
    # Polygon: SW, SE, 400m vertices, 400m crossing, 1200m crossing, 1200m vertices.
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, rev(x12[j12]))
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, rev(y12[j12]))
  }

  # nj == 3: three corners below y2. Only one corner is clipped off.

  if (nj == 3 & ney > y2){
    # NE corner is above y2. Clip the SE-NE and NE-NW edges at y2.
    xj1 <- xj[1]
    yj1 <- yj[1]
    xj2 <- xj[2]
    yj2 <- yj[2]
    # Intersect 400m contour with y = y2.
    j4 <- which(y4>yj[2] & y4<y2)
    k <- max(which(y4<y2))
    if (length(j4)>0){
      k <- j4[length(j4)]
    }
    b4 <- (y4[k+1]-y4[k])/(x4[k+1]-x4[k])
    a4 <- y4[k]-b4*x4[k]
    xj3 <- (y2-a4)/b4  # 400m contour crossing at y2
    yj3 <- y2
    # Intersect the NE-NW edge with y = y2.
    bnwne <- (yj[4]-yj[3])/(xj[4]-xj[3])
    anwne <- yj[4] - bnwne*xj[4]
    xj4 <- (y2 - anwne)/bnwne
    yj4 <- y2
    xj5 <- xj[4]
    yj5 <- yj[4]
    j12 <- which(y12>yj[1] & y12 < yj[4])
    # Polygon: SW, SE, 400m vertices, 400m crossing, NE-NW crossing, NW, 1200m vertices.
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, xj5, rev(x12[j12]))
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, yj5, rev(y12[j12]))
  }

  if (nj == 3 & nwy > y2){
    # NW corner is above y2. Clip the NE-NW and SW-NW edges at y2.
    xj1 <- xj[1]
    yj1 <- yj[1]
    xj2 <- xj[2]
    yj2 <- yj[2]
    j4 <- which(y4>yj[2] & y4<yj[3])
    xj3 <- xj[3]
    yj3 <- yj[3]
    # Intersect the NE-NW edge with y = y2.
    bnwne <- (nwy-ney)/(nwx-nex)
    anwne <- nwy - bnwne*nwx
    xj4 <- (y2-anwne)/bnwne
    yj4 <- y2
    # Intersect the SW-NW edge with y = y2.
    bnwsw <- (nwy-swy)/(nwx-swx)
    anwsw <- nwy - bnwsw*nwx
    xj5 <- (y2-anwsw)/bnwsw
    yj5 <- y2
    j12 <- which(y12>yj[1] & y12<y2)
    # Polygon: SW, SE, 400m vertices, NE, NE-NW crossing, SW-NW crossing, 1200m vertices.
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, xj5, rev(x12[j12]))
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, yj5, rev(y12[j12]))
  }
}

# upmode 2: fully interior — all four corners lie within [y1, y2].
# Include any depth-contour vertices between the SE and NE corners (400m side)
# and between the SW and NW corners (1200m side, reversed) to follow the
# actual depth boundaries rather than a straight edge.
if (upmode == 2){
  nj <- 4
  j4  <- which(y4  > yj[2] & y4  < yj[3])  # 400m  vertices between SE and NE
  j12 <- which(y12 > yj[1] & y12 < yj[4])  # 1200m vertices between SW and NW
  xsub <- c(swx, sex, x4[j4],  nex, nwx, rev(x12[j12]))
  ysub <- c(swy, sey, y4[j4],  ney, nwy, rev(y12[j12]))
}

# upmode 9: entirely outside the band — return the raw quadrilateral with zero area.
# (The calling code in zigzagrevnewx discards substrata where jout == 1.)
if (upmode == 9) {
  nj <- 0
  xsub <- c(swx, sex, nex, nwx)
  ysub <- c(swy, sey, ney, nwy)
}

# Convert the final polygon vertices from geographic degrees (lon/lat) back to
# earth radians so the output is consistent with the rest of zigzagrevnewx.
# ls/bs = longitude/latitude in decimal degrees (returned for display).
# xs/ys = same vertices in earth radians (returned for inpolygon testing).
ls <- xsub
bs <- ysub
xs <- ls
ys <- bs
xsys = lb2xy(ls,bs,lonm,latm)
xs <- xsys[,1]
ys <- xsys[,2]
xs <- xs/f
ys <- ys/f
lsbsxsys<-list("ls"=ls,"bs"=bs,"xs"=xs,"ys"=ys,"nj"=nj)
return(lsbsxsys)
}
  
subab <- function(x,y,fac){
# Computes the slope of the perpendicular to the 700m curve at a point
# interpolated by fac between samples. Uses the average of the slopes
# of the two adjacent segments, weighted by fac. Returns -1/b (perpendicular).
#
# x, y : four consecutive points on the 700m curve (k-1, k, k+1, k+2)
# fac  : fractional position between points k and k+1 (0 = at k, 1 = at k+1)

# Slope of the tangent at the lower side of the interpolation interval:
# average the slopes of segments [k-1,k] and [k,k+1].
blow <- (y[2] - y[1])/(x[2] - x[1])   # slope of segment [k-1, k]
blow <- blow + (y[3]-y[2])/(x[3]-x[2]) # add slope of segment [k, k+1]
blow <- blow/2                           # mean slope at the lower boundary

# Slope of the tangent at the upper side of the interpolation interval:
# average the slopes of segments [k,k+1] and [k+1,k+2].
bhigh<-(y[4]-y[3])/(x[4]-x[3])          # slope of segment [k+1, k+2]
bhigh<-bhigh + (y[3]-y[2])/(x[3]-x[2])  # add slope of segment [k, k+1]
bhigh <- bhigh/2                          # mean slope at the upper boundary

# Linearly interpolate between the two tangent slopes using fac.
b <- blow + fac*(bhigh-blow)

# The perpendicular to a line with slope b has slope -1/b.
b <- -1/b
return(b)
}

drop_dupes <- function(x, y){
# Remove duplicate consecutive points from a contour (x, y).
# A point is considered duplicate if both coordinates are within 1e-10 of the
# preceding point. Used to clean up contours after the southward/northward
# extension may introduce coincident points at the splice location.
  n    <- length(x)
  ind0 <- which(abs(diff(x)) + abs(diff(y)) < 1e-10)
  keep <- setdiff(1:n, ind0)
  list(x = x[keep], y = y[keep])
}

subxylat <- function(lat1,lat2,lonm,latm){
# Returns Cartesian coordinates (earth radians) and linear regression
# parameters for the southern (lat1) and northern (lat2) latitude boundary
# curves across the survey area (lon 0–20°E). Used to clip substrata at
# band boundaries in subxsys() and to find the band entry/exit points.
li <- seq(0,20,by=0.1)
nli <- length(li)
lonmdeg <- lonm
latmdeg <- latm
faktor <- 6400/1.852
xylat1 <- lb2xy(li,lat1*rep(1,length(li)),lonmdeg,latmdeg)
xylat2 <- lb2xy(li,lat2*rep(1,length(li)),lonmdeg,latmdeg)
xlat1 <- xylat1[,1]/faktor
ylat1 <- xylat1[,2]/faktor
xlat2 <- xylat2[,1]/faktor
ylat2 <- xylat2[,2]/faktor
blat1 <- diff(ylat1)/diff(xlat1)
alat1 <- ylat1[1:(length(ylat1)-1)] - blat1*xlat1[1:(length(xlat1)-1)]
blat2 <- diff(ylat2)/diff(xlat2)
alat2 <- ylat2[1:(length(ylat2)-1)] - blat2*xlat2[1:(length(xlat2)-1)]
return(list(xlat1,ylat1,alat1,blat1,xlat2,ylat2,alat2,blat2))
}

# --- Step 1: load smoothed 400m/700m/1200m/1500m bathymetric contours ---
# uvsmooth.RData contains a single-element list whose first element is a named
# list with the following fields (all coordinates in Cartesian earth radians,
# stereographic projection centred at lon=15°E, lat=75°N):
#
#   u4sm,  v4sm,  j4sm  : x, y, and EggaNord index range for the 400m  contour
#   u7sm,  v7sm,  j7sm  : x, y, and EggaNord index range for the 700m  contour
#   u12sm, v12sm, j12sm : x, y, and EggaNord index range for the 1200m contour
#   u15sm, v15sm, j15sm : x, y, and EggaNord index range for the 1500m contour
#
# The contours were derived from ETOPO2 bathymetry and smoothed to remove
# small-scale irregularities. They cover a broader area than the survey;
# the j*sm index vectors (overridden below for 400/700/1200m) clip each
# contour to the EggaNord survey extent (68–80°N).
load(here::here('data','uvsmooth.RData')) # smoothed depth contours from etopo2
uvsmooth<-uvsmooth[[1]]

lonm <- 15  # stereographic tangent-point longitude
latm <- 75  # stereographic tangent-point latitude
f <- 6400/1.852  # Earth radius in nmi; converts earth-radians ↔ nmi
ds <- dsnm/f     # reference-point spacing in earth radians

# Compute Cartesian coordinates and piecewise linear regression coefficients
# for the southern (lat1) and northern (lat2) band-boundary latitude lines.
# subxylat samples each latitude line across lon 0–20°E, converts to earth
# radians, and fits segment-wise  y = a + b*x  for use in clipping and in
# finding where the zigzag and depth contours cross the band edges.
#
# Return values (naming: s=south, n=north, o=boundary line):
#   xso, yso : Cartesian x/y of the southern boundary line (earth radians)
#   aso, bso : intercept and slope for each segment of the southern line
#   xno, yno : Cartesian x/y of the northern boundary line (earth radians)
#   ano, bno : intercept and slope for each segment of the northern line
multireturn <- subxylat(lat1,lat2,lonm,latm)

xso<-multireturn[[1]]
yso<-multireturn[[2]]
aso<-multireturn[[3]]
bso<-multireturn[[4]]
xno<-multireturn[[5]]
yno<-multireturn[[6]]
ano<-multireturn[[7]]
bno<-multireturn[[8]]
	
# smoothed depth constraints for zigzag
u4sm <- uvsmooth$u4sm# 400m x-values
v4sm <- uvsmooth$v4sm# 400m y-values
j4sm <- uvsmooth$j4sm# 400m-index adapted to 68-80 lat limit
u7sm <- uvsmooth$u7sm# 700m x-values
v7sm <- uvsmooth$v7sm# 700m y-values
j7sm <- uvsmooth$j7sm# 700m-index adapted to 68-80 lat limit
u12sm <- uvsmooth$u12sm# 1200m x-values
v12sm <- uvsmooth$v12sm# 1200m x-values
j12sm <- uvsmooth$j12sm# 1200m-index adapted to 68-80 lat limit
u15sm <- uvsmooth$u15sm# 1500m x-values
v15sm <- uvsmooth$v15sm# 1500m y-values
j15sm <- uvsmooth$j15sm# 1500m-index adapted to 68-80 lat limit

x4 <- u4sm
y4 <- v4sm
x12 <- u12sm
y12 <- v12sm
x15 <- u15sm
y15 <- v15sm

# Override the index vectors loaded from uvsmooth.RData with hardcoded ranges
# that were manually calibrated to clip each contour to the EggaNord survey
# area (68–80°N). The stored j*sm values cover a broader geographic extent and
# were found to be slightly off for this survey geometry.
# j15sm is not overridden — the 1500m index from the file is used as-is.
j4sm  <- 28:378  # 400m  contour: EggaNord-trimmed index range
j7sm  <- 24:366  # 700m  contour: EggaNord-trimmed index range
j12sm <- 57:420  # 1200m contour: EggaNord-trimmed index range

x4 <- u4sm[j4sm]# adapted 400m x-values
y4 <- v4sm[j4sm]# adapted 400m y-values
x7 <- u7sm[j7sm]# adapted 700m x-values
y7 <- v7sm[j7sm]# adapted 700m y-values
x12 <- u12sm[j12sm]# adapted 1200m x-values
y12 <- v12sm[j12sm]# adapted 1200m y-values
x15 <- u15sm[j15sm]# adapted 1500m x-values
y15 <- v15sm[j15sm]# adapted 1500m y-values

# 2 mai 2025  more detailed 1200 and 1500 (anna)

# Load higher-resolution 1200m and 1500m contours digitised by Anna.
# lbxy12anna.csv / lbxy15anna.csv store pre-processed Cartesian coordinates
# (columns 3–4, earth radians) with monotone filtering already applied.
lbxy12 <- read.csv(here::here('data','lbxy12anna.csv'))
lbxy15 <- read.csv(here::here('data','lbxy15anna.csv'))
x12 <- lbxy12[,3]/f
y12 <- lbxy12[,4]/f
x15 <- lbxy15[,3]/f
y15 <- lbxy15[,4]/f

# Load the monotone 400m contour (manually curated to be single-valued in y)
# and convert from geographic degrees to Cartesian earth radians.
lola400mono <- read.csv(here::here('data','lola400x.csv'))
xy4mono <- lb2xy(lola400mono[,1],lola400mono[,2],lonm,latm)
x4 <- xy4mono[,1]/f
y4 <- xy4mono[,2]/f

# Resample the 700m curve to 1001 equally spaced y-values using a cubic spline.
# This gives finer resolution along the reference axis used for equidistant
# spacing in Step 4. Store the original as x7init/y7init for use in Step 3
# (straight-line substitution when smode == 1).
xout1 <- seq(min(y7),max(y7),length.out=1001)
xx <- spline(y7,x7,xout=xout1)
x7 <- xx[[2]]
y7 <- xout1
y7init <- y7
x7init <- x7
lonlat    <- xy2lb(x7init*f,y7init*f,lonm,latm)
lon7init  <- lonlat[,1]
lat7init  <- lonlat[,2]

# If the deep limit is 1500m, alias x12/y12 to the 1500m contour so the
# rest of the function uses a single (x12, y12) pair as the western boundary.
if (dypmax == 1500){
    x12 <- x15
    y12 <- y15
}

# Convert all four contours from Cartesian earth radians to geographic degrees
# to build the lon*/lat* arrays used for latitude-based filtering throughout.
lonlat <- xy2lb(x4*f,y4*f,lonm,latm)
lon4   <- lonlat[,1]
lat4   <- lonlat[,2]
lonlat <- xy2lb(x7*f,y7*f,lonm,latm)
lon7   <- lonlat[,1]
lat7   <- lonlat[,2]
lonlat <- xy2lb(x12*f,y12*f,lonm,latm)
lon12  <- lonlat[,1]
lat12  <- lonlat[,2]
lonlat <- xy2lb(x15*f,y15*f,lonm,latm)
lon15  <- lonlat[,1]
lat15  <- lonlat[,2]

# --- Step 2: extend all contours south (by dyext) and north for clean transect entry/exit ---
j7s <- which(lat7 < lat1)# finds index to
j7s <- j7s[length(j7s)]# southern 700m point
b7s <- (y7[j7s]-y7[j7s-1])/(x7[j7s]-x7[j7s-1])# slope
dys <- seq((y7[j7s]-dyext),y7[j7s],length.out=round(j7s))-(y7[j7s])# y-extension southwards
dxs <- dys/b7s # x-extension southwards

y7 <-c((dys + y7[j7s]),y7[(j7s+1):length(y7)])# adjusting 700m y-coord
x7 <-c((dxs + x7[j7s]), x7[(j7s+1):length(x7)])# adjusting 700m x-coord
lonlat <- xy2lb(x7*f,y7*f,lonm,latm)# adjusting 700m lon-lat
lon7<-lonlat[,1]
lat7<-lonlat[,2]

j4s <- which(lat4 < lat1)# adjustment soutwhards as
j4s <- j4s[length(j4s)]# above (700m),now for 400m

y4 <- c(dys + y4[j4s], y4[(j4s+1):length(y4)])
x4 <- c(dxs + x4[j4s], x4[(j4s+1):length(x4)])
lonlat <- xy2lb(x4*f,y4*f,lonm,latm)
lon4<-lonlat[,1]
lat4<-lonlat[,2]

j12s <- which(lat12 < lat1)# adjustment soutwhards as
j12s <- j12s[length(j12s)]# above, now for 1200m
y12 <- c(dys + y12[j12s], y12[(j12s+1):length(y12)])
x12 <- c(dxs + x12[j12s], x12[(j12s+1):length(x12)])
lonlat <- xy2lb(x12*f,y12*f,lonm,latm)
lon12<-lonlat[,1]
lat12<-lonlat[,2]

j15s <- which(lat15 < lat1)# adjustment soutwhards as
j15s <- j15s[length(j15s)]# above, now for 1200m
y15 <- c(dys + y15[j15s], y15[(j15s+1):length(y15)])
x15 <- c(dxs + x15[j15s], x15[(j15s+1):length(x15)])
lonlat<- xy2lb(x15*f,y15*f,lonm,latm)
lon15<-lonlat[,1]
lat15<-lonlat[,2]


# EXTENSION NORTHWARDS FOR EXIT FROM STRATA
# Analogous to extension southwards (see above)
j7n <- which(lat7 > lat2)
j7n <- j7n[1]
b7n <- (y7[j7n+2]-y7[j7n+1])/(x7[j7n+2]-x7[j7n+1])
dyn <- seq(y7[j7n],y7[j7n]+dyext,length.out=length(lat7)-j7n)-y7[j7n]
dxn <- dyn/b7n
y7 <- c(y7[1:j7n], dyn + y7[j7n])
x7 <- c(x7[1:j7n], dxn + x7[j7n])
lonlat<- xy2lb(x7*f,y7*f,lonm,latm)
lon7<-lonlat[,1]
lat7<-lonlat[,2]

j4n <- which(lat4 > lat2)
j4n <- j4n[1]
y4 <- c(y4[1:j4n], dyn + y4[j4n])
x4 <- c(x4[1:j4n], dxn + x4[j4n])
lonlat <- xy2lb(x4*f,y4*f,lonm,latm)
lon4<-lonlat[,1]
lat4<-lonlat[,2]

j12n <- which(lat12 > lat2)
j12n <- j12n[1]
y12 <- c(y12[1:j12n], dyn + y12[j12n])
x12 <- c(x12[1:j12n], dxn + x12[j12n])
lonlat <- xy2lb(x12*f,y12*f,lonm,latm)
lon12<-lonlat[,1]
lat12<-lonlat[,2]

j15n <- which(lat15 > lat2)
j15n <- j15n[1]
y15 <- c(y15[1:j15n], dyn + y15[j15n])
x15 <- c(x15[1:j15n], dxn + x15[j15n])
lonlat <- xy2lb(x15*f,y15*f,lonm,latm)
lon15<-lonlat[,1]
lat15<-lonlat[,2]

# REMOVE POSSIBLE OVERLAPPING POINTS
tmp <- drop_dupes(x4,  y4);  x4  <- tmp$x; y4  <- tmp$y
tmp <- drop_dupes(x7,  y7);  x7  <- tmp$x; y7  <- tmp$y
tmp <- drop_dupes(x12, y12); x12 <- tmp$x; y12 <- tmp$y
tmp <- drop_dupes(x15, y15); x15 <- tmp$x; y15 <- tmp$y

# --- Step 3: if smode==1, replace 700m curve with a straight line ---
if (smode == 1){
    # Find the last 700m point south of the band and the first point north of it.
    j7s <- which(lat7init < lat1)
    j7s <- j7s[length(j7s)]  # index of the southernmost point still inside the band
    j7n <- which(lat7init > lat2)
    j7n <- j7n[1]             # index of the northernmost point still inside the band

    n7 <- length(x7)  # keep the same number of points as the original curve

    # Slope of the straight line connecting the two band-edge points on x7init/y7init.
    b7init <- (y7init[j7n]-y7init[j7s])/(x7init[j7n]-x7init[j7s])

    # Replace x7/y7 with evenly spaced points along the straight line,
    # extended by dyext beyond each band edge so the band entry/exit handling works.
    x7 <- seq(x7init[j7s]-dyext/b7init, x7init[j7n]+dyext/b7init, length.out=n7)
    y7 <- seq(y7init[j7s]-dyext,         y7init[j7n]+dyext,         length.out=n7)
}

# Convert all four contours from Cartesian (earth radians) to geographic degrees
# after the step-3 substitution so lon/lat arrays are consistent with x/y arrays.
lonlat <- xy2lb(x4*f,y4*f,lonm,latm)
lon4<-lonlat[,1]
lat4<-lonlat[,2]

lonlat <- xy2lb(x7*f,y7*f,lonm,latm)
lon7<-lonlat[,1]
lat7<-lonlat[,2]

lonlat <- xy2lb(x12*f,y12*f,lonm,latm)
lon12<-lonlat[,1]
lat12<-lonlat[,2]

lonlat <- xy2lb(x15*f,y15*f,lonm,latm)
lon15<-lonlat[,1]
lat15<-lonlat[,2]

# --- Linear regression coefficients for all depth contours (y = a + b*x) ---
b4 <- diff(y4)/diff(x4)
a4 <- y4[1:(length(y4)-1)] - b4*x4[1:(length(x4)-1)]
b7 <- diff(y7)/diff(x7)
a7 <- y7[1:(length(y7)-1)] - b7*x7[1:(length(x7)-1)]
b12 <- diff(y12)/diff(x12)
a12 <- y12[1:(length(y12)-1)] - b12*x12[1:(length(x12)-1)]
b15 <- diff(y15)/diff(x15)
a15 <- y15[1:(length(y15)-1)] - b15*x15[1:(length(x15)-1)]

# FIND CROSS POINTS BETWEEN 700 CURVE AND LAT1 AND LAT2
j1 <- which(lat7 < lat1)
j1 <- j1[length(j1)]
fac1 <- (lat1-lat7[j1])/(lat7[j1+1]-lat7[j1])
lon1 <- lon7[j1] + fac1*(lon7[j1+1]-lon7[j1])
xy <- lb2xy(lon1,lat1,lonm,latm)
x1<-xy[,1]
y1<-xy[,2]
x1 <- x1/f
y1 <- y1/f
xx <- x7[(j1-1):(j1+2)]
yy <- y7[(j1-1):(j1+2)]
b1 <- subab(xx,yy,fac1)
a1 <- y1 - b1*x1

j2 <- which(lat7 < lat2)
j2 <- j2[length(j2)]
fac2 <- (lat2-lat7[j2])/(lat7[j2+1]-lat7[j2])
lon2 <- lon7[j2] + fac2*(lon7[j2+1]-lon7[j2])
xy <- lb2xy(lon2,lat2,lonm,latm)
x2<-xy[,1]
y2<-xy[,2]
x2 <- x2/f
y2 <- y2/f
xx <- x7[(j2-1):(j2+2)]
yy <- y7[(j2-1):(j2+2)]
b2 <- subab(xx,yy,fac2)
a2 <- y2 - b2*x2

# FINDS CROSSPOINTS BETWEEN 400, 1200, LAT1 AND LAT2
# s = south, n = nortwh, e = east, w = west
xsw <- -(a1 - a12)/(b1 - b12)
ysw <- a12 + b12*xsw
ind <- which((y12[2:length(y12)]-ysw)*(y12[1:(length(y12)-1)]-ysw) < 0)
xsw <- xsw[ind]
ysw <- ysw[ind]

xse <- -(a1 - a4)/(b1 - b4)
yse <- a4 + b4*xse
ind <- which((y4[2:length(y4)]-yse)*(y4[1:(length(y4)-1)]-yse) < 0)
xse <- xse[ind]
yse <- yse[ind]

xnw <- -(a2 - a12)/(b2 - b12)
ynw <- a12 + b12*xnw
ind <- which((y12[2:length(y12)]-ynw)*(y12[1:(length(y12)-1)]-ynw) < 0)
xnw <- xnw[ind]
ynw <- ynw[ind]

xne = -(a2 - a4)/(b2 - b4);
yne = a4 + b4*xne;
ind = which((y4[2:length(y4)]-yne)*(y4[1:(length(y4)-1)]-yne) < 0);
xne = xne[ind];
yne = yne[ind];

j = which(lat12 < lat2);
j = j[length(j)];
b = (y12[j+1]-y12[j])/(x12[j+1]-x12[j]);
a = y12[j] - b*x12[j];
x = -(ano - a)/(bno - b);
y = a + b*x;
j = which((xno[1:(length(xno)-1)]-x)*(xno[2:length(xno)]-x) < 0);
xnw = x[j];
ynw = ano[j] + bno[j]*xnw;

j <- which(lat4 < lat2)
j <- j[length(j)]
b <- (y4[j+1]-y4[j])/(x4[j+1]-x4[j])
a <- y4[j] - b*x4[j]
x <- -(ano - a)/(bno - b)
j=which((xno[1:(length(xno)-1)]-x)*(xno[2:length(xno)]-x) < 0)
xne <- x[j]
yne <- ano[j] + bno[j]*xne

j <- which(lat12 < lat1)
j <- j[length(j)]
b <- (y12[j+1]-y12[j])/(x12[j+1]-x12[j])
a <- y12[j] - b*x12[j]
x <- -(aso - a)/(bso - b)
#j = find((xso(1:end-1)-x).*(xso(2:end)-x) < 0);
j = which((xso[1:(length(xso)-1)]-x)*(xso[2:length(xso)]-x) < 0)
xsw <- x[j]
ysw <- aso[j] + bso[j]*xsw

j <- which(lat4 < lat1)
j <- j[length(j)]
b <- (y4[j+1]-y4[j])/(x4[j+1]-x4[j])
a <- y4[j] - b*x4[j]
x <- -(aso - a)/(bso - b)
j = which((xso[1:(length(xso)-1)]-x)*(xso[2:length(xso)]-x) < 0);
xse <- x[j]
yse <- aso[j] + bso[j]*xse

# FINDS POLYGON DEFINED BY 400, 1200, LAT1 AND LAT2
j4 <- which(y4 > yse & y4 < yne)
j12 <- which(y12 > ysw & y12 < ynw)
xstrat <- c(x4[j4], rev(x12[j12]))
ystrat <- c(y4[j4], rev(y12[j12]))

# --- Step 4: parameterise equidistant reference points along 700m curve (s-axis) ---
# A uniform random phase shift (rnd) is applied so each run uses a different starting offset.
d <- sqrt(diff(x7)^2 + diff(y7)^2)# dist between succeeding 700-points
d7cum <-cumsum(d)# cumulative dist along 700m curve

j1 <- which(y7 < y1)
j1 <- j1[length(j1)]

dd1 <- sqrt((x1-x7[j1])^2 + (y1-y7[j1])^2)
d1 <- d7cum[j1] + dd1

j2 <- which(y7 < y2)
j2 <- j2[length(j2)]

dd2 <- sqrt((x2-x7[j2])^2 + (y2-y7[j2])^2)
d2 <- d7cum[j2] + dd2

# Uniform random phase shift so each survey run uses a different starting offset.
#rnd <- .5;
rnd <- runif(1)
#rnd <- 0.9972006  # 18 april 2025
#rnd <- 0.6532009
write.csv(rnd,here::here('output','rnd.csv'))

s <- seq((d1-2*ds),(d2+2*ds),by=ds) + as.numeric(rnd*ds)
s <- s[which(s > d1 & s < d2)]
ds2 <- 2*ds
s <- c(min(s)-ds2, min(s)-ds,s, max(s)+ds, max(s)+ds2)
ns <- length(s)

# Allocate arrays for reference points (c), left turning points (l=1200m),
# and right turning points (r=400m). l = left/west, r = right/east.
xc <- array(0,c(ns,1))# x-coordinates s-ref points
yc <- array(0,c(ns,1))# y-coordinates s-ref points
xcl <- array(0,c(ns,1))# x-values to turning points for one of two zigzags
ycl <- array(0,c(ns,1))# y-values to turning points for one of two zigzags
xcr <- array(0,c(ns,1))# x-values to turning points for two of two zigzags
ycr <- array(0,c(ns,1))# y-values to turning points for two of two zigzags

for (j in 1:ns){# zigzag loop
    k <- which(d7cum < s[j])# finds last cum point before s(j)
    k <- k[length(k)]

    # finds distance between s(j) and last cum point less than s(j)
    fac <- (s[j] - d7cum[k])/(d7cum[k+1] - d7cum[k])
    xc[j] <- x7[k] + fac*(x7[k+1] - x7[k])
    yc[j] <- y7[k] + fac*(y7[k+1] - y7[k])
    xx <- x7[(k-1):(k+2)]# needs some xx-values to calculate mean slope
    yy <- y7[(k-1):(k+2)]# needs some yy-values to calcluate mean slope
    b <- subab(xx,yy,fac)# calculates slope of gradient to (xc(j),yc(j))
    a <- yc[j] - b*xc[j]# gradient to (xc(j),yc(j)) has eq y = a + b*x

    # --- Step 5: compute perpendicular to 700m curve; find intersections with 400m (right) and 1200/1500m (left) ---

    # left turning point calculus
    xl <- -(a - a12)/(b - b12)
    yl <- a12 + b12*xl
    ind <- which((y12[2:length(y12)]-yl)*(y12[1:(length(y12)-1)]-yl) < 0)
    if (length(ind) > 1){
        #print('error, ind empty')
        print(length(ind))
    }
    xcl[j] <- xl[ind]
    ycl[j] <- yl[ind]

    # right turning point calculus
    xr <- -(a - a4)/(b - b4)
    yr <- a4 + b4*xr
    ind <- which((y4[2:length(y4)]-yr)*(y4[1:(length(y4)-1)]-yr) < 0)
    if (length(ind) > 1){
        #print('error, ind <- 0')
        print(length(ind))
    }
    xcr[j] <- xr[ind]
    ycr[j] <- yr[ind]
}

# --- Step 6: interleave left/right turning points into two complementary zigzag transects ---
# xzl starts west (1200m), xzr starts east (400m).
xzl <- array(0,c(ns,1))
yzl <- array(0,c(ns,1))
xzr <- array(0,c(ns,1))
yzr <- array(0,c(ns,1))

xzl[seq(1,length(xcl),by=2)] <- xcl[seq(1,length(xcl),by=2)]
xzl[seq(2,length(xcl),by=2)] <- xcr[seq(2,length(xcr),by=2)]
yzl[seq(1,length(yzl),by=2)] <- ycl[seq(1,length(ycl),by=2)]
yzl[seq(2,length(yzl),by=2)] <- ycr[seq(2,length(ycr),by=2)]
xzr[seq(1,length(xzr),by=2)] <- xcr[seq(1,length(xcr),by=2)]
xzr[seq(2,length(xzr),by=2)] <- xcl[seq(2,length(xcl),by=2)]
yzr[seq(1,length(yzr),by=2)] <- ycr[seq(1,length(ycr),by=2)]
yzr[seq(2,length(yzr),by=2)] <- ycl[seq(2,length(ycl),by=2)]

xacstrat<- list()
yacstrat<- list()
xrnd<- c()
yrnd<- c()
njsub <- c()
    
# --- Step 7: for each zigzag lag, build substratum polygon (subxsys) and draw one random interior point ---
for (j in 1:(ns-1)){
  newmode <- 1
  xastrat<-data.frame(matrix(nrow=1,ncol=2))
  colnames(xastrat)<-c("xs","ls") 
  yastrat<-data.frame(matrix(nrow=1,ncol=2))
  colnames(yastrat)<-c("ys","bs")
  
  jstrat <- j
  #print(jstrat)
  x4 <- as.matrix(x4)
  y4 <- as.matrix(y4)
  x12 <- as.matrix(x12)
  y12 <- as.matrix(y12)
  x15 <- as.matrix(x15)
  y15 <- as.matrix(y15)
    
  lsbsxsys <- subxsys(xcl,ycl,xcr,ycr,x4,y4,x12,y12,x15,y15,lat1,lat2,f,lonm,latm,dypmax,jstrat)
  xs <- lsbsxsys$xs
  ys <- lsbsxsys$ys
  ls <- lsbsxsys$ls
  bs <- lsbsxsys$bs
  nj <- lsbsxsys$nj
    
  jout <- 1
  if (!is.na(bs[1])){
    jout <- 0
  }
  if (jout == 0 & (max(bs) < lat1 | min(bs) > lat2)){
    xs <- NaN
    ys <- NaN
    ls <- NaN
    bs <- NaN
    jout <- 1
  }
    
  if(jout == 0){
    xs1 <- min(xs)
    ys1 <- min(ys)
    xs2 <- max(xs)
    ys2 <- max(ys)
  }

  xsxtab<-cbind(xs,ls)
  ysxtab<-cbind(ys,bs)    
  xastrat <- xsxtab
  yastrat <- ysxtab
  xacstrat[[j]]<-xastrat
  yacstrat[[j]]<-yastrat

  njsub[j] <- nj
  
  if (jout == 0){
    inn <- 0
    jrnd <- 0
    while (inn== 0){
      jrnd <- jrnd+1
      urnd <- xs1 + runif(1)*(xs2-xs1)
      vrnd <- ys1 + runif(1)*(ys2-ys1)
      inn <- inpolygon(urnd,vrnd,xs,ys)
      inn <- as.numeric(inn)    
      inn <- min(inn)
    }
    xrnd[j] <- urnd[inn[1]]
    yrnd[j] <- vrnd[inn[1]]
  }
  #addition 28 oct, forgotten?
  if (jout == 1){
    xrnd[j] = NaN
    yrnd[j] = NaN
  }
  #addition ended  
  #}
}

# FINDS CROSSPOINTS BETWEEN ZIGZAGS AND LAT1 AND LAT2
# z = zigzag, l = left, r = right, b = latitutde, s = south, n = north

# left zigzag
lonlat <- xy2lb(xzl*f,yzl*f,lonm,latm)
ll<-lonlat[,1]
bl<-lonlat[,2]

lonlat <- xy2lb(xzr*f,yzr*f,lonm,latm)
lr<-lonlat[,1]
br<-lonlat[,2]
jbl <- which(bl > lat1 & bl < lat2)
jbr <- which(br > lat1 & br < lat2)
bls <- seq(bl[jbl[1]-1],bl[jbl[1]],length.out=101)
lls <- seq(ll[jbl[1]-1],ll[jbl[1]],length.out=101)

bln <- seq(bl[jbl[length(jbl)]],bl[jbl[length(jbl)]+1],length.out=101)
lln <- seq(ll[jbl[length(jbl)]],ll[jbl[length(jbl)]+1],length.out=101)

j <- which(bls < lat1)
j <- j[length(j)]
fac <- (lat1-bls[j])/(bls[j+1]-bls[j])
lzls <- lls[j] + fac*(lls[j+1]-lls[j])
xy <- lb2xy(lzls,lat1,lonm,latm)
xzls<-xy[,1]
yzls<-xy[,2]
xzls <- xzls/f
yzls <- yzls/f

j <- which(bln < lat2)
j <- j[length(j)]
fac <- (lat2-bln[j])/(bln[j+1]-bln[j])
lzln <- lln[j] + fac*(lln[j+1]-lln[j])
xy <- lb2xy(lzln,lat2,lonm,latm)
xzln<-xy[,1]
yzln<-xy[,2]
xzln <- xzln/f
yzln <- yzln/f

# right zigzag
brs <- seq(br[jbr[1]-1],br[jbr[1]],length.out=101)
lrs <- seq(lr[jbr[1]-1],lr[jbr[1]],length.out=101)
brn <- seq(br[jbr[length(jbr)]],br[jbr[length(jbr)]+1],length.out=101)
lrn <- seq(lr[jbr[length(jbr)]],lr[jbr[length(jbr)]+1],length.out=101)

j <- which(brs < lat1)
j <- j[length(j)]
fac <- (lat1-brs[j])/(brs[j+1]-brs[j])
lzrs <- lrs[j] + fac*(lrs[j+1]-lrs[j])
xy <- lb2xy(lzrs,lat1,lonm,latm)
xzrs<-xy[,1]
yzrs<-xy[,2]
xzrs <- xzrs/f
yzrs <- yzrs/f

j <- which(brn < lat2)
j <- j[length(j)]
fac <- (lat2-brn[j])/(brn[j+1]-brn[j])
lzrn <- lrn[j] + fac*(lrn[j+1]-lrn[j])
xy<- lb2xy(lzrn,lat2,lonm,latm)
xzrn<-xy[,1]
yzrn<-xy[,2]

xzrn <- xzrn/f
yzrn <- yzrn/f

xyls <- c(xzls, yzls)
xyln <- c(xzln, yzln)
xyrs <- c(xzrs, yzrs)
xyrn <- c(xzrn, yzrn)

xyedge<-data.frame(matrix(nrow=1,ncol=8))
colnames(xyedge)<-c("xse","yse", "xne", "yne", "xnw", "ynw", "xsw", "ysw")
# DEFINES xyedge FOR POLYGON CROSSPOINTS 400-1200-LAT1-LAT2
xyedge.xse <- xse
xyedge.yse <- yse
xyedge.xne <- xne
xyedge.yne <- yne
xyedge.xnw <- xnw
xyedge.ynw <- ynw
xyedge.xsw <- xsw
xyedge.ysw <- ysw

output<-list("xc"=xc,"yc"=yc,"xcl"=xcl,"ycl"=ycl, "xcr"=xcr, "ycr"=ycr, "xzl"=xzl, "yzl"=yzl, "xzr"=xzr, "yzr"=yzr, "xstrat"=xstrat, "ystrat"=ystrat, "xacstrat"=xacstrat,"yacstrat"=yacstrat, "xrnd"=xrnd,"yrnd"=yrnd,"xyedge"=xyedge,"xyls"=xyls,"xyln"=xyln,"xyrs"=xyrs,"xyrn"=xyrn,"njsub"=njsub)
}
