cartesian_to_geo <- function(x, y, lonmdeg, latmdeg){
# Inverse stereographic projection: Cartesian nautical miles -> geographic coordinates.
# Reverses geo_to_cartesian(). The tangent-point arguments must match those used in geo_to_cartesian().
#
# INPUT
#   x, y            : easting and northing in nautical miles (vectors)
#   lonmdeg, latmdeg: tangent-point coordinates (lon=15, lat=75 for EggaNord)
#
# OUTPUT
#   cbind(londeg, latdeg): longitude and latitude in decimal degrees

xnm <- as.numeric(x)
ynm <- as.numeric(y)

R    <- 6400/1.852
lonm <- lonmdeg/180*pi
latm <- latmdeg/180*pi
clatm <- cos(latm)
slatm <- sin(latm)

# Angular distance c from the tangent point to the projected point.
rho <- sqrt(xnm^2 + ynm^2)
c   <- 2*asin(rho/R/2)
cc  <- cos(c)
sc  <- sin(c)

# Inverse stereographic formulas for latitude and longitude.
arglat <- cc*slatm + ynm*sc*clatm/rho              # rho = 0 exactly at the tangent point (lon=15, lat=75) — division below produces NaN there, but this point lies outside the survey area.
rho <- sqrt(xnm^2 + ynm^2)
arglon <- xnm*sc/(rho*clatm*cc - ynm*slatm*sc)
latrad <- asin(arglat)
lonrad <- lonm + atan(arglon)

latdeg <- latrad/pi*180
londeg <- lonrad/pi*180
return(cbind(londeg, latdeg))
}
