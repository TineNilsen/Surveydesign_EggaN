geo_to_cartesian <- function(londeg, latdeg, lonmdeg, latmdeg){
# Stereographic projection: geographic coordinates -> Cartesian nautical miles.
# The tangent plane touches the globe at (lonmdeg, latmdeg).
# All survey computation is done in this (x,y) system; convert back with cartesian_to_geo().
#
# INPUT
#   londeg, latdeg  : longitude and latitude in decimal degrees (vectors)
#   lonmdeg, latmdeg: tangent-point coordinates (lon=15, lat=75 for EggaNord)
#
# OUTPUT
#   cbind(xnm, ynm) : easting and northing in nautical miles

londeg <- as.numeric(londeg)
latdeg <- as.numeric(latdeg)

R   <- 6400/1.852          # Earth radius in nautical miles
lon <- londeg/180*pi
lat <- latdeg/180*pi
lonm <- lonmdeg/180*pi
latm <- latmdeg/180*pi

# Scale factor k: maps the sphere onto the tangent plane (stereographic formula).
# k=1 at the tangent point and increases with angular distance from it.
k <- 2/(1 + sin(latm)*sin(lat) + cos(latm)*cos(lat)*cos(lon-lonm))
k <- sqrt(k)

xnm <- R*cos(lat)*sin(lon-lonm)*k
ynm <- R*(cos(latm)*sin(lat) - sin(latm)*cos(lat)*cos(lon-lonm))*k
return(cbind(xnm, ynm))
}
