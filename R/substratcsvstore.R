substratcsvstore <- function(zigzagout) {
# Writes per-latitude-band acoustic substratum boundary coordinates to CSV for
# use in route planning and GIS. Column 2 of each xacstrat/yacstrat matrix
# holds decimal-degree coordinates. NA rows (empty substrata) are dropped.
# Output files: output/lonlat68.csv, lonlat705.csv, lonlat735.csv, lonlat76.csv
# Each CSV has columns: lon (°), lat (°), substratum index.

# --- 68–70.5°N ---
lon<-c()
x <- zigzagout$xacstrat68
n <- length(x)
for (j in 1:n) {
  lj <- as.matrix(x[[j]][,2])
  nj <- length(lj)
  lon <- rbind(lon,cbind(lj,repmat(j,nj,1)))
}
jok <- which(is.na(lon[,1])==0)
lon <- lon[jok,]

lat = c()
y <- zigzagout$yacstrat68
for (j in 1:n) {
  bj <- as.matrix(y[[j]][,2])
  lat <- rbind(lat,bj)
}
lat = lat[jok,]
lat <- as.matrix(lat)
lonlat <- cbind(lon[,1],lat,lon[,2])
write.csv(lonlat,here::here('output','lonlat68.csv'))

# --- 70.5–73.5°N ---
lon<-c()
x <- zigzagout$xacstrat705
n <- length(x)
for (j in 1:n) {
  lj <- as.matrix(x[[j]][,2])
  nj <- length(lj)
  lon <- rbind(lon,cbind(lj,repmat(j,nj,1)))
}
jok <- which(is.na(lon[,1])==0)
lon <- lon[jok,]

lat = c()
y <- zigzagout$yacstrat705
for (j in 1:n) {
  bj <- as.matrix(y[[j]][,2])
  lat <- rbind(lat,bj)
}
lat = lat[jok,]
lat <- as.matrix(lat)
lonlat <- cbind(lon[,1],lat,lon[,2])
write.csv(lonlat,here::here('output','lonlat705.csv'))

# --- 73.5–76°N ---
lon<-c()
x <- zigzagout$xacstrat735
n <- length(x)
for (j in 1:n) {
  lj <- as.matrix(x[[j]][,2])
  nj <- length(lj)
  lon <- rbind(lon,cbind(lj,repmat(j,nj,1)))
}
jok <- which(is.na(lon[,1])==0)
lon <- lon[jok,]

lat = c()
y <- zigzagout$yacstrat735
for (j in 1:n) {
  bj <- as.matrix(y[[j]][,2])
  lat <- rbind(lat,bj)
}
lat = lat[jok,]
lat <- as.matrix(lat)
lonlat <- cbind(lon[,1],lat,lon[,2])
write.csv(lonlat,here::here('output','lonlat735.csv'))

# --- 76–80°N ---
lon<-c()
x <- zigzagout$xacstrat76
n <- length(x)
for (j in 1:n) {
  lj <- as.matrix(x[[j]][,2])
  nj <- length(lj)
  lon <- rbind(lon,cbind(lj,repmat(j,nj,1)))
}
jok <- which(is.na(lon[,1])==0)
lon <- lon[jok,]

lat = c()
y <- zigzagout$yacstrat76
for (j in 1:n) {
  bj <- as.matrix(y[[j]][,2])
  lat <- rbind(lat,bj)
}
lat = lat[jok,]
lat <- as.matrix(lat)
lonlat <- cbind(lon[,1],lat,lon[,2])
write.csv(lonlat,here::here('output','lonlat76.csv'))
}


