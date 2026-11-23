substratcsvstore <- function(zigzagout) {

# 68 deg N
lon<-c()
x <- zigzagout$xacstrat68
n <- length(x)
for (j in 1:n) {
  lj <- as.matrix(x[[j]][,2])
  nj <- length(lj)
  jvec <- repmat(j,length(lj),1)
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
#return(lonlat)

# 70.5 deg N
lon<-c()
x <- zigzagout$xacstrat705
n <- length(x)
for (j in 1:n) {
  lj <- as.matrix(x[[j]][,2])
  nj <- length(lj)
  jvec <- repmat(j,length(lj),1)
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
#return(lonlat)

# 73.5 deg N
lon<-c()
x <- zigzagout$xacstrat735
n <- length(x)
for (j in 1:n) {
  lj <- as.matrix(x[[j]][,2])
  nj <- length(lj)
  jvec <- repmat(j,length(lj),1)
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
#return(lonlat)

# 76 deg N
lon<-c()
x <- zigzagout$xacstrat76
n <- length(x)
for (j in 1:n) {
  lj <- as.matrix(x[[j]][,2])
  nj <- length(lj)
  jvec <- repmat(j,length(lj),1)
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
#return(lonlat)
}


