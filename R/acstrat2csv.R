acstrat2csv <- function(){
# Reads zigzagout.RData and writes per-latitude-band acoustic substratum
# boundary coordinates to CSV for external use (e.g. plotting, GIS).
# Column 2 of each xacstrat/yacstrat matrix holds decimal degrees (lon/lat).
# NaN rows (substrata with no valid boundary) are replaced with -1 as a
# sentinel value so downstream tools can filter them easily.
#
# OUTPUT (written to output/ and returned as a list)
#   xy68.csv, xy705.csv, xy735.csv, xy76.csv :
#     columns lon, lat, substratum-index for each lat band

zigzagout <- readRDS(here::here('output','zigzagout.RData'))
z <- zigzagout

# --- 68–70.5 deg N ---
x68 <- z$xacstrat68
y68 <- z$yacstrat68
n <- length(x68)
xy68 <- c()
for (j in 1:n){
  lj <- x68[[j]][,2]      # column 2 = decimal degrees
  bj <- y68[[j]][,2]
  nj <- rep(j, length(lj))
  rowj <- cbind(lj, bj, nj)
  xy68 <- rbind(xy68, rowj)
}
jj <- as.numeric(which(is.nan(xy68[,1])))
xy68[jj,] <- -1            # replace NaN substrata with sentinel -1

# --- 70.5–73.5 deg N ---
x705 <- z$xacstrat705
y705 <- z$yacstrat705
n <- length(x705)
xy705 <- c()
for (j in 1:n){
  lj <- x705[[j]][,2]
  bj <- y705[[j]][,2]
  nj <- rep(j, length(lj))
  rowj <- cbind(lj, bj, nj)
  xy705 <- rbind(xy705, rowj)
}
jj <- as.numeric(which(is.nan(xy705[,1])))
xy705[jj,] <- -1

# --- 73.5–76 deg N ---
x735 <- z$xacstrat735
y735 <- z$yacstrat735
n <- length(x735)
xy735 <- c()
for (j in 1:n){
  lj <- x735[[j]][,2]
  bj <- y735[[j]][,2]
  nj <- rep(j, length(lj))
  rowj <- cbind(lj, bj, nj)
  xy735 <- rbind(xy735, rowj)
}
jj <- as.numeric(which(is.nan(xy735[,1])))
xy735[jj,] <- -1

# --- 76–80 deg N ---
x76 <- z$xacstrat76
y76 <- z$yacstrat76
n <- length(x76)
xy76 <- c()
for (j in 1:n){
  lj <- x76[[j]][,2]
  bj <- y76[[j]][,2]
  nj <- rep(j, length(lj))
  rowj <- cbind(lj, bj, nj)
  xy76 <- rbind(xy76, rowj)
}
jj <- as.numeric(which(is.nan(xy76[,1])))
xy76[jj,] <- -1

write.csv(xy68, here::here('output','xy68.csv'))
write.csv(xy705,here::here('output','xy705.csv'))
write.csv(xy735,here::here('output','xy735.csv'))
write.csv(xy76, here::here('output','xy76.csv'))

xyrn76=z$xyrn76
xyzl735=z$xyzl735
xyzr735=z$xyzr735
xacstrat735=z$xacstrat735
yacstrat735=z$yacstrat735
out = list("xy68"=xy68,"xy705"=xy705,"xy735"=xy735,"xy76"=xy76,
           "xyzl735"=xyzl735,"xyzr735"=xyzr735,"xyrn76"=xyrn76,
           "xacstrat735"=xacstrat735,"yacstrat735"=yacstrat735)
return(out)
}