export_substrata_csv <- function(zigzagout) {
# Writes per-latitude-band acoustic substratum boundary coordinates to CSV for
# use in route planning and GIS. Column 2 of each xacstrat/yacstrat matrix
# holds decimal-degree coordinates. NA rows (empty substrata) are dropped.
# Output files: output/lonlat68.csv, lonlat705.csv, lonlat735.csv, lonlat76.csv
# Each CSV has columns: lon (°), lat (°), substratum index.

write_band_csv <- function(xacstrat, yacstrat, outfile) {
  lon <- c()
  n <- length(xacstrat)
  for (j in 1:n) {
    lj <- as.matrix(xacstrat[[j]][,2])  # col 2 = decimal degrees
    lon <- rbind(lon, cbind(lj, repmat(j, length(lj), 1)))
  }
  jok <- which(!is.na(lon[,1]))
  lon <- lon[jok,]
  lat <- c()
  for (j in 1:n) {
    lat <- rbind(lat, as.matrix(yacstrat[[j]][,2]))
  }
  lonlat <- cbind(lon[,1], lat[jok,], lon[,2])
  write.csv(lonlat, here::here('output', outfile))
}

write_band_csv(zigzagout$xacstrat68,  zigzagout$yacstrat68,  'lonlat68.csv')
write_band_csv(zigzagout$xacstrat705, zigzagout$yacstrat705, 'lonlat705.csv')
write_band_csv(zigzagout$xacstrat735, zigzagout$yacstrat735, 'lonlat735.csv')
write_band_csv(zigzagout$xacstrat76,  zigzagout$yacstrat76,  'lonlat76.csv')
}
