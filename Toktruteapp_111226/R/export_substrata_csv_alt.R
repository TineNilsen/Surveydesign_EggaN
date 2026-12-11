export_substrata_csv_alt <- function(){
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

build_band_xy <- function(xacstrat, yacstrat) {
  xy <- c()
  for (j in 1:length(xacstrat)) {
    lj <- xacstrat[[j]][,2]
    bj <- yacstrat[[j]][,2]
    xy <- rbind(xy, cbind(lj, bj, rep(j, length(lj))))
  }
  xy[which(is.nan(xy[,1])),] <- -1
  xy
}

xy68  <- build_band_xy(z$xacstrat68,  z$yacstrat68)
xy705 <- build_band_xy(z$xacstrat705, z$yacstrat705)
xy735 <- build_band_xy(z$xacstrat735, z$yacstrat735)
xy76  <- build_band_xy(z$xacstrat76,  z$yacstrat76)

write.csv(xy68,  here::here('output','xy68.csv'))
write.csv(xy705, here::here('output','xy705.csv'))
write.csv(xy735, here::here('output','xy735.csv'))
write.csv(xy76,  here::here('output','xy76.csv'))

out = list("xy68"=xy68,"xy705"=xy705,"xy735"=xy735,"xy76"=xy76,
           "xyzl735"=z$xyzl735,"xyzr735"=z$xyzr735,"xyrn76"=z$xyrn76,
           "xacstrat735"=z$xacstrat735,"yacstrat735"=z$yacstrat735)
return(out)
}
