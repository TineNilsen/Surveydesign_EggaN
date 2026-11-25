zigzagbatchrevx<- function(){
# Generates acoustic zigzag transects for all four EggaNord latitude bands by
# calling zigzagrevnewx() once per band. Parameters are loaded from output/
# (written earlier by enruninput).
#
# Latitude bands (each extended slightly beyond its nominal range to produce
# clean entry/exit transects at band boundaries):
#   68–70.5°N, 70.5–73.5°N, 73.5–76°N, 76–80°N
#
# INPUT (loaded from output/*.RData)
#   dsnm   : acoustic substratum spacing (nmi) per band
#   dypmax : western depth limit (m) per band
#   smode  : headline mode per band (1=straight, 2=follows 700m contour)
#   dyext  : lat extension (earth radians) beyond band edge for transect ends
#
# OUTPUT
#   zigzagout : named list of transect results for all four bands; field naming
#     convention — suffix denotes band start latitude (68, 705, 735, 76):
#     xyc*    center depth (700m) reference curve
#     xycl*/xycr*  left/right contour bounds
#     xyzl*/xyzr*  left/right zigzag turning points
#     xacstrat*/yacstrat*  per-substratum boundary polygons (Cartesian, earth radians)
#     xyrnd*  random turning point within each substratum
#     xyls*/xyrs*/xyln*/xyrn*  south/north corners of left/right survey boundary

zigzagout<-list()

load(here::here('output', 'dsnm.RData'))
load(here::here('output', 'dypmax.RData'))
load(here::here('output', 'smode.RData'))
load(here::here('output', 'dyext.RData'))
dsnm68 <- dsnm[1]
dsnm705 <- dsnm[2]
dsnm735 <- dsnm[3]
dsnm76 <- dsnm[4]
dypmax68 <- dypmax[1]
dypmax705 <- dypmax[2]
dypmax735 <- dypmax[3]
dypmax76 <- dypmax[4]
print(paste("dypmax [68, 705, 735, 76]:", dypmax68, dypmax705, dypmax735, dypmax76))
smode68 <- smode[1]
smode705 <- smode[2]
smode735 <- smode[3]
smode76 <- smode[4]

lat1 <- 68-.0
lat2 <- 70.5+.0
output <- zigzagrevnewx(lat1,lat2,dsnm68,dypmax68,dyext,smode68)

xc68<-output$xc
yc68<-output$yc
xcl68<-output$xcl
ycl68<-output$ycl
xcr68<-output$xcr
ycr68<-output$ycr
xzl68<-output$xzl
yzl68<-output$yzl
xzr68<-output$xzr
yzr68<-output$yzr
xstrat68<-output$xstrat
ystrat68<-output$ystrat
xacstrat68<-output$xacstrat
yacstrat68<-output$yacstrat
xrnd68<-output$xrnd
yrnd68<-output$yrnd
xyedge68<-output$xyedge
xyls68<-output$xyls
xyln68<-output$xyln
xyrs68<-output$xyrs
xyrn68<-output$xyrn
njsub68 <- output$njsub

lat1 <- 70.5-.0
lat2 <- 73.5+.0
output <- zigzagrevnewx(lat1,lat2,dsnm705,dypmax705,dyext,smode705)
  
xc705<-output$xc
yc705<-output$yc
xcl705<-output$xcl
ycl705<-output$ycl
xcr705<-output$xcr
ycr705<-output$ycr
xzl705<-output$xzl
yzl705<-output$yzl
xzr705<-output$xzr
yzr705<-output$yzr
xstrat705<-output$xstrat
ystrat705<-output$ystrat
xacstrat705<-output$xacstrat
yacstrat705<-output$yacstrat
xrnd705<-output$xrnd
yrnd705<-output$yrnd
xyedge705<-output$xyedge
xyls705<-output$xyls
xyln705<-output$xyln
xyrs705<-output$xyrs
xyrn705<-output$xyrn
njsub705 <- output$njsub

lat1 <- 73.5-.0
lat2 <- 76+.0
output <- zigzagrevnewx(lat1,lat2,dsnm735,dypmax735,dyext,smode735)

xc735<-output$xc
yc735<-output$yc
xcl735<-output$xcl
ycl735<-output$ycl
xcr735<-output$xcr
ycr735<-output$ycr
xzl735<-output$xzl
yzl735<-output$yzl
xzr735<-output$xzr
yzr735<-output$yzr
xstrat735<-output$xstrat
ystrat735<-output$ystrat
xacstrat735<-output$xacstrat
yacstrat735<-output$yacstrat
xrnd735<-output$xrnd
yrnd735<-output$yrnd
xyedge735<-output$xyedge
xyls735<-output$xyls
xyln735<-output$xyln
xyrs735<-output$xyrs
xyrn735<-output$xyrn
njsub735 <- output$njsub

lat1 <- 76-.0
lat2 <- 80+.0
output <- zigzagrevnewx(lat1,lat2,dsnm76,dypmax76,dyext,smode76)

xc76<-output$xc
yc76<-output$yc
xcl76<-output$xcl
ycl76<-output$ycl
xcr76<-output$xcr
ycr76<-output$ycr
xzl76<-output$xzl
yzl76<-output$yzl
xzr76<-output$xzr
yzr76<-output$yzr
xstrat76<-output$xstrat
ystrat76<-output$ystrat
xacstrat76<-output$xacstrat
yacstrat76<-output$yacstrat
xrnd76<-output$xrnd
yrnd76<-output$yrnd
xyedge76<-output$xyedge
xyls76<-output$xyls
xyln76<-output$xyln
xyrs76<-output$xyrs
xyrn76<-output$xyrn
njsub76 <- output$njsub

# Assemble per-band results into zigzagout list.
# Field prefix key: c=center(700m), z=zigzag, l=left, r=right, acstrat=substratum
# polygons, rnd=random turning point, s=south, n=north.
# Example: xyrs68 = right-side south corner of the 68°N band (lat≈68, depth≈400m).

zigzagout$xyc68 <- cbind(xc68, yc68)
zigzagout$xycl68 <- cbind(xcl68, ycl68)
zigzagout$xycr68 <- cbind(xcr68, ycr68)
zigzagout$xyzl68 <- cbind(xzl68, yzl68)
zigzagout$xyzr68 <- cbind(xzr68, yzr68)
zigzagout$xacstrat68 <- xacstrat68
zigzagout$yacstrat68 <- yacstrat68
zigzagout$xyrnd68 <- cbind(xrnd68, yrnd68)
zigzagout$xyls68 <- xyls68
zigzagout$xyrs68 <- xyrs68
zigzagout$xyln68 <- xyln68
zigzagout$xyrn68 <- xyrn68
zigzagout$njsub68 <- njsub68

zigzagout$xyc705 <- cbind(xc705, yc705)
zigzagout$xycl705 <- cbind(xcl705, ycl705)
zigzagout$xycr705 <- cbind(xcr705, ycr705)
zigzagout$xyzl705 <- cbind(xzl705, yzl705)
zigzagout$xyzr705 <- cbind(xzr705, yzr705)
zigzagout$xacstrat705 <- xacstrat705
zigzagout$yacstrat705 <- yacstrat705
zigzagout$xyrnd705 <- cbind(xrnd705, yrnd705) 
zigzagout$xyls705 <- xyls705
zigzagout$xyrs705 <- xyrs705
zigzagout$xyln705 <- xyln705
zigzagout$xyrn705 <- xyrn705
zigzagout$njsub705 <- njsub705

zigzagout$xyc735 <- cbind(xc735, yc735)
zigzagout$xycl735 <- cbind(xcl735, ycl735)
zigzagout$xycr735 <- cbind(xcr735, ycr735)
zigzagout$xyzl735 <- cbind(xzl735, yzl735)
zigzagout$xyzr735 <- cbind(xzr735, yzr735)
zigzagout$xacstrat735 <- xacstrat735
zigzagout$yacstrat735 <- yacstrat735
zigzagout$xyrnd735 <- cbind(xrnd735, yrnd735)
zigzagout$xyls735 <- xyls735
zigzagout$xyrs735 <- xyrs735
zigzagout$xyln735 <- xyln735
zigzagout$xyrn735 <- xyrn735
zigzagout$njsub735 <- njsub735

zigzagout$xyc76 <- cbind(xc76, yc76)
zigzagout$xycl76 <- cbind(xcl76, ycl76)
zigzagout$xycr76 <- cbind(xcr76, ycr76)
zigzagout$xyzl76 <- cbind(xzl76, yzl76)
zigzagout$xyzr76 <- cbind(xzr76, yzr76)
zigzagout$xacstrat76 <- xacstrat76
zigzagout$yacstrat76 <- yacstrat76
zigzagout$xyrnd76 <- cbind(xrnd76, yrnd76)
zigzagout$xyls76 <- xyls76
zigzagout$xyrs76 <- xyrs76
zigzagout$xyln76 <- xyln76
zigzagout$xyrn76 <- xyrn76
zigzagout$njsub76 <- njsub76

return(zigzagout)
}


