run_pipeline <- function(newmode){
# Top-level pipeline function: generates a full randomised EggaNord survey
# route starting and ending in Tromsø. The survey covers the latitudinal region between 68°N - 80°N along the Egga slope (Eggakanten), 
# then Bjørnøyrenna before returning to Tromsø. The survey combines acoustic zigzag transects and bottom trawl
# stations. This script writes route_table.csv and all intermediate output CSVs.
#
# INPUT
#   newmode : 0 = use default parameters; 1 = interactive readline override
#             (see survey_parameters). The !interactive() guard in survey_parameters ensures
#             newmode=1 is ignored during non-interactive Quarto renders.
#
# OUTPUT (returned as list; most fields also written to output/)
#   x, y       : full route coordinates (nmi), Tromsø prepended and appended
#   tabdatax   : complete waypoint table from build_route_table
#   trtype     : integer vector; point type for each waypoint
#                  0=Tromsø, 1=acoustic turning point, 2=inlier trawl Egga,
#                  3=outlier trawl Egga, 4=trawl Bjørnøyrenna
#   j0–j4      : index vectors for each trtype class
#   xytrawl, xydtrawl, lbdsind : Egga trawl station data
#   xtr, ytr, dtr : final route coordinates with snapped trawl positions (nmi)
#   zigzagout  : full zigzag result list from zigzag_all_bands()

library('pracma')

bottmode <- 1               # 1=fixed trawl count, 2=equal coverage (Bjørnøyrenna)
inputout <- survey_parameters(newmode)
load(here::here('output','hauls_per_stratum.RData'))   # trawl haul count per Egga stratum
load(here::here('output','dsnm.RData'))       # acoustic substratum spacing (nmi) per band
load(here::here('output','dypmax.RData'))     # western depth limit (m) per band
load(here::here('output','smode.RData'))      # headline mode per band (1=straight, 2=curved)
load(here::here('output','vel.RData'))        # ship speed (knots)
load(here::here('output','dyext.RData'))      # lat extension for transect end construction
load(here::here('output','ntrawlbj.RData'))   # trawl hauls in Bjørnøyrenna
load(here::here('output','tidbjrenna.RData')) # available acoustic survey time Bjørnøyrenna (hr)

ntrawl <- sum(hauls_per_stratum)     # total trawl hauls along Eggakanten

# --- CHECK 1: input parameters ---
stopifnot(
  "hauls_per_stratum must have 16 elements"       = length(hauls_per_stratum) == 16,
  "hauls_per_stratum values must be non-negative" = all(hauls_per_stratum >= 0),
  "stratum 16 must have 0 stations"      = hauls_per_stratum[16] == 0,
  "dsnm must have 4 positive values"     = length(dsnm) == 4 && all(dsnm > 0),
  "dypmax values must be 1200 or 1500"   = all(dypmax %in% c(1200, 1500)),
  "smode values must be 1 or 2"          = all(smode %in% c(1, 2)),
  "vel must be positive"                 = vel > 0,
  "ntrawlbj must be positive"            = ntrawlbj > 0,
  "tidbjrenna must be positive"          = tidbjrenna > 0
)
cat(sprintf("[CHECK 1] Parameters OK — %d Egga strata, %d total trawls, vel=%.0f kn\n",
            sum(hauls_per_stratum > 0), ntrawl, vel))
lonm <- 15                  # stereographic tangent-point longitude
latm <- 75                  # stereographic tangent-point latitude
load(here::here('data','tromso_port.RData'))
xtromso<-xylonlattromso$xtromso
ytromso<-xylonlattromso$ytromso
lontromso<-xylonlattromso$lontromso
lattromso<-xylonlattromso$lattromso

output1<-sample_trawl_stations(hauls_per_stratum) # Egga trawl stations only (Bjørnøyrenna handled separately)
xytrawl<-output1$xytrawl        # ntrawl × 2 matrix: x (col 1), y (col 2) in nmi
xydtrawl <- output1$xydtrawl    # ntrawl × 3 matrix: x, y (nmi), depth (m)
lbdsind<-output1$lbdsind        # ntrawl × 5 matrix: lon, lat, depth, stratum index, Egga pool index

# --- CHECK 2: trawl station draw ---
stopifnot(
  "xytrawl must have 2 columns"              = ncol(xytrawl) == 2,
  "xytrawl row count must equal ntrawl"      = nrow(xytrawl) == ntrawl,
  "xytrawl must contain no NAs"              = !any(is.na(xytrawl)),
  "lbdsind must have 5 columns"              = ncol(lbdsind) == 5,
  "lbdsind row count must equal ntrawl"      = nrow(lbdsind) == ntrawl,
  "trawl latitudes must be within 68–80°N"   = all(lbdsind[,2] >= 68 & lbdsind[,2] <= 80),
  "trawl longitudes must be within 5–30°E"   = all(lbdsind[,1] >= 5  & lbdsind[,1] <= 30)
)
cat(sprintf("[CHECK 2] Trawl draw OK — %d stations, lat %.1f–%.1f°N, lon %.1f–%.1f°E\n",
            nrow(xytrawl), min(lbdsind[,2]), max(lbdsind[,2]),
            min(lbdsind[,1]), max(lbdsind[,1])))

zigzagout<-zigzag_all_bands()    # see zigzag_all_bands.R
export_substrata_csv(zigzagout)
strata <-assign_substrata(zigzagout,xytrawl) # see assign_substrata.R

xyl<-optimise_route(strata)  # chronological waypoints (x,y nmi, band 1–4), Egga only

# --- CHECK 3: route optimisation ---
stopifnot(
  "xyl must have 3 columns"              = ncol(xyl) == 3,
  "xyl must have at least 1 row"         = nrow(xyl) > 0,
  "xyl must contain no NAs"             = !any(is.na(xyl)),
  "xyl band labels must be in 1:4"       = all(xyl[,3] %in% 1:4),
  "all 4 lat bands must be represented"  = all(1:4 %in% xyl[,3])
)
cat(sprintf("[CHECK 3] Route OK — %d waypoints, bands %s present\n",
            nrow(xyl), paste(sort(unique(xyl[,3])), collapse=",")))

# build_route_table adds Bjørnøyrenna and builds the full captain-ready route table
output3 <- build_route_table(xyl, vel, tidbjrenna, ntrawlbj, bottmode, zigzagout)
tabdatax<-output3$tabdatax

# --- CHECK 4: full route table ---
stopifnot(
  "tabdatax$lon must exist"                       = !is.null(tabdatax$lon),
  "tabdatax$lat must exist"                       = !is.null(tabdatax$lat),
  "lon and lat must have equal length"            = length(tabdatax$lon) == length(tabdatax$lat),
  "tabdatax$lon must contain no NAs"              = !any(is.na(tabdatax$lon)),
  "tabdatax$lat must contain no NAs"              = !any(is.na(tabdatax$lat)),
  "route latitudes must be within 65–82°N"        = all(tabdatax$lat >= 65 & tabdatax$lat <= 82),
  "route longitudes must be within 5–35°E"        = all(tabdatax$lon >= 5  & tabdatax$lon <= 35),
  "tabdatax$xyl must exist"                       = !is.null(tabdatax$xyl),
  "tabdatax$xyl must have at least 2 columns"     = ncol(tabdatax$xyl) >= 2
)
cat(sprintf("[CHECK 4] Route table OK — %d waypoints, lat %.1f–%.1f°N, lon %.1f–%.1f°E\n",
            length(tabdatax$lon), min(tabdatax$lat), max(tabdatax$lat),
            min(tabdatax$lon),    max(tabdatax$lon)))

#load(here::here('output')) # Egga trawl positions

xtrawl <- xytrawl[,1]
ytrawl <- xytrawl[,2]

xtrawlout <- tabdatax$xtrawlout                 # outlier Egga trawl positions (nmi)
ytrawlout <- tabdatax$ytrawlout
dtrawlout <- tabdatax$dtrawlout                 # their depths (m)

xyl <- tabdatax$xyl               # updated xyl including outlier detours, excluding Tromsø
x <- c(xtromso,xyl[,1],xtromso)   # prepend and append Tromsø
y <- c(ytromso,xyl[,2],ytromso)

# Total time (in hrs) for whole route, bottom trawl hauls inclusive
tid <- sum(sqrt(diff(x)^2+diff(y)^2))/vel/24+((length(xtrawl)+ntrawlbj)*1.5)/24
cat(sprintf("Estimated total survey duration: %.2f days\n", tid))

plot(x,y,col="black",xlab = "x", ylab = "y",pch=16, cex=1, main=("Full turning point route w outlier trawl positions (red)"),cex.main=1,xlim=c(-120,220))
lines(x,y,col="black")
points(xtrawlout,ytrawlout,col="red",pch=16,cex=1)

tx <- tabdatax              # output list from build_route_table
lon <- tx$lon               # chronological longitude for full route
lat <- tx$lat
x <- tx$xyl
y <- tx$y
londeg <- tx$londeg         # integer degrees of longitude (floor(lon))
lonmin <- tx$lonmin         # decimal minutes of longitude
latdeg <- tx$latdeg         # integer degrees of latitude
latmin <- tx$latmin         # decimal minutes of latitude
depth <- tx$depth

xtrawlout <- tx$xtrawlout   # Egga trawl stations off the acoustic area (x nmi)
ytrawlout <- tx$ytrawlout
dtrawlout <- tx$dtrawlout   # their depths (m)
xcross <- tx$xcross         # nearest point on main route for each outlier (nmi)
ycross <- tx$ycross
xbj <- tx$xbott             # Bjørnøyrenna bottom trawl positions (earth radians)
ybj <- tx$ybott

# Assign point-type codes (trtype) and snap trawl positions to route:
#   0=Tromsø, 1=acoustic turning point, 2=inlier trawl Egga,
#   3=outlier trawl Egga, 4=trawl Bjørnøyrenna
f <- 6400/1.852
ntr <- length(lon)
xytr <- geo_to_cartesian(lon,lat,lonm,latm)
xtr <- xytr[,1]
ytr <- xytr[,2]
dtr <- rep(0,ntr)

neout <- length(xtrawlout)  # outlier (off-transect) trawl count
nein <- length(xtrawl)      # total Egga trawl count (adjusted below)
jtrawlout <- rep(0,neout)
dtrawl = lbdsind[,3]        # depth (m) for all Egga trawl stations
# Match each outlier to its nearest route position
for (j in 1:neout){
  dj <- (xtrawl-xtrawlout[j])^2 + (ytrawl-ytrawlout[j])^2
  jtrawlout[j] <- which(dj == min(dj))
}
dtrawlout <- dtrawl[jtrawlout]
# Inlier indices = all Egga trawl positions minus the outliers
jtrawlin <- setdiff(1:nein,jtrawlout)
xtrawlin <- xtrawl[jtrawlin]
ytrawlin <- ytrawl[jtrawlin]
dtrawlin <- dtrawl[jtrawlin]
nein = nein - neout         # adjust to inlier count only

# Find route indices for outlier trawl positions
jtrout <- rep(0,neout)
for (j in 1:neout){
  dj=(xtr-xtrawlout[j])^2+(ytr-ytrawlout[j])^2 
  jtrout[j] = which(dj == min(dj))
}
xtr[jtrout] = xtrawlout
ytr[jtrout] = ytrawlout
dtr[jtrout] = dtrawlout

# Find route indices for inlier trawl positions
jtrin <- rep(0,nein)
for (j in 1:nein){
  dj = (xtr-xtrawlin[j])^2+(ytr-ytrawlin[j])^2
  k = which(dj == min(dj))
  jtrin[j] = k[1]
}
xtr[jtrin] = xtrawlin
ytr[jtrin] = ytrawlin
dtr[jtrin] = dtrawlin

# Re-project Bjørnøyrenna trawl positions from local tangent (lat=70) to survey
# tangent (lat=75) so they can be compared with xtr/ytr.
lb <- cartesian_to_geo(xbj*f,ybj*f,lonm,70)
xybj75 <- geo_to_cartesian(lb[,1],lb[,2],lonm,latm)
xbj75 <- xybj75[,1]
ybj75 <- xybj75[,2]
nbj75 <- length(xbj75)
dbj75 <- rep(400,nbj75)
jbj <- rep(0,nbj75)
for (j in 1:nbj75){
  dj = (xtr-xbj75[j])^2 + (ytr-ybj75[j])^2
  jbj[j] = which(dj==min(dj))
}
xtr[jbj] = xbj75
ytr[jbj] = ybj75
dtr[jbj] = 400

# Assign point-type codes: 1=acoustic turning point, 2–4=trawl types
trtype <- rep(1,ntr)            # 1) acoustic turning point
trtype[jtrin] <- 2              # 2) inlier trawl Egga
trtype[jtrout] <-3              # 3) outlier trawl Egga
trtype[jbj] = 4                 # 4) trawl Bjørnøyrenna
trtype[1] = 0
trtype[ntr] = 0
j0 <- which(trtype == 0)        # 0)  Tromsø
j1 <- which(trtype == 1)
j2 <- which(trtype == 2)
j3 <- which(trtype == 3)
j4 <- which(trtype == 4)

# --- CHECK 5: point-type classification ---
stopifnot(
  "trtype values must be in 0:4"                      = all(trtype %in% 0:4),
  "must be exactly 2 Tromsø waypoints"                = length(j0) == 2,
  "inlier + outlier trawls must equal ntrawl"         = length(j2) + length(j3) == ntrawl,
  "Bjørnøyrenna trawl count must equal ntrawlbj"      = length(j4) == ntrawlbj,
  "point-type groups must not overlap"                = length(unique(c(j0,j1,j2,j3,j4))) == ntr
)
cat(sprintf("[CHECK 5] Classification OK — %d turning pts, %d inlier trawls, %d outlier trawls, %d Bjrenna trawls\n",
            length(j1), length(j2), length(j3), length(j4)))

plot(xtr,ytr,xlab = "x", ylab = "y",main=("Full turning point route (Cartesian coordinates)"),cex.main=1)
lines(xtr,ytr)
points(xtr[j2],ytr[j2],pch=16,col = 'red')
points(xtr[j3],ytr[j3],pch=16,col = 'blue')
points(xtr[j4],ytr[j4],pch=16,col = 'magenta')

lbtr <- cartesian_to_geo(xtr,ytr,lonm,latm)
ltr <- lbtr[,1]                   # longitude (°E) for full round-trip route
btr <- lbtr[,2]                   # latitude (°N); point types in trtype vector above

plot(ltr,btr,xlab = "longitude", ylab = "Latitude",main=("Full turning point route (geographical coordinates)"),cex.main=1)
lines(ltr,btr)
points(ltr[j2],btr[j2],pch=16,col = 'red')
points(ltr[j3],btr[j3],pch=16,col = 'blue')
points(ltr[j4],btr[j4],pch=16,col = 'magenta')

op <- here::here('output')
write.csv(lbdsind,  file.path(op,'lbdsind.csv'))
write.csv(lon,      file.path(op,'lon.csv'))
write.csv(lat,      file.path(op,'lat.csv'))
write.csv(x,        file.path(op,'x.csv'))
write.csv(y,        file.path(op,'y.csv'))
write.csv(londeg,   file.path(op,'londeg.csv'))
write.csv(lonmin,   file.path(op,'lonmin.csv'))
write.csv(latdeg,   file.path(op,'latdeg.csv'))
write.csv(latmin,   file.path(op,'latmin.csv'))
write.csv(depth,      file.path(op,'depth.csv'))
write.csv(xyl,      file.path(op,'xyl.csv'))
write.csv(xtrawlout,file.path(op,'xtrawlout.csv'))
write.csv(ytrawlout,file.path(op,'ytrawlout.csv'))
write.csv(dtrawlout,file.path(op,'dtrawlout.csv'))
write.csv(xcross,   file.path(op,'xcross.csv'))
write.csv(ycross,   file.path(op,'ycross.csv'))
write.csv(ltr,      file.path(op,'ltr.csv'))
write.csv(btr,      file.path(op,'btr.csv'))
write.csv(j0,       file.path(op,'j0.csv'))
write.csv(j1,       file.path(op,'j1.csv'))
write.csv(j2,       file.path(op,'j2.csv'))
write.csv(j3,       file.path(op,'j3.csv'))
write.csv(j4,       file.path(op,'j4.csv'))

saveRDS(zigzagout,file=here::here('output','zigzagout.RData'))
saveRDS(strata,   file=here::here('output','strata.RData'))

enrunoutput <- list("x"=x,"y"=y,"tabdatax"=tabdatax,
"trtype"=trtype,"j0"=j0,"j1"=j1,"j2"=j2,"j3"=j3,"j4"=j4,"xytrawl"=xytrawl,
"xydtrawl"=xydtrawl,"lbdsind"=lbdsind,"xtr"=xtr,"ytr"=ytr,"dtr"=dtr,
"zigzagout"=zigzagout)


# Compute cumulative distances and times for the full route.
# Each trawl haul adds 1.5 hours; sailing time = distance / vel.
ntr <- length(ltr)
jtr <- union(j2,union(j3,j4))       # all trawl station indices (Egga + Bjørnøyrenna)
trawl <- rep(0,ntr)
trawl[jtr] <- 1
xy <- geo_to_cartesian(ltr,btr,lonm,latm)
x <- xy[,1]
y <- xy[,2]
dist <- sqrt(diff(x)^2+diff(y)^2)
dist <- c(0,dist)
distcum <- cumsum(dist)             # cumulative distance from Tromsø (nmi)
trawlcum <- cumsum(trawl)           # cumulative trawl count
trawlhrcum <- trawlcum*1.5          # cumulative trawl time (hr), 1.5 hr/haul
hrcum <- distcum/vel + trawlcum*1.5 # total cumulative time (hr)
achrcum <- hrcum - trawlhrcum       # acoustic-only cumulative time (hr)
hrj  <- diff(hrcum)                 # time increment per segment (hr)
hrj <- c(0,hrj)
distj <- diff(distcum)              # distance increment per segment (nmi)
distj <- c(0,distj)

# Per-zone time breakdown
soner <- c('Tromsø-lat 68','lat 68-70_5','lat 70_5-73_5','lat 73_5-76','lat 76-80','lat 80 - Bjrenna','Bjrenna','Bjrenna-Tromsø')
hr <- c('hr','hr','hr','hr','hr','hr','hr','hr')
tid1 <- hrcum[2] - hrcum[1]
tid705 <- hrcum[min(which(btr >= 70.5))]
tid735 <- hrcum[min(which(btr >= 73.5))]
tid76 <- hrcum[min(which(btr >= 76))]
ind80 <- max(which(seq_len(ntr) < min(j4) & ltr < 15))
tid80 <- hrcum[ind80]
tid2 <- tid705 - tid1
tid3 <- tid735 - tid705
tid4 <- tid76 - tid735
tid5 <- tid80 - tid76
tid80_bjrenna <- hrcum[ind80+1] - hrcum[ind80]
tid6 <- tid80_bjrenna
tidbjrenna <- hrcum[ntr-1] - hrcum[ind80+1]
tidbjrenna_tromso <- hrcum[ntr] - hrcum[ntr-1]
tid7 <- tidbjrenna
tid8 <- tidbjrenna_tromso
zone_times <- data.frame(soner,c(tid1,tid2,tid3,tid4,tid5,tid6,tid7,tid8),hr)
save(zone_times,file=here::here('output','zone_times.RData'))

# Round output for readability in the captain's table
lat <- round(btr*1000)/1000
lon <- round(ltr*1000)/1000
distcum <- round(distcum*10)/10
distj <- round(distj*10)/10
hrcum <- round(hrcum*10)/10
hrj <- round(hrj*10)/10

depth <- read.csv(here::here('output','depth.csv'))
depth <- depth[,2]

route_table <- data.frame(lat,lon,depth,trawl,distj,distcum,hrj,hrcum,trawlcum,achrcum,trawlhrcum)

save(route_table,file=here::here('output','route_table.RData'))
write.csv(route_table,here::here('output','route_table.csv'))

#print(cbind(ltr,btr,dtr,trtype))
#print(route_table)
print(zone_times)
cat(sprintf("Total survey duration: %.2f days\n", round(tid*100)/100))

print('INPUT:')
print(hauls_per_stratum)
print(c(dsnm,dypmax,smode))
print(c(dyext,ntrawlbj,inputout$tidbjrenna))

return(enrunoutput)
}
