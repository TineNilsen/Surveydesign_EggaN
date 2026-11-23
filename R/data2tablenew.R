data2tablenew <- function(xyl,vel,tidbj,ntrawlbj,printmode,bottmode,zigzagout){
# Builds the captain-friendly waypoint table for the full EggaNord survey,
# including Tromsø departure/arrival and the Bjørnøyrenna leg. The function:
#   1. Classifies Egga trawl stations as inliers (on acoustic transects) or
#      outliers (off transects). Outliers get side-trip detours via subindout().
#   2. Generates the Bjørnøyrenna zigzag + trawl positions via zigzagrectxrev().
#   3. Assembles the full chronological route with lon/lat, depth, and
#      point-type strings ("turning point", "bottom trawl", "random point").
#
# INPUT
#   xyl       : n×3 matrix; Egga route waypoints (x nmi, y nmi, band 1–4)
#   vel       : ship speed (knots)
#   tidbj     : available acoustic survey time in Bjørnøyrenna (hours)
#   ntrawlbj  : number of bottom trawl hauls in Bjørnøyrenna
#   printmode : 0 = silent; 1 = print route table
#   bottmode  : 1 = fixed trawl count; 2 = equal coverage (passed to zigzagrectxrev)
#   zigzagout : list from zigzagbatchrevx()
#
# OUTPUT (list)
#   tabdata  : initial route table (without detours)
#   tabdatax : final route table including outlier detours and Bjørnøyrenna;
#              fields: lon, lat, londeg, lonmin, latdeg, latmin, dyp,
#                      trawlstring, pointmode, xyl, indrndx, indlat,
#                      xtrawlout, ytrawlout, dtrawlout, xcross, ycross,
#                      xbott, ybott

load(here::here('output', 'lbdsind.RData'))
load(here::here('output', 'xytrawl.RData'))
load(here::here('data',   'xylonlattromso.RData'))
xtromso<-xylonlattromso$xtromso
ytromso<-xylonlattromso$ytromso
lontromso<-xylonlattromso$lontromso
lattromso<-xylonlattromso$lattromso
load(here::here('data', 'bjrennainput.RData'))
# bjrennainput coordinates are in earth radians (not nmi)
bjrennainput<-bjrenna[[1]]
f <- 6400/1.852

xtrawl <- xytrawl[,1]
ytrawl <- xytrawl[,2]
dtrawl <- lbdsind[,3]# dyp
strbottomtrawl <- 'bottom trawl'

str <- rbind("turning point","bottom trawl","random point")
z <- zigzagout# se zigzagbatchrev
lonm <- 15
latm <- 75

fac <- 6400/1.852
x97 <- xytrawl[,1]   # trawl x (nmi)
y97 <- xytrawl[,2]   # trawl y (nmi)
l97 <- lbdsind[,1]   # trawl longitude (°)
b97 <- lbdsind[,2]   # trawl latitude (°)
d97 <- lbdsind[,3]   # trawl depth (m)

ntrawl <- length(x97)

# UNORDERED INDEX FOR EGGA TRAWLS IN THE SUCCESSIVE TURNING POINT LOCATIONS
indtrawl <- rep(0,ntrawl) # xyl-index for original trawlpositions
ind97 <- lbdsind[,5]      # index to Egga trawl position pool
dyptrawl <- rep(0,ntrawl) 
for (j in 1:ntrawl){
  dj <- sqrt((xyl[,1]-x97[j])^2 + (xyl[,2]-y97[j])^2)
  indj <- which(dj == min(min(dj)))
  indj <- indj[1]
  if (dj[indj] < 1e-6){
    indtrawl[j] <- indj[1]
    dyptrawl[j] <- d97[j]
  }
}

# Identify outlier trawl stations: those whose minimum distance to any xyl
# waypoint is non-zero (they don't coincide with any acoustic turning point).
aabb <- sort(indtrawl,index.return=T)
aa <- aabb$x
bb <- aabb$ix
indpos <- which(indtrawl > 0)
jout <- setdiff(union(1:ntrawl,indpos),intersect(1:ntrawl,indpos))

# OUTLIER ROUTE LOCATIONS, ROUTE INDEXING
l97out <- l97[jout]
b97out <- b97[jout]
d97out <- d97[jout]
xtrawlout <- x97[jout]
ytrawlout <- y97[jout]
dtrawlout <- d97out

# tabdata is important output "list" variable
tabdata<-c()
if (length(jout) > 0){
  tabdata$xtrawlout <- xtrawlout
  tabdata$ytrawlout <- ytrawlout    
  tabdata$dtrawlout <- dtrawlout
}

# ROUTE INDEXING
indtrawl <- indtrawl[indpos]
dyptrawl <- dyptrawl[indpos]
nxyl <- dim(xyl)[1]
indxyl <- rep(0,nxyl)
indxyl[indtrawl] <- 1
indtur<-which(indxyl==0)
indtr<-which(indxyl==1)
trawlstring <- c()
trawlstring[indtur] <- str[1]
trawlstring[indtr] <- str[2]

trawlstring <- c('Tromso',trawlstring,'Tromso')

lonlat <- xy2lb(xyl[,1],xyl[,2],lonm,latm)
lon<-lonlat[,1]
lat<-lonlat[,2]
lon <- c(lontromso, lon, lontromso)
lat <- c(lattromso, lat, lattromso)
londeg <- floor(lon)
latdeg <- floor(lat)
lonmin <- (lon-londeg)*60
latmin <- (lat-latdeg)*60
dyp <- rep(0,nxyl)
dyp[indtrawl] <- dyptrawl
dyp <- c(0,dyp,0)

xyrnd68 <- z$xyrnd68
xyrnd705 <- z$xyrnd705
xyrnd735 <- z$xyrnd735
xyrnd76 <- z$xyrnd76
xyrnd68_76 <- rbind(xyrnd68,xyrnd705,xyrnd735,xyrnd76)
j <- as.numeric(is.na(xyrnd68_76[,1]))
k <- which(j == 0)
nk <- length(k)
xyrnd68_76 <- xyrnd68_76[k,]*fac
indrnd <- rep(0,nk)
q <- xyrnd68_76
for (j in 1:nk){
  dj <- sqrt((xyl[,1]-q[j,1])^2 + (xyl[,2]-q[j,2])^2)
  jmin <- which(dj == min(dj))
  jmin <- jmin[1]
  indrnd[j] <- jmin
}
indrnd <- sort(indrnd)

tabdata$lon <- lon
tabdata$lat <- lat
tabdata$londeg <- londeg
tabdata$latdeg <- latdeg
tabdata$lonmin <- lonmin
tabdata$latmin <- latmin
tabdata$dyp <- dyp
tabdata$dyptrawl <- dyptrawl
tabdata$trawlstring <- trawlstring
tabdata$lbdsind <- lbdsind
tabdata$xyl <- xyl
tabdata$lonmlatm <- c(15, 75)
tabdata$dypmax <- c(1200, 1500, 1200, 1200)
tabdata$smode <- c(2, 1, 2, 2)
tabdata$indmod <- c(1, 1, 1, 1)
tabdata$indtrawl <- indtrawl
tabdata$indtrawlpos <- indpos
tabdata$indrnd <- indrnd

tabdatax <- tabdata

if (length(jout) > 0){
  output<-subindout(xyl,xtrawl,ytrawl,xtrawlout,ytrawlout,dtrawlout,tabdata,q,xtromso,ytromso,zigzagout)
  indout=output$indcross
  indoutmode=output$indcrossmode
  xcross=output$xcross
  ycross=output$ycross
  tabdatax=output$tabdatax
  xyl=tabdatax$xyl
  dyp=tabdatax$dyp
  trawlstring<-tabdatax$trawlstring
  
  xylnew <- rbind(rep(0,3), xyl, rep(0,3))
  nc <- length(xcross)


  if (nc > 0){
    for (j in 1:nc){
      j1 <- which(abs(xylnew[,1]-xcross[j]) + abs(xylnew[,2]-ycross[j])<1e-6)
      if (length(j1) > 0){
        j2 <- which(abs(xtrawl-xylnew[j1[1],1]) + abs(ytrawl-xylnew[j1[1],2])<1e-6)
        if (length(j2) > 0){
          dypj <- dtrawl[j2]
          dyp[j1] <- dypj
          trawlstring[j1[1]] <- strbottomtrawl
        }
      }
    }
  }
  tabdatax$indout <- indout
  tabdatax$indoutmode <- indoutmode
  tabdatax$xtrawlout <- xtrawlout
  tabdatax$ytrawlout <- ytrawlout
  tabdatax$dtrawlout <- dtrawlout
  tabdatax$xcross <- xcross
  tabdatax$ycross <- ycross
}

# --- Bjørnøyrenna leg ---
# Generate zigzag transect and trawl positions for the Bear Island Trench area.
xpoly <- bjrennainput$xpoly
ypoly <- bjrennainput$ypoly
upoly <- bjrennainput$upoly
vpoly <- bjrennainput$vpoly
urect <- bjrennainput$urect
vrect <- bjrennainput$vrect
x0bj <- bjrennainput$x0
y0bj <- bjrennainput$y0
tet <- bjrennainput$tet
vel <- bjrennainput$vel
ifig <- 12

bottmode <- 1
f <- 6400/1.852
output<-zigzagrectxrev(xpoly,ypoly,upoly,vpoly,urect,vrect,x0bj,y0bj,tet,vel,tidbj,ifig,ntrawlbj,bottmode,0)
xbott<-output$xbott
ybott<-output$ybott
xzb<-output$xzb
yzb<-output$yzb
indbott<-output$indbott

nbj <- length(xzb)
indbj <- rep(0,nbj)
indbj[indbott] <- 2
indbj[setdiff(union(1:nbj,indbott),intersect(1:nbj,indbott))] <- 1
str1 <- 'turning point'
str2 <- 'bottom trawl'
bjstring <- c()
bjstring[indbj==1]<-str1
bjstring[indbj==2]<-str2

# Bjørnøyrenna coords are computed at the local tangent point (lon=15, lat=70).
# Re-project to the survey-wide tangent point (lon=15, lat=75) for consistency.
lonlat <- xy2lb(xzb*f,yzb*f,15,70)

lonzb<-lonlat[,1]
latzb<-lonlat[,2]

xy<- lb2xy(lonzb,latzb,15,75)
xzb75<-xy[,1]
yzb75<-xy[,2]

lonzbdeg <- floor(lonzb)
lonzbmin <- (lonzb-lonzbdeg)*60
latzbdeg <- floor(latzb)
latzbmin <- (latzb-latzbdeg)*60
dypbj <- rep(400,nbj)

lon <- tabdatax$lon
lat <- tabdatax$lat
londeg <- tabdatax$londeg
lonmin <- tabdatax$lonmin
latdeg <- tabdatax$latdeg
latmin <- tabdatax$latmin
dyp <- tabdatax$dyp
xyl <- tabdatax$xyl

lon = c(lon[1:(length(lon)-1)],lonzb,lon[length(lon)])

lat = c(lat[1:(length(lat)-1)],latzb, lat[length(lat)])
londeg = c(londeg[1:(length(londeg)-1)],lonzbdeg, londeg[length(londeg)])
lonmin = c(lonmin[1:(length(lonmin)-1)],lonzbmin,lonmin[length(lonmin)])
latdeg = c(latdeg[1:(length(latdeg)-1)],latzbdeg,latdeg[length(latdeg)])
latmin = c(latmin[1:(length(latmin)-1)],latzbmin,latmin[length(latmin)])
dyp = c(dyp[1:(length(dyp)-1)],dypbj,dyp[length(dyp)])
trawlstring = c(trawlstring[1:(length(trawlstring)-1)],bjstring,trawlstring[1])
xyl = rbind(xyl,cbind(xzb75, yzb75, dypbj))
n <- length(dyp)
pointmode <- rep(0,n)
indrndx <- tabdatax$indrndx
nindnrndx <- length(indrndx)
trawlstring[indrndx] <- "random point"

pointmode[which(trawlstring == "random point")] <- 3
pointmode[which(trawlstring == "bottom trawl")] <- 2
pointmode[which(trawlstring == "turning point")] <- 1

tabdatax$lon = lon
tabdatax$lat = lat
tabdatax$londeg = londeg
tabdatax$lonmin = lonmin
tabdatax$latdeg = latdeg
tabdatax$latmin = latmin
tabdatax$dyp = dyp
tabdatax$trawlstring = trawlstring
tabdatax$pointmode = pointmode
tabdatax$xyl = xyl
tabdatax$indrndx = indrndx
tabdatax$indlat = rbind(0,xyl[,3],0)
indlat <- tabdatax$indlat
tabdatax$xbott = xbott
tabdatax$ybott = ybott

output<-list("tabdata"=tabdata,"tabdatax"=tabdatax)
return(output)
}

