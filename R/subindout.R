subindout <- function(xyl,xtrawl,ytrawl,xtrawlout,ytrawlout,dtrawlout,tabdata,q,xtromso,ytromso,zigzagout){
# Inserts detours to "outlier" trawl stations into the main sailing route.
# Outlier stations are those that lie away from the acoustic transects and must
# be visited via a short side-trip. For each outlier the function finds the
# nearest point on the route — either a new perpendicular crossing point
# (indcrossmode=1) or an existing turning point (indcrossmode=2) — then
# splices an out-and-back detour into xyl and rebuilds the full tabdatax.
#
# INPUT
#   xyl         : n×3 matrix; main route waypoints (x, y nmi, band label)
#   xtrawl, ytrawl     : vectors; all in-track trawl station coordinates (nmi)
#   xtrawlout, ytrawlout : vectors; outlier trawl station coordinates (nmi)
#   dtrawlout   : vector; depths (m) of outlier trawl stations
#   tabdata     : list; current route table (lon, lat, dyp, trawlstring, xyl, etc.)
#   q           : matrix; random acoustic turning points (xyrnd across all bands)
#   xtromso, ytromso : scalars; Tromsø port coordinates (nmi)
#   zigzagout   : list from zigzagbatchrevx()
#
# OUTPUT (list)
#   indcross     : insertion indices into xyl (one per outlier)
#   indcrossmode : 1 = new perpendicular crossing point; 2 = existing turning point
#   xcross, ycross : coordinates of the insertion points (nmi)
#   tabdatax     : updated route table with detours spliced in
#   xyl          : updated waypoint matrix
#   dyp          : updated depth vector

load(here::here('data', 'xylonlattromso.RData'))
tabdatax<-c()
lontromso<-xylonlattromso$lontromso
lattromso<-xylonlattromso$lattromso
lonm <- 15
latm <- 75
xyl <- tabdata$xyl
lo <- tabdata$lon[seq(2,(length(tabdata$lon)-1))]
la <- tabdata$lat[seq(2,(length(tabdata$lat)-1))]
dd <- tabdata$dyp[seq(2,(length(tabdata$dyp)-1))]

strbottomtrawl <- 'bottom trawl '
strturningpoint <- 'turning point'
s <- tabdata$trawlstring[seq(2,length(tabdata$trawlstring)-1)]
stromso <- tabdata$trawlstring[1]

x <- xyl[,1]
y <- xyl[,2]
x0 <- xtrawlout
y0 <- ytrawlout
d0 <- dtrawlout
n0 <- length(x0)

indcross <- rep(0,n0)
indcrossmode <- rep(1,n0)
indold1 <- rep(0,n0)
indold2 <- rep(0,n0)
xcross <- rep(0,n0)
ycross <- rep(0,n0)

# Line parameters for each route segment: y = axyl + bxyl*x
bxyl <- diff(y)/diff(x)
axyl <- y[1:(length(y)-1)]-bxyl*x[1:(length(x)-1)]

for (j in 1:n0){
  dmin <- 1e6
  x0j <- x0[j]
  y0j <- y0[j]
  # Perpendicular foot from outlier (x0j,y0j) onto each segment line
  t <- (bxyl*y0j - (1 + bxyl^2)*x[1:(length(x)-1)]+x0j - axyl*bxyl)/(1 + bxyl^2)
  xc <- x[1:(length(x)-1)]+t
  yc <- (axyl+bxyl*x[1:(length(x)-1)])+bxyl*t
  # jneg: foot lies between the two segment endpoints (sign of both projections negative)
  jxsign = (xc-x[1:(length(x)-1)])*(xc-x[seq(2,length(x))]);
  jysign = (yc-y[1:(length(y)-1)])*(yc-y[seq(2,length(y))]);
  jneg <- which(jxsign<0 & jysign<0)
  if (length(jneg) > 0){
    d <- sqrt((x0j-xc[jneg])^2+(y0j-yc[jneg])^2)
    jmin <- which(d == min(d))
    dmin <- d[jmin]
    xcj <- xc[jneg[jmin]]
    ycj <- yc[jneg[jmin]]
    indj <- jneg[jmin]
    indmodej <- 1
  }
  # Fallback: snap to the nearest existing turning point if closer than any foot
  dturn <- sqrt((x0j-x)^2 + (y0j-y)^2)
  jdturnmin <- which(dturn == min(dturn))
  jdturnmin <- jdturnmin[1]
  dturnmin <- dturn[jdturnmin]
  if (dturnmin < dmin){
    xcj <- x[jdturnmin]
    ycj <- y[jdturnmin]
      indj <- jdturnmin
      indmodej <- 2
  }
  indcross[j] <- indj
  indcrossmode[j] <- indmodej
  xcross[j] <- xcj
  ycross[j] <- ycj
  indold2[j] <- indcross[j] + 1 - indcrossmode[j]
  indold1[j] <- indcross[j] + 1
}

# Sort outliers by their insertion position so splicing is order-consistent
n <- dim(xyl)[1]
aabb <- sort(indcross,index.return=T)
aa<-aabb$x
bb<-aabb$ix
xc <- xcross[bb]
yc <- ycross[bb]
xt <- x0[bb]
yt <- y0[bb]
dt <- d0[bb]
jc <- indcross[bb]
jcmode <- indcrossmode[bb]
jo1 <- c(1, indold1[bb])
jo2 <- c(indold2[bb], n)

xylold<-vector(mode='list',length=n0+1)
dold<-vector(mode='list',length=n0+1)
sold<-vector(mode='list',length=n0+1)
xylnew<-vector(mode='list',length=n0+1) 
snew<-vector(mode='list',length=n0+1)
dnew<-vector(mode='list',length=n0+1)

for (j in 1:n0){
  xylold[[j]]$xyl <- xyl[seq(jo1[j],jo2[j]),]
  dold[[j]]$d <- dd[seq(jo1[j],jo2[j])]
  sold[[j]]$s <- s[seq(jo1[j],jo2[j])]
    
  xylnew[[j]]$xyl <- cbind(rbind(xc[j], xt[j], xc[j]), rbind(yc[j], yt[j],yc[j]), as.matrix(rep(0,3),nrow=1))
  snew[[j]]$s <- rbind(strturningpoint, strbottomtrawl, strturningpoint)
  dnew[[j]]$d <- rbind(0, dt[j], 0)
}
xylold[[n0+1]]$xyl <- xyl[seq(jo1[n0+1],jo2[n0+1]),]
dold[[n0+1]]$d <- dd[seq(jo1[n0+1],jo2[n0+1])]
sold[[n0+1]]$s <- s[seq(jo1[n0+1],jo2[n0+1])]

xyl <- c()
dyp <- c()
str <- c()

for (j in 1:n0){
  xyl <- rbind(xyl, xylold[[j]]$xyl, xylnew[[j]]$xyl)
  dyp <- c(dyp, dold[[j]]$d, dnew[[j]]$d)
  str <- c(str, sold[[j]]$s, snew[[j]]$s)
}
xyl <- rbind(xyl, xylold[[n0+1]]$xyl)
dyp <- c(dyp, dold[[n0+1]]$d)
str <- c(str, sold[[n0+1]]$s)

lonlat<- xy2lb(xyl[,1],xyl[,2],lonm,latm)
l<-lonlat[,1]
b<-lonlat[,2]
ldeg <- floor(l)
bdeg <- floor(b)
lmin <- (l-ldeg)*60
bmin <- (b-bdeg)*60

z <- zigzagout

# Re-index random acoustic turning points to their new positions in the
# updated xyl (after detour splicing may have shifted indices).
dimq <- dim(q)
lenq <- dimq[1]

nq <- lenq# q = xyrnd68_76
indrndx <- rep(0,nq)
drndx <- rep(1,nq)

for (j in 1:nq) {
  dj <- sqrt((x - q[j,1])^2 + (y - q[j,2])^2)
  k <- which.min(dj)
  if (min(dj[k[1]]) < 1e-10){
    indrndx[j] <- k[1]
    drndx[j] <- dj[k[1]]
  }
}
indrndx <- sort(indrndx)

indrndx <- indrndx[which(indrndx > 0)]

# Re-index in-track trawl stations to their new positions in the updated xyl.
ntrawl <- length(xtrawl)
indtrawlx <- rep(0,ntrawl)
dtrawlx <- rep(1,ntrawl)

for (j in 1:ntrawl){
  dj <- sqrt((x - xtrawl[j])^2 + (y - ytrawl[j])^2)
  k <- which(dj==min(dj))
  if (min(dj) < 1e-10){
    indtrawlx[j] <- k[1]
    dtrawlx[j] <- dj[k[1]]
  }
}
indtrawlx <- sort(indtrawlx)

# Turning point indices = all xyl rows that are neither acoustic random points
# nor trawl stations (complement of their union).
n <- length(x)

indturnx<-setdiff(union(1:n,union(indrndx, indtrawlx)),intersect(1:n,union(indrndx, indtrawlx)))
indturnx <- indturnx[seq(2:(length(indturnx)-1))]

# Build updated tabdatax: Tromsø prepended/appended, all indices updated.

tabdatax$lon <- c(lontromso, l, lontromso)
tabdatax$lat <- c(lattromso, b, lattromso)
tabdatax$x <- c(xtromso, xyl[,1],xtromso)
tabdatax$y <- c(ytromso, xyl[,2],ytromso)
tabdatax$londeg <- floor(tabdatax$lon)
tabdatax$lonmin <- (tabdatax$lon - tabdatax$londeg)*60
tabdatax$latdeg <- floor(tabdatax$lat)
tabdatax$latmin <- (tabdatax$lat - tabdatax$latdeg)*60
tabdatax$dyp <- c(0, dyp, 0)
tabdatax$trawlstring <- rbind(stromso,str,stromso)
tabdatax$xyl <- xyl
tabdatax$indrndx <- indrndx
tabdatax$indtrawlx <- indtrawlx
tabdatax$indturnx <- indturnx

out <- list("indcross"=indcross, "indcrossmode"=indcrossmode, "xcross"=xcross,"ycross"=ycross, "tabdatax"=tabdatax,"xyl"=xyl,"dyp"=dyp)
return(out)
}
