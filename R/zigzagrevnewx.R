zigzagrevnewx <- function(lat1,lat2,dsnm,dypmax,dyext,smode){
# Calculates random zigzag for turning points at 400m and 1200m contour

#   INPUT
#   lat1 = minimum latitude in degrees
#   lat2 = maximum latitude in degrees
#   dsnm = distance in nm between succeeding ref.points
#       along smoothed 700m transect as reference fors
#       calculation of zigzag turning points
#   dypmax = smoothed depth contour for western constraint
#   dyext = extension of 700m curve, def. .035 jordradier
#   smode = 1) linear, 2) curved for smoothed 700m head cuve

#   OUTPUT
#   (xc,yc) = equidistant ref.points along 700m contour
#   (xcr-xcl,ycr-ycl) = lines perpendicular to (xc,yc),
#           crosspoints with 400m and 1200m define zigzag turning points
#   (xzl,yzl) = one of two clean zigzag transects
#   (xzr,yzr) = two of two claen zigzag transects
#   (xstrat,ystrat) = acoustic strata boundary points
#       constrained by 400m, 1200m, lat1 and lat2
#   (xacstrat(j).xs, yacstrat(j).ys) = substratum between
#       succeeding zigzag turning points
#   xyedge = (x,y) coordinates for N-S E-W edges (400,1200,lat1,lat2)
#   xyls = (x,y) coordinates for south starting point, l-transect
#   xyln = (x,y) coordinates for nort ending point, l-transect
#   xyrs = (x,y) coordinates for south starting point, r-transect
#   xyrn = (x,y) coordinates for nort ending point, r-transect

subxsys <- function(xcl,ycl,xcr,ycr,x4,y4,x12,y12,x15,y15,lat1,lat2,f,lonm,latm,dypmax,jstrat){
# calculates (x,y) polygon defining each substrata in Egga area between lat1 and lat2

loncllatcl <- xy2lb(xcl*f,ycl*f,lonm,latm)
loncrlatcr <- xy2lb(xcr*f,ycr*f,lonm,latm)
loncl <- loncllatcl[,1]
latcl <- loncllatcl[,2]
loncr <- loncrlatcr[,1]
latcr <- loncrlatcr[,2]
    
x4 <- as.matrix(x4)
y4 <- as.matrix(y4)
x12 <- as.matrix(x12)
y12 <- as.matrix(y12)
x15 <- as.matrix(x15)
y15 <- as.matrix(y15)
    
    
if (dypmax == 1500){
  x12 <- x15
  y12 <- y15
}
    
y1 <- lat1
y2 <- lat2
xj <- c(xcl[jstrat], xcr[jstrat], xcr[jstrat+1], xcl[jstrat+1])
yj <- c(ycl[jstrat], ycr[jstrat], ycr[jstrat+1], ycl[jstrat+1])
swx <- xj[1]
sex <- xj[2]
nex <- xj[3]
nwx <- xj[4]
swy <- yj[1]
sey <- yj[2]
ney <- yj[3]
nwy <- yj[4]
lon4lat4 <- xy2lb(x4*f,y4*f,lonm,latm)
lon4 <- lon4lat4[,1]
lat4 <- lon4lat4[,2]
lon12lat12 <- xy2lb(x12*f,y12*f,lonm,latm)
lon12 <- lon12lat12[,1]
lat12 <- lon12lat12[,2]
lon15lat15 <- xy2lb(x15*f,y15*f,lonm,latm)
lon15 <- lon15lat15[,1]
lat15 <- lon15lat15[,2]
    
x4 <- as.matrix(x4)
y4 <- as.matrix(y4)
x12 <- as.matrix(x12)
y12 <- as.matrix(y12)
x15 <- as.matrix(x15)
y15 <- as.matrix(y15)
    
lonjlatj <- xy2lb(xj*f,yj*f,lonm,latm)
lonj <- lonjlatj[,1]
latj <- lonjlatj[,2]
swlswb <- xy2lb(swx*f,swy*f,lonm,latm)
swl <- swlswb[,1]
swb <- swlswb[,2]
selseb <- xy2lb(sex*f,sey*f,lonm,latm)
sel <- selseb[,1]
seb <- selseb[,2]
nelneb <- xy2lb(nex*f,ney*f,lonm,latm)
nel <- nelneb[,1]
neb <- nelneb[,2]
nwlnwb <- xy2lb(nwx*f,nwy*f,lonm,latm)
nwl <- nwlnwb[,1]
nwb <- nwlnwb[,2]

xj <- lonj
yj <- latj
swx <- swl
sex <- sel
nex <- nel
nwx <- nwl
swy <- swb
sey <- seb
ney <- neb
nwy <- nwb

x4 <- lon4
y4 <- lat4
x12 <- lon12
y12 <- lat12
x15 <- lon15
y15 <- lat15

if (dypmax == 1500){
  x12 <- x15
  y12 <- y15
}

x4 <- as.matrix(x4)
y4 <- as.matrix(y4)
x12 <- as.matrix(x12)
y12 <- as.matrix(y12)
x15 <- as.matrix(x15)
y15 <- as.matrix(y15)

upmode <- 2
if (min(yj) < y1 & max(yj) > y1){ 
  upmode <- 0 
}
if (max(yj) > y2 & min(yj) < y2){
  upmode <- 1 
}
if (max(yj)<y1 | min(yj)>y2 ){
  upmode <- 9  
}
subrndlr <- c(-1,-1)
#upmode
if (upmode == 0){
  nj <- length(which(yj > y1))
  if (nj == 1)
    {
    indj <- which(yj > y1)
    if (indj == 3){
      # rndsub = 1) if zigleft, 0) if sigright
      subrndlr <- c(1,0)
      bnenw <- diff(yj[3:4])/diff(xj[3:4])
      anenw <- yj[3] - bnenw*xj[3]
      xj1 <- (y1-anenw)/bnenw
      yj1 <- y1
      j4 <- which(y4 > y1 & y4 < yj[3])
      k <- min(which(y4 > y1))     
      if (length(j4) > 0){
        k <- j4[1]
      }
      b4 <- (y4[k]-y4[k-1])/(x4[k]-x4[k-1])
      a4 <- y4[k] - b4*x4[k]
      xj2 <- (y1 - a4)/b4
      yj2 <- y1
      xj3 <- xj[3]
      yj3 <- yj[3]
      xsub <- c(xj1, xj2, x4[j4], xj3)
      ysub <- c(yj1, yj2, y4[j4], yj3)
    }
    if (indj == 4){
      subrndlr <- c(0,1)
      j12 <- which(y12 > y1 & y12 < yj[4])
      k <- min(which(y12 > y1))
      if (length(j12) > 0){
        k <- j12[1]
      }
      b12 <- (y12[k]-y12[k-1])/(x12[k]-x12[k-1])
      a12 <- y12[k] - b12*x12[k]
      xj1 <- (y1 - a12)/b12
      yj1 <- y1
      bnenw <- diff(yj[3:4])/diff(xj[3:4])
      anenw <- yj[3] - bnenw*xj[3]
      xj2 <- (y1-anenw)/bnenw
      yj2 <- y1
      xj3 <- xj[4]
      yj3 <- yj[4]
      xsub <- c(xj1, xj2, xj3, rev(x12[j12]))
      ysub <- c(yj1, yj2, yj3, rev(y12[j12]))
    }
  }
  if (nj == 2 & sey < y1 & ney < y1){ # ?? j = ?'                                                   
    xj1 <- xj[1]
    yj1 <- yj[1]
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj2 <- (y1-aswse)/bswse
    yj2 <- y1
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj3 <- (y1-anenw)/bnenw
    yj3 <- y1
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- which(y12 < y1 & y12 < y4[j])
    xsub <- c(xj1, xj2, xj3, xj4)
    ysub <- c(yj1, yj2, yj3, yj4)
    if (length(j12) > 0){ 
      xsub <- c(xsub, rev(x12[j12]))
      ysub <- c(ysub, rev(y12[j12]))
    }
  }
  if (nj == 2 & nwy < y1 & swy < y1){
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj1 <- (y1-anenw)/bnenw
    yj1 <- y1
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj2 <- (y1-aswse)/bswse
    yj2 <- y1
    xj3 <- xj[2]
    yj3 <- yj[2]
    xj4 <- xj[3]
    yj4 <- yj[3]
    j4 <- which(y4 > yj[2] & y4 < yj[3])
    xsub <- c(xj1, xj2, xj3, x4[j4], xj4)
    ysub <- c(yj1, yj2, yj3, y4[j4], yj4)
  }
  if (nj == 2 & swy < y1 & sey < y1){
    j12 <- which(y12 > y1 & y12 < yj[4])
    k <- min(which(y12>y1))
    if (length(j12) > 0){
      k <- j12[1]
    }        #        k <- j12(1);
    b12 <- (y12[k]-y12[k-1])/(x12[k]-x12[k-1])
    a12 <- y12[k] - b12*x12[k]
    xj1 <- (y1-a12)/b12
    yj1 <- y1
    j4 <- which(y4>y1 & y4 < yj[3])
    k <- min(which(y4 > y1))
    if (length(j4) > 0){
      k <- j4[1]
    }
    b4 <- (y4[k]-y4[k-1])/(x4[k]-x4[k-1])
    a4 <- y4[k] - b4*x4[k]
    xj2 <- (y1-a4)/b4
    yj2 <- y1
    xj3 <- xj[3]
    yj3 <- yj[3]
    xj4 <- xj[4]
    yj4 <- yj[4]
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, rev(x12[j12]))
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, rev(y12[j12]))
  }
  if (nj == 3 & sey < y1){
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj1 <- (y1-aswse)/bswse
    yj1 <- y1
    j4 <- which(y4>y1 & y4<yj[3])
    k <- min(which(y4>y1))
    if (length(k) > 0){
      k <- k[1]
    }
    b4 <- (y4[k]-y4[k-1])/(x4[k]-x4[k-1])
    a4 <- y4[k] - b4*x4[k]
    xj2 <- (y1 - a4)/b4
    yj2 <- y1        
    xj3 <- xj[3]
    yj3 <- yj[3]
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- which(y12>yj[1] & y12<yj[4])
    xj5 <- xj[1]
    yj5 <- yj[1]
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, rev(x12[j12]), xj5)
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, rev(y12[j12]), yj5)
  }
  if (nj == 3 & swy < y1){
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj1 <- (y1-aswse)/bswse
    yj1 <- y1
    xj2 <- xj[2]
    yj2 <- yj[2]
    j4 <- which(y4>yj[2] & y4<yj[3])
    k <- min(which(y4 > yj[2]))
    if (length(j4) > 0){
      k <- j4[1]
    }
    xj3 <- xj[3]
    yj3 <- yj[3]
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- which(y12>y1 & y12<yj[4])
    k <- min(which(y12 > y1))
    if (length(j12) > 0){
      k <- j12[1]
    }
    b12 <- (y12[k]-y12[k-1])/(x12[k]-x12[k-1])
    a12 <- y12[k] - b12*x12[k]
    xj5 <- (y1 - a12)/b12
    yj5 <- y1
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, rev(x12[j12]), xj5)
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, rev(y12[j12]), yj5)        
  }
}
    
if (upmode == 1){
  nj <- length(which(yj < y2))
  if (nj == 1){
    indj <- which(yj < y2)
    if (indj == 1){
      subrndlr <- c(0,1)
      xj1 <- xj[1]
      yj1 <- yj[1]
      bswse <- (swy-sey)/(swx-sex)
      aswse <- swy - bswse*swx
      xj2 <- (y2-aswse)/bswse
      yj2 <- y2
      j12 <- which(y12>yj[1] & y12<y2)
      k <- max(which(y12 < y2))
      if (length(j12) > 0){
        k <- j12[length(j12)]
      }
      b12 <- (y12[k+1]-y12[k])/(x12[k+1]-x12[k])
      a12 <- y12[k]-b12*x12[k]
      xj3 <- (y2 - a12)/b12
      yj3 <- y2
      xsub <- c(xj1, xj2, xj3, rev(x12[j12]))
      ysub <- c(yj1, yj2, yj3, rev(y12[j12]))
    }
    if (indj == 2){
      subrndlr <- c(1,0)
      bsesw <- (sey-swy)/(sex-swx)
      asesw <- sey - bsesw*sex
      xj1 <- (y2-asesw)/bsesw
      yj1 <- y2
      xj2 <- xj[2]
      yj2 <- yj[2]
      j4 <- which(y4>yj[2] & y4<y2)
      k <- max(which(y4<y2))
      if (length(j4) > 0){
        k <- j4[length(j4)]  
      }
      b4 <- (y4[k+1]-y4[k])/(x4[k+1]-x4[k])
      a4 <- y4[k] - b4*x4[k]
      xj3 <- (y2-a4)/b4
      yj3 <- y2
      xsub <- c(xj1, xj2, x4[j4], xj3)
      ysub <- c(yj1, yj2, y4[j4], yj3)
    }
  }
  if (nj == 2 & swy < y2 & nwy < y2){
    xj1 <- xj[1]
    yj1 <- yj[1]
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj2 <- (y2-aswse)/bswse
    yj2 <- y2
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj3 <- (y2-anenw)/bnenw
    yj3 <- y2
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- which(y12 > yj[1] & y12 < yj[4])
    xsub <- c(xj1, xj2, xj3, xj4, rev(x12[j12]))
    ysub <- c(yj1, yj2, yj3, yj4, rev(y12[j12]))
  }
  if (nj == 2 & nwy > y2 & swy > y2){
    xj1 <- xj[2]
    yj1 <- yj[2]
    j4 <- which(y4>yj[2] & y4 < yj[3])
    xj2 <- xj[3]
    yj2 <- yj[3]
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj3 <- (y2-anenw)/bnenw
    yj3 <- y2
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj4 <- (y2-aswse)/bswse
    yj4 <- y2
    #xsub <- [swx sexnew nexnew nwx];
    #ysub <- [swy seynew neynew nwy];
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4)
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4)
  }
  if (nj == 2 & swy < y2 & sey < y2){
    xj1 <- xj[1]
    yj1 <- yj[1]
    xj2 <- xj[2]
    yj2 <- yj[2]
    j4 <- which(y4 > yj[2] & y4<y2)
    k <- max(which(y4<y2))
    if (length(j4) > 0){
      k <- j4[length(j4)]
    }
    b4 <- (y4[k+1]-y4[k])/(x4[k+1]-x4[k])
    a4 <- y4[k]-b4*x4[k]
    xj3 <- (y2-a4)/b4
    yj3 <- y2
    j12 <- which(y12 > yj[1] & y12 < y2)
    k <- max(which(y12<y2))
    if (length(j12) > 0){
      k <- j12[length(j12)]
    }            
    b12 <- (y12[k+1]-y12[k])/(x12[k+1]-x12[k])
    a12 <- y12[k]-b12*x12[k]
    xj4 <- (y2-a12)/b12
    yj4 <- y2
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, rev(x12[j12]))
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, rev(y12[j12]))
  }
  if (nj == 3 & ney > y2){
    xj1 <- xj[1]
    yj1 <- yj[1]
    xj2 <- xj[2]
    yj2 <- yj[2]
    j4 <- which(y4>yj[2] & y4<y2)
    k <- max(which(y4<y2))
    if (length(j4)>0){
      k <- j4[length(j4)]
    }
    b4 <- (y4[k+1]-y4[k])/(x4[k+1]-x4[k])
    a4 <- y4[k]-b4*x4[k]
    xj3 <- (y2-a4)/b4
    yj3 <- y2
    bnwne <- (yj[4]-yj[3])/(xj[4]-xj[3])
    anwne <- yj[4] - bnwne*xj[4]
    xj4 <- (y2 - anwne)/bnwne
    yj4 <- y2
    xj5 <- xj[4]
    yj5 <- yj[4]
    j12 <- which(y12>yj[1] & y12 < yj[4])
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, xj5, rev(x12[j12]))
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, yj5, rev(y12[j12]))
  }
  if (nj == 3 & nwy > y2){
    xj1 <- xj[1]
    yj1 <- yj[1]
    xj2 <- xj[2]
    yj2 <- yj[2]
    j4 <- which(y4>yj[2] & y4<yj[3])
    xj3 <- xj[3]
    yj3 <- yj[3]
    bnwne <- (nwy-ney)/(nwx-nex)
    anwne <- nwy - bnwne*nwx
    xj4 <- (y2-anwne)/bnwne
    yj4 <- y2
    bnwsw <- (nwy-swy)/(nwx-swx)
    anwsw <- nwy - bnwsw*nwx
    xj5 <- (y2-anwsw)/bnwsw
    yj5 <- y2
    j12 <- which(y12>yj[1] & y12<y2)
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, xj5, rev(x12[j12]))
    ysub <- c(yj1, yj2, y4[j4], yj3, yj4, yj5, rev(y12[j12]))
  }
}

if (upmode == 2){
  nj <- 4;
  j4 <- which(y4 > yj[2] & y4 < yj[3])
  j12 <- which(y12 > yj[1] & y12<yj[4])
  xsub <- c(swx, sex, x4[j4], nex, nwx, rev(x12[j12]))
  ysub <- c(swy, sey, y4[j4], ney, nwy, rev(y12[j12]))
}
if (upmode == 9) {
  nj <- 0;
  xsub <- c(swx, sex, nex, nwx)
  ysub <- c(swy, sey, ney, nwy)
}

ls <- xsub
bs <- ysub
xs <- ls
ys <- bs
xsys = lb2xy(ls,bs,lonm,latm)
xs <- xsys[,1]
ys <- xsys[,2]
xs <- xs/f
ys <- ys/f
lsbsxsys<-list("ls"=ls,"bs"=bs,"xs"=xs,"ys"=ys,"subrndlr"=subrndlr,"nj"=nj)
return(lsbsxsys)
}
  
subab <- function(x,y,fac){
# calculates mean weigted slope for a line perpendicular to a point
# on a line between two sampling points
blow <- (y[2] - y[1])/(x[2] - x[1])
blow <- blow + (y[3]-y[2])/(x[3]-x[2])
blow <- blow/2
bhigh<-(y[4]-y[3])/(x[4]-x[3])
bhigh<-bhigh + (y[3]-y[2])/(x[3]-x[2])
bhigh <- bhigh/2
b <- blow + fac*(bhigh-blow)
b <- -1/b
return(b)
}

subxylat <- function(lat1,lat2,lonm,latm){
# calculates coordinates for latitude curves at lat1 and lat2
# along with regression parameters for lines between succeeding coordinates
li <- seq(0,20,by=0.1)
nli <- length(li)
lonmdeg <- lonm
latmdeg <- latm
faktor <- 6400/1.852
xylat1 <- lb2xy(li,lat1*rep(1,length(li)),lonmdeg,latmdeg)
xylat2 <- lb2xy(li,lat2*rep(1,length(li)),lonmdeg,latmdeg)
xlat1 <- xylat1[,1]/faktor
ylat1 <- xylat1[,2]/faktor
xlat2 <- xylat2[,1]/faktor
ylat2 <- xylat2[,2]/faktor
blat1 <- diff(ylat1)/diff(xlat1)
alat1 <- ylat1[1:(length(ylat1)-1)] - blat1*xlat1[1:(length(xlat1)-1)]
blat2 <- diff(ylat2)/diff(xlat2)
alat2 <- ylat2[1:(length(ylat2)-1)] - blat2*xlat2[1:(length(xlat2)-1)]
return(list(xlat1,ylat1,alat1,blat1,xlat2,ylat2,alat2,blat2))
}

load(here::here('data','uvsmooth.RData')) # smoothed depth contours from etopo2
uvsmooth<-uvsmooth[[1]]

lonm <- 15 # (lonm,latm) is intersection point between hyperplan
latm <- 75 # and globe
f <- 6400/1.852 # convertion factor from nm to earth radius scale
ds <- dsnm/f # convertion from nm to earth radius scale

# coordinates for upper (lat2) and lower (lat1) latitude curves and
# regression coefficients for lines between succsive coordinates
# so = south, no = north, b = slope, a = intersect
multireturn <- subxylat(lat1,lat2,lonm,latm)

xso<-multireturn[[1]]
yso<-multireturn[[2]]
aso<-multireturn[[3]]
bso<-multireturn[[4]]
xno<-multireturn[[5]]
yno<-multireturn[[6]]
ano<-multireturn[[7]]
bno<-multireturn[[8]]
	
# smoothed depth constraints for zigzag
u4sm <- uvsmooth$u4sm# 400m x-values
v4sm <- uvsmooth$v4sm# 400m y-values
j4sm <- uvsmooth$j4sm# 400m-index adapted to 68-80 lat limit
u7sm <- uvsmooth$u7sm# 700m x-values
v7sm <- uvsmooth$v7sm# 700m y-values
j7sm <- uvsmooth$j7sm# 700m-index adapted to 68-80 lat limit
u12sm <- uvsmooth$u12sm# 1200m x-values
v12sm <- uvsmooth$v12sm# 1200m x-values
j12sm <- uvsmooth$j12sm# 1200m-index adapted to 68-80 lat limit
u15sm <- uvsmooth$u15sm# 1500m x-values
v15sm <- uvsmooth$v15sm# 1500m y-values
j15sm <- uvsmooth$j15sm# 1500m-index adapted to 68-80 lat limit

x4 <- u4sm
y4 <- v4sm
x12 <- u12sm
y12 <- v12sm
x15 <- u15sm
y15 <- v15sm

j4sm <- 28:378# adjusted indices to egganor
j7sm <- 24:366# adjusted indices
j12sm <- 57:420# adjusted indices

x4 <- u4sm[j4sm]# adapted 400m x-values
y4 <- v4sm[j4sm]# adapted 400m y-values
x7 <- u7sm[j7sm]# adapted 700m x-values
y7 <- v7sm[j7sm]# adapted 700m y-values
x12 <- u12sm[j12sm]# adapted 1200m x-values
y12 <- v12sm[j12sm]# adapted 1200m y-values
x15 <- u15sm[j15sm]# adapted 1500m x-values
y15 <- v15sm[j15sm]# adapted 1500m y-values

# 2 mai 2025  more detailed 1200 and 1500 (anna)

nmode = 1;
if (nmode > 0){
#lonlat1200anna <- read.csv('lonlat1200anna.csv')
lonlat1200anna <- read.csv(here::here('data','lonlat1200annanew.csv')) # 2 sep 2026
l12anna <- lonlat1200anna[,2]
b12anna <- lonlat1200anna[,3]
#lonlat1500anna <- read.csv('lonlat1500anna.csv')
lonlat1500anna <- read.csv(here::here('data','lonlat1500annanew.csv')) # 2 sep 2026
l15anna <- lonlat1500anna[,2]
b15anna <- lonlat1500anna[,3]
xy12 <- lb2xy(l12anna,b12anna,lonm,latm)
xy15 <- lb2xy(l15anna,b15anna,lonm,latm)
x12 <- (xy12[,1])/f
y12 <- (xy12[,2])/f
n12 <- length(x12)
x15 <- (xy15[,1])/f
y15 <- (xy15[,2])/f
n15 <- length(x15)
y12[1] = y12[1]  - 1e-6
y12[length(y12)] = y12[length(y12)] + 1e-6
y15[1] = y15[1]  - 1e-6
y15[length(y15)] = y15[length(y15)] + 1e-6

x12n <- x12[1]
y12n <- y12[1]
y12max <- y12n
x15n <- x15[1]
y15n <- y15[1]
y15max <- y15n

for (j in 2:n12){
  if (y12[j]>y12max) {
    y12max <- y12[j]
    x12n <- rbind(x12n,x12[j])
    y12n <- rbind(y12n,y12[j])
  }
}
x12 <- x12n
y12 <- y12n
n12 <- length(x12)

for (j in 2:n15){
  if (y15[j]>y15max) {
    y15max <- y15[j]
    x15n <- rbind(x15n,x15[j])
    y15n <- rbind(y15n,y15[j])
  }
}
x15 <- x15n
y15 <- y15n
n15 <- length(x15)

lbxy12 <- read.csv(here::here('data','lbxy12anna.csv'))
lbxy15 <- read.csv(here::here('data','lbxy15anna.csv'))
x12 <- lbxy12[,3]/f
y12 <- lbxy12[,4]/f
x15 <- lbxy15[,3]/f
y15 <- lbxy15[,4]/f
}
# end change 2 may

#d12 <- sqrt(diff(x12)^2 + diff(y12)^2)
#d15 <- sqrt(diff(x15)^2 + diff(y15)^2)
#jd12 <- which(diff(d12)>0) + 1
#n12 <- length(x12)
#jin12 <- setdiff(union(1:n12,jd12),intersect(1:n12,jd12))
#jd15 <- which(diff(y15)>0) + 1
#n15 <- length(x15)
#jin15 <- setdiff(union(1:n15,jd15),intersect(1:n15,jd15))
#n12 <- length(jin12)
#n15 <- length(jin15)
#x12 <- x12[jin12]
#y12 <- y12[jin12] #+ runif(n12)*1e-10
#x15 <- x15[jin15]
#y15 <- y15[jin15] #+ runif(n15)*1e-10

# non-smoothed contours 18.02.2025
#lola400  <- read.csv('lola400.csv')
#lola1200 <- read.csv('lola1200.csv')
#lola1500 <- read.csv('lola1500.csv')

#lola400mono <- read.csv('lola400mono.csv')
lola400mono <- read.csv(here::here('data','lola400x.csv')) # 2 sep 2025

#xy4 <- lb2xy(lola400[,1],lola400[,2],lonm,latm)
#xy12 <- lb2xy(lola1200[,1],lola1200[,2],lonm,latm)
#xy15 <- lb2xy(lola1500[,1],lola1500[,2],lonm,latm)
xy4mono <- lb2xy(lola400mono[,1],lola400mono[,2],lonm,latm)
x4 <- xy4mono[,1]/f
y4 <- xy4mono[,2]/f

xout1 <- seq(min(y7),max(y7),length.out=1001)# makes finer resolution
xx <- spline(y7,x7,xout=xout1)# of x7 and y7
x7<-xx[[2]]
y7 <-xout1
y7init <- y7
x7init <- x7
lonlat<- xy2lb(x7init*f,y7init*f,lonm,latm)
lon7init<-lonlat[,1]
lat7init<-lonlat[,2] 


# A T T E N T I O N
if (dypmax == 1500){# for convenience, (x12,y12) used as
    x12 <- x15# western strata limits
    y12 <- y15
}

# regression coefficients for depth curves between succeeding coordinates
b4 <- diff(y4)/diff(x4)# b4 and a4 are regression coefficients
a4 <- y4[1:(length(y4)-1)] - b4*x4[1:(length(x4)-1)]
# for 400m segments, y4j = a4 + b4*x4j
b7 <- diff(y7)/diff(x7)# b7 and a7 are regression coefficients
a7 <- y7[1:(length(y7)-1)] - b7*x7[1:(length(y7)-1)]# for 700m segments, y7j = a7 + b7*x7j
b12 <- diff(y12)/diff(x12)# b12 and a12 are regression coeff.
a12 <- y12[1:(length(y12)-1)] - b12*x12[1:(length(x12)-1)]# for 1200m, y12j = a12 + b12*x12j
b15 <- diff(y15)/diff(x15)# b15 and a15 are regression coeff.
a15 <- y15[1:(length(y15)-1)] - b15*x15[1:(length(x15)-1)]# for 1500m, y15j = a15 + b15*x15j

# defines area-conserving projection in etopo2
lonlat <- xy2lb(x4*f,y4*f,lonm,latm)# converts from deg to earth radians
lon4<-lonlat[,1]
lat4<-lonlat[,2]
lonlat <- xy2lb(x7*f,y7*f,lonm,latm)# converts from deg to earth radians
lon7<-lonlat[,1]
lat7<-lonlat[,2]
lonlat <- xy2lb(x12*f,y12*f,lonm,latm)# converts from deg to earth radians
lon12<-lonlat[,1]
lat12<-lonlat[,2]
lonlat <- xy2lb(x15*f,y15*f,lonm,latm)# converts from deg to earth radians
lon15<-lonlat[,1]
lat15<-lonlat[,2]

# EXTENSION SOUTHWARDS FOR ENTRANCE TO STRATA
j7s <- which(lat7 < lat1)# finds index to
j7s <- j7s[length(j7s)]# southern 700m point
b7s <- (y7[j7s]-y7[j7s-1])/(x7[j7s]-x7[j7s-1])# slope
dys <- seq((y7[j7s]-dyext),y7[j7s],length.out=round(j7s))-(y7[j7s])# y-extension southwards
dxs <- dys/b7s # x-extension southwards
a <- (dys + y7[j7s])
b <- y7[(j7s+1):length(y7)]

y7 <-c((dys + y7[j7s]),y7[(j7s+1):length(y7)])# adjusting 700m y-coord
x7 <-c((dxs + x7[j7s]), x7[(j7s+1):length(x7)])# adjusting 700m x-coord
lonlat <- xy2lb(x7*f,y7*f,lonm,latm)# adjusting 700m lon-lat
lon7<-lonlat[,1]
lat7<-lonlat[,2]

j4s <- which(lat4 < lat1)# adjustment soutwhards as
j4s <- j4s[length(j4s)]# above (700m),now for 400m

y4 <- c(dys + y4[j4s], y4[(j4s+1):length(y4)])
x4 <- c(dxs + x4[j4s], x4[(j4s+1):length(x4)])
lonlat <- xy2lb(x4*f,y4*f,lonm,latm)
lon4<-lonlat[,1]
lat4<-lonlat[,2]

j12s <- which(lat12 < lat1)# adjustment soutwhards as
j12s <- j12s[length(j12s)]# above, now for 1200m
y12 <- c(dys + y12[j12s], y12[(j12s+1):length(y12)])
x12 <- c(dxs + x12[j12s], x12[(j12s+1):length(x12)])
lonlat <- xy2lb(x12*f,y12*f,lonm,latm)
lon12<-lonlat[,1]
lat12<-lonlat[,2]

j15s <- which(lat15 < lat1)# adjustment soutwhards as
j15s <- j15s[length(j15s)]# above, now for 1200m
y15 <- c(dys + y15[j15s], y15[(j15s+1):length(y15)])
x15 <- c(dxs + x15[j15s], x15[(j15s+1):length(x15)])
lonlat<- xy2lb(x15*f,y15*f,lonm,latm)
lon15<-lonlat[,1]
lat15<-lonlat[,2]


# EXTENSION NORTHWARDS FOR EXIT FROM STRATA
# Analogous to extension southwards (see above)
j7n <- which(lat7 > lat2)
j7n <- j7n[1]
b7n <- (y7[j7n+2]-y7[j7n+1])/(x7[j7n+2]-x7[j7n+1])
dyn <- seq(y7[j7n],y7[j7n]+dyext,length.out=length(lat7)-j7n)-y7[j7n]
dxn <- dyn/b7n
y7 <- c(y7[1:j7n], dyn + y7[j7n])
x7 <- c(x7[1:j7n], dxn + x7[j7n])
lonlat<- xy2lb(x7*f,y7*f,lonm,latm)
lon7<-lonlat[,1]
lat7<-lonlat[,2]

j4n <- which(lat4 > lat2)
j4n <- j4n[1]
y4 <- c(y4[1:j4n], dyn + y4[j4n])
x4 <- c(x4[1:j4n], dxn + x4[j4n])
lonlat <- xy2lb(x4*f,y4*f,lonm,latm)
lon4<-lonlat[,1]
lat4<-lonlat[,2]

j12n <- which(lat12 > lat2)
j12n <- j12n[1]
y12 <- c(y12[1:j12n], dyn + y12[j12n])
x12 <- c(x12[1:j12n], dxn + x12[j12n])
lonlat <- xy2lb(x12*f,y12*f,lonm,latm)
lon12<-lonlat[,1]
lat12<-lonlat[,2]

j15n <- which(lat15 < lat2)
j15n <- j15n[length(j15n)]
y15 <- c(y15[1:j15n], dyn + y15[j15n])
x15 <- c(x15[1:j15n], dxn + x15[j15n])
lonlat <- xy2lb(x15*f,y15*f,lonm,latm)
lon15<-lonlat[,1]
lat15<-lonlat[,2]

# REMOVE POSSIBLE OVERLAPPING POINTS
x <- x4
y <- y4
n <- length(x)
ind0 <-c()
for (j in 1:(n-1)){
  if (abs(diff(x[c(j, j+1)])) + abs(diff(y[c(j, j+1)])) < 1e-10){
    ind0 <- append(ind0, j)
    }
}

x4<- x[setdiff(union(1:n,ind0),intersect(1:n,ind0))]
y4<- y[setdiff(union(1:n,ind0),intersect(1:n,ind0))]

x <- x7
y <- y7
n <- length(x)
ind0 <- c()
for (j in 1:(n-1)){
    if (abs(diff(x[c(j, j+1)])) + abs(diff(y[c(j, j+1)])) < 1e-10){
        ind0 <- append(ind0, j)
    }
}
x7 <- x[setdiff(union(1:n,ind0),intersect(1:n,ind0))]
y7 <- y[setdiff(union(1:n,ind0),intersect(1:n,ind0))]

x <- x12
y <- y12
n <- length(x)
ind0 <- c()
for (j in 1:(n-1)){
    if (abs(diff(x[c(j, j+1)])) + abs(diff(y[c(j, j+1)])) < 1e-10){
        ind0 <- append(ind0, j)
    }
}
x12 <- x[setdiff(union(1:n,ind0),intersect(1:n,ind0))]
y12 <- y[setdiff(union(1:n,ind0),intersect(1:n,ind0))]

x <- x15
y <- y15
n <- length(x)
ind0 <- c()
for (j in 1:(n-1)){
    if (abs(diff(x[c(j, j+1)])) + abs(diff(y[c(j, j+1)])) < 1e-10){
        ind0 <- append(ind0, j)
    }
}
x15 <- x[setdiff(union(1:n,ind0),intersect(1:n,ind0))]
y15 <- y[setdiff(union(1:n,ind0),intersect(1:n,ind0))]

# RECALCULATES THE 700m CURVE TO A STRAIGHT LINE IF smode = 1
if (smode == 1){
    j7s <- which(lat7init < lat1)
    j7s <- j7s[length(j7s)]
    j7n <- which(lat7init > lat2)
    j7n <- j7n[1]
    n7 <- length(x7)
    b7init <- (y7init[j7n]-y7init[j7s])/(x7init[j7n]-x7init[j7s])
    x7 <- seq(x7init[j7s]-dyext/b7init,x7init[j7n]+dyext/b7init,length.out=n7)
    y7 <- seq(y7init[j7s]-dyext,y7init[j7n]+dyext,length.out=n7)
}

lonlat <- xy2lb(x4*f,y4*f,lonm,latm)
lon4<-lonlat[,1]
lat4<-lonlat[,2]

lonlat <- xy2lb(x7*f,y7*f,lonm,latm)
lon7<-lonlat[,1]
lat7<-lonlat[,2]

lonlat <- xy2lb(x12*f,y12*f,lonm,latm)
lon12<-lonlat[,1]
lat12<-lonlat[,2]

lonlat <- xy2lb(x15*f,y15*f,lonm,latm)
lon15<-lonlat[,1]
lat15<-lonlat[,2]

# REGRESSION COEFFS FOR 400, 700, 1200 AND 1500 CONTOURS
b4 <- diff(y4)/diff(x4)
a4 <- y4[1:(length(y4)-1)] - b4*x4[1:(length(x4)-1)]
b7 <- diff(y7)/diff(x7)
a7 <- y7[1:(length(y7)-1)] - b7*x7[1:(length(x7)-1)]
b12 <- diff(y12)/diff(x12)
a12 <- y12[1:(length(y12)-1)] - b12*x12[1:(length(x12)-1)]
b15 <- diff(y15)/diff(x15)
a15 <- y15[1:(length(y15)-1)] - b15*x15[1:(length(y15)-1)]

# FIND CROSS POINTS BETWEEN 700 CURVE AND LAT1 AND LAT2
j1 <- which(lat7 < lat1)
j1 <- j1[length(j1)]
fac1 <- (lat1-lat7[j1])/(lat7[j1+1]-lat7[j1])
lon1 <- lon7[j1] + fac1*(lon7[j1+1]-lon7[j1])
xy <- lb2xy(lon1,lat1,lonm,latm)
x1<-xy[,1]
y1<-xy[,2]
x1 <- x1/f
y1 <- y1/f
xx <- x7[(j1-1):(j1+2)]
yy <- y7[(j1-1):(j1+2)]
b1 <- subab(xx,yy,fac1)
a1 <- y1 - b1*x1

j2 <- which(lat7 < lat2)
j2 <- j2[length(j2)]
fac2 <- (lat2-lat7[j2])/(lat7[j2+1]-lat7[j2])
lon2 <- lon7[j2] + fac2*(lon7[j2+1]-lon7[j2])
xy <- lb2xy(lon2,lat2,lonm,latm)
x2<-xy[,1]
y2<-xy[,2]
x2 <- x2/f
y2 <- y2/f
xx <- x7[(j2-1):(j2+2)]
yy <- y7[(j2-1):(j2+2)]
b2 <- subab(xx,yy,fac2)
a2 <- y2 - b2*x2

# FINDS CROSSPOINTS BETWEEN 400, 1200, LAT1 AND LAT2
# s = south, n = nortwh, e = east, w = west
xsw <- -(a1 - a12)/(b1 - b12)
ysw <- a12 + b12*xsw
ind <- which((y12[2:length(y12)]-ysw)*(y12[1:(length(y12)-1)]-ysw) < 0)
xsw <- xsw[ind]
ysw <- ysw[ind]

xse <- -(a1 - a4)/(b1 - b4)
yse <- a4 + b4*xse
ind <- which((y4[2:length(y4)]-yse)*(y4[1:(length(y4)-1)]-yse) < 0)
xse <- xse[ind]
yse <- yse[ind]

xnw <- -(a2 - a12)/(b2 - b12)
ynw <- a12 + b12*xnw
ind <- which((y12[2:length(y12)]-ynw)*(y12[1:(length(y12)-1)]-ynw) < 0)
xnw <- xnw[ind]
ynw <- ynw[ind]

xne = -(a2 - a4)/(b2 - b4);
yne = a4 + b4*xne;
ind = which((y4[2:length(y4)]-yne)*(y4[1:(length(y4)-1)]-yne) < 0);
xne = xne[ind];
yne = yne[ind];

j = which(lat12 < lat2);
j = j[length(j)];
b = (y12[j+1]-y12[j])/(x12[j+1]-x12[j]);
a = y12[j] - b*x12[j];
x = -(ano - a)/(bno - b);
y = a + b*x;
j = which((xno[1:(length(xno)-1)]-x)*(xno[2:length(xno)]-x) < 0);
xnw = x[j];
ynw = ano[j] + bno[j]*xnw;

j <- which(lat4 < lat2)
j <- j[length(j)]
b <- (y4[j+1]-y4[j])/(x4[j+1]-x4[j])
a <- y4[j] - b*x4[j]
x <- -(ano - a)/(bno - b)
j=which((xno[1:(length(xno)-1)]-x)*(xno[2:length(xno)]-x) < 0)
xne <- x[j]
yne <- ano[j] + bno[j]*xne

j <- which(lat12 < lat1)
j <- j[length(j)]
b <- (y12[j+1]-y12[j])/(x12[j+1]-x12[j])
a <- y12[j] - b*x12[j]
x <- -(aso - a)/(bso - b)
#j = find((xso(1:end-1)-x).*(xso(2:end)-x) < 0);
j = which((xso[1:(length(xso)-1)]-x)*(xso[2:length(xso)]-x) < 0)
xsw <- x[j]
ysw <- aso[j] + bso[j]*xsw

j <- which(lat4 < lat1)
j <- j[length(j)]
b <- (y4[j+1]-y4[j])/(x4[j+1]-x4[j])
a <- y4[j] - b*x4[j]
x <- -(aso - a)/(bso - b)
j = which((xso[1:(length(xso)-1)]-x)*(xso[2:length(xso)]-x) < 0);
xse <- x[j]
yse <- aso[j] + bso[j]*xse

# FINDS POLYGON DEFINED BY 400, 1200, LAT1 AND LAT2
j4 <- which(y4 > yse & y4 < yne)
j12 <- which(y12 > ysw & y12 < ynw)
xstrat <- c(x4[j4], rev(x12[j12]))
ystrat <- c(y4[j4], rev(y12[j12]))

# DEFINE s-AXIS ALONG 700M
d <- sqrt(diff(x7)^2 + diff(y7)^2)# dist between succeeding 700-points
d7cum <-cumsum(d)# cumulative dist along 700m curve

j1 <- which(y7 < y1)
j1 <- j1[length(j1)]

dd1 <- sqrt((x1-x7[j1])^2 + (y1-y7[j1])^2)
d1 <- d7cum[j1] + dd1

j2 <- which(y7 < y2)
j2 <- j2[length(j2)]

dd2 <- sqrt((x2-x7[j2])^2 + (y2-y7[j2])^2)
d2 <- d7cum[j2] + dd2

# RANDOM START FOR EGGA ZIGZAG SUBSEGMENTS FOR ENTIRE EGGA AREA
#rnd <- .5;
rnd <- runif(1)
#rnd <- 0.9972006  # 18 april 2025
#rnd <- 0.6532009
write.csv(rnd,here::here('output','rnd.csv'))

s <- seq((d1-2*ds),(d2+2*ds),by=ds) + as.numeric(rnd*ds)
s <- s[which(s > d1 & s < d2)]
ds2 <- 2*ds
s <- c(min(s)-ds2, min(s)-ds,s, max(s)+ds, max(s)+ds2)
ns <- length(s)

# VARIABLES
# c = center depth (700m), l = left zigzag start, r = right start
xc <- array(0,c(ns,1))# x-coordinates s-ref points
yc <- array(0,c(ns,1))# y-coordinates s-ref points
xcl <- array(0,c(ns,1))# x-values to turning points for one of two zigzags
ycl <- array(0,c(ns,1))# y-values to turning points for one of two zigzags
xcr <- array(0,c(ns,1))# x-values to turning points for two of two zigzags
ycr <- array(0,c(ns,1))# y-values to turning points for two of two zigzags

for (j in 1:ns){# zigzag loop
    k <- which(d7cum < s[j])# finds last cum point before s(j)
    k <- k[length(k)]

    # finds distance between s(j) and last cum point less than s(j)
    fac <- (s[j] - d7cum[k])/(d7cum[k+1] - d7cum[k])
    xc[j] <- x7[k] + fac*(x7[k+1] - x7[k])
    yc[j] <- y7[k] + fac*(y7[k+1] - y7[k])
    xx <- x7[(k-1):(k+2)]# needs some xx-values to calculate mean slope
    yy <- y7[(k-1):(k+2)]# needs some yy-values to calcluate mean slope
    b <- subab(xx,yy,fac)# calculates slope of gradient to (xc(j),yc(j))
    a <- yc[j] - b*xc[j]# gradient to (xc(j),yc(j)) has eq y = a + b*x

    # FINDS CROSS POINTS BETWEEN (xc,yc) GRADIENT AND 400 AND 1200

    # left turning point calculus
    xl <- -(a - a12)/(b - b12)
    yl <- a12 + b12*xl
    ind <- which((y12[2:length(y12)]-yl)*(y12[1:(length(y12)-1)]-yl) < 0)
    if (length(ind) > 1){
        #print('error, ind empty')
        print(length(ind))
    }
    xcl[j] <- xl[ind]
    ycl[j] <- yl[ind]

    # right turning point calculus
    xr <- -(a - a4)/(b - b4)
    yr <- a4 + b4*xr
    ind <- which((y4[2:length(y4)]-yr)*(y4[1:(length(y4)-1)]-yr) < 0)
    if (length(ind) > 1){
        #print('error, ind <- 0')
        print(length(ind))
    }
    xcr[j] <- xr[ind]
    ycr[j] <- yr[ind]
}

#  FINDS THE TWO ZIGZAG TRANSECTS
xzl <- array(0,c(ns,1))
yzl <- array(0,c(ns,1))
xzr <- array(0,c(ns,1))
yzr <- array(0,c(ns,1))

xzl[seq(1,length(xcl),by=2)] <- xcl[seq(1,length(xcl),by=2)]
xzl[seq(2,length(xcl),by=2)] <- xcr[seq(2,length(xcr),by=2)]
yzl[seq(1,length(yzl),by=2)] <- ycl[seq(1,length(ycl),by=2)]
yzl[seq(2,length(yzl),by=2)] <- ycr[seq(2,length(ycr),by=2)]
xzr[seq(1,length(xzr),by=2)] <- xcr[seq(1,length(xcr),by=2)]
xzr[seq(2,length(xzr),by=2)] <- xcl[seq(2,length(xcl),by=2)]
yzr[seq(1,length(yzr),by=2)] <- ycr[seq(1,length(ycr),by=2)]
yzr[seq(2,length(yzr),by=2)] <- ycl[seq(2,length(ycl),by=2)]

xacstrat<- list()
yacstrat<- list()
xrnd<- c()
yrnd<- c()
njsub <- c()
    
# FINDS ONE RANDOM POINT FOR EACH ZIGZAG LAG
for (j in 1:(ns-1)){
  newmode <- 1
  xastrat<-data.frame(matrix(nrow=1,ncol=2))
  colnames(xastrat)<-c("xs","ls") 
  yastrat<-data.frame(matrix(nrow=1,ncol=2))
  colnames(yastrat)<-c("ys","bs")
  
  jstrat <- j
  #print(jstrat)
  x4 <- as.matrix(x4)
  y4 <- as.matrix(y4)
  x12 <- as.matrix(x12)
  y12 <- as.matrix(y12)
  x15 <- as.matrix(x15)
  y15 <- as.matrix(y15)
    
  lsbsxsys <- subxsys(xcl,ycl,xcr,ycr,x4,y4,x12,y12,x15,y15,lat1,lat2,f,lonm,latm,dypmax,jstrat)
  xs <- lsbsxsys$xs
  ys <- lsbsxsys$ys
  ls <- lsbsxsys$ls
  bs <- lsbsxsys$bs
  nj <- lsbsxsys$nj
    
  jout <- 1
  if (!is.na(bs[1])){
    jout <- 0
  }
  if (jout == 0 & (max(bs) < lat1 | min(bs) > lat2)){
    xs <- NaN
    ys <- NaN
    ls <- NaN
    bs <- NaN
    jout <- 1
  }
    
  if(jout == 0){
    xs1 <- min(xs)
    ys1 <- min(ys)
    xs2 <- max(xs)
    ys2 <- max(ys)
  }

  xsxtab<-cbind(xs,ls)
  ysxtab<-cbind(ys,bs)    
  xastrat <- xsxtab
  yastrat <- ysxtab
  xacstrat[[j]]<-xastrat
  yacstrat[[j]]<-yastrat

  njsub[j] <- nj
  
  if (jout == 0){
    inn <- 0
    jrnd <- 0
    while (inn== 0){
      jrnd <- jrnd+1
      urnd <- xs1 + runif(1)*(xs2-xs1)
      vrnd <- ys1 + runif(1)*(ys2-ys1)
      inn <- inpolygon(urnd,vrnd,xs,ys)
      inn <- as.numeric(inn)    
      inn <- min(inn)
    }
    xrnd[j] <- urnd[inn[1]]
    yrnd[j] <- vrnd[inn[1]]
  }
  #addition 28 oct, forgotten?
  if (jout == 1){
    xrnd[j] = NaN
    yrnd[j] = NaN
  }
  #addition ended  
  #}
}

# FINDS CROSSPOINTS BETWEEN ZIGZAGS AND LAT1 AND LAT2
# z = zigzag, l = left, r = right, b = latitutde, s = south, n = north

# left zigzag
lonlat <- xy2lb(xzl*f,yzl*f,lonm,latm)
ll<-lonlat[,1]
bl<-lonlat[,2]

lonlat <- xy2lb(xzr*f,yzr*f,lonm,latm)
lr<-lonlat[,1]
br<-lonlat[,2]
jbl <- which(bl > lat1 & bl < lat2)
jbr <- which(br > lat1 & br < lat2)
bls <- seq(bl[jbl[1]-1],bl[jbl[1]],length.out=101)
lls <- seq(ll[jbl[1]-1],ll[jbl[1]],length.out=101)

bln <- seq(bl[jbl[length(jbl)]],bl[jbl[length(jbl)]+1],length.out=101)
lln <- seq(ll[jbl[length(jbl)]],ll[jbl[length(jbl)]+1],length.out=101)

j <- which(bls < lat1)
j <- j[length(j)]
fac <- (lat1-bls[j])/(bls[j+1]-bls[j])
lzls <- lls[j] + fac*(lls[j+1]-lls[j])
xy <- lb2xy(lzls,lat1,lonm,latm)
xzls<-xy[,1]
yzls<-xy[,2]
xzls <- xzls/f
yzls <- yzls/f

j <- which(bln < lat2)
j <- j[length(j)]
fac <- (lat2-bln[j])/(bln[j+1]-bln[j])
lzln <- lln[j] + fac*(lln[j+1]-lln[j])
xy <- lb2xy(lzln,lat2,lonm,latm)
xzln<-xy[,1]
yzln<-xy[,2]
xzln <- xzln/f
yzln <- yzln/f

# right zigzag
brs <- seq(br[jbr[1]-1],br[jbr[1]],length.out=101)
lrs <- seq(lr[jbr[1]-1],lr[jbr[1]],length.out=101)
brn <- seq(br[jbr[length(jbr)]],br[jbr[length(jbr)]+1],length.out=101)
lrn <- seq(lr[jbr[length(jbr)]],lr[jbr[length(jbr)]+1],length.out=101)

j <- which(brs < lat1)
j <- j[length(j)]
fac <- (lat1-brs[j])/(brs[j+1]-brs[j])
lzrs <- lrs[j] + fac*(lrs[j+1]-lrs[j])
xy <- lb2xy(lzrs,lat1,lonm,latm)
xzrs<-xy[,1]
yzrs<-xy[,2]
xzrs <- xzrs/f
yzrs <- yzrs/f

j <- which(brn < lat2)
j <- j[length(j)]
fac <- (lat2-brn[j])/(brn[j+1]-brn[j])
lzrn <- lrn[j] + fac*(lrn[j+1]-lrn[j])
xy<- lb2xy(lzrn,lat2,lonm,latm)
xzrn<-xy[,1]
yzrn<-xy[,2]

xzrn <- xzrn/f
yzrn <- yzrn/f

xyls <- c(xzls, yzls)
xyln <- c(xzln, yzln)
xyrs <- c(xzrs, yzrs)
xyrn <- c(xzrn, yzrn)

xyedge<-data.frame(matrix(nrow=1,ncol=8))
colnames(xyedge)<-c("xse","yse", "xne", "yne", "xnw", "ynw", "xsw", "ysw")
# DEFINES xyedge FOR POLYGON CROSSPOINTS 400-1200-LAT1-LAT2
xyedge.xse <- xse
xyedge.yse <- yse
xyedge.xne <- xne
xyedge.yne <- yne
xyedge.xnw <- xnw
xyedge.ynw <- ynw
xyedge.xsw <- xsw
xyedge.ysw <- ysw

output<-list("xc"=xc,"yc"=yc,"xcl"=xcl,"ycl"=ycl, "xcr"=xcr, "ycr"=ycr, "xzl"=xzl, "yzl"=yzl, "xzr"=xzr, "yzr"=yzr, "xstrat"=xstrat, "ystrat"=ystrat, "xacstrat"=xacstrat,"yacstrat"=yacstrat, "xrnd"=xrnd,"yrnd"=yrnd,"xyedge"=xyedge,"xyls"=xyls,"xyln"=xyln,"xyrs"=xyrs,"xyrn"=xyrn,"njsub"=njsub)
}

#cat <- setwd('your path') # assigns variable cat to current directory
#cat <- setwd('~/OneDrive - Havforskningsinstituttet/Egganord-sør/Kode')

# slightly extended 400m contour to avoid some bottom trawl
# positions to become outliers
#load('u4smx.RData')
#load ('v4smx.RData')
# cancel adjustment 13.02.2025
#u4sm <- u4smx
#v4sm <- v4smx
#print("v4smx")
#Sys.sleep(5)
#

#randds = read.table('rand_zigzagrev_randds.txt')
#randu = read.table('rand_zigzagrev_randu.txt')
#randv = read.table('rand_zigzagrev_randv.txt')
#randu = as.matrix(randu)
#randv = as.matrix(randv)

#print(x4[1:5])
#x4min <- x4[1]
#x4max <- x4[length(x4)]
#y4min <- y4[1]
#y4max <- y4[length(y4)]
#x4 <- c(x4min,x4[seq(6,length(x4)-5,by=5)],x4max)
#y4 <- c(y4min,y4[seq(6,length(y4)-5,by=5)],y4max)
#y4 <- y4[seq(1,length(y4),by=5)]

#x4 <- xy4[,1]
#y4 <- xy4[,2]
#x12 <- xy12[,1]
#y12 <- xy12[,2]
#x15 <- xy15[,1]
#y15 <- xy15[,2]

#x4 <- xy4mono[,1]
#y4 <- xy4mono[,2]
#x4 <- x4[seq(1,length(x4),by=5)]
#y4 <- y4[seq(1,length(y4),by=5)]

# end

##



#if (newmode < 1){
#  xastrat<-data.frame(matrix(nrow=1,ncol=2))
#  colnames(xastrat)<-c("xs","xsx")
#  yastrat<-data.frame(matrix(nrow=1,ncol=2))
#  colnames(yastrat)<-c("ys","ysx")
  
#  kl <- which(y12 > ycl[j] & y12 < ycl[j+1])
#  kr <- which(y4 > ycr[j] & y4 < ycr[j+1])
#  xs <- c(xcr[j], x4[kr], xcr[j+1], xcl[j+1], rev(x12[kl]), xcl[j])
#  ys <- c(ycr[j], y4[kr], ycr[j+1], ycl[j+1], rev(y12[kl]), ycl[j])
#  lonlat <- xy2lb(xs*f,ys*f,lonm,latm)
#  ls<-lonlat[,1]
#  bs<-lonlat[,2]
#  jlat1 <- which(bs < lat1)
#  jlat2 <- which(bs > lat2)
#  
#  lonlat <- xy2lb(c(xcr[j], xcr[j+1], xcl[j], xcl[j+1])*f,
#                  c(ycr[j], ycr[j+1], ycl[j], ycl[j+1])*f,lonm,latm)
#  lsc<-lonlat[,1]
#  bsc<-lonlat[,2]
#  if (length(jlat1) > 0){
#    for (k in 1:length(jlat1)){
#      x <- xs[jlat1[k]]
#      jk <- which(xso < x)
#      jk <- jk[length(jk)]
#      fac <- (x-xso[jk])/(xso[jk+1]-xso[jk])
#      ys[jlat1[k]] <- yso[jk] + fac*(yso[jk+1]-yso[jk])
#    }
#  }
#  if (length(jlat2) > 0){
#    for (k in 1:length(jlat2)){
#      x <- xs[jlat2[k]]
#      jk <- which(xno < x)
#      jk <- jk[length(jk)]
#      fac <- (x-xno[jk])/(xno[jk+1]-xno[jk])
#      ys[jlat2[k]] <- yno[jk] + fac*(yno[jk+1]-yno[jk])
#    }
#  }
#  
#  xy<- lb2xy(ls,bs,lonm,latm)
#  xsx<-xy[,1]
#  ysx<-xy[,2]
#  xsx <- xsx/f
#  ysx <- ysx/f
#  
  
  #subxsys <- function(xcl,ycl,xcr,ycr,x4,y4,x12,y12,x15,y15,lat1,lat2,f,lonm,latm,dypmax,jstrat){
#  jout <- 0
#  if (max(bsc) < lat1 | min(bsc) > lat2){
#    xs <- NaN
#    ys <- NaN
#    xsx <- NaN
#    ysx <- NaN
#    jout <- 1
    
    #xrnd[j] <- NaN
    #yrnd[j] <- NaN
    
#    xsxtab<-cbind(xs,xsx)
#    ysxtab<-cbind(ys,ysx)    
#    xastrat <- xsxtab
#    yastrat <- ysxtab
    # yastrat[1,] <- ys
    # xastrat[2,] <- xsx
    # yastrat[2,] <- ysx
#    xacstrat[[j]]<-xastrat
#    yacstrat[[j]]<-yastrat
#    xs1 <- min(xs)
#    ys1 <- min(ys)
#    xs2 <- max(xs)
#    ys2 <- max(ys)
#    lonlat <- xy2lb(xs*f,ys*f,lonm,latm)
#    ls<-lonlat[,1]
#    bs<-lonlat[,2]
#    if (all(!is.nan(bs))){
#      if (min(bs)>lat2 | max(bs)<lat1 | max(bs)-min(bs) < 1e-4){
#        jout <- 1
#      }
#    }
#  }
#}
#print(newmode)

# from 1st subroutine at start of script
# x4 <- x4org;
# y4 = y4org;
# x7 = x7org;
# y7 = y4org;
# x12 = x12org;
# y12 = y12org;
# x15 = x15org;
# y15 = y15org;
# dypmax = 1200;
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
#    end
#        if length(j4) > 0
#            xsub = [xsub(1:3) x4[j4] xsub(4)];
#            ysub = [ysub(1:3) y4[j4] ysub(4)];
#        end
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
#        k <- j4(1);
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);       



