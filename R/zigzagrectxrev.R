zigzagrectxrev<-function(xpoly,ypoly,upoly,vpoly,urect,vrect,x0,y0,tet,vel,tid,ifig,ntrawl,bottmode,retur){
# creates random zigzag with equal coverage probability along zigzag
# transects as well as random bottom trawl positions along the transects
# lonm = 15, latm = 70, radius = 20

# INPUT
# (upoly,vpoly) = transformed original polygon (xpoly,ypoly), see
#   zigzagrectopt.m, based on lonbjrenna.mat and latbjrenna.mat
# (urect,vrect) = minimum enclosing rectangle to (up(oly,vpoly)
# (x0,y0) = rotation point, see zigzagrectopt.m
#    def: lon0=20,lat0=73, x0=0.025493035001616, y0=0.053404805973964
# tet = optimum rotation angle, see zigzagrectopt.m
#   def: (res=1deg, tet= 0.366519142918809)
# vel = vessel velocity (default = 10);
# tid = time parameter, close to available time in hour (default 50/sqrt(2))
# ifig > 0: figure plot in figure(ifig), also plot in figure(ifig+1)
# bottmode = 1) Alf, fixed number of trawl hauls, 2) elvar, equal coverage

# OUTPUT
# (xzig,yzig) = random zigzag cross points with study area border
# (xbott,ybott) = random positions of bottom trawls
# (xzb,yzb) = all positions of zigzag and bottom trawls in chron. order
# indbott = index to xzb and yzb for bottom trawl stations

library('pracma')
nlayer <- c() # number of horizontal layers if bottmode = 2

trawlmode <- 1 # 31.01.2025
  
dzrnd <-c()
durnd <-c()
dvrnd <-c()
f <- 6400/1.852
facnm <- 1
# R is rotation matrix to obtain head direction in horizontal u-direction
R <- matrix(c(cos(tet), sin(tet), -sin(tet),cos(tet)),nrow=2,ncol=2)

# Adjusts upoly and vpoly as closed polygons
upoly <- as.matrix(upoly,ncol = 1)
vpoly <- as.matrix(vpoly,ncol = 1)
siz <- dim(upoly)
npoly <- max(siz)
if (abs(upoly[1]-upoly[length(vpoly)]) > 0 & abs(vpoly[1]-vpoly[length(vpoly)])>0){
  upoly <- as.matrix(append(upoly,upoly[1]),ncol = 1)
  vpoly <- as.matrix(append(vpoly,vpoly[1]),ncol = 1)
}

# Corner points in enclosing (u,v) rectangle
umin <- urect[1]
umax <- urect[2]
vmin <- vrect[1]
vmax <- vrect[3]
Apolyu <- abs(polyarea(upoly,vpoly))

# Determines u-interval, cc, between succeeding zigzag lags, units: knots, hr, nmi
B <- umax-umin
H <- Apolyu/B
#f <- 1
cc <- c(H/sqrt((((vel*tid)/f)/B)^2 - 1))

# (urnd,vrnd) equidistant zigzag points extending polygon at both ends
# Uniform random initial point from U(0,2*cc) distribution, 2*cc = zigzag interval
seqinit <- umin + (runif(1)-1)*2*cc
seqmax <- umax[1]+2*cc
urnd <- seq(seqinit,seqmax,by=cc)
vrnd <- vmin*rep(1,length(urnd))  # initially vmin is allocated to all v-points
nrnd <- length(urnd)
vrnd[seq(2,length(vrnd),by=2)] <- vmax # vmax alloctaed to each second v-point
        
# (ap,bp) = linear regression parameters for each successive (upoly,vpoly) pair
bp <- diff(vpoly)/diff(upoly)
ap <- vpoly[1:(length(vpoly)-1)] - bp*upoly[1:(length(upoly)-1)]

# (uc,vc) are crossing points between zigzag and polygon border
# (ub,vb) are random bottom trawl positions along zigzag transects
uc <- c()
vc <- c()
ub <- c()
vb <- c()
facb <- seq(0,1,length.out=trawlmode+1)
facb <- facb[1:(length(facb)-1)]

# (uc,vc) loop from zigzag leg to zigzag leg
for (j in 1:(nrnd-1)){
  # (aj,bj) are linear regression parameters for leg j
  bj <- (vrnd[j+1]-vrnd[j])/(urnd[j+1]-urnd[j])
  aj <- vrnd[j] - bj*urnd[j]
  # (u,v) are succeeding crossing points between polygon and zigzag
  u <- -(aj-ap)/(bj-bp)
  v <- aj + bj*u
  # k identifies correct crossing points
  k = which((upoly[1:(length(upoly)-1)]-u)*(upoly[2:length(upoly)]-u)<0 & ((vpoly[1:(length(vpoly)-1)]-v)*(vpoly[2:length(vpoly)]-v)<0))
  if (length(k) > 0){
  # sorting the u-values for the crossing points in increasing order,
  # aa$x are the sorted u-values, aa$ix are the corresponding k-indices
  aa <- sort(u[k],index.return=T)
  bb<-aa$ix
  aa<-aa$x
  
  # (uc,vc) accumulates the cross points from zigzag leg to zigzag leg
#  uc <- rbind(uc, aa)
#  vc <- rbind(vc, v[k[bb]])
  uc <- c(uc, aa)
  vc <- c(vc, v[k[bb]])
  #xc <- uc
  #yc <- vc
  duj = urnd[j+1] - urnd[j]
  ubj <- urnd[j] + (facb + runif(length(trawlmode)))*duj
  vbj <- aj + bj*ubj
  ub <- c(ub, ubj)
  vb <- c(vb, vbj)
  }
}
xc <- uc
yc <- vc

#nzig <- (uc[length(uc)] - uc[1])/cc # number of zigzag legs

# (ub,vb) determination when bottmode = 1
# bottmode = 1 guarantees a predefined number of random traw locations
if (bottmode == 1){
  # dz = all distances between succeeding zigzag points
  uzig <- xc
  vzig <- yc
  dz <- sqrt(diff(uzig)^2+diff(vzig)^2)
  # dzcum accumulates the dz-distances and supplies with 0 as start
  dzcum <- cumsum(dz)
  dzcum<-c(0,dzcum)
  dz <- c(0,dz)
  # dzin = all the distances between succeeding zigzag points 
  # excluding the transport distances from one leg to the next
  dzin <- sum(dz[c(seq(2,length(dz),by=2))])
  # dd <- constant interval width for each interval with a random
  # possible bottom trawl location
  dd <- dzin/2/ntrawl
  dd2 <- 2*dd
  #drnd = cumulative distances between successive possible trawl locations
  drnd <-seq(0,dzin,length.out=2*ntrawl+1)
  drnd <-drnd+runif(length(drnd))*dd
  # jrnd1 = index that defines the starting bottom trawl position
  jrnd1<-floor(runif(1)*2)+1
  # picks out cumulative distance between successive random bottom trawl
  # positions, one position for each second interval
  drnd<-drnd[seq(jrnd1,(2*ntrawl),by=2)]
  # dzincum = accumulated distances to the end of each transport interval
  # as reference to find (u,v) values for the bottom trawl positions
  dzincum <- cumsum(dz[seq(2,length(dz),by=2)])
  dzincum <- c(0,dzincum)
  zi <- dzcum[seq(1,length(dzcum),by=2)]
  for (j in 1:ntrawl){
    k <- max(which(dzincum < drnd[j]))
    dzrnd[j] <- drnd[j]- dzincum[k] + zi[k]
    durnd[j] <- (drnd[j]-dzincum[k])/(dzincum[k+1]-dzincum[k])*(uc[2*(k-1)+2]-uzig[2*(k-1)+1]) +uzig[2*(k-1)+1]
    dvrnd[j] <- (drnd[j]-dzincum[k])/(dzincum[k+1]-dzincum[k])*(vc[2*(k-1)+2]-vzig[2*(k-1)+1]) +vzig[2*(k-1)+1]
    }
  ub <- durnd
  vb <- dvrnd
  dzstrat = seq(dd,dzin,length.out<-2*ntrawl)
  ustrat <- c()
  vstrat <- c()
  for (j in 1:length(dzstrat)){
    ustrat[j] <- (dzstrat[j]-dzincum[k])/(dzincum[k+1]-dzincum[k])*(uzig[2*(k-1)+2]-uzig[2*(k-1)+1])+uzig[2*(k-1)+1]
    vstrat[j] <- (dzstrat[j]-dzincum[k])/(dzincum[k+1]-dzincum[k])*(vzig[2*(k-1)+2]-vzig[2*(k-1)+1])+vzig[2*(k-1)+1]
  }
} 

# (ub,vb) determination when bottmode = 2
# bottmode = 2 guarantees equal coverage, but the number of trawl hauls will vary
nzig <- 10. # 31.01.2025
if (bottmode == 2){
  nlayer <- round(2*ntrawl/nzig)          # number of horizontal layers
  facb <- seq(0,1,length.out=(nlayer+1))
  facb <- facb[1:(length(facb)-1)]
  dub <- (urnd[length(urnd)]-urnd[1])/cc/(nlayer)
  dub <- cc/nlayer # u-difference between successive bottom trawl intervals
  ndub <- round((urnd[length(urnd)]-urnd[1])/dub) # totalt number of possible bottom trawl positions
  # ub0 = left initial values in successive possible trawl haul intervals
  ub0 <- seq(urnd[1],urnd[length(urnd)],length.out = ndub+1)
  ub0 <- ub0[1:ndub]
  dv <- vmax - vmin
  du <- urnd[2]-urnd[1]
  slope <- dv/du  # slope of first zigzag leg
  # ub = successive random possible trawl positions
  ub <- ub0 + runif(length(ub0))*dub
  # jtrawl = index to bottom trawl haul interval
  jtrawl <- floor((ub-urnd[1])/du)
  # jlike = index 2, 4, 6, ... in jtrawl
  jlike <- which(jtrawl/2 == floor(jtrawl/2))
  # jodd = index 1, 3, 5, ... in jtrawl 
  jodd <- which(jtrawl/2 != floor(jtrawl/2))
  # vb = v-values corresponding to ub-values
  vb <- rep(0,length(ub))
  vb[jlike] <- vmin + (ub[jlike] - urnd[1] - jtrawl[jlike]*du)*slope
  vb[jodd] <- vmax - (ub[jodd] - urnd[1] - jtrawl[jodd]*du)*slope

  ru <- runif(1)
  if (ru >= .5){
    ub <- ub[seq(2,length(ub),by=2)]
    vb <- vb[seq(2,length(vb),by=2)]
  }
  if (ru < .5){
    ub <- ub[seq(1,length(ub),by=2)]
    vb <- vb[seq(1,length(vb),by=2)]
  }
}
inn <- inpolygon(ub,vb,upoly,vpoly)
inn <- which(inn == 1)
ub <- ub[inn]
vb <- vb[inn]
xbyb <- R%*%as.matrix(rbind(ub,vb))
xbott <- xbyb[1,] + c(x0)
ybott <- xbyb[2,] + c(y0)
uvzb<-cbind(c(uc,ub),c(vc,vb),c(rep(1,length(uc)),rep(1,length(ub))+1))
aa <- sort(uvzb[,1],index.return=T)
bb<-aa$ix
aa<-aa$x
indzb <- uvzb[bb,3]
uzb <- uvzb[bb,1]
vzb <- uvzb[bb,2]
indbott <- which(indzb == 2)
xyzb <- cbind(uzb,vzb)%*%as.matrix(t(R))
xzb <- xyzb[,1] + c(x0)
yzb <- xyzb[,2] + c(y0)
xy <- R%*%rbind(t(uc),t(vc))
xzig <- xy[1,] + c(x0)
yzig <- xy[2,] + c(y0)
lonm <- 15
latm <- 70
radius <- 20

if (ifig > 0){
  # Figure plot with (u,v)-polygon, zigzags, trawl positions, entry (big red point)
  # and exit (big blue point)
  #quartz()
  plot(upoly,vpoly,col='black',type="l",xlim=c(-85,85),ylim=c(-55,50),asp=1)
  polygon(urect,vrect,col = adjustcolor('blue',alpha.f=0.2))
  polygon(xpoly,ypoly,col = adjustcolor('blue',alpha.f=0.2))
  lines(urnd,vrnd,col='black',type="l")
  points(xzig,yzig,col='black',pch=16,cex=2,lwd=2)
  lines(xzig,yzig,col='black',type='l',lwd=2)
  points(xbott,ybott,col='red',pch=16,cex=2)
  dv <- (vmax-vmin)/nlayer
  col <- 'ybybybybybybybybybybyb'
}

# tidz = accumulated acoustic travel time
tidac <- sum(sqrt(diff(xzb)^2+diff(yzb)^2))/vel
LB <- xy2lb(xzb*f,yzb*f,lonm,latm)
L <- LB[,1]
B <- LB[,2]
ind <- rep(1,length(L))
ind[indbott] <- 2
LBind <- matrix(rbind(L,B,ind),ncol =3,byrow = TRUE)

output<-list("tet"=tet,"xbott"=xbott,"ybott"=ybott,"xzb"=xzb,"yzb"=yzb,
             "indbott"=indbott,"xpoly"=xpoly,"ypoly"=ypoly,
             "upoly"=upoly,"vpoly"=vpoly,"urect"=urect,"vrect"=vrect,
             "uzb"=uzb,"vzb"=vzb,
             "urnd"=urnd,"vrnd"=vrnd,"tidac"=tidac,"nlayer"=nlayer,
             "nzig"=nzig,"ntrawl"=ntrawl,"nlayer"=nlayer,"lonm"=lonm,"latm"=latm,
             "LBind"=LBind)

return(output)

}

####### Commented out for now:

#tid = 40;
#ntrawl<-10


#setwd('~/OneDrive - Havforskningsinstituttet/EggaNord-sør/Kode')

#load('bjrennainput.RData')
#bjrenna<-bjrenna[[1]]
#lonbjrenna<-bjrenna$lonbjrenna
#latbjrenna<-bjrenna$latbjrenna
#xpoly<-bjrenna$xpoly
#ypoly<-bjrenna$ypoly
#upoly<-bjrenna$upoly
#vpoly<-bjrenna$vpoly
#urect<-bjrenna$urect
#vrect<-bjrenna$vrect
#x0<-bjrenna$x0
#y0<-bjrenna$y0
#tet<-bjrenna$tet
#trawlmode<-c(bjrenna$trawlmode)
#nrow<-bjrenna$nrow
#ncol<-bjrenna$ncol
#vel<-bjrenna$vel

#randinit <- read.table('rand_bjrennna_randinit.txt')
#randtrawlmode <- read.table('rand_bjrennna_randtrawlmode.txt')
#randbottm1drnd <- read.table('rand_bjrennna_randbottm1drnd.txt')
#randbottm1single <- read.table('rand_bjrennna_randbottm1single.txt')
#randbottm2ub0 <- read.table('rand_bjrennna_randbottm2ub0.txt')
#ru <- read.table('rand_bjrennna_randru.txt')

#randinit <- as.matrix(randinit)
#randtrawlmode <- as.matrix(randtrawlmode)
#randbottm1drnd <- as.matrix(randbottm1drnd)
#randbottm1single <- as.matrix(randbottm1single)
#randbottm2ub0 <- as.matrix(randbottm2ub0)
#ru <- as.matrix(ru)

#cat = cd;
#catmap =  '/users/alfhar/Desktop/alf/map/m_map/';

#upoly <- t(upoly)
#vpoly <- t(vpoly)

# # f <- 6400/1.852
# #load '/Users/alfhar/Desktop/alf/tokt/eggasor2018/lonbjrenna'
# #load '/Users/alfhar/Desktop/alf/tokt/eggasor2018/latbjrenna'
# lonlat<- xy2lb(xbott*f,ybott*f,lonm,latm)
# lonbott<-lonlat[,1]
# latbott<-lonlat[,2]
# lonlat<- xy2lb(xzig*f,yzig*f,lonm,latm)
# lonzig<-lonlat[,1]
# latzig<-lonlat[,2]

# lonlat <- xy2lb(xpoly*f,ypoly*f,lonm,latm)
# lonpoly<-lonlat[,1]
# latpoly<-lonlat[,2]
# #figure(15);hold on;plot(lonbott,latbott,'.r','markersize',20);plot(lonzig,latzig,'k');
# #plot(xpoly/f,ypoly/f,'k');
# #figure(15);plot([lonpoly;lonpoly(1)],[latpoly;latpoly(1)],'k','linewidth',2);

# #cd(cat);
# d <- sum(sqrt(diff(xzig)^2+diff(yzig)^2));
# dcum <- sum(d[1:2:length(sqrt)])
# dcum <- sum(d[c(1,length(d),by=2)])*facnm
# fprintf('%f\n',dcum)



#             for j = 1:trawlmode
#                 patch([umin umax umax umin],...
#                     vmin+[(j-1)*dv (j-1)*dv j*dv j*dv],...
#                     'k','facecolor',col(j),'facealpha',.2);
#             end

#           axis([umin umax vmin vmax])

# (ub,vb) accumulates randomly distributed bottom trawl locations
# along zigzag transects, one random point per equidistant interval
#duj <- urnd[j+1]-urnd[j]
#ubj <- urnd[j] + (facb + runif(nlayer)/nlayer)*duj
#vbj <- aj + bj*ubj
#ub <- c(ub, ubj)
#vb <- c(vb, vbj)

#dev.new()
#quartz()
#dev.new()
#plot(upoly,vpoly,col='black',type='l',asp=1)
#points(uzig,vzig,col='black',pch=16,cex=2)
#lines(uzig,vzig,col='black',lwd=2)
#lines(urnd,vrnd,col="blue")
#points(ub,vb,col='red',pch=16,cex=2)

# (uzig,vzig) = zigzag transect within polygon including possible
# random bottom trawl positions
#uzig <- uc
#vzig <- vc

