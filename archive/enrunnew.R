enrunnew <- function(){
library('pracma')

#setwd('~/OneDrive - Havforskningsinstituttet/EggaNord-sør/R_eggaN')
source('enruninput.R')
source('lb2xy.R')
source('xy2lb.R')
source('Trawlposcreate.R')
source('zigzagrevnewx.R')
source('zigzagbatchrevx.R')
source('stratcumnew.R')
source('indcreate.R')
source('travsalex.R')
source('mindist.R')
source('subindout.R')
source('zigzagrectxrev.R')
source('data2tablenew.R')

bottmode <- 1
newmode <- 0
inputout <- enruninput(newmode)

load('ninstrat.RData')  # def: 3 10 10  3  3 10 10  3  3 13 11  3  3  6  6  0
load('dsnm.RData')      # def: 30 30 30 30 (nmi)
load('dypmax.RData')    # def: 1200 1500 1200 1200 m
load('smode.RData')     # def: 2 1 2 2
load('vel.RData')       # def: 10
load('dyext.RData')     # def: .035 earth radius (120.95 nmi)
load('ntrawlbj.RData')  # def: 10
load('tidbjrenna.RData') # def: 40 hr (trawl hauls exclusive)

ntrawl <- sum(ninstrat)
ifig=1
printmode = 0;
lonm <- 15
latm <- 75

# POSITION DATA TROMSØ
load('xylonlattromso.RData')
xtromso <-xylonlattromso$xtromso
ytromso <- xylonlattromso$ytromso
lontromso <- xylonlattromso$lontromso
lattromso <- xylonlattromso$lattromso

# GENERATE RANDOM TRAWL HAULS FROM EGGA POOL LOCATIONS
output1<-Trawlposcreate(ninstrat)
xytrawl<-output1$xytrawl        # ntrawl X 2 matrise med x og y i kol. 1 og 2
xydtrawl <- output1$xydtrawl    # ntrawl X 3 matrise, kol: x,y,dyp
lbdsind<-output1$lbdsind        # ntrawl X 5 matrise, kol: x,y,dyp,strat,eggaind

# GENERATE RANDOM ZIGZAG EGGGA TRANSECTS
zigzagout<-zigzagbatchrevx()
saveRDS(zigzagout,file = 'zigzagout.RData')
write.csv(xytrawl,'xytrawl.csv')
# GENERATE ADJACENT EGGA SUBSTRATA FOR ALL ZIGZAG LEGS WITH 
# TRAWL AND ACOUSTIC TURN LOCATIONS
#print('stata begin')
strata <-stratcumnew(zigzagout,xytrawl)
#print('strata end')
# CREATES MINIMUM SAILING ROUTE SUBSTRATA BY SUBSTRATA
xyl<-mindist(strata)  # kronologiske rutepunkt, l = 1:4 for eggaområder

# GENERATE OUTPUT TABLES WITH LOCATIONS, TYPE OF TURNING POINTS, AND DISTANCES
output3<-data2tablenew(xyl,vel,tidbjrenna,ntrawlbj,printmode,bottmode,zigzagout)

tabdata<-output3$tabdata
tabdatax<-output3$tabdatax

load('xytrawl.RData')

xtrawl <- xytrawl[,1]
ytrawl <- xytrawl[,2]
xbott <- xtrawl
ybott <- ytrawl
lonlat<- xy2lb(xtrawl,ytrawl,lonm,latm)

ltrawl<-lonlat[,1]
btrawl<-lonlat[,2] 

dat <- tabdata
indtrawl <- dat$indtrawl
indtrawlpos <- dat$indtrawlpos
#indout = dat.indout;
xtp <- xyl[indtrawl,1]
ytp <- xyl[indtrawl,2]

# jtout2in <- rep(0,length(indtrawl))
# for (j in 1:length(indtrawl)){
#   dj <- sqrt((xtrawl-xtp[j])^2 + (ytrawl-ytp[j])^2)
#    k <- which(dj == min(dj))
#    jtout2in[j] <- k
# }

xylnew <- tabdatax$xyl
xylnew[1,]<-c(xtromso,ytromso,NA)
xylnew[dim(xylnew)[1],]<-c(xtromso,ytromso,NA)
xtrawlout <- tabdatax$xtrawlout
ytrawlout <- tabdatax$ytrawlout
dtrawlout <- tabdatax$dtrawlout
x <- c(xtromso,tabdatax$xyl[,1],xtromso)
y <- c(ytromso,tabdatax$xyl[,2],ytromso)
xold <- x
yold <- y

# segment moved as text to bottom of script

# identifies indices to x and y to bottom trawl (2) and turning points (1)
indturnbott <- rep(1,length(x))

x97 <- xtrawl
y97 <- ytrawl
fac <- 1
for (j in 1:ntrawl){
  dj <- sqrt((x-x97[j]*fac)^2 + (y-y97[j]*fac)^2)
  k <- which(dj == min(dj))
  indturnbott[k] = 2
}
lb <- xy2lb(xbott*fac,ybott*fac,lonm,70)
lonbott = lb[,1]
latbott = lb[,2]
xybott75 = lb2xy(lonbott,latbott,lonm,latm)
xbj <- xybott75[,1]
ybj <- xybott75[,2]
for (j in 1:ntrawlbj){
  dj <- sqrt((x-xbj[j])^2 + (y-ybj[j])^2)
  k <- which(dj == min(dj))
  indturnbott[k] = 2
  #indturnbott[k] = 4
}

tid <- sum(sqrt(diff(x)^2+diff(y)^2))/vel/24+((length(xtrawl)+ntrawlbj)*1.5)/24
print(tid)

#plot.new()
#quartz(ifig)
#ifig <- 1
#quartz()
#dev.new()
plot(x,y,col="black",pch=16,cex=1,xlim=c(-120,220))
lines(x,y,col="black")
points(xtrawlout,ytrawlout,col="red",pch=16,cex=1)

#enrunoutput <- list("x"=x,"y"=y,"indturnbott"=indturnbott,"tabdatax"=tabdatax)
#enrunoutput <- list("x"=x,"y"=y,"indnew"=indnew,"indturnbott"=indturnbott,"tabdatax"=tabdatax)

#tabdatax <- enrunoutput$tabdatax
tx <- tabdatax
lon <- tx$lon
lat <- tx$lat
x <- tx$x
y <- tx$y
londeg <- tx$londeg
lonmin <- tx$lonmin
latdeg <- tx$latdeg
latmin <- tx$latmin
dyp <- tx$dyp
trawlstring <- tx$trawlstring
outformat <- tx$outformat
outprint <- tx$outprint
xyl <- tx$xyl
indrndx <- tx$indrndx
indtrawlx <- tx$indtrawlx
indturnx <- tx$indturnx
indout <- tx$indout
indoutmode <- tx$indoutmode
xtrawlout <- tx$xtrawlout
ytrawlout <- tx$ytrawlout
dtrawlout <- tx$dtrawlout
xcross <- tx$xcross
ycross <- tx$ycross
pointmode <- tx$pointmode
indlat <- tx$indlat
xbott <- tx$xbott
ybott <- tx$ybott

# finds transect index to inside bottom trawl, outside bottom trawl and turning points
# trtype = 0) Tromsø, 1) turning points, 2) inside bottom trawl egga, 3) outside
# bottom trawl egga, 4) bottom trawl Bear Island trench

f <- 6400/1.852
ntr <- length(lon)
#le <- lbdsind[,1]
#be <- lbdsind[,2]
xytr <- lb2xy(lon,lat,lonm,latm)
xtr <- xytr[,1]
ytr <- xytr[,2]
dtr <- rep(0,ntr)

neout <- length(xtrawlout)
nein <- length(xtrawl)
jtrawlout <- rep(0,neout)
dtrawl = lbdsind[,3]
for (j in 1:neout){
  dj <- (xtrawl-xtrawlout[j])^2 + (ytrawl-ytrawlout[j])^2
  jtrawlout[j] <- which(dj == min(dj))
}
dtrawlout <- dtrawl[jtrawlout]
jtrawlin <- setdiff(union(1:nein,jtrawlout),intersect(1:nein,jtrawlout))
xtrawlin <- xtrawl[jtrawlin]
ytrawlin <- ytrawl[jtrawlin]
dtrawlin <- dtrawl[jtrawlin]
#xtrawlout <- xtrawl[jtrawlout]
#ytrawlout <- ytrawl[jtrawlout]

#depth <- rep(0,ntr)
#depth[jtrawlin] = dtrawlin
nein = nein - neout

jtrout <- rep(0,neout)
for (j in 1:neout){
  dj=(xtr-xtrawlout[j])^2+(ytr-ytrawlout[j])^2 
  jtrout[j] = which(dj == min(dj))
}
xtr[jtrout] = xtrawlout
ytr[jtrout] = ytrawlout
dtr[jtrout] = dtrawlout

jtrin <- rep(0,nein)
for (j in 1:nein){
  dj = (xtr-xtrawlin[j])^2+(ytr-ytrawlin[j])^2
  k = which(dj == min(dj))
  jtrin[j] = k[1]
}
xtr[jtrin] = xtrawlin
ytr[jtrin] = ytrawlin
dtr[jtrin] = dtrawlin

lb <- xy2lb(xbott*f,ybott*f,lonm,70)
xybott75 <- lb2xy(lb[,1],lb[,2],lonm,latm)
xbott75 <- xybott75[,1]
ybott75 <- xybott75[,2]
nbott75 <- length(xbott75)
dbott75 <- rep(400,nbott75)
jbott <- rep(0,nbott75)
for (j in 1:nbott75){
  dj = (xtr-xbott75[j])^2 + (ytr-ybott75[j])^2
  jbott[j] = which(dj==min(dj))
}
xtr[jbott] = xbott75
ytr[jbott] = ybott75
dtr[jbott] = 400

trtype <- rep(0,ntr)
trtype[jtrin] <- 2
trtype[jtrout] <-3
trtype[which(trtype == 0)] = 1
trtype[jbott] = 4
trtype[1] = 0
trtype[ntr] = 0
j0 <- which(trtype == 0)
j1 <- which(trtype == 1)
j2 <- which(trtype == 2)
j3 <- which(trtype == 3)
j4 <- which(trtype == 4)

plot(xtr,ytr)
lines(xtr,ytr)
points(xtr[j2],ytr[j2],pch=16,col = 'red')
points(xtr[j3],ytr[j3],pch=16,col = 'blue')
points(xtr[j4],ytr[j4],pch=16,col = 'magenta')

lbtr <- xy2lb(xtr,ytr,lonm,latm)
ltr <- lbtr[,1]
btr <- lbtr[,2]

#print(cbind(ltr,btr,dtr,trtype))

plot(ltr,btr)
lines(ltr,btr)
points(ltr[j2],btr[j2],pch=16,col = 'red')
points(ltr[j3],btr[j3],pch=16,col = 'blue')
points(ltr[j4],btr[j4],pch=16,col = 'magenta')

z <- zigzagout
xyzl68 <- z$xyzl68
xyzr68 <- z$xyzr68
xyrnd68 <- z$xyrnd68
xyzl705 <- z$xyzl705
xyzr705 <- z$xyzr705
xyrnd705 <- z$xyrnd705
xyzl735 <- z$xyzl735
xyzr735 <- z$xyzr735
xyrnd735 <- z$xyrnd735
xyzl76 <- z$xyzl76
xyzr76 <- z$xyzr76
xyrnd76 <- z$xyrnd76

write.csv(lon,'lon.csv')
write.csv(lat,'lat.csv')
write.csv(x,'x.csv')
write.csv(y,'y.csv')
write.csv(londeg,'londeg.csv')
write.csv(lonmin,'lonmin.csv')
write.csv(latdeg,'latdeg.csv')
write.csv(latmin,'latmin.csv')
write.csv(dyp,'dyp.csv')
write.csv(trawlstring,'trawlstring.csv')
write.csv(outformat,'outformat.csv')
write.csv(outprint,'outprint.csv')
write.csv(xyl,'xyl.csv')
write.csv(indrndx,'indrndx.csv')
write.csv(indtrawlx,'indtrawlx.csv')
write.csv(indturnx,'indturnx.csv')
write.csv(indout,'indout.csv')
write.csv(indoutmode,'indoutmode.csv')
write.csv(xtrawlout,'xtrawlout.csv')
write.csv(ytrawlout,'ytrawlout.csv')
write.csv(dtrawlout,'dtrawlout.csv')
write.csv(xcross,'xcross.csv')
write.csv(ycross,'ycross.csv')
write.csv(pointmode,'pointmode.csv')
write.csv(indlat,'indlat.csv')
write.csv(xbott,'xbott.csv')
write.csv(ybott,'ybott.csv')
write.csv(ltr,'ltr.csv')
write.csv(btr,'btr.csv')
write.csv(j0,'j0.csv')
write.csv(j1,'j1.csv')
write.csv(j2,'j2.csv')
write.csv(j3,'j3.csv')
write.csv(j4,'j4.csv')

write.csv(xyzl68,'xyzl68.csv')
write.csv(xyzr68,'xyzr68.csv')
jrnd <- which(as.numeric(!is.na(xyrnd68[,2]))>0)
write.csv(xyrnd68[jrnd,],'xyrnd68.csv')
write.csv(xyzl705,'xyzl705.csv')
write.csv(xyzr705,'xyzr705.csv')
jrnd <- which(as.numeric(!is.na(xyrnd705[,2]))>0)
write.csv(xyrnd705[jrnd,],'xyrnd705.csv')
write.csv(xyzl735,'xyzl735.csv')
write.csv(xyzr735,'xyzr735.csv')
jrnd <- which(as.numeric(!is.na(xyrnd735[,2]))>0)
write.csv(xyrnd735[jrnd,],'xyrnd735.csv')
write.csv(xyzl76,'xyzl76.csv')
write.csv(xyzr76,'xyzr76.csv')
jrnd <- which(as.numeric(!is.na(xyrnd76[,2]))>0)
write.csv(xyrnd76[jrnd,],'xyrnd76.csv')

write.csv(trtype,'trtype.csv')
write.csv(lbdsind,'lbdsind.csv')

saveRDS(zigzagout,file="zigzagout.RData")
saveRDS(strata,file="strata.RData")

#zigzagout <- readRDS('zigzagout.RData')

enrunoutput <- list("x"=x,"y"=y,"indturnbott"=indturnbott,"tabdatax"=tabdatax,
"trtype"=trtype,"j0"=j0,"j1"=j1,"j2"=j2,"j3"=j3,"j4"=j4,"xytrawl"=xytrawl,
"xydtrawl"=xydtrawl,"lbdsind"=lbdsind,"xtr"=xtr,"ytr"=ytr,"dtr"=dtr,
"zigzagout"=zigzagout)

ntr <- length(ltr)
jtr <- union(j2,union(j3,j4))
trawl <- rep(0,ntr)
trawl[jtr] <- 1
xy <- lb2xy(ltr,btr,lonm,latm)
x <- xy[,1]
y <- xy[,2]
dist <- sqrt(diff(x)^2+diff(y)^2)
dist <- c(0,dist)
distcum <- cumsum(dist)
trawlcum <- cumsum(trawl)
tidcum <- distcum/vel + trawlcum*1.5
tidj <- diff(tidcum)
tidj <- c(0,tidj)
distj <- diff(distcum)
distj <- c(0,distj)

latdec <- round(btr*1000)/1000
londec <- round(ltr*1000)/1000
distcum <- round(distcum*10)/10
distj <- round(distj*10)/10
tidcum <- round(tidcum*10)/10
tidj <- round(tidj*10)/10
dyp <- read.csv('dyp.csv')
dyp <- dyp[,2]

rutetabell <- data.frame(latdec,londec,dyp,trawl,distj,distcum,tidj,tidcum)
#rutetabell <- cbind(latdec,londec,dyp,trawl,distj,distcum,tidj,tidcum)

soner <- c('Tromsø-trål 1','lat 68-70_5','lat 70_5-73_5','lat 73_5-76','lat 76-80','lat 80 - Bjrenna','Bjrenna','Bjrenna-Tromsø')
hr <- c('hr','hr','hr','hr','hr','hr','hr','hr')
tid1 <- tidcum[j2[1]]
tid705 <- tidcum[min(which(latdec >= 70.5))]
tid735 <- tidcum[min(which(latdec >= 73.5))]
tid76 <- tidcum[min(which(latdec >= 76))]
ind80 <- max(which(latdec<=80 & londec < 15))
tid80 <- tidcum[ind80]
tid2 <- tid705 - tid1
tid3 <- tid735 - tid2
tid4 <- tid76 - tid3
tid5 <- tid80 - tid4
tid80_bjrenna <- max(tidj[ind80:(ntr-10)])
tid6 <- tid80_bjrenna
indbjentrance <- which(tidj == tid80_bjrenna)
cumtidbjexit <- tidcum[ntr-1]
tidbjrenna <- cumtidbjexit - tidcum[indbjentrance]
tid7 <- tidbjrenna
tidbjrenna_tromso <- tidj[ntr]
tid8 <- tidbjrenna_tromso
tider <- c(tid1,tid2,tid3,tid4,tid5,tid6,tid7,tid8)
sonetider <- data.frame(soner,c(tid1,tid2,tid3,tid4,tid5,tid6,tid7,tid8),hr)

#sonetider <- cbind(as.matrix(soner),as.matrix(tider))

save(rutetabell,file='rutetabell.Rda')
save(sonetider,file = 'sonetider.RData')

#print(cbind(ltr,btr,dtr,trtype))
#print(rutetabell)
#print(sonetider)
print(c('totalt',round(tid*100)/100, 'døgn'))
print(btr[which(abs(btr-70.5)<1e-6|abs(btr-73.5)<1e-6|abs(btr-76)<1e-6)])

acout <- acstrat2csv()
lr <- read.csv('lr.csv')
print(lr[,2])

#print(zigzagout$xyrn76)
#dum <- btr[which(abs(btr-70.5)<-.01)|abs(btr-73.5)<.01|abs(btr-76)<.01]
#dum <- btr[which(abs(btr-70.5)<.01|abs(btr-73.5)<.01|abs(btr-76)<.01)]

#rutetabell
#sonetider
#return(zigzagout)
return(enrunoutput)

}
# find

# sluttmode <- 1;  # 8.2.2025
# finner ikke ut av denne
#if (sluttmode >0){
  
# Removes wrong overlaps, indnew takes out the correct indices
  
#  indoverlap = 0
#  
#  if (indoverlap > 0){
#    n <- length(x)
#    xy <- x + 500*y      # reduces 2D to 1D problem
#    xyu <- unique(xy)    # the unique xy-value
#    nu  <- length(xyu)   # nu < n if there are overlaps
#    nou <- rep(1,nu)     # number of overlaps for each unique xy-value
#    for (j in 1:nu){
#      indj <- which(xy == xyu[j])
#      nou[j] <- length(indj)
#    }
#    j2 <- which(nou > 1)
#    nj2 <- length(j2)
#    if (nj2>0){
      #  j12 <- cbind(rep(1,nj2),rep(1,nj2))  # (nj2,2) matrix with indices to duplicate (x,y)
#      j12 <- cbind(rep(1,nj2),rep(1,nj2))  # (nj2,2) matrix with indices to duplicate (x,y)
#      for (j in 1:nj2){
#        indj2 <- which(xy == xyu[j2[j]])
#        j12[j,] <- indj2
#      }
#    }
#    jout <- which(diff(t(j12)) > 2)  # finds which duplicates that deviate by more than 2 indices
#    jout <- j12[jout,2]              # picks out the last duplicate index as outlier
#    indnew <- setdiff(1:n,jout)      # makes new correct indices with corrct duplicates
#    indnew <- append(indnew,n)       # the last Tromso value is an excuse and must be re-inset
#    x <- x[indnew]
#    y <- y[indnew]
#  }
  #indnew
  # end sluttmode. 8.2.2025




