enrunelvarfinal <- function(newmode){
# Beregner Egganord randomisert toktrute med start og stopp i Tromsø
# Starter mot sørligste punkt (68 deg N), går nordover til
# 80 deg N langs Eggakanten, deretter til Bjørnøyrenna vest-øst og retur Tromsø
# Kombinasjon av bunntråltrekk og sikk sakk akustikktransekt 
  
library('pracma')

bottmode <- 1               # Alf metode for valg av bunntrålposisjoner i Bjrenna
inputout <- enruninput(newmode) # input som fremgår nedenfor:
load(here::here('output','ninstrat.RData'))   # antall tråltrekk pr. Egga-stratum
load(here::here('output','dsnm.RData'))       # oppløsning i nmi i 4 hovedområder langs Eggakanten
load(here::here('output','dypmax.RData'))     # avgrensning mot vest i de 4 hoved-Eggaområdene
load(here::here('output','smode.RData'))      # krum eller rettlinja hovedretning i de 4 hovedomr.
load(here::here('output','vel.RData'))        # seilehastighet i knop
load(here::here('output','dyext.RData'))      # helpevariabel for sikksakkkonstruksjon
load(here::here('output','ntrawlbj.RData'))   # antall tråltrekk i Bjørnøyrenna
load(here::here('output','tidbjrenna.RData')) # seiletimer til rådighet i Bjørnøyrenna eks tråltrekk

ntrawl <- sum(ninstrat)     # totalt antall tråltrekk Eggakanten
printmode = 0;
lonm <- 15                  # (lonm,latm) = tangeringspunkt for tangentplan til jorda
latm <- 75                  # for transformasjon (lon,lat) <-> (x,y)

# geografiske data for Tromsø, x og y generelt i jordradier, lon og lag i desimalgrader
load(here::here('data','xylonlattromso.RData'))
xtromso<-xylonlattromso$xtromso
ytromso<-xylonlattromso$ytromso
lontromso<-xylonlattromso$lontromso
lattromso<-xylonlattromso$lattromso

output1<-Trawlposcreate(ninstrat) # NB! Kun Eggakanten
xytrawl<-output1$xytrawl        # ntrawl X 2 matrise med x og y i kol. 1 og 2
xydtrawl <- output1$xydtrawl    # ntrawl X 3 matrise, kol: x,y,dyp
lbdsind<-output1$lbdsind        # ntrawl X 5 matrise, kol: lon,lat,dyp,strat,eggaind
zigzagout<-zigzagbatchrevx()    # se info i zigzagbatchrevx.R
substratcsvstore(zigzagout)
strata <-stratcumnew(zigzagout,xytrawl) # se info i stratcumnew.R

xyl<-mindist(strata)  # kronologiske toktrutepunkt, (x,y), l = 1:4 for eggaområder,
                      # eksklusive outliers, se info i mindist.R

# data2tablenew inkluderer Bjørnøyrenna og lager tabeller for skipper/toktleder
output3<-data2tablenew(xyl,vel,tidbjrenna,ntrawlbj,printmode,bottmode,zigzagout)
                      # se info i data2tablenew.R
tabdatax<-output3$tabdatax

load(here::here('output','xytrawl.RData')) # trålposisjoner Eggakanten
xtrawl <- xytrawl[,1]
ytrawl <- xytrawl[,2]
xbott <- xtrawl
ybott <- ytrawl
lonlat<- xy2lb(xtrawl,ytrawl,lonm,latm)
xtrawlout <- tabdatax$xtrawlout                 # trålposisjoner langs Egga-kanten
ytrawlout <- tabdatax$ytrawlout                 # utenfor akustikkområdet
dtrawlout <- tabdatax$dtrawlout                 # d = dybde

xyl <- tabdatax$xyl               # oppdatert xyl inklusive outliers, eksklusive Tromsø
x <- c(xtromso,xyl[,1],xtromso)   # utvider (xy) i (xyl) med Tromsø først
y <- c(ytromso,xyl[,2],ytromso)   # og Tromsø sist

# Total time (in hrs) for whole route, bottom trawl hauls inclusive
tid <- sum(sqrt(diff(x)^2+diff(y)^2))/vel/24+((length(xtrawl)+ntrawlbj)*1.5)/24
print(tid)

plot(x,y,col="black",pch=16,cex=1,xlim=c(-120,220))
lines(x,y,col="black")
points(xtrawlout,ytrawlout,col="red",pch=16,cex=1)

tx <- tabdatax              # utvariabel (liste) fra data2tablenew
lon <- tx$lon               # kronologisk lon og lat for hele ruta
lat <- tx$lat
x <- tx$xyl                 # kronologsik x og y for hele ruta
y <- tx$y
londeg <- tx$londeg         # heltallsverdi for lengdegrad (floor(lon))
lonmin <- tx$lonmin         # heltallsverdi for breddegrad (floor(lat))
latdeg <- tx$latdeg         # desimalminutter lengdegrad
latmin <- tx$latmin         # desimalminutter btreddegrad
dyp <- tx$dyp

xtrawlout <- tx$xtrawlout   # (xtrawlout,ytrawlout,dtrawlout):
ytrawlout <- tx$ytrawlout   # posisjoner og dyp til Eggatråltrekk utenfor ac.omr
dtrawlout <- tx$dtrawlout
xcross <- tx$xcross         # (xcross,ycross) = punkt på toktruta uten outliers
ycross <- tx$ycross         # som er nærmest (xtrawlout,ytrawlout)
xbj <- tx$xbott             # (xbj,ybj) = bunntrålposisjoner Bjørnøyrenna
ybj <- tx$ybott

# finds transect index to inside bottom trawl, outside bottom trawl and turning points
# trtype = 0) Tromsø, 1) turning points, 2) inside bottom trawl egga, 3) outside
# bottom trawl egga, 4) bottom trawl Bear Island trench

# Endelig toktrute med x, y og d i kronologisk l´rekkefølge
f <- 6400/1.852
ntr <- length(lon)
xytr <- lb2xy(lon,lat,lonm,latm)
xtr <- xytr[,1]
ytr <- xytr[,2]
dtr <- rep(0,ntr)

# Finner korrekt indeks og (x,y,d) til bunntrålposisjoner langs Eggakanten
# in: posisjoner innenfor akustikkområdet
# out: posisjoner utenfor akustikkområdet
neout <- length(xtrawlout)  # antall tråltrekk utenfor akustikkområdet
nein <- length(xtrawl)      # totalt antall bunntråltrekk, justeres lenger ned
jtrawlout <- rep(0,neout)
dtrawl = lbdsind[,3]        # dybde
# Finner trålindeks til outliers
for (j in 1:neout){
  dj <- (xtrawl-xtrawlout[j])^2 + (ytrawl-ytrawlout[j])^2
  jtrawlout[j] <- which(dj == min(dj))
}
dtrawlout <- dtrawl[jtrawlout]
# Finner trålindeks til inliers
jtrawlin <- setdiff(union(1:nein,jtrawlout),intersect(1:nein,jtrawlout))
xtrawlin <- xtrawl[jtrawlin]
ytrawlin <- ytrawl[jtrawlin]
dtrawlin <- dtrawl[jtrawlin]
nein = nein - neout         # justerer nein til antall tråltrekk innafor akuomr

# Finner toktruteindeks jtrout til outliers
jtrout <- rep(0,neout)
for (j in 1:neout){
  dj=(xtr-xtrawlout[j])^2+(ytr-ytrawlout[j])^2 
  jtrout[j] = which(dj == min(dj))
}
xtr[jtrout] = xtrawlout
ytr[jtrout] = ytrawlout
dtr[jtrout] = dtrawlout

# Finner toktruteindeks jtrin til inliers
jtrin <- rep(0,nein)
for (j in 1:nein){
  dj = (xtr-xtrawlin[j])^2+(ytr-ytrawlin[j])^2
  k = which(dj == min(dj))
  jtrin[j] = k[1]
}
xtr[jtrin] = xtrawlin
ytr[jtrin] = ytrawlin
dtr[jtrin] = dtrawlin

# Finner toktruteindeks jbj til bunntråltrekk i Bjørnøyrenna
lb <- xy2lb(xbj*f,ybj*f,lonm,70)
xybj75 <- lb2xy(lb[,1],lb[,2],lonm,latm)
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

# Toktrutevariabel med rutepunkt kategorier
trtype <- rep(0,ntr)            
trtype[which(trtype == 0)] = 1  # 1)  akustikkvendepunkt
trtype[jtrin] <- 2              # 2)  inlier tråltrekk Egga 
trtype[jtrout] <-3              # 3)  outlier tråltrekk Egga
trtype[jbj] = 4                 # 4)  tråltrekk Bjørnøyrenna
trtype[1] = 0
trtype[ntr] = 0
j0 <- which(trtype == 0)        # 0)  Tromsø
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
ltr <- lbtr[,1]                   # (ltr,btr) = (lon,lat) for hele ruta t/r
btr <- lbtr[,2]                   # type punkt i trtype, se litt lenger opp

plot(ltr,btr)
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
write.csv(dyp,      file.path(op,'dyp.csv'))
write.csv(xyl,      file.path(op,'xyl.csv'))
write.csv(xtrawlout,file.path(op,'xtrawlout.csv'))
write.csv(ytrawlout,file.path(op,'ytrawlout.csv'))
write.csv(dtrawlout,file.path(op,'dtrawlout.csv'))
write.csv(xcross,   file.path(op,'xcross.csv'))
write.csv(ycross,   file.path(op,'ycross.csv'))
write.csv(xbott,    file.path(op,'xbott.csv'))
write.csv(ybott,    file.path(op,'ybott.csv'))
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


# Beregner tider og avstander og indekser for ulike punktkategorier
ntr <- length(ltr)                  # antall rutepunkt tromsø-tromsø
jtr <- union(j2,union(j3,j4))       # indeks til tråltrekk (j2 egga, j3 out, j4 bjrenna)
trawl <- rep(0,ntr)                 # initiering trålindeksvektor
trawl[jtr] <- 1                     # trålindeks
xy <- lb2xy(ltr,btr,lonm,latm)      # beregner londeg og latdeg
x <- xy[,1]       
y <- xy[,2]
dist <- sqrt(diff(x)^2+diff(y)^2)   # avstand fra punkt til punkt
dist <- c(0,dist)     
distcum <- cumsum(dist)             # kumulative avstander forrige til aktuelt punkt
trawlcum <- cumsum(trawl)           # vektor med kumulativt antall tråltrekk
trawlhrcum <- trawlcum*1.5          # vektor med kumulativt antall tråltimer
hrcum <- distcum/vel + trawlcum*1.5 # vektor med totalt kumulativt tidsforbruk i timer
achrcum <- hrcum - trawlhrcum       # vektor med akustisk kumlativt tidsforbruk i timer
hrj  <- diff(hrcum)                 # timeforbruk i seiletid (eks trål) fra punkt til punkt               
hrj <- c(0,hrj)                     # legger til 0 timer i Tromsø
distj <- diff(distcum)              # avstand fra punkt til punkt i nautiske mil
distj <- c(0,distj)

# Beregner tidsforbruk på ulike strekninger
soner <- c('Tromsø-lat 68','lat 68-70_5','lat 70_5-73_5','lat 73_5-76','lat 76-80','lat 80 - Bjrenna','Bjrenna','Bjrenna-Tromsø')
hr <- c('hr','hr','hr','hr','hr','hr','hr','hr')
tid1 <- hrcum[2] - hrcum[1]
tid705 <- hrcum[min(which(btr >= 70.5))]
tid735 <- hrcum[min(which(btr >= 73.5))]
tid76 <- hrcum[min(which(btr >= 76))]
ind80 <- max(which(lat<=80 & ltr < 15))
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
tider <- c(tid1,tid2,tid3,tid4,tid5,tid6,tid7,tid8)
sonetider <- data.frame(soner,c(tid1,tid2,tid3,tid4,tid5,tid6,tid7,tid8),hr)
save(sonetider,file=here::here('output','sonetider.RData'))

# hjelpevariable med tilpasset antall desimaler
lat <- round(btr*1000)/1000
lon <- round(ltr*1000)/1000
dist <- round(distcum*10)/10
distj <- round(distj*10)/10
hrcum <- round(hrcum*10)/10
hrj <- round(hrj*10)/10

dyp <- read.csv(here::here('output','dyp.csv'))
dyp <- dyp[,2]

rutetabell <- data.frame(lat,lon,dyp,trawl,distj,distcum,hrj,hrcum,trawlcum,achrcum,trawlhrcum)

save(rutetabell,file=here::here('output','rutetabell.Rda'))
write.csv(rutetabell,here::here('output','rutetabell.csv'))

print(cbind(ltr,btr,dtr,trtype))
print(rutetabell)
print(sonetider)
print(c('totalt',round(tid*100)/100, 'døgn'))

print('INPUT:')
print(ninstrat)
print(c(dsnm,dypmax,smode))
print(c(dyext,ntrawlbj,inputout$tidbjrenna))

return(enrunoutput)
}
