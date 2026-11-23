data2tablenew <- function(xyl,vel,tidbj,ntrawlbj,printmode,bottmode,zigzagout){
# Lager strukturvariabel med skippervennlige elementer for hele
# Egganor toktet, inklusive avgang og ankomst Tromsø og inklusive Bjørnøyrenna.

# INNPUTT
# xyl = nx3 matrise med kronologisk toktrute fra mindist.m
# vel = seilehastighet i knop (def: vel = 10)
# tidbj = tilgjengelig seiletid (akustikktransekt) i Bjørnøyrenna
# ntrawlbj = antall buntråltrekk i Bjørnøyrenna (tilleggstid: 1.5 hr/trekk)
# printmode = 0) ingen ruteliste, 1) liste med hele toktruta

# UTPUTT
# tabdata = strukturfil basert på xyl
# tabdatax = oppdatert strukturfil som tar med "outlier" tråltrekk

load(here::here('output', 'lbdsind.RData'))
load(here::here('output', 'xytrawl.RData'))
load(here::here('data',   'xylonlattromso.RData'))
xtromso<-xylonlattromso$xtromso
ytromso<-xylonlattromso$ytromso
lontromso<-xylonlattromso$lontromso
lattromso<-xylonlattromso$lattromso
load(here::here('data', 'bjrennainput.RData'))
# NB bjrennainput koordinater i jordradius enheter
bjrennainput<-bjrenna[[1]]
f <- 6400/1.852 # faktor fra jordradius til nautiske mil

xtrawl <- xytrawl[,1]
ytrawl <- xytrawl[,2]
dtrawl <- lbdsind[,3]# dyp
strbottomtrawl <- 'bottom trawl'

str <- rbind("turning point","bottom trawl","random point")
z <- zigzagout# se zigzagbatchrev
lonm <- 15
latm <- 75

# tråldata
fac <- 6400/1.852
x97 <- xytrawl[,1]# trålposisjoner nm
y97 <- xytrawl[,2]#     "-"
l97 <- lbdsind[,1]# lengdegrad
b97 <- lbdsind[,2]# breddegrad
d97 <- lbdsind[,3]# dyp

ntrawl <- length(x97)# antall tråltrekk totalt (Eggakanten)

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

# RANGING OF EGGA TRAWL POSITIONS AND IDENTIFICATION OF OUTLIERS
aabb <- sort(indtrawl,index.return=T)
aa <- aabb$x
bb <- aabb$ix
indpos <- which(indtrawl > 0)
# identifies Egga trawl locations outside the acoustic area
jout <- setdiff(union(1:ntrawl,indpos),intersect(1:ntrawl,indpos))

# test 24 feb 2025
# jout <- indpos
#jout <- indtrawl

# OUTLIER ROUTE LOCATIONS, ROUTE INDEXING
l97out <- l97[jout]
b97out <- b97[jout]
d97out <- d97[jout]
xtrawlout <- x97[jout]
ytrawlout <- y97[jout]
dtrawlout <- d97out

# tabdata is important output "list" variable
#Sys.sleep(5)
tabdata<-c()
if (length(jout) > 0){
  tabdata$xtrawlout <- xtrawlout
  tabdata$ytrawlout <- ytrawlout    
  tabdata$dtrawlout <- dtrawlout
}

# ROUTE INDEXING
indtrawl <- indtrawl[indpos]
dyptrawl <- dyptrawl[indpos]
#dyptrawl = lbdsind(bb(indpos),3);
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

#    [indout,indoutmode,xcross,ycross,tabdatax,xyl,dyp]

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
  tabdatax.dyp <- dyp
  tabdatax.trawlstring <- trawlstring

  #if length(jout) > 0
  tabdatax$indout <- indout
  tabdatax$indoutmode <- indoutmode
  tabdatax$xtrawlout <- xtrawlout
  tabdatax$ytrawlout <- ytrawlout
  tabdatax$dtrawlout <- dtrawlout
  tabdatax$xcross <- xcross
  tabdatax$ycross <- ycross
  #end
}

# bjornoyrenna
xpoly <- bjrennainput$xpoly
ypoly <- bjrennainput$ypoly
upoly <- bjrennainput$upoly
vpoly <- bjrennainput$vpoly
urect <- bjrennainput$urect
vrect <- bjrennainput$vrect
x0bj <- bjrennainput$x0
y0bj <- bjrennainput$y0
tet <- bjrennainput$tet
trawlmode <- bjrennainput$trawlmode
nrow <- bjrennainput$nrow
ncol <- bjrennainput$ncol
vel <- bjrennainput$vel
ifig <- 12

bottmode <- 1
f <- 6400/1.852
#output<-zigzagrectxrev(xpoly,ypoly,upoly,vpoly,urect,vrect,x0bj,y0bj,tet,vel,tidbj,trawlmode,ifig,nrow,ncol,ntrawlbj,bottmode,0)
output<-zigzagrectxrev(xpoly,ypoly,upoly,vpoly,urect,vrect,x0bj,y0bj,tet,vel,tidbj,ifig,ntrawlbj,bottmode,0)
xzig<-output$xzig
yzig<-output$yzig
uzig<-output$uzig
vzig<-output$vzig
xbott<-output$xbott
ybott<-output$ybott
xzb<-output$xzb
yzb<-output$yzb
indbott<-output$indbott

lonlat<- xy2lb(xzb*f,yzb*f,15,70)
lonzb<-lonlat[,1]
latzb<-lonlat[,2]

nbj <- length(xzb)
indbj <- rep(0,nbj)
indbj[indbott] <- 2
indbj[setdiff(union(1:nbj,indbott),intersect(1:nbj,indbott))] <- 1
bjstring <- c()
str1 <- 'turning point'
str2 <- 'bottom trawl'

bjstring <- c()

bjstring[indbj==1]<-str1
bjstring[indbj==2]<-str2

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
#pointmode[which(trawlstring == "bottom trawl ")] <- 2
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
#tabdatax.indtrawlx = indtrawlx
#tabdatax.indturnx = indturnx
tabdatax$indlat = rbind(0,xyl[,3],0)
indlat <- tabdatax$indlat
tabdatax$xbott = xbott
tabdatax$ybott = ybott

output<-list("tabdata"=tabdata,"tabdatax"=tabdatax)
return(output)
}

#ltur<-length(indxyl)-length(indtrawl)
#str1 <- 'turning point'
#str2 <- 'bottom  trawl'
#str3 <- 'random  point'

#trawlstring <- repmat(str[1],nxyl)
#trawlstring[indtr] <- str[2]
#trawlstring[indtur] <- str[1]

#trawlstring[indtur]<-str1
#trawlstring[indtr]<-str2
#trawlstring[jout]<-str3

# for (j in 1:nxyl){
# trawlstring <- rbind(trawlstring,as.character(indxyl[j]+1))
# }

#tabdata.outformat in '%i\t%i\t%6.3f\t%i\t%6.3f\t%i\t%s\n'){
#tabdata.outprint in 'for (j in 1:length(londeg);fprintf(outformat,londeg(j),lonmin(j),latdeg(j),latmin(j),dyp(j),(trawlstring(j,:)));}'){
# tabdata.howtocreateroute2019m = fileread('/Users/alfhar/Desktop/alf/tokt/egganor2019/HOW_TO_CREATE_ROUTE2019.m');
# tabdata.zigzagbatchm = fileread('/Users/alfhar/Desktop/alf/tokt/egganor2019/zigzagbatch.m');
# tabdata.zigzagxm = fileread('/Users/alfhar/Desktop/alf/tokt/egganor2017/zigzagx.m');
# tabdata.stratcumm = fileread('/Users/alfhar/Desktop/alf/tokt/egganor2019/stratcum.m');
# tabdata.mindistm = fileread('/Users/alfhar/Desktop/alf/tokt/egganor2019/mindist.m');
# tabdata.data2tablem = fileread('/Users/alfhar/Desktop/alf/tokt/egganor2019/data2table.m');
# tabdata.routemapm = fileread('/Users/alfhar/Desktop/alf/tokt/egganor2019/routemap.m');
# tabdata.travsalesor19m = fileread('/Users/alfhar/Desktop/alf/tokt/egganor2019/travsalesor19.m');
# tabdata.testrunm = fileread('/Users/alfhar/Desktop/alf/tokt/egganor2019/testrun.m');

#    xylnew <- rbind(rep(0,3), tabdatax$xyl, rep(0,3))
#dyp <- tabdatax$dyp
#trawlstring <- tabdatax$trawlstring
#end

#xylnew = [zeros(1,3); tabdatax.xyl; zeros(1,3)];
#nc = length(xcross);
#dyp = tabdatax.dyp;
#trawlstring = tabdatax.trawlstring;
