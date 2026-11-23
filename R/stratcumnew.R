stratcumnew <- function(zigzagout,xytrawl){
# Fletter sammen all nødvendig sikksakk og trålposisjon data

# INNPUTT
# xytrawl = 97X2 matrise med posisjoner til 97 tråltrekk i jordradianer
# zigzagout = strukturfil med feltene gjengitt i lista nedenfor,
#   se innputt til zigzagx.m for nærmere forklaring.
#   Eks: xyrnd68 angir de tilfeldig valgte vendepunktene i strata mellom
#   breddegrad 68 og 70.5, med en tilfeldig posisjon innen hvert segment
#   avgrenset av området mellom to påfølgende verdier av xycl68 og xycr68.
#   Felt:

    # xyc68
    # xycl68
    # xycr68
    # xyzl68
    # xyzr68
    # xacstrat68
    # yacstrat68
    # xyrnd68
    # xyls68
    # xyrs68
    # xyln68
    # xyrn68
    # xyc705
    # xycl705
    # xycr705
    # xyzl705
    # xyzr705
    # xacstrat705
    # yacstrat705
    # xyrnd705
    # xyls705
    # xyrs705
    # xyln705
    # xyrn705
    # xyc735
    # xycl735
    # xycr735
    # xyzl735
    # xyzr735
    # xacstrat735
    # yacstrat735
    # xyrnd735
    # xyls735
    # xyrs735
    # xyln735
    # xyrn735
    # xyc76
    # xycl76
    # xycr76
    # xyzl76
    # xyzr76
    # xacstrat76
    # yacstrat76
    # xyrnd76
    # xyls76
    # xyrs76
    # xyln76
    # xyrn76

# UTPUTT
# strata = strukturfil med ordning av all stratainformasjon og med
#   følgende felt som også er strukturfiler:

#   strata.strat68l = strat68l;
#   strata.strat68r = strat68r;
#   strata.strat705l = strat705l;
#   strata.strat705r = strat705r;
#   strata.strat735l = strat735l;
#   strata.strat735r = strat735r;
#   strata.strat76l = strat76l;
#   strata.strat76r = strat76r;

#   Merk at l = left og r = right betegner om første sørligste sikksakk
#   starter til venstre eller høyre

# Eksempel
# strat.strat68l =

#  1×8 struct array with geographical segment fields:
#
#    xys        Sørligste ytterposisjoner (EW) av segment
#    xyn        Nordligste ytterposisjoner (EW) av segment
#    xyrnd      posisjon til tilfeldig vendepunkt i segment
#    xyt        posisjon til trålstasjoner i segment
#    xs         x-verdier til segmentpolygon
#    ys         y-verdier til segmentpolygon

load(here::here('data', 'uvsmooth.RData'))
load(here::here('data', 'xiyi6880.RData'))

begendmode <- 0 # dropper xytbegin og xytend seksjoner
z <- zigzagout
f <- 6400/1.852
x97 <- xytrawl[,1]/f
y97 <- xytrawl[,2]/f
lonm <- 15
latm <- 75

#print('start 68 left')
# 68-70.5 LEFT
xyzl <- z$xyzl68
xylrnd <- z$xyrnd68
xyls <- z$xyls68
xyln <- z$xyln68
njsub <- z$njsub68
jsin <- which(xyzl[,2] > xyls[2] & xyzl[,2] < xyln[2])
js1 <- jsin[1]-1
js2 <- jsin[length(jsin)]
jstrat <-seq(js1,js2)
strat68l<-vector(mode = "list", length = length(jstrat))
xysubs <- c() # possible additional poins in southern substratum
xysubn <- c() # possible additional points in northern substratum
for (js in 1:length(jstrat)) {
  k <- jstrat[js]
  xys <- xyzl[k,]
  xyn <- xyzl[k+1,]
  xyrnd <- xylrnd[k,]
  nj <- njsub[k]
  if (js == 1) {
    xys <- xyls
  }
  if (js == length(jstrat)) {
    xyn <- xyln
  }
  strat68l[[js]]$xys <- as.array(xys)
  strat68l[[js]]$xyn <- as.array(xyn)
  strat68l[[js]]$nj <- nj
  xs <- as.vector(z$xacstrat68[[k]][,1])
  ys <- as.vector(z$yacstrat68[[k]][,1])
  strat68l[[js]]$xs <- as.array(xs)
  strat68l[[js]]$ys <- as.array(ys)
  inn <- which(inpolygon(x97,y97,xs,ys)==1)
  xyt <- as.matrix(cbind(x97[inn],y97[inn]))
  strat68l[[js]]$xyt <- xyt    
  strat68l[[js]]$xyrnd <- xyrnd
}

#print('strat 68 right')
# 68-70.5 RIGHT
xyzr <- z$xyzr68
xyrrnd <- z$xyrnd68
xyrs <- z$xyrs68
xyrn <- z$xyrn68
njsub <- z$njsub68
jsin <- which(xyzr[,2] > xyrs[2] & xyzr[,2] < xyrn[2])
js1 <- jsin[1]-1
js2 <- jsin[length(jsin)]
jstrat <-seq(js1,js2,by=1)
strat68r<-vector(mode = "list", length = length(jstrat))
for (js in 1:length(jstrat)){
  k <- jstrat[js]
  xys <- xyzr[k,]
  xyn <- xyzr[k+1,]
  xyrnd <- xyrrnd[k,]
  nj <- njsub[k]
  if (js == 1) {
    xys <- xyrs
  }
  if (js == length(jstrat)) {
    xyn <- xyrn
  }
  strat68r[[js]]$xys <- as.array(xys)
  strat68r[[js]]$xyn <- as.array(xyn)
  strat68r[[js]]$nj <- nj
  strat68r[[js]]$xyrnd <- xyrnd
  xs <- as.vector(z$xacstrat68[[k]][,1])
  ys <- as.vector(z$yacstrat68[[k]][,1]) 
  inn <- which(inpolygon(x97,y97,xs,ys)==1)
  strat68r[[js]]$inn <- as.array(inn)
  strat68r[[js]]$xyt <- as.matrix(cbind(x97[inn], y97[inn]))
  strat68r[[js]]$xs <- as.array(xs)
  strat68r[[js]]$ys <- as.array(ys)
}

#print('strat 70.5 left')
# 70.5-73.5 LEFT
xyzl <- z$xyzl705
xylrnd <- z$xyrnd705
xyls <- z$xyls705
xyln <- z$xyln705
njsub <- z$njsub705
jsin <- which(xyzl[,2] > xyls[2] & xyzl[,2] < xyln[2])
js1 <- jsin[1]-1
js2 <- jsin[length(jsin)]
jstrat <- seq(js1,js2,by=1)
strat705l<-vector(mode = "list", length = length(jstrat))
for (js in 1:length(jstrat)){
  k <- jstrat[js]
  xys <- xyzl[k,]
  xyn <- xyzl[k+1,]
  xyrnd <- xylrnd[k,]
  nj = njsub[k]
  if (js == 1) {
    xys <- xyls
  }
  if (js == length(jstrat)) {
    xyn <- xyln
  }
  strat705l[[js]]$xys <- as.array(xys)
  strat705l[[js]]$xyn <-as.array(xyn)
  strat705l[[js]]$xyrnd <- as.array(xyrnd)
  strat705l[[js]]$nj = nj
  xs <- z$xacstrat705[[k]][,1]    
  ys <- z$yacstrat705[[k]][,1]
  inn <- which(inpolygon(x97,y97,xs,ys)==1)
  strat705l[[js]]$inn <- as.array(inn)
  strat705l[[js]]$xyt <- as.matrix(cbind(x97[inn], y97[inn]))
  strat705l[[js]]$xs <- as.array(xs)
  strat705l[[js]]$ys <- as.array(ys)
}

#print('strat 70.5 right')
# 70.5-73.5 RIGHT
xyzr <- z$xyzr705
xyrrnd <- z$xyrnd705
xyrs <- z$xyrs705
xyrn <- z$xyrn705
njsub <- z$njsub705
jnjp = as.numeric(which(njsub>0))
njsubp = njsub[jnjp]
jsin <- which(xyzr[,2] > xyrs[2] & xyzr[,2] < xyrn[2])
js1 <- jsin[1]-1
js2 <- jsin[length(jsin)]
jstrat <-seq(js1,js2,by=1)
strat705r<-vector(mode = "list", length = length(jstrat))
for (js in 1:length(jstrat)){
  k <- jstrat[js]
  xys <- xyzr[k,]
  xyn <- xyzr[k+1,]
  xyrnd <- xyrrnd[k,]
  nj <- njsub[k]
  if (js == 1) {
    xys <- xyrs
  }
  if (js == length(jstrat)) {
    xyn <- xyrn      
  }
  strat705r[[js]]$xys <- as.array(xys)
  strat705r[[js]]$xyn <- as.array(xyn)
  strat705r[[js]]$xyrnd <- as.array(xyrnd)
  strat705r[[js]]$nj <- nj
  xs <- as.vector(z$xacstrat705[[k]][,1])
  ys <- as.vector(z$yacstrat705[[k]][,1])
  inn <- which(inpolygon(x97,y97,xs,ys)==1)
  strat705r[[js]]$inn <- as.array(inn)
  strat705r[[js]]$xyt <- as.matrix(cbind(x97[inn], y97[inn]))
  strat705r[[js]]$xs <- as.array(xs)
  strat705r[[js]]$ys <- as.array(ys)
}

#print('strat 73.5 left')
# 73.5-76 LEFT
xyzl <- z$xyzl735
xylrnd <- z$xyrnd735
xyls <- z$xyls735
xyln <- z$xyln735
njsub <- z$njsub735
jsin <- which(xyzl[,2] > xyls[2] & xyzl[,2] < xyln[2])
js1 <- jsin[1]-1
js2 <- jsin[length(jsin)]
jstrat <- seq(js1,js2,by=1)
strat735l<-vector(mode = "list", length = length(jstrat))
for (js in 1:length(jstrat)){
  k <- jstrat[js]
  xys <- xyzl[k,]
  xyn <- xyzl[k+1,]
  xyrnd <- xylrnd[k,]
  nj <- njsub[k]
  if (js == 1) {
    xys <- xyls
  }
  if (js == length(jstrat)) {
    xyn <- xyln
  }
  strat735l[[js]]$xys <- as.array(xys)
  strat735l[[js]]$xyn <- as.array(xyn)
  strat735l[[js]]$xyrnd <- xyrnd
  strat735l[[js]]$nj <- nj
  xs <- as.vector(z$xacstrat735[[k]][,1])
  ys <- as.vector(z$yacstrat735[[k]][,1])
  inn <- which(inpolygon(x97,y97,xs,ys)==1)
  strat735l[[js]]$inn <- as.array(inn)
  strat735l[[js]]$xyt <-as.matrix(cbind(x97[inn], y97[inn]))
  strat735l[[js]]$xs <- as.array(xs)
  strat735l[[js]]$ys <- as.array(ys)
}

#print('strat 73.5 right')
# 73.5-76 RIGHT
xyzr <- z$xyzr735
xyrrnd <- z$xyrnd735
xyrs <- z$xyrs735
xyrn <- z$xyrn735
njsub <- z$njsub735
jsin <- which(xyzr[,2] > xyrs[2] & xyzr[,2] < xyrn[2])
js1 <- jsin[1]-1
js2 <- jsin[length(jsin)]
jstrat <-seq(js1,js2,by=1)
strat735r<-vector(mode = "list", length = length(jstrat))
for (js in 1:length(jstrat)){
  k <- jstrat[js]
  xys <- xyzr[k,]
  xyn <- xyzr[k+1,]
  xyrnd <- xyrrnd[k,]
  nj <- njsub[k]
  if (js == 1) {
    xys <- xyrs
  }
  if (js == length(jstrat)) {
    xyn <- xyrn
  }
  strat735r[[js]]$xys <-as.array(xys)
  strat735r[[js]]$xyn <- as.array(xyn)
  strat735r[[js]]$xyrnd <- xyrnd
  strat735r[[js]]$nj <- nj
  xs <- as.vector(z$xacstrat735[[k]][,1])
  ys <- as.vector(z$yacstrat735[[k]][,1])
  inn <- which(inpolygon(x97,y97,xs,ys)==1)
  strat735r[[js]]$inn <- as.array(inn)
  strat735r[[js]]$xyt <- as.matrix(cbind(x97[inn], y97[inn]))
  strat735r[[js]]$xs <- as.array(xs)
  strat735r[[js]]$ys <-as.array(ys)
}

#print('strat 76 left')
# 76-lat2 LEFT
xyzl <- z$xyzl76
xylrnd <- z$xyrnd76
xyls <- z$xyls76
xyln <- z$xyln76
njsub <- z$njsub76
xacstrat <- z$xacstrat76
yacstrat <- z$yacstrat76
jsin <- which(xyzl[,2] > xyls[2] & xyzl[,2] < xyln[2])
js1 <- jsin[1]-1
js2 <- jsin[length(jsin)]
jstrat <- seq(js1,js2,by=1)
njstrat <- length(jstrat)
strat76l<-vector(mode = "list", length = njstrat)
for (js in 1:length(jstrat)){
  k <- jstrat[js]
  xys <- xyzl[k,]
  xyn <- xyzl[k+1,]
  xyrnd <- xylrnd[k,]
  nj <- njsub[k]
  if (js == 1) {
    xys <- xyls
  }
  if (js == length(jstrat) ) {
    xyn <- xyln
  }
  strat76l[[js]]$xys <- as.array(xys)
  strat76l[[js]]$xyn <- as.array(xyn)
  strat76l[[js]]$xyrnd <- xyrnd
  strat76l[[js]]$nj <- nj
  xs <- as.vector(z$xacstrat76[[k]][,1])
  ys <- as.vector(z$yacstrat76[[k]][,1])
  inn <- which(inpolygon(x97,y97,xs,ys)==1)
  strat76l[[js]]$inn <- as.array(inn)
  strat76l[[js]]$xyt <- as.matrix(cbind(x97[inn], y97[inn]))
  strat76l[[js]]$xs <- as.array(xs)
  strat76l[[js]]$ys <- as.array(ys)
}

#print('strat 76 right')
# 76-lat2 RIGHT
xyzr <- z$xyzr76
xyrrnd <- z$xyrnd76
xyrs <- z$xyrs76
xyrn <- z$xyrn76
njsub <- z$njsub76
jsin <- which(xyzr[,2] > xyrs[2] & xyzr[,2] < xyrn[2])
js1 <- jsin[1]-1
js2 <- jsin[length(jsin)]
jstrat <- seq(js1,js2,by=1)
strat76r<-vector(mode = "list", length = length(jstrat))
for (js in 1:length(jstrat)){
  k <- jstrat[js]
  xys <- xyzr[k,]
  xyn <- xyzr[k+1,]
  xyrnd <- xyrrnd[k,]
  nj <- njsub[k]
  if (js == 1) {
    xys <- xyrs
  }
  if (js == length(jstrat)) {
    xyn <- xyrn
  }
  strat76r[[js]]$xys <- xys
  strat76r[[js]]$xyn <- xyn
  strat76r[[js]]$xyrnd <- xyrnd
  strat76r[[js]]$nj <- nj
  xs <- as.vector(z$xacstrat76[[k]][,1])
  ys <- as.vector(z$yacstrat76[[k]][,1])
  inn <- which(inpolygon(x97,y97,xs,ys)==1)
  strat76r[[js]]$inn <- inn
  strat76r[[js]]$xyt <- as.matrix(cbind(x97[inn], y97[inn]))
  strat76r[[js]]$xs <- xs
  strat76r[[js]]$ys <- ys
}

strata<-list()
strata$strat68l <- strat68l
strata$strat68r <- strat68r
strata$strat705l <- strat705l
strata$strat705r <- strat705r
strata$strat735l <- strat735l
strata$strat735r <- strat735r
strata$strat76l <- strat76l
strata$strat76r <- strat76r

return(strata)
}
