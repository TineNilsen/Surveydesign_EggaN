stratcumnew <- function(zigzagout,xytrawl){
# Assembles per-substratum strata structures for all four EggaNord latitude
# bands. For each band and each zigzag direction (left/right), it steps through
# the acoustic substrata and records: southern/northern boundary points (xys,
# xyn), the random acoustic turning point (xyrnd), and the trawl stations that
# fall inside the substratum polygon (xyt, found via inpolygon).
#
# INPUT
#   zigzagout : list from zigzagbatchrevx(); contains zigzag turning points,
#               substratum boundary polygons, and random waypoints for each band
#   xytrawl   : n×2 matrix; Cartesian trawl station coordinates (nmi)
#
# OUTPUT
#   strata : list of 8 per-band/per-direction sublists (strat68l, strat68r,
#            strat705l, strat705r, strat735l, strat735r, strat76l, strat76r).
#            Each element [[j]] is a substratum record with fields:
#              xys, xyn   : south/north boundary points (earth radians)
#              xyrnd      : random acoustic turning point (earth radians)
#              xyt        : trawl stations inside this substratum (earth radians)
#              xs, ys     : substratum polygon vertices (earth radians)
#              nj         : number of acoustic waypoints in substratum
#            l = left (westward first transect), r = right (eastward first)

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

begendmode <- 0
z <- zigzagout
f <- 6400/1.852
x97 <- xytrawl[,1]/f    # trawl positions in earth radians
y97 <- xytrawl[,2]/f
lonm <- 15
latm <- 75

# --- 68–70.5°N LEFT (westward first transect) ---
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
xysubs <- c()
xysubn <- c()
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

# --- 68–70.5°N RIGHT ---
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

# --- 70.5–73.5°N LEFT ---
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

# --- 70.5–73.5°N RIGHT ---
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

# --- 73.5–76°N LEFT ---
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

# --- 73.5–76°N RIGHT ---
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

# --- 76–80°N LEFT ---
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

# --- 76–80°N RIGHT ---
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
