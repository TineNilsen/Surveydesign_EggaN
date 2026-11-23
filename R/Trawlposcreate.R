Trawlposcreate <- function(ninstrat){
# Draws random trawl station positions from a pool of 192 candidate EggaNord
# positions, stratified by latitude band × depth band. Within each stratum a
# simple random sample of size ninstrat[j] is drawn without replacement.
#
# INPUT
#   ninstrat : length-16 integer vector; number of stations to draw per stratum
#     Default: c(3, 10, 10, 3, 3, 10, 10, 3, 3, 13, 11, 3, 3, 6, 6, 0)
#     Strata are bounded by latitudes 68, 70.5, 73.5, 76, 80°N and
#     depths 400, 500, 700, 1000, 1500 m. Stratum 16 (68–70.5°N, >1000 m)
#     has no candidates and is always 0.
#
# OUTPUT (returned as list; xytrawl and lbdsind also saved to output/)
#   xytrawl  : n×2 matrix; Cartesian coordinates (nmi) for each drawn station
#   xydtrawl : n×3 matrix; xytrawl with depth column appended
#   lbdsind  : n×5 matrix; columns lon, lat, depth (m), stratum, pool index

# Load pool of 192 candidate positions from data/eggadata.RData
load(here::here('data', 'eggadata.RData'))
eggalon<-eggadata$eggalon
eggalat<-eggadata$eggalat
eggadyp<-eggadata$eggadyp
eggastrat<-eggadata$eggastrat

j705 = which(eggalat == 70.5)
if (length(j705) > 0) {
  eggalat[j705[1]] = 70.5 - .0001
}

lonm <- 15
latm <- 75

lbdsind <-c()
aa<-array()
bb<-array()

for (jstrat in 1:15){
    k <- which(eggastrat == jstrat)   # pool indices for this stratum
    nk <- length(k)
    njstrat <- ninstrat[jstrat]
    njstrat <- min(njstrat,nk)        # never draw more than available
    ab <- sort(runif(nk),index.return=T)
    aa<-ab$x
    bb<-ab$ix                         # random rank order within stratum
    indj <- k[bb[1:njstrat]]          # selected pool indices
    lbdsind <- rbind(lbdsind,as.array(cbind(eggalon[indj], eggalat[indj], eggadyp[indj], eggastrat[indj], indj)))
}
colnames(lbdsind)<-c('eggalon','eggalat','eggadyp','eggastrat','indj')
lon <- lbdsind[,1]
lat <- lbdsind[,2]
dyp <- lbdsind[,3]
strat <- lbdsind[,4]

xytrawl <- lb2xy(lon,lat,lonm,latm)
xydtrawl <- cbind(xytrawl,dyp)
save(xytrawl,file=here::here('output','xytrawl.RData'))
save(lbdsind,file=here::here('output','lbdsind.RData'))
output<-list("xytrawl"=xytrawl, "xydtrawl"=xydtrawl, "lbdsind"=lbdsind)
return(output)
}
