sample_trawl_stations <- function(hauls_per_stratum){
# Draws random trawl station positions from a pool of 192 candidate EggaNord
# positions, stratified by latitude band × depth band. Within each stratum a
# simple random sample of size hauls_per_stratum[j] is drawn without replacement.
#
# INPUT
#   hauls_per_stratum : length-16 integer vector; number of stations to draw per stratum
#     Default: c(3, 10, 10, 3, 3, 10, 10, 3, 3, 13, 11, 3, 3, 6, 6, 0)
#     Strata are bounded by latitudes 68, 70.5, 73.5, 76, 80°N and
#     depths 400, 500, 700, 1000, 1500 m. Stratum 16 (68–70.5°N, >1000 m)
#     has no candidates and is always 0.
#
# OUTPUT (returned as list; xytrawl and lbdsind also saved to output/)
#   xytrawl  : n×2 matrix; Cartesian coordinates (nmi) for each drawn station
#   xydtrawl : n×3 matrix; xytrawl with depth column appended
#   lbdsind  : n×5 matrix; columns lon, lat, depth (m), stratum, pool index

# Load pool of 192 candidate positions from data/trawl_candidate_pool.RData
load(here::here('data', 'trawl_candidate_pool.RData'))
eggalon<-eggadata$eggalon
eggalat<-eggadata$eggalat
eggadyp<-eggadata$eggadyp
eggastrat<-eggadata$eggastrat

j705 = which(eggalat == 70.5)
if (length(j705) > 0) {
  eggalat[j705[1]] = 70.5 - .0001
}

lonm <- 15       # stereographic tangent-point longitude
latm <- 75       # stereographic tangent-point latitude

lbdsind <- c()  # accumulator, station rows appended by rbind in each stratum iteration
bb <- array()

# Loop over the 15 strata that have candidate positions (stratum 16 has none).
for (jstrat in 1:15){
    k <- which(eggastrat == jstrat)   # pool indices for this stratum
    nk <- length(k)                   # pool size for this stratum
    njstrat <- hauls_per_stratum[jstrat]       # requested draw size
    njstrat <- min(njstrat,nk)        # never draw more than available
    bb <- sort(runif(nk),index.return=T)$ix  # random permutation of pool indices via sort of uniform draws
    indj <- k[bb[1:njstrat]]          # first njstrat ranks → selected pool indices
    # Append selected stations (lon, lat, depth, stratum, pool index) to output matrix.
    lbdsind <- rbind(lbdsind,as.array(cbind(eggalon[indj], eggalat[indj], eggadyp[indj], eggastrat[indj], indj)))
}

colnames(lbdsind) <- c('eggalon','eggalat','eggadyp','eggastrat','indj')
lon <- lbdsind[,1]
lat <- lbdsind[,2]
depth <- lbdsind[,3]

# Convert lon/lat to Cartesian coordinates and save outputs.
xytrawl <- geo_to_cartesian(lon,lat,lonm,latm)
xydtrawl <- cbind(xytrawl,depth)
save(xytrawl,file=here::here('output','xytrawl.RData'))
save(lbdsind,file=here::here('output','lbdsind.RData'))
output<-list("xytrawl"=xytrawl, "xydtrawl"=xydtrawl, "lbdsind"=lbdsind)
return(output)
}