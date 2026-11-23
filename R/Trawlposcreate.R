Trawlposcreate <- function(ninstrat){
# Beregner tilfeldige trålposisjoner fra pool av 192 Egganord-posisjoner

# INPUT
# ninstrat = 1X15 vektor med antall posisjoner i stratum 1,2,...,15
#   default: ninstrat = c(3, 10, 10, 3, 3, 10, 10, 3, 3, 13, 11, 3, 3, 6, 6, 0)
#   strata avgrenset av breddegrader 68, 70.5, 73.5, 76 og 80 og
#   dybder 400, 500, 700, 1000 og 1500.
#   antall posisjoner: n = sum(ninstrat)
#   fortløpende stratanummer som starter lengst nord og øst, går vestover før
#   ny runde vestover fra neste (lavere) breddegrad.
#   ingen trålposisjoner i stratum 16 (breddegrad 68-70.5, dyp 1000-1500 m)

# OUTPUT (vektorer)
#  lon = desimal-lengdegrad
#  lat = desimal-breddegrad
#  dyp = dyp i meter
#  strat = strata nummer (1-15)
#  (xtrawl,ytrawl) = posisjoner i jordradianer, projeksjon til tangerings-
#     plan med tangering jordkloden i lonm = 15 grader og latm = 75 grader
#  lbdsind = nX5 matrise med kolonner lon, lat, dyp, strat, ind der
#     ind er indeks til poolen med 192 stasjoner, lbdsind lagres på cat
#  xytrawl = nX2 matrise med kartesiske koordinater (nm) for lon og lat

# Laster data for pool av 192 utgangsposisjoner
load(here::here('data', 'eggadata.RData'))
eggalon<-eggadata$eggalon
eggalat<-eggadata$eggalat
eggadyp<-eggadata$eggadyp
eggastrat<-eggadata$eggastrat

j705 = which(eggalat == 70.5)
if (length(j705) > 0) {
  eggalat[j705[1]] = 70.5 - .0001
}

# eggalat[15] <- 70.5 - .0001 # 70.5 på grensa mellom hovedomr 1 og 2
lonm <- 15
latm <- 75

lbdsind <-c()
aa<-array()
bb<-array()

# strataløkke
for (jstrat in 1:15){
    k <- which(eggastrat == jstrat)
    nk <- length(k)
    njstrat <- ninstrat[jstrat]
    njstrat <- min(njstrat,nk)
    ab <- sort(runif(nk),index.return=T)
    aa<-ab$x
    bb<-ab$ix
    indj <- k[bb[1:njstrat]]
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

#rnd <- read.table('rand_trawlposcreate.txt')        
# NB! 17 feb 2025 eggalat på 70.5 forandret til 70.51
#j705 <- which(eggalat == 70.5)
#eggalat[j705] <- 70.49
#eggastrat[j705] <- 14
# end 17 feb (kansellert)

# 3 april 2025

# 

#cat <- setwd('your path') # assigns variable cat to current directory
#cat <- setwd('~/OneDrive - Havforskningsinstituttet/Egganord-sør/Kode')

#ab <- sort(rnd[1:nk,jstrat],index.return=T)    

#    if(length(lbdsind)==0){
#      lbdsind<-as.array(cbind(eggalon[indj], eggalat[indj], eggadyp[indj], eggastrat[indj], indj))    	
#    }    else
#    {

#test 2 april 2025
#ninstrat<-c(3, 10, 10, 3, 3, 10, 10, 3, 3, 13, 11, 3, 3, 6, 6, 0) 
# ninstrat<-c(3, 10, 10, 3, 3, 10, 10, 3, 3, 14, 11, 3, 3, 6, 6, 0) 
#lbdsind <- rbind(lbdsind,as.array(cbind(eggalon[15],eggalat[15],eggadyp[15],10,15)))
# test end
#xytrawl <- cbind(xtrawl ytrawl)
