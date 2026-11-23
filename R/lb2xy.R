lb2xy<-function(londeg,latdeg,lonmdeg,latmdeg){


londeg <- as.numeric(londeg)
latdeg <- as.numeric(latdeg)

R <- 6400/1.852;
lon <- londeg/180*pi;
lat <- latdeg/180*pi;
lonm <- lonmdeg/180*pi;
latm <- latmdeg/180*pi;
k <- 2/(1+sin(latm)*sin(lat)+cos(latm)*cos(lat)*cos(lon-lonm));
k <- sqrt(k);
xnm <- R*cos(lat)*sin(lon-lonm)*k
ynm <- R*(cos(latm)*sin(lat)-sin(latm)*cos(lat)*cos(lon-lonm))*k
#lb2xy=c(xnm,ynm)
#lb2xy=cbind(xnm,ynm)
return(cbind(xnm,ynm))
}
