xy2lb<-function(x,y,lonmdeg,latmdeg){
lonm = 15;
latm = 75;

xnm <- as.numeric(x)
ynm <- as.numeric(y)

R = 6400/1.852;

lonm = lonmdeg/180*pi;
latm = latmdeg/180*pi;
clatm = cos(latm)
slatm = sin(latm)

rho = sqrt(xnm^2 + ynm^2);
c = 2*asin(rho/R/2);
c/pi*180
cc = cos(c);
sc = sin(c);
arglat = cc*slatm + ynm*sc*clatm/rho;
arglon = xnm*sc/(rho*clatm*cc - ynm*slatm*sc);
latrad = asin(arglat);
lonrad = lonm + atan(arglon);
latdeg = latrad/pi*180;
londeg = lonrad/pi*180;
xy2nm=cbind(londeg,latdeg)
return(xy2nm)
}
