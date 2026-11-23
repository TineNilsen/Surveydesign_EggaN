enruninput <- function(newmode){
# INNPUTT default
# antall tråltrekk i stratum 1,2,...,16:
  ninstrat<-c(3, 10, 10, 3, 3, 10, 10, 3, 3, 13, 11, 3, 3, 6, 6, 0) 
  stratno <- 1:16
# oppløsning i nmi mellom hvert akustikk substratum:
  dsnm <- c('30','30','30','30')
  latomr <- c("1) 68-70.5","2) 70.5-73.5","3) 73.5-76","4) 76-80")
  dypmax <- c('1200','1500','1200','1200')
# 1) rettlinjet head-retning, 2) head-retning langs 700m kontur:
  smode <- c('2','1','2','2')
  kategori <- c('kat1 = vel (knots)','kat2 = dyext','kat3 = ntrawlbj','kat4 = tidbjrenna (hr)')
  katnum <- c('10','.035','10','40')
  vel <- 10       # velocity i knop
  dyext <- .035   # utvidelse "nordover" og "sørover" for hvert latområde for å definere avslutning på akustikktransekt
  ntrawlbj <- 10  # antall tråltrekk i Bjørnøyrenna
  tidbjrenna <- 40  # tid til rådighet i timer for Bjørnøyrenna
  
  # print(t(cbind(stratno,ninstrat)))
  no = newmode;
  if (no > 0) { print(t(cbind(stratno,ninstrat))) }
  while (no > 0){
     no <- readline('hvilket stratum ønskes antall tråltrekk forandret? (0 hvis ingen) ')
     no <- as.numeric(no)
     if (no > 0){
       print(c("stratum = ", as.character(no)," no = ",as.character(ninstrat[no]) ))
       nnew <- readline('how many hauls? ')
       nnew <- as.numeric(nnew)
       ninstrat[no] = nnew
       print(t(cbind(stratno,ninstrat)))
     }
  }
  
  no = newmode;
#  if (no > 0) { print(t(cbind(stratno,ninstrat))) }
  if (no > 0) { print(t(cbind(latomr,dsnm))) }
  while (no > 0){
    no <- readline('i hvilket breddegraomåde ønskes oppløsning dsnm forandret? (0 hvis ingen) ')
    no <- as.numeric(no)
    if (no > 0){
      print(c("breddegradsområde = ", as.character(no)," dsnm = ",dsnm[no]) )
      dsnmnew <- readline('new dsnm = ? ')
      dsnm[no] = dsnmnew
      print(t(cbind(latomr,dsnm)))
    }
  }
  dsnm <- as.numeric(dsnm)

  no = newmode;
#  if (no > 0) { print(t(cbind(stratno,ninstrat))) }
  if (no > 0) { print(t(cbind(latomr,dypmax))) }
  while (no > 0){
    no <- readline('i hvilket breddegraomåde ønskes dypmax forandret? (0 hvis ingen) ')
    no <- as.numeric(no)
    if (no > 0){
      print(c("breddegradområde = ", as.character(no)," dypmax = ",dypmax[no]) )
      dypmaxnew <- readline('new dypmax = ? ')
      dypmax[no] = dypmaxnew
      print(t(cbind(latomr,dypmax)))
    }
  }
  dypmax <- as.numeric(dypmax)
  
  # smode = 1: rettlinja headline, 2: headline følger 700m dybdekontur
  no = newmode;
#  if (no > 0) { print(t(cbind(stratno,ninstrat))) }
  if (no > 0) { print(t(cbind(latomr,smode))) }
  while (no > 0){
    no <- readline('i hvilket breddegraomåde ønskes smode forandret? (0 hvis ingen) ')
    no <- as.numeric(no)
    if (no > 0){
      print(c("breddegradområde = ", as.character(no)," smode = ",smode[no]) )
      smodenew <- readline('new smode = ? ')
      smode[no] = smodenew
      print(t(cbind(latomr,smode)))
    }
  }
  smode <- as.numeric(smode)

  no = newmode;
#  if (no > 0) { print(t(cbind(stratno,ninstrat))) }
  if (no > 0) { print(t(cbind(kategori,katnum))) }
  while (no > 0){
    no <- readline('i hvilken kategori ønskes noe forandret? (0 hvis ingen) ')
    no <- as.numeric(no)
    if (no > 0){
      print(c(kategori[no], " = ",katnum[no]) )
      katnumnew <- readline('new value = ? ')
      katnum[no] = katnumnew
      print(t(cbind(kategori,katnum)))
    }
  }
  katnum <- as.numeric(katnum)
  vel <- katnum[1]
  dyext <- katnum[2]
  ntrawlbj <- katnum[3]
  tidbjrenna <- katnum[4]

  save(ninstrat,  file = here::here('output', 'ninstrat.RData'))
  save(dsnm,      file = here::here('output', 'dsnm.RData'))
  save(dypmax,    file = here::here('output', 'dypmax.RData'))
  save(smode,     file = here::here('output', 'smode.RData'))
  save(vel,       file = here::here('output', 'vel.RData'))
  save(dyext,     file = here::here('output', 'dyext.RData'))
  save(ntrawlbj,  file = here::here('output', 'ntrawlbj.RData'))
  save(tidbjrenna,file = here::here('output', 'tidbjrenna.RData'))
  
  dsnm <- as.numeric(dsnm)
  dypmax <- as.numeric(dypmax)
  smode <- as.numeric(smode)

  inputout <- list("ninstrat"=ninstrat,"dsnm"=dsnm,"dypmax"=dypmax,"smode"=smode,"dyext"=dyext,"ntrawlbj"=ntrawlbj,"tidbjrenna"=tidbjrenna)
  return(inputout)
}

#  print(ninstrat)
#  print(dsnm)
#  print(dypmax)
#  print(smode)
#  print(vel)
#  print(dyext)
#  print(ntrawlbj)
#  print(tidbjrenna)

