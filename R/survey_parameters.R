survey_parameters <- function(newmode){
# Collects survey design parameters, either interactively (newmode=1) or from
# built-in defaults (newmode=0). Called once at the start of the pipeline;
# saves 8 RData files to output/ for use by downstream functions.
#
# INPUT
#   newmode : 0 = use defaults; 1 = prompt user via readline() to override each
#             parameter group. Guards against non-interactive rendering via the
#             !interactive() check on the next line.
#
# OUTPUT (returned as list; also saved individually to output/*.RData)
#   hauls_per_stratum   : length-16 integer vector; trawl station count per stratum
#   dsnm       : length-4 numeric; acoustic substratum spacing (nmi) per lat band
#   dypmax     : length-4 numeric; western depth limit (m) per lat band
#   smode      : length-4 integer; headline mode (1=straight, 2=follows 700m contour)
#   dyext      : scalar; lat extension (earth radians) beyond band edge for transect ends
#   ntrawlbj   : scalar; number of trawl hauls in Bjørnøyrenna
#   tidbjrenna : scalar; time budget (hours) for Bjørnøyrenna leg

  if (!interactive()) newmode <- 0

  # --- Default parameter values ---
  hauls_per_stratum<-c(3, 10, 10, 3, 3, 10, 10, 3, 3, 13, 11, 3, 3, 6, 6, 0)
  stratno <- 1:16
  dsnm <- c('30','30','30','30')    # acoustic substratum spacing (nmi) per lat band
  latomr <- c("1) 68-70.5","2) 70.5-73.5","3) 73.5-76","4) 76-80")
  dypmax <- c('1200','1500','1200','1200')   # western depth limit (m) per band
  smode <- c('2','1','2','2')    # 1=straight headline, 2=headline follows 700m contour
  kategori <- c('1 = vel (ship speed, knots)',
                '2 = dyext (lat extension beyond band edge, radians)',
                '3 = ntrawlbj (trawl hauls in Bjørnøyrenna)',
                '4 = tidbjrenna (Bjørnøyrenna time budget, hours)')
  katnum <- c('10','.035','10','40')   
  # katnum(1) = vel, ship velocity (knots), 
  # katnum(2) = dyext, lat extension beyond band edge, used to define transect end points, 
  # katnum(3) = ntrawlbj, trawl hauls in Bjørnøyrenna,
  # katnum(4) = tidbjrenna, Bjørnøyrenna time budget, hours,
  
  # --- Interactive override loops ---
  # Each group shows the current values and loops until the user enters 0.
  no = newmode;
  if (no > 0) { print(t(cbind(stratno,hauls_per_stratum))) }
  while (no > 0){
     no <- readline('Which stratum should the trawl haul count be changed? (0 to exit) ')
     no <- as.numeric(no)
     if (no > 0){
       cat(sprintf("  Stratum %d: current haul count = %d\n", no, hauls_per_stratum[no]))
       nnew <- readline('how many hauls? ')
       nnew <- as.numeric(nnew)
       hauls_per_stratum[no] = nnew
       print(t(cbind(stratno,hauls_per_stratum)))
     }
  }
  
  no = newmode;
  if (no > 0) { print(t(cbind(latomr,dsnm))) }
  while (no > 0){
    no <- readline('In which latitude band should the transect spacing (dsnm) be changed? (0 to exit) ')
    no <- as.numeric(no)
    if (no > 0){
      cat(sprintf("  Band %d: current dsnm = %s nmi\n", no, dsnm[no]))
      dsnmnew <- readline('new dsnm = ? ')
      dsnm[no] = dsnmnew
      print(t(cbind(latomr,dsnm)))
    }
  }
  dsnm <- as.numeric(dsnm)

  no = newmode;
  if (no > 0) { print(t(cbind(latomr,dypmax))) }
  while (no > 0){
    no <- readline('In which latitude band should the depth limit (dypmax) be changed? (0 to exit) ')
    no <- as.numeric(no)
    if (no > 0){
      cat(sprintf("  Band %d: current dypmax = %s m\n", no, dypmax[no]))
      dypmaxnew <- readline('new dypmax = ? ')
      dypmax[no] = dypmaxnew
      print(t(cbind(latomr,dypmax)))
    }
  }
  dypmax <- as.numeric(dypmax)
  
  # smode = 1: straight headline, 2: headline follows 700 m depth contour
  no = newmode;
  if (no > 0) { print(t(cbind(latomr,smode))) }
  while (no > 0){
    no <- readline('In which latitude band should the headline mode (smode) be changed? (0 to exit) ')
    no <- as.numeric(no)
    if (no > 0){
      cat(sprintf("  Band %d: current smode = %s\n", no, smode[no]))
      smodenew <- readline('new smode = ? ')
      smode[no] = smodenew
      print(t(cbind(latomr,smode)))
    }
  }
  smode <- as.numeric(smode)

  no = newmode;
  if (no > 0) { print(t(cbind(kategori,katnum))) }
  while (no > 0){
    no <- readline('Which parameter category should be changed? (0 to exit) ')
    no <- as.numeric(no)
    if (no > 0){
      cat(sprintf("  %s: current value = %s\n", kategori[no], katnum[no]))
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

  save(hauls_per_stratum,  file = here::here('output', 'hauls_per_stratum.RData'))
  save(dsnm,      file = here::here('output', 'dsnm.RData'))
  save(dypmax,    file = here::here('output', 'dypmax.RData'))
  save(smode,     file = here::here('output', 'smode.RData'))
  save(vel,       file = here::here('output', 'vel.RData'))
  save(dyext,     file = here::here('output', 'dyext.RData'))
  save(ntrawlbj,  file = here::here('output', 'ntrawlbj.RData'))
  save(tidbjrenna,file = here::here('output', 'tidbjrenna.RData'))
  
  inputout <- list("hauls_per_stratum"=hauls_per_stratum,"dsnm"=dsnm,"dypmax"=dypmax,"smode"=smode,"vel"=vel, "dyext"=dyext,"ntrawlbj"=ntrawlbj,"tidbjrenna"=tidbjrenna)
  return(inputout)
}

