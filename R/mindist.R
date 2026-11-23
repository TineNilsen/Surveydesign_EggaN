mindist <- function(strata){
# finds shortest track through all transect turning points
# Result will depend on the random choice of left or right zigzag start in each 
# of the 4 main lat-areas along Eggakanten (l = left/west, r = right/east)
strat68l <- strata$strat68l     # output from stratcumnew.R for left zigzag in 68-70.5 area
strat68r <- strata$strat68r
strat705l <- strata$strat705l
strat705r <- strata$strat705r
strat735l <- strata$strat735l
strat735r <- strata$strat735r
strat76l <- strata$strat76l
strat76r <- strata$strat76r

col <- c('red','blue','red','blue','red','blue','red','blue','red','blue','red','blue','red','blue')

# LEFT
load(here::here('data', 'xylonlattromso.RData'))
xtromso<-xylonlattromso$xtromso
ytromso<-xylonlattromso$ytromso
lontromso<-xylonlattromso$lontromso
lattromso<-xylonlattromso$lattromso

mth <- 11
lrmode <- 1
if (lrmode > 0){
  lr <- runif(4)
  #lr <- c(0.8841530,.4176522,.9782218,.6929884)
  #lr <- c(0.8785498, 0.2750236, 0.07498896, 0.1187721) # test 18 april 2025
  #lr[4] = .9
  #lr <- c(.2, .2, .2, .2)
  lr1 <- lr[1]
  lr2 <- lr[2]
  lr3 <- lr[3]
  lr4 <- lr[4]
  print(lr)
  write.csv(lr,here::here('output','lr.csv'))
  #lr <- read.table('rand_mindist_lrrand.txt')
}

tfac <- 2;
it1 <- 1;
it2 <- 500;
t0 <- 0

# ONE RANDOM ACOUSTIC RANDOM POINT PER EGGA ZIGZAG SUBSTRATUM
nrnd <- 1

fac <- 6400/1.852
indmod68 <- 1
indmod705 <- 1
indmod735 <- 1
indmod76 <- 1
tfac <- 2
it1 <- 1
it2 <- 500

# 68 - 70.5 DEG NORTH
s <- strat68l
if (lr[1] > .5){
    s <- strat68r
}

n <- length(s)
xyl <- c()
strat <- c()

for (j in 1:n){	
  xylj <- s[[j]]$xyt
  xylj <- rbind(xylj, c(s[[j]]$xyrnd)*nrnd)*fac
  xj <- xylj[,1]
  yj <- xylj[,2]
  
  xys <- s[[j]]$xys*fac
  xyn <- s[[j]]$xyn*fac
  siz <- dim(xylj)
  m <- siz[1]
  ind <- seq(1,m)
  if (m < mth & m > 0 ){
    starttime<-Sys.time()
    ind <- indcreate(m)
    ind<-as.matrix(ind)
    sizind <-dim(ind)
    nind <- sizind[2]
    if (m==2){
      x <- rbind(xys[1]*rep(1,nind), cbind(xj,rev(xj)), xyn[1]*rep(1,nind))
      y <- rbind(xys[2]*rep(1,nind), cbind(yj,rev(yj)), xyn[2]*rep(1,nind))
      } else{
    x <- rbind(xys[1]*rep(1,nind), matrix(xj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[1]*rep(1,nind))
    y <- rbind(xys[2]*rep(1,nind), matrix(yj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[2]*rep(1,nind))
    }
    d <- colSums(sqrt(diff(x)^2 + diff(y)^2))
    jd <- which(d == min(d))
    jd <- jd[1]
    x <- x[,jd]
    y <- y[,jd]
    if (j == 1){
      xyl <- rbind(xyl, cbind(x,y, rep(1,length(x))))
    }
    if (j > 1){
      xyl <- rbind(xyl, cbind(x[seq(2,length(x))], y[seq(2,length(y))], rep(1,length(x[seq(2,length(x))]))))
    }
    endtime<-Sys.time()
    timem11<-endtime-starttime
  }
    
  if (m > mth-1){
    print('Travelling Salesman')
    xy <- rbind(as.vector(xys),cbind(xj, yj),as.vector(xyn))
    outputlist <- travsalesor19(m+2,xy[,1],xy[,2],tfac,it1,it2,t0)
    ind<-outputlist$ind
    xyj <- cbind(xy[ind,], rep(1,c(length(ind))))
    xyl <- rbind(xyl, xyj)
  }
  if (m == 0){
   col1 <- c(xys[1],xyn[1])
   col2 <- c(xys[2],xyn[2])
   col3 <- rep(1,2)
   dim(col1) <- c(2,1)
   dim(col2) <- c(2,1)
   dim(col3) <- c(2,1)
   xyl <- rbind(xyl,col1,col2,col3)
  }
}

# 70.5 - 73.5 DEG NORTH
s <- strat705l
if (lr[2] > .5){
    s <- strat705r
}
n <- length(s)

for (j in 1:n){
  xylj <- s[[j]]$xyt
  xylj <- rbind(xylj, s[[j]]$xyrnd*nrnd)*fac
  xj <- as.matrix(xylj[,1],nrow=length(xylj[,1]))
  yj <- as.matrix(xylj[,2],nrow=length(xylj[,2]))    
  xys <- s[[j]]$xys*fac
  xyn <- s[[j]]$xyn*fac
  siz <- dim(xylj)
  m <- siz[1]
  ind <- seq(1,m)
  if (m < mth & m > 0){
    starttime<-Sys.time()
    ind <- indcreate(m)
    ind<-as.matrix(ind,nrow=dim(ind)[1],ncol=dim(ind)[2])
    sizind <- dim(ind)
    nind <- sizind[2]
    if (m==2){
      x <- rbind(xys[1]*rep(1,nind), cbind(xj,rev(xj)), xyn[1]*rep(1,nind))
      y <- rbind(xys[2]*rep(1,nind), cbind(yj,rev(yj)), xyn[2]*rep(1,nind))
      } else{
    x <- rbind(xys[1]*rep(1,nind), matrix(xj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[1]*rep(1,nind))
    y <- rbind(xys[2]*rep(1,nind), matrix(yj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[2]*rep(1,nind))
    }    
    d <- colSums(sqrt(diff(x)^2 + diff(y)^2))
    jd <- which(d == min(d))
    jd <- jd[1]
    x <- x[,jd]
    y <- y[,jd]
    if (j == 1){
      xyl <- rbind(xyl, cbind(x, y, rep(2,length(x))))
    }
    if (j > 1){
      xyl <- rbind(xyl, cbind(x[seq(2,length(x))], y[seq(2,length(y))], rep(2,length(x[seq(2,length(x))]))))
    }
    endtime<-Sys.time()
    timem11<-endtime-starttime
  }
  if (m > mth-1){
    print('Travelling Salesman')
    xy <- rbind(as.vector(xys),cbind(xj, yj),as.vector(xyn))
    outputlist <- travsalesor19(m+2,xy[,1],xy[,2],tfac,it1,it2,t0)
    ind<-outputlist$ind
    xyj <- cbind(xy[ind,], rep(2,length(ind)))
    xyl <- rbind(xyl, xyj)
  }
  if (m == 0){
    col1 <- c(xys[1],xyn[1])
    col2 <- c(xys[2],xyn[2])
    col3 <- rep(2,2)
    dim(col1) <- c(2,1)
    dim(col2) <- c(2,1)
    dim(col3) <- c(2,1)
    xyl <- rbind(xyl,col1,col2,col3)
  }
}

# 73.5 - 76 DEG NORTH
s <- strat735l
if (lr[3] > .5){
    s <- strat735r
}
n <- length(s)

for (j in 1:n){
  xylj <- s[[j]]$xyt
  xylj <- rbind(xylj, (s[[j]]$xyrnd*nrnd))*fac
  xj <- as.matrix(xylj[,1],nrow=length(xylj[,1]))
  yj <- as.matrix(xylj[,2],nrow=length(xylj[,2]))
  xys <- s[[j]]$xys*fac
  xyn <- s[[j]]$xyn*fac
  siz <- dim(xylj)
  m <- siz[1]
  ind <- seq(1,m)
  if (m < mth & m > 0 ){
  	starttime<-Sys.time()
    ind <- indcreate(m)
    ind<-as.matrix(ind)
    sizind <-dim(ind)        
    nind <- sizind[2]
    if (m==2){
      x <- rbind(xys[1]*rep(1,nind), cbind(xj,rev(xj)), xyn[1]*rep(1,nind))
      y <- rbind(xys[2]*rep(1,nind), cbind(yj,rev(yj)), xyn[2]*rep(1,nind))
      } else{
    x <- rbind(xys[1]*rep(1,nind), matrix(xj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[1]*rep(1,nind))
    y <- rbind(xys[2]*rep(1,nind), matrix(yj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[2]*rep(1,nind))
    }
    d <- colSums(sqrt(diff(x)^2 + diff(y)^2))
    jd <- which(d == min(d))
    jd <- jd[1]
    x <- x[,jd]
    y <- y[,jd] 
    if (j == 1){
        xyl <- rbind(xyl, cbind(x, y, rep(3,length(x))))
    }
    if (j > 1){
        xyl <- rbind(xyl, cbind(x[seq(2,length(x))], y[seq(2,length(x))], rep(3,length(x[seq(2,length(x))]))))
    }
    endtime<-Sys.time()
    timem11<-endtime-starttime
  }
    
  if (m > mth-1){
    print('Travelling Salesman')
    xy <- rbind(as.vector(xys), cbind(xj, yj),as.vector(xyn))
    outputlist <- travsalesor19(m+2,xy[,1],xy[,2],tfac,it1,it2,t0)
    ind<-outputlist$ind
    xyj <- cbind(xy[ind,], rep(3,length(ind)))
    xyl <- rbind(xyl, xyj)
  }
  if (m == 0){
    col1 <- c(xys[1],xyn[1])
    col2 <- c(xys[2],xyn[2])
    col3 <- rep(3,2)
    dim(col1) <- c(2,1)
    dim(col2) <- c(2,1)
    dim(col3) <- c(2,1)
    xyl <- rbind(xyl,col1,col2,col3)
  }
 #pause
}


# 76 - 80 DEG NORTH
s <- strat76l
if (lr[4] > .5){
    s <- strat76r
}

n <- length(s)

#if (indmod76 == 1){
for (j in 1:n){
  xylj <- s[[j]]$xyt
  xylj <- rbind(xylj, (s[[j]]$xyrnd)*nrnd)*fac
  xj <- as.matrix(xylj[,1],nrow=length(xylj[,1]))
  yj <- as.matrix(xylj[,2],nrow=length(xylj[,2]))
  xys <- s[[j]]$xys*fac
  xyn <- s[[j]]$xyn*fac
  siz <- dim(xylj)
  m <- siz[1]
  ind <- seq(1,m)
  if (m < mth & m > 0 ){
    starttime<-Sys.time()
    ind <- indcreate(m)
    ind<-as.matrix(ind)
    sizind <-dim(ind)
    nind <- sizind[2]
    if (m==2){
      x <- rbind(xys[1]*rep(1,nind), cbind(xj,rev(xj)), xyn[1]*rep(1,nind))
      y <- rbind(xys[2]*rep(1,nind), cbind(yj,rev(yj)), xyn[2]*rep(1,nind))
      } else{
    x <- rbind(xys[1]*rep(1,nind), matrix(xj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[1]*rep(1,nind))
    y <- rbind(xys[2]*rep(1,nind), matrix(yj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[2]*rep(1,nind))
    }
    d <- colSums(sqrt(diff(x)^2 + diff(y)^2))
    jd <- which(d == min(d))
    jd <- jd[1]
    x <- x[,jd]
    y <- y[,jd]
    if (j == 1){
        xyl <- rbind(xyl, cbind(x, y, rep(4,length(x))))
    }
    if (j > 1){
        xyl <- rbind(xyl, cbind(x[seq(2,length(x))],y[seq(2,length(x))], rep(4,length(x[seq(2,length(x))]))))
    }
    endtime<-Sys.time()
    timem11=endtime-starttime
  }
  if (m > mth-1){
    xy <- rbind(as.vector(xys),cbind(xj, yj),as.vector(xyn))
    print('Travelling Salesman')
    outputlist <- travsalesor19(m+2,xy[,1],xy[,2],tfac,it1,it2,t0)
    ind<-outputlist$ind
    xyj <- cbind(xy[ind,], rep(4,length(ind)))
    xyl <- rbind(xyl, xyj)
  }
  if (m == 0){
    col1 <- c(xys[1],xyn[1])
    col2 <- c(xys[2],xyn[2])
    col3 <- rep(4,2)
    dim(col1) <- c(2,1)
    dim(col2) <- c(2,1)
    dim(col3) <- c(2,1)
    xyl <- rbind(xyl,col1,col2,col3)
  }
}

jlin <- which(rowSums(xyl[,c(1:2)]) != 0)
xyl <- xyl[jlin,]

# Beregner tidsbruk: tid=distanse/hastighet (10 knop). 
tid <- sum(sqrt(diff(xyl[,1])^2+diff(xyl[,2])^2))/10/24
tid_tromso_egga <- (sqrt((xtromso*fac-xyl[1,1])^2+(ytromso*fac-xyl[1,2])^2)/10)/24
tid_egga_tromso <- (sqrt((xyl[dim(xyl)[1],1]-xtromso*fac)^2 + (xyl[dim(xyl)[1],2]-ytromso*fac)^2)/10)/24
totaltid <- tid_tromso_egga + tid + tid_egga_tromso + 6.06

return(xyl)
}


#if (indmod68 == 2){
#  xy <- c()
#  for (j in 1:n){
#    xyj <- rbind(s[[j]]$xyt,s[[j]]$xyrnd,s[[j]]$xyn)
#    xy <- rbind(xy, xyj)
#  }
#  xy <- rbind(s[[1]]$xys, xy)*fac
#  siz <- dim(xy)
#  m <- siz[1]
#  print('Travelling Salesman')
#  outputlist <- travsalesor19(m,xy[,1],xy[,2],tfac,it1,it2,t0)
#  ind<-outputlist$ind
#  xyj <- cbind(xy[ind,], rep(1,length(ind)))
#  xyl <- rbind(xyl, xyj)
#}

#if (indmod705 == 2){
#  xy <- c()
#  for (j in 1:n){
#    xyj <- cbind(s[[j]]$xyt,s[[j]]$xyrnd,s[[j]]$xyn)
#    xy <- rbind(xy, xyj)
#  }
#  xy <- cbind(s[[1]]$xys, xy)*fac
#  siz <- dim(xy)
#  m <- siz[1]
#  print('Travelling Salesman')
#  outputlist <- travsalesor19(m,xy[,1],xy[,2],tfac,it1,it2,t0)
#  indz-outputlist$ind
#  xyj <- cbind(xy[ind,], rep(2,length(ind)))
#  xyl <- rbind(xyl, xyj)
#}

#if (indmod735 == 2){
#  xy <- c()
#  for (j in 1:n){
    #'strat68'
    #j
#    xyj <- rbind(s[[j]]$xyt,s[[j]]$xyrnd,s[[j]]$xyn)
#    xy <- rbind(xy, xyj)
#  }
#  xy <- rbind(s[[1]]$xys, xy)*fac
#  siz <- dim(xy)
#  m <- siz[1]
#  print('Travelling Salesman')
#  outputlist <- travsalesor19(m,xy[,1],xy[,2],tfac,it1,it2,t0)
#  ind<-outputlist$ind
#  xyj <- cbind(xy[ind,], rep(3,length(ind)))
#  xyl <- rbind(xyl, xyj)
#}

#if (indmod76 == 2){
#  xy <- c()
#  for (j in 1:n){
    #'strat68'
    #j
#    xyj <- rbind(s[[j]]$xyt, s[[j]]$xyrnd, s[[j]]$xyn)
#    xy <- rbind(xy, xyj)
#  }
#  xy <- rbind(s[[1]]$xys, xy)*fac
#  siz <- dim(xy)
#  m <- siz[1]
#  print('Travelling Salesman')
#  outputlist <- travsalesor19(m,xy[,1],xy[,2],tfac,it1,it2,t0)
#  ind<-outputlist$ind
#  xyj <- cbind(xy[ind,], rep(4,length(ind)))
#  xyl <- rbind(xyl, xyj)
#}

#if (indmod68 == 1){


#jin <- which(abs(xyl[,1]) < 1000)
#xyl <- xyl[jin,]

