subxsys <- function(xcl,ycl,xcr,ycr,x4,y4,x12,y12,x15,y15,lat1,lat2,f,lonm,latm,dypmax,jstrat){

loncllatcl <- xy2lb(xcl*f,ycl*f,lonm,latm)
loncrlatcr <- xy2lb(xcr*f,ycr*f,lonm,latm)
loncl <- loncllatcl[,1]
latcl <- loncllatcl[,2]

# x4 <- x4org;
# y4 = y4org;
# x7 = x7org;
# y7 = y4org;
# x12 = x12org;
# y12 = y12org;
# x15 = x15org;
# y15 = y15org;
# dypmax = 1200;

if (dypmax == 1500){
  x12 <- x15
  y12 <- y15
}

y1 <- lat1
y2 <- lat2
xj <- c(xcl[jstrat], xcr[jstrat], xcr[jstrat+1], xcl[jstrat+1])
yj <- c(ycl[jstrat], ycr[jstrat], ycr[jstrat+1], ycl[jstrat+1])
swx <- xj[1]
sex <- xj[2]
nex <- xj[3]
nwx <- xj[4]
swy <- yj[1]
sey <- yj[2]
ney <- yj[3]
nwy <- yj[4]
lon4lat4 <- xy2lb(x4*f,y4*f,lonm,latm)
lon4 <- lon4lat4[,1]
lat4 <- lon4lat4[,2]
lon12lat12 <- xy2lb(x12*f,y12*f,lonm,latm)
lon12 <- lon12lat12[,1]
lat12 <- lon12lat12[,2]
lon15lat15 <- xy2lb(x15*f,y15*f,lonm,latm)
lon15 <- lon15lat15[,1]
lat15 <- lon15lat15[,2]
lonjlatj <- xy2lb(xj*f,yj*f,lonm,latm)
swlswb <- xy2lb(swx*f,swy*f,lonm,latm)
swl <- swlswb[,1]
swb <- swlswb[,2]
selseb <- xy2lb(sex*f,sey*f,lonm,latm)
sel <- selseb[,1]
seb <- selseb[,2]
nelneb <- xy2lb(nex*f,ney*f,lonm,latm)
nel <- nelneb[,1]
neb <- nelneb[,2]
nwlnwb <- xy2lb(nwx*f,nwy*f,lonm,latm)
nwl <- nwlnwb[,1]
nwb <- nwlnwb[,2]
lonjlatj <- xy2lb(xj*f,yj*f,lonm,latm)
lonj <- lonjlatj[,1]
latj <- lonjlatj[,2]

xj <- lonj
yj <- latj
swx <- swl
sex <- sel
nex <- nel
nwx <- nwl
swy <- swb
sey <- seb
ney <- neb
nwy <- nwb
x4 <- lon4
y4 <- lat4
x12 <- lon12
y12 <- lat12
x15 <- lon15
y15 <- lat15
if (dypmax == 1500){
  x12 <- x15
  y12 <- y15
}

upmode <- 2
if (min(yj) < y1 & max(yj) > y1){ 
  upmode <- 0 
}
if (max(yj) > y2 & min(yj) < y2){
  upmode <- 1 
}
if (max(yj)<y1 | min(yj)>y2 ){
  upmode <- 9
}

#upmode
if (upmode == 0){
  nj <- length(find(yj > y1))
  if (nj == 1){
    indj <- find(yj > y1)
    if (indj == 3){
      bnenw <- diff(yj[3:4])/diff(xj[3:4])
      anenw <- yj[3] - bnenw*xj[3]
      xj1 <- (y1-anenw)/bnenw
      yj1 <- y1
      j4 <- find(y4 > y1 & y4 < yj[3])
      k <- min(find(y4 > y1))     
      if (length(j4) > 0){
        k <- j4[1]
      }
      b4 <- (y4[k]-y4[k-1])/(x4[k]-x4[k-1])
      a4 <- y4[k] - b4*x4[k]
      xj2 <- (y1 - a4)/b4
      yj2 <- y1
      xj3 <- xj[3]
      yj3 <- yj[3]
      xsub <- c(xj1, xj2, x4[j4], xj3)
      ysub <- c(yj1, yj2, y4[j4], yj3)
    }
    if (indj == 4){
      j12 <- find(y12 > y1 & y12 < yj[4])
      k <- min(find(y12 > y1))
      if (length(j12) > 0){
        k <- j12[1]
      }
      b12 <- (y12[k]-y12[k-1])/(x12[k]-x12[k-1])
      a12 <- y12[k] - b12*x12[k]
      xj1 <- (y1 - a12)/b12
      yj1 <- y1
      bnenw <- diff(yj[3:4])/diff(xj[3:4])
      anenw <- yj[3] - bnenw*xj[3]
      xj2 <- (y1-anenw)/bnenw
      yj2 <- y1
      xj3 <- xj[4]
      yj3 <- yj[4]
      xsub <- c(xj1, xj2, xj3, fliplr(x12[j12]))
      ysub <- c(yj1, yj2, yj3, fliplr(y12[j12]))
    }
  }
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);

  if (nj == 2 & sey < y1 & ney < y1){
    xj1 <- xj[1]
    yj1 <- yj[1]
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj2 <- (y1-aswse)/bswse
    yj2 <- y1
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj3 <- (y1-anenw)/bnenw
    yj3 <- y1
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- find(y12 < y1 & y12 < y4[j])
    xsub <- c(xj1, xj2, xj3, xj4)
    ysub <- c(yj1, yj2, yj3, yj4)
    if (length(j12) > 0){ 
      xsub <- c(xsub, fliplr(x12[j12]))
      ysub <- c(ysub, fliplr(y12[j12]))
    }
  }
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
#    end
  if (nj == 2 & nwy < y1 & swy < y1){
    bnenw <- (ney-nwy)/(nex-nwx)
    anenw <- ney - bnenw*nex
    xj1 <- (y1-anenw)/bnenw
    yj1 <- y1
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj2 <- (y1-aswse)/bswse
    yj2 <- y1
    xj3 <- xj[2]
    yj3 <- yj[2]
    xj4 <- xj[3]
    yj4 <- yj[3]
    j4 <- find(y4 > yj[2] & y4 < yj[3])
    xsub <- c(xj1, xj2, xj3, x4[j4], xj4)
    ysub <- c(yj1, yj2, yj3, y4[j4], yj4)
  }
#        if length(j4) > 0
#            xsub = [xsub(1:3) x4(j4) xsub(4)];
#            ysub = [ysub(1:3) y4(j4) ysub(4)];
#        end
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
  if (nj == 2 & swy < y1 & sey < y1){
    j12 <- find(y12 > y1 & y12 < yj[4])
    k <- min(find(y12>y1))
    if (length(j12) > 0){
      k <- j12[1]
    }
#        k <- j12(1);
    b12 <- (y12[k]-y12[k-1])/(x12[k]-x12[k-1])
    a12 <- y12[k] - b12*x12[k]
    xj1 <- (y1-a12)/b12
    yj1 <- y1
    j4 <- find(y4>y1 & y4 < yj[3])
    k <- min(find(y4 > y1))
    if (length(j4) > 0){
      k <- j4[1]
    }
#        k <- j4(1);
    b4 <- (y4[k]-y4[k-1])/(x4[k]-x4[k-1])
    a4 <- y4[k] - b4*x4[k]
    xj2 <- (y1-a4)/b4
    yj2 <- y1
    xj3 <- xj[3]
    yj3 <- yj[3]
    xj4 <- xj[4]
    yj4 <- yj[4]
    xsub <- c(xj1, xj2, x4[j4], xj3, xj4, fliplr(x12[j12]))
    ysub <- c(yj1, yj2, y4(j4), yj3, yj4, fliplr(y12[j12]))
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
  }
  if (nj == 3 & sey < y1){
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj1 <- (y1-aswse)/bswse
    yj1 <- y1
    j4 <- find(y4>y1 & y4<yj[3])
    k <- min(find(y4>y1))
    if (length(j4) > 0){
      k <- j4[1]
    }
    b4 <- (y4[k]-y4[k-1])/(x4[k]-x4[k-1])
    a4 <- y4[k] - b4*x4[k]
    xj2 <- (y1 - a4)/b4
    yj2 <- y1        
    xj3 <- xj[3]
    yj3 <- yj[3]
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- find(y12>yj[1] & y12<yj[4])
    xj5 <- xj[1]
    yj5 <- yj[1]
    xsub <- c(xj1, xj2, x4(j4), xj3, xj4, fliplr(x12[j12]), xj5)
    ysub <- c(yj1, yj2, y4(j4), yj3, yj4, fliplr(y12[j12]), yj5)
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);       
  }
  if (nj == 3 & swy < y1){
    bswse <- (swy-sey)/(swx-sex)
    aswse <- swy - bswse*swx
    xj1 <- (y1-aswse)/bswse
    yj1 <- y1
    xj2 <- xj[2]
    yj2 <- yj[2]
    j4 <- find(yj>yj[2] & yj<yj[3])
    k <- min(find(yj > yj[2]))
    if (length[j4] > 0){
      k <- j4[1]
    }
    xj3 <- xj[3]
    yj3 <- yj[3]
    xj4 <- xj[4]
    yj4 <- yj[4]
    j12 <- find(yj>y1 & yj<yj[4])
    k <- min(find(yj > y1))
    if (length(j12) > 0){
      k <- j12[1]
    }
    b12 <- (y12[k]-y12[k-1])/(x12[k]-x12[k-1])
    a12 <- y12[k] - b12*x12[k]
    xj5 <- (y1 - a12)/b12
    yj5 <- y1
    xsub <- c(xj1, xj2, x4(j4), xj4, fliplr(x12[j12]), xj5)
    ysub <- c(yj1, yj2, y4(j4), yj4, fliplr(y12[j12]), yj5)        
#        patch(xsub,ysub,'c');
#        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);        
  }
}

if (upmode == 1){
  nj <- length(find(yj < y2))
  if (nj == 1){
    indj <- find(yj < y2)
    if (indj == 1){
      xj1 <- xj[1]
      yj1 <- yj[1]
      bswse <- (swy-sey)/(swx-sex)
      aswse <- swy - bswse*swx
      xj2 <- (y2-aswse)/bswse
      yj2 <- y2
      j12 <- find(y12>yj[1] & y12<y2)
      k <- max(find(y12 < y2))
      if (length(j12) > 0){
        k <- j12[length(j12)]
        }
      #                k = j12(end);
      b12 <- (y12[k+1]-y12[k])/(x12[k+1]-x12[k])
      a12 <- y12[k]-b12*x12[k]
      xj3 <- (y2 - a12)/b12
      yj3 <- y2
      xsub <- C(xj1, xj2, xj3, fliplr(x12[j12]))
      ysub <- C(yj1, yj2, yj3, fliplr(y12[j12]))
      #            patch(xsub,ysub,'c');
      #            axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
    }
    if (indj == 2){
      bsesw <- (sey-swy)/(sex-swx)
      asesw <- sey - bsesw*sex
      xj1 <- (y2-asesw)/bsesw
      yj1 <- y2
      xj2 <- xj[2]
      yj2 <- yj[2]
      j4 <- find(y4>yj[2] & y4<y2)
      k <- max(find(y4<y2))
      if (length[j4] > 0){
        k <- j4[length(j4)]  
      }
      #            k <- max(j4);
      b4 <- (y4[k+1]-y4[k])/(x4[k+1]-x4[k])
      a4 <- y4[k] - b4*x4[k]
      xj3 <- (y2-a4)/b4
      yj3 <- y2
      xsub <- C(xj1, xj2, x4[j4], xj3)
      ysub <- C(yj1, yj2, y4[j4], yj3)
      #patch(xsub,ysub,'c');
      #axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
    }
    if (nj == 2 & swy < y2 & nwy < y2){
      xj1 <- xj[1]
      yj1 <- yj[1]
      bswse <- (swy-sey)/(swx-sex)
      aswse <- swy - bswse*swx
      xj2 <- (y2-aswse)/bswse
      yj2 <- y2
      bnenw <- (ney-nwy)/(nex-nwx)
      anenw <- ney - bnenw*nex
      xj3 <- (y2-anenw)/bnenw
      yj3 <- y2
      xj4 <- xj[4]
      yj4 <- yj[4]
      j12 <- find(y12 > yj[1] & y12 < yj[4])
      xsub <- c(xj1, xj2, xj3, xj4, fliplr(x12[j12]))
      ysub <- c(yj1, yj2, yj3, yj4, fliplr(y12[j12]))
      #        patch(xsub,ysub,'c');
      #        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
    }
    if (nj == 2 & nwy > y2 & swy > y2){
      xj1 <- xj[2]
      yj1 <- yj[2]
      j4 <- find(y4>yj[2] & y4 < yj[3])
      xj2 <- xj[3]
      yj2 <- yj[3]
      bnenw <- (ney-nwy)/(nex-nwx)
      anenw <- ney - bnenw*nex
      xj3 <- (y2-anenw)/bnenw
      yj3 <- y2
      bswse <- (swy-sey)/(swx-sex)
      aswse <- swy - bswse*swx
      xj4 <- (y2-aswse)/bswse
      yj4 <- y2
      #xsub <- [swx sexnew nexnew nwx];
      #ysub <- [swy seynew neynew nwy];
      xsub <- c(xj1, xj2, x4[j4], xj3, xj4)
      ysub <- c(yj1, yj2, y4[j4], yj3, yj4)
      #        patch(xsub,ysub,'c');
      #        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
    }
    if (nj == 2 & swy < y2 & sey < y2){
      xj1 <- xj[1]
      yj1 <- yj[1]
      xj2 <- xj[2]
      yj2 <- yj[2]
      j4 <- find(y4 > yj[2] & y4<y2)
      k <- max(find(y4<y2))
      if (length(j4) > 0){
        k <- j4[length(j4)]
        b4 <- (y4[k+1]-y4[k])/(x4[k+1]-x4[k])
        a4 <- y4[k]-b4*x4[k]
        xj3 <- (y2-a4)/b4
        yj3 <- y2
        j12 <- find(y12 > yj[1] & y12 < 2)
        k <- max(find(y12<y2))
        if (length(j12) > 0){
          k <- j12[length(j12)]
        }
        b12 <- (y12[k+1]-y12[k])/(x12[k+1]-x12[k])
        a12 <- y12[k]-b12*x12[k]
        xj4 <- (y2-a12)/b12
        yj4 <- y2
        xsub <- c(xj1, xj2, x4(j4), xj3, xj4, fliplr(x12[j12]))
        ysub <- c(yj1, yj2, y4(j4), yj3, yj4, fliplr(y12[j12]))
        #        patch(xsub,ysub,'c');
        #        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
      }
      if (nj == 3 & ney > y2){
        xj1 <- xj[1]
        yj1 <- yj[1]
        xj2 <- xj[2]
        yj2 <- yj[2]
        j4 <- find(y4>yj[2] & y4<y2)
        #k4 <- j4(end);
        k <- max(find(y4<y2))
        if (length(j4)>0){
          k <- j4[length(j4)]
        }
        b4 <- (y4[k+1]-y4[k])/(x4[k+1]-x4[k])
        a4 <- y4(k)-b4*x4[k]
        xj3 <- (y2-a4)/b4
        yj3 <- y2
        bnwne <- (yj[4]-yj[3])/(xj[4]-xj[3])
        anwne <- yj[4] - bnwne*xj[4]
        xj4 <- (y2 - anwne)/bnwne
        yj4 <- y2
        xj5 <- xj[4]
        yj5 <- yj[4]
        j12 <- find(y12>yj[1] & y12 < yj[4])
        xsub <- c(xj1, xj2, x4(j4), xj3, xj4, xj5, fliplr(x12[j12]))
        ysub <- c(yj1, yj2, y4(j4), yj3, yj4, yj5, fliplr(y12[j12]))
        #        patch(xsub,ysub,'c');
        #        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds])
        
      }
      if (nj == 3 & nwy > y2){
        xj1 <- xj[1]
        yj1 <- yj[1]
        xj2 <- xj[2]
        yj2 <- yj[2]
        j4 <- find(y4>yj[2] & y4<yj[3])
        xj3 <- xj[3]
        yj3 <- yj[3]
        bnwne <- (nwy-ney)/(nwx-nex)
        anwne <- nwy - bnwne*nwx
        xj4 <- (y2-anwne)/bnwne
        yj4 <- y2
        bnwsw <- (nwy-swy)/(nwx-swx)
        anwsw <- nwy - bnwsw*nwx
        xj5 <- (y2-anwsw)/bwnsw
        yj5 <- y2
        j12 <- find(y12>yj[1] & y12<y2)
        xsub <- c(xj1, xj2, x4[j4], xj3, xj4, xj5, fliplr(x12[j12]))
        ysub <- c(yj1, yj2, y4[j4], yj3, yj4, yj5, fliplr(y12[j12]))
        #        patch(xsub,ysub,'c');
        #        axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds])
      }
    }
  }

}
#output<-list("tabdata"=tabdata,"tabdatax"=tabdatax)
#return(output)

if (upmode == 2){
nj <- 4;
j4 <- find(y4 > yj[2] & y4 < yj[3])
j12 <- find(y12 > yj[1] & y12<yj[4])
xsub <- c(swx, sex, x4[j4], nex, nwx, fliplr(x12[j12]))
ysub <- c(swy, sey, y4[j4], ney, nwy, fliplr(y12[j12]))
#    patch(xsub,ysub,'c');
#    axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
}

if (upmode == 9) {
nj <- 0;
xsub <- c(swx, sex, nex, nwx)
ysub <- c(swy, sey, ney, nwy)
#    patch(xsub,ysub,'k');
#    axis([min(xsub)-ds max(xsub)+ds min(ysub)-ds max(ysub)+ds]);
# end
}

ls <- xsub
bs <- ysub
xsys = lb2xy(ls,bs,lonm,latm)
xs <- xsys[,1]
ys <- xsys[,2]
#[xs,ys] <- lb2xy(ls,bs,lonm,latm);
xs <- xs/f;
ys <- ys/f;
#[ls bs xs ys]
#pause

lsbsxsys<-list("ls"=ls,"bs"=bs,"xs"=xs,"ys"=ys)
return(lsbsxsys)
}
