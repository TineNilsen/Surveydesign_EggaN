
init <- function(x,y,n,tfac) {
dcum <- rep(0,100)
for (i in 1:100) {
tmp <- sort(runif(n),index.return = TRUE)
s <- tmp$x
ind <- tmp$ix
d <- sqrt((diff(x[ind]))^2 + diff((y[ind]))^2)
dcum[i] = sum(d)
}
t0 <- sd(dcum)
t0 <- t0*tfac
list(t0 = t0)
}

revcost <- function(x,y,ind,n) {
j = rep(0,4);
ab <- sort(runif(n-2),index.return = TRUE);
b <- ab$ix
j[1] = min(b[1],b[2]) + 1
j[2] = max(b[1],b[2]) + 1
j[3] = j[1] - 1
j[4] = j[2] + 1
u = x[ind[j]]
v = y[ind[j]]
de = -sqrt((u[1]-u[3])^2+(v[1]-v[3])^2) -
  sqrt((u[2]-u[4])^2+(v[2]-v[4])^2) +
  sqrt((u[1]-u[4])^2+(v[1]-v[4])^2) +
  sqrt((u[2]-u[3])^2+(v[2]-v[3])^2)
list(de = de,j = j)
}

reverse = function(ind,ind1,ind2,j,n) {
indnew <- ind1;
indnew[j[1]:j[2]] <- seq(j[2],j[1],len = abs(j[1]-j[2])+1)
indnew <- ind[indnew]
list(indnew = indnew)
}

transcost <- function(x,y,ind,ind2,n) {
j = rep(0,6);
ab <- sort(runif(n-2),index.return = TRUE);
a = ab$x
b <- ab$ix
j[1] = min(b[1],b[2]) + 1;
j[2] = max(b[1],b[2]) + 1;
nj=j[2]-j[1] + 1;
if (nj == n-2) {
  de=0;
}

if (nj < n-2) {  
  j1 <- j[1]:j[2]
  j2 <- 2:(n-1)
  j1u2 = union(j1,j2)
  j12 = intersect(j1,j2)
  c <- match(j1u2,j12)
  jr <- which(is.na(c) == TRUE)
  jr <- j1u2[jr]
  njr <- length(jr)
  ab <- sort(runif(njr),index.return = TRUE)
  a <- ab$x
  b <- ab$ix
  j[3] = jr[b[1]]
  j[4] = j[3] + 1
  j[5] = j[1] - 1
  j[6] = j[2] + 1
  u <- x[ind[j]]
  v <- y[ind[j]]
  de <- -sqrt((u[2]-u[6])^2 + (v[2]-v[6])^2) -
  sqrt((u[1]-u[5])^2+(v[1]-v[5])^2) -
  sqrt((u[3]-u[4])^2+(v[3]-v[4])^2) +
  sqrt((u[1]-u[3])^2+(v[1]-v[3])^2) +
  sqrt((u[2]-u[4])^2+(v[2]-v[4])^2) +
  sqrt((u[5]-u[6])^2+(v[5]-v[6])^2)
}
list(de = de, j = j)
}

transport <- function(ind,ind2,j,n) {
n1 = j[2] - j[1] + 1
n2 = j[5] - j[4] + 1
n3 = 1 + j[3] - j[6] - floor((j[3]-j[6])/n)*n
indnew <- 1:n
if(j[3] < j[1]) {
  if (j[1]<=j[2]) {
    indnew[(j[3]+1):(j[3]+n1)] = j[1]:j[2]    
  }
  if (j[4]<=j[5]) {
    indnew[(j[3]+n1+1):(j[3]+n1+n2)] = j[4]:j[5]
  }
}
if (j[3]>j[1]) {
  if (j[6] <= j[3]) {
    indnew[(j[5]+1):(j[5]+n3)] = j[6]:j[3]
  }
  if (j[1] <= j[2]) {
    indnew[(j[5]+n3+1):(j[5]+n3+n1)] = j[1]:j[2]
  }
}
indnew = ind[indnew] 
list(indnew = indnew)
}


# M A I N   P R O G R A M
# _______________________



travsalesor19<-function(n,x,y,tfac,it1,it2,t0){
#n<-m+2
#x<-xy[,1]
#y<-xy[,2]


ifast = 1
#tfac <- 2
#it1 <- 1
#it2 <- 500


#input<-read.matrix("randomlocsPigghaa.txt",header=TRUE)
#n <- dim(input)[1]
#x <- runif(n)
#y <- runif(n)


#x <- runif(n)
#y <- runif(n)


#n <- length(x)
#x <- input[,1]
#y <- input[,2]
#n = length(x)

if (it1==1) {
  t0 = init(x,y,n,tfac)
}
t0 <- t0$t0

ind = 1:n;
ind1 = ind;
ind2 = c(ind, ind);

t = t0;
t = t0*tfac;
nsuccmax = 100;
nitmax = 1000;

if (ifast>0) {
  nsuccmax=100;
  nitmax=1000;
}
indnew = ind;

tf=(.5/t0)^(1/n);
dist2 = sqrt(diff(x)^2+diff(y)^2)
dist3 = sum(sqrt(diff(x)^2+diff(y)^2))
dist1 = 0;

for (it in it1:it2) {
  dist1 = dist2;
  t = t*tf;
  nsucc=0;
  nit=0;
  nitmax <- 100
  while (nsucc<=nsuccmax & nit<nitmax) {
    nit <- nit + 1
    imod <- runif(1)
    
    if (imod <= .5) {
      out <- revcost(x,y,ind,n)
      de <- out$de
      j4 <- out$j
      if (de < 0 | runif(1) <exp(-de/t))  {
        nsucc = nsucc+1;
        indnew = reverse(ind,ind1,ind2,j4,n);
        indnew = indnew$indnew
        ind=indnew
      }
    }
    
    if (imod>.5) {
      out <- transcost(x,y,ind,ind2,n);
      de <- out$de
      j6 <- out$j
      if (de<0 | runif(1) <exp(-de/t)) {
        nsucc=nsucc+1;
        if (de == 0) {indnew=ind}
        if (de != 0) {
          indnew = transport(ind,ind2,j6,n);
          indnew <- indnew$indnew
        }
        ind = indnew
      }
    }
  }
  dist2 = sqrt(diff(x[ind])^2+diff(y[ind])^2);
  dist3 = sum(sqrt(diff(x[ind])^2+diff(y[ind])^2));
  indxy = ind
}
outputlist=list("ind"=ind,"distbetween"=dist2,"distcum"=dist3)
return(outputlist)
}