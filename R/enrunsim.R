enrunsim <- function(nsim) {
#nsim <- 10
lsim <- c()
bsim <- c()
  
for (jsim in 1:nsim){
enrunelvarfinal(0)
ltr <- read.csv('ltr.csv')
btr <- read.csv('btr.csv')
#j0 <- read.csv('j0.csv')
j1 <- read.csv('j1.csv')
#j2 <- read.csv('j2.csv')
#j3 <- read.csv('j3.csv')
#j4 <- read.csv('j4.csv')
ltr1 <- ltr[,2]
btr1 <- btr[,2]
j1 <- j1[,2]
#ltr1 <- ltr[j1]
lsim <- append(lsim,ltr1[j1]);
bsim <- append(bsim,btr1[j1]);
}
lbsim <- cbind(as.matrix(lsim),as.matrix(bsim));
write.csv(lbsim,'lbsim.csv')
#output <- list("lsim"=lsim,"bsim"=bsim);
return(lbsim);
}


#for (j in 1:39){
#  + dj<-abs(ltr-lrnd[j])+abs(btr-brnd[j])
#  + indj <- which(dj == min(dj))
#  + indj <- indj[1]
#  + indrnd[j] <- indj
#  + mindiff[j]<-dj[indj]
#  + }