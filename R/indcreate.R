indcreate <- function(m){
# calculates all ordered vector indices 1:m
# m = 11 takes 13 sec, m = 10 takes 0.7 sec

# INPUT
# m = number of indices

# OUTPUT
# mxn index matrices with n = m!

i2 <- matrix(c(1,2,2,1),nrow=2)
j1 <- i2
k <- 2
if (m == 1){ ind <- 1; }
if (m == 2){ ind <- i2; }
if (m > 2){
for (jm in 3:m){
    siz <- dim(j1)
    j2a <- rbind(c(1,1),(j1 + 1))
    j2 <- j2a
    for (jrep in 1:siz[1]){
        j2 <- cbind(j2,((j2a + jrep-1)%%(siz[1]+1))+1)
    }
    j1 <- j2
    }
ind <- j1

}
return(ind)}
