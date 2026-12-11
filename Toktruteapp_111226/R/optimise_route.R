optimise_route <- function(strata){
# Finds the shortest sailing track through all acoustic turning points and
# trawl stations across the four EggaNord latitude bands.
#
# For each band a random binary draw (lr[i] > 0.5) selects whether the zigzag
# starts on the left (west) or right (east) side. Within each acoustic
# substratum, the optimal visit order for the turning points is found by:
#   - exhaustive enumeration (generate_permutations) when m < 11 waypoints
#   - simulated annealing (simulated_annealing) when m >= 11 waypoints
#
# INPUT
#   strata : list from assign_substrata(); contains strat68l/r, strat705l/r, etc.
#
# OUTPUT
#   xyl : n×3 matrix; columns x (nmi), y (nmi), band label (1–4).
#         Band labels: 1=68–70.5°N, 2=70.5–73.5°N, 3=73.5–76°N, 4=76–80°N.
#         The random left/right draw (lr) is saved to output/lr.csv.

mth <- 11
lr <- runif(4)              # random left/right draw for each band
print(lr)
write.csv(lr, here::here('output','lr.csv'))

tfac <- 2
it1  <- 1
it2  <- 500
t0   <- 0

fac <- 6400/1.852

# Helper: appends one latitude band's waypoints to xyl.
# Selects left or right zigzag direction via lr_val, then loops over substrata.
# Closes over mth, fac, tfac, it1, it2, t0 from the enclosing optimise_route scope.
process_band <- function(strat_l, strat_r, lr_val, label, xyl) {
  s <- strat_l
  if (lr_val > .5) s <- strat_r
  n <- length(s)

  for (j in 1:n) {
    xylj <- rbind(s[[j]]$xyt, s[[j]]$xyrnd) * fac
    xj   <- as.matrix(xylj[,1])
    yj   <- as.matrix(xylj[,2])
    xys  <- s[[j]]$xys * fac
    xyn  <- s[[j]]$xyn * fac
    m    <- nrow(xylj)
    if (m < mth & m > 0) {
      ind  <- as.matrix(generate_permutations(m))
      nind <- dim(ind)[2]
      if (m == 2) {
        x <- rbind(xys[1]*rep(1,nind), cbind(xj,rev(xj)), xyn[1]*rep(1,nind))
        y <- rbind(xys[2]*rep(1,nind), cbind(yj,rev(yj)), xyn[2]*rep(1,nind))
      } else {
        x <- rbind(xys[1]*rep(1,nind), matrix(xj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[1]*rep(1,nind))
        y <- rbind(xys[2]*rep(1,nind), matrix(yj[ind],nrow=dim(ind)[1],ncol=dim(ind)[2]), xyn[2]*rep(1,nind))
      }
      d  <- colSums(sqrt(diff(x)^2 + diff(y)^2))
      jd <- which(d == min(d))[1]
      x  <- x[,jd]
      y  <- y[,jd]
      if (j == 1) {
        xyl <- rbind(xyl, cbind(x, y, rep(label, length(x))))
      } else {
        xyl <- rbind(xyl, cbind(x[seq(2,length(x))], y[seq(2,length(x))], rep(label, length(x)-1)))
      }
    }
    if (m > mth-1) {
      print('Travelling Salesman')
      xy         <- rbind(as.vector(xys), cbind(xj,yj), as.vector(xyn))
      outputlist <- simulated_annealing(m+2, xy[,1], xy[,2], tfac, it1, it2, t0)
      ind        <- outputlist$ind
      xyl        <- rbind(xyl, cbind(xy[ind,], rep(label, length(ind))))
    }
    if (m == 0) {
      col1 <- c(xys[1],xyn[1]); dim(col1) <- c(2,1)
      col2 <- c(xys[2],xyn[2]); dim(col2) <- c(2,1)
      col3 <- rep(label,2);     dim(col3) <- c(2,1)
      xyl  <- rbind(xyl, col1, col2, col3)
    }
  }
  xyl
}

xyl <- c()
xyl <- process_band(strata$strat68l,  strata$strat68r,  lr[1], 1, xyl)
xyl <- process_band(strata$strat705l, strata$strat705r, lr[2], 2, xyl)
xyl <- process_band(strata$strat735l, strata$strat735r, lr[3], 3, xyl)
xyl <- process_band(strata$strat76l,  strata$strat76r,  lr[4], 4, xyl)

jlin <- which(rowSums(xyl[,c(1:2)]) != 0)
xyl  <- xyl[jlin,]

return(xyl)
}
