
# Simulated annealing solver for the Travelling Salesman Problem (TSP).
# Used by mindist() when a substratum contains >= 11 waypoints (exhaustive
# enumeration via indcreate() becomes too slow above that threshold).
#
# Two move types are applied at random with equal probability:
#   reverse   : reverse the order of a randomly chosen sub-sequence (2-opt)
#   transport : cut a sub-sequence and re-insert it at a random position (3-opt)
#
# Temperature schedule: geometric cooling t <- t * tf each outer iteration,
# where tf is chosen so the acceptance probability for a random move falls to
# ~0.5 by the final iteration.


init <- function(x, y, n, tfac) {
# Estimates a starting temperature t0 by sampling 100 random tours and taking
# the standard deviation of their total lengths, scaled by tfac.
# A temperature around 1 SD ensures most moves are initially accepted,
# allowing the annealer to escape local minima early.
dcum <- rep(0, 100)
for (i in 1:100) {
  tmp <- sort(runif(n), index.return = TRUE)
  ind <- tmp$ix
  d <- sqrt((diff(x[ind]))^2 + diff((y[ind]))^2)
  dcum[i] <- sum(d)
}
t0 <- sd(dcum) * tfac
list(t0 = t0)
}


revcost <- function(x, y, ind, n) {
# 2-opt move: computes the change in tour length (de) from reversing the
# sub-sequence between two randomly chosen interior positions j[1] and j[2].
# j[3] and j[4] are the neighbours just outside the reversed segment.
# de < 0 means the reversal shortens the tour.
j <- rep(0, 4)
ab <- sort(runif(n-2), index.return = TRUE)
b <- ab$ix
j[1] <- min(b[1], b[2]) + 1
j[2] <- max(b[1], b[2]) + 1
j[3] <- j[1] - 1
j[4] <- j[2] + 1
u <- x[ind[j]]
v <- y[ind[j]]
de <- -sqrt((u[1]-u[3])^2 + (v[1]-v[3])^2) -
       sqrt((u[2]-u[4])^2 + (v[2]-v[4])^2) +
       sqrt((u[1]-u[4])^2 + (v[1]-v[4])^2) +
       sqrt((u[2]-u[3])^2 + (v[2]-v[3])^2)
list(de = de, j = j)
}


reverse <- function(ind, ind1, ind2, j, n) {
# Applies the 2-opt reversal: flips the order of indices between j[1] and j[2].
indnew <- ind1
indnew[j[1]:j[2]] <- seq(j[2], j[1], len = abs(j[1]-j[2]) + 1)
indnew <- ind[indnew]
list(indnew = indnew)
}


transcost <- function(x, y, ind, ind2, n) {
# 3-opt move (transport): computes the change in tour length (de) from cutting
# the sub-sequence [j[1]:j[2]] and reinserting it after a randomly chosen
# position j[3] outside the segment.
# j[5]=j[1]-1 and j[6]=j[2]+1 are the outer neighbours of the cut segment;
# j[3] and j[4]=j[3]+1 are the insertion point neighbours.
# de=0 (no move) if the segment spans the entire interior of the tour.
j <- rep(0, 6)
ab <- sort(runif(n-2), index.return = TRUE)
b <- ab$ix
j[1] <- min(b[1], b[2]) + 1
j[2] <- max(b[1], b[2]) + 1
nj <- j[2] - j[1] + 1
if (nj == n-2) {
  de <- 0
}
if (nj < n-2) {
  # Find positions outside the cut segment where reinsertion is possible.
  j1   <- j[1]:j[2]
  j2   <- 2:(n-1)
  j1u2 <- union(j1, j2)
  j12  <- intersect(j1, j2)
  c    <- match(j1u2, j12)
  jr   <- j1u2[which(is.na(c))]   # indices outside the segment
  njr  <- length(jr)
  ab   <- sort(runif(njr), index.return = TRUE)
  b    <- ab$ix
  j[3] <- jr[b[1]]
  j[4] <- j[3] + 1
  j[5] <- j[1] - 1
  j[6] <- j[2] + 1
  u <- x[ind[j]]
  v <- y[ind[j]]
  de <- -sqrt((u[2]-u[6])^2 + (v[2]-v[6])^2) -
         sqrt((u[1]-u[5])^2 + (v[1]-v[5])^2) -
         sqrt((u[3]-u[4])^2 + (v[3]-v[4])^2) +
         sqrt((u[1]-u[3])^2 + (v[1]-v[3])^2) +
         sqrt((u[2]-u[4])^2 + (v[2]-v[4])^2) +
         sqrt((u[5]-u[6])^2 + (v[5]-v[6])^2)
}
list(de = de, j = j)
}


transport <- function(ind, ind2, j, n) {
# Applies the 3-opt transport: removes segment [j[1]:j[2]] from its current
# position and inserts it after j[3]. Handles both j[3]<j[1] and j[3]>j[1].
n1 <- j[2] - j[1] + 1               # length of moved segment
n2 <- j[5] - j[4] + 1               # length of gap left behind (j[3]<j[1] case)
n3 <- 1 + j[3] - j[6] - floor((j[3]-j[6])/n)*n  # wrap-around length (j[3]>j[1])
indnew <- 1:n
if (j[3] < j[1]) {
  # Segment moves earlier in the tour: shift intervening points forward.
  if (j[1] <= j[2])   indnew[(j[3]+1):(j[3]+n1)]          <- j[1]:j[2]
  if (j[4] <= j[5])   indnew[(j[3]+n1+1):(j[3]+n1+n2)]    <- j[4]:j[5]
}
if (j[3] > j[1]) {
  # Segment moves later in the tour: shift intervening points backward.
  if (j[6] <= j[3])   indnew[(j[5]+1):(j[5]+n3)]          <- j[6]:j[3]
  if (j[1] <= j[2])   indnew[(j[5]+n3+1):(j[5]+n3+n1)]    <- j[1]:j[2]
}
indnew <- ind[indnew]
list(indnew = indnew)
}


# ---------------------------------------------------------------------------
# MAIN: simulated annealing TSP solver
# ---------------------------------------------------------------------------

travsalesor19 <- function(n, x, y, tfac, it1, it2, t0){
# Finds a short (near-optimal) tour through n points using simulated annealing.
# Called by mindist() for substrata with >= 11 waypoints.
#
# INPUT
#   n           : number of points
#   x, y        : point coordinates (nautical miles)
#   tfac        : temperature scale factor (def: 2)
#   it1, it2    : first and last outer iteration (def: 1, 500)
#   t0          : initial temperature list from init(), or 0 to auto-compute
#
# OUTPUT
#   ind         : optimal visit order (index vector of length n)
#   distbetween : vector of segment lengths in the final tour
#   distcum     : total tour length

ifast <- 1

if (it1 == 1) {
  t0 <- init(x, y, n, tfac)
}
t0 <- t0$t0

ind   <- 1:n
ind1  <- ind
ind2  <- c(ind, ind)   # doubled index array used by transport()

t        <- t0 * tfac
nsuccmax <- 100        # stop inner loop after this many accepted moves
nitmax   <- 1000

if (ifast > 0) {
  nsuccmax <- 100
  nitmax   <- 1000
}
indnew <- ind

# tf: geometric cooling factor so t decays from t0 to ~0.5 over it2 iterations.
tf    <- (0.5/t0)^(1/n)
dist2 <- sqrt(diff(x)^2 + diff(y)^2)
dist3 <- sum(sqrt(diff(x)^2 + diff(y)^2))
dist1 <- 0

for (it in it1:it2) {
  dist1  <- dist2
  t      <- t * tf       # cool the temperature
  nsucc  <- 0
  nit    <- 0
  nitmax <- 100

  while (nsucc <= nsuccmax & nit < nitmax) {
    nit  <- nit + 1
    imod <- runif(1)

    if (imod <= 0.5) {
      # --- 2-opt: reverse a random sub-sequence ---
      out  <- revcost(x, y, ind, n)
      de   <- out$de
      j4   <- out$j
      # Accept if improvement, or probabilistically if worsening (Metropolis).
      if (de < 0 | runif(1) < exp(-de/t)) {
        nsucc  <- nsucc + 1
        indnew <- reverse(ind, ind1, ind2, j4, n)$indnew
        ind    <- indnew
      }
    }

    if (imod > 0.5) {
      # --- 3-opt: transport a random sub-sequence to a new position ---
      out  <- transcost(x, y, ind, ind2, n)
      de   <- out$de
      j6   <- out$j
      if (de < 0 | runif(1) < exp(-de/t)) {
        nsucc <- nsucc + 1
        if (de == 0) { indnew <- ind }
        if (de != 0) {
          indnew <- transport(ind, ind2, j6, n)$indnew
        }
        ind <- indnew
      }
    }
  }
  dist2  <- sqrt(diff(x[ind])^2 + diff(y[ind])^2)
  dist3  <- sum(sqrt(diff(x[ind])^2 + diff(y[ind])^2))
  indxy  <- ind
}
outputlist <- list("ind"=ind, "distbetween"=dist2, "distcum"=dist3)
return(outputlist)
}
