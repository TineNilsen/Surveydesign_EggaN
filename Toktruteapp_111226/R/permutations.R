generate_permutations <- function(m){
# Generates all m! permutations of 1:m as columns of an m x m! matrix.
# Used by optimise_route() to exhaustively find the shortest route through m points
# when m is small (m < 11). Above that threshold simulated_annealing() is used instead.
# Runtime grows factorially: m=10 ~0.7s, m=11 ~13s.
#
# INPUT
#   m : number of points (integer)
#
# OUTPUT
#   ind : m x m! integer matrix; each column is one permutation of 1:m

i2 <- matrix(c(1,2,2,1), nrow=2)   # base case: both permutations of {1,2}
j1 <- i2

if (m == 1){ ind <- 1 }
if (m == 2){ ind <- i2 }
if (m > 2){
  # Builds the permutation matrix iteratively: at each step, inserts the new
  # element (jm) into every possible position of each existing permutation.
  for (jm in 3:m){
    siz <- dim(j1)
    # Prepend row of 1s and shift existing indices up by 1 to make room for
    # the new element at the top.
    j2a <- rbind(c(1,1), (j1 + 1))
    j2 <- j2a
    # Rotate the new element through all siz[1]+1 positions via modular arithmetic.
    for (jrep in 1:siz[1]){
      j2 <- cbind(j2, ((j2a + jrep - 1) %% (siz[1]+1)) + 1)
    }
    j1 <- j2
  }
  ind <- j1
}
return(ind)
}
