zigzagbatchrevnew<- function(){
#  sink(file("zigzagbatchrevnew.r", "w"), type="message")
# Beregner zigzag transekter for suksessive lat-intervaller
# (68-70.5, 70.5-73.5, 73.5-76, 76-80)
# Hvert intervall er utvidet med en halv breddegrad sørover og nordover for
# å få inngangs- og utgangstransekt.

# INPUT
# dsnm = avstand mellom suksessive referansepunkt langs s-kurven
# smode = 1) with straight line s-curve, 2) with 700m s-curve
# dyext = extension of 700m curve in earth radians
# dypmax = western depth constraint for zigzag

# OUTPUT
# zigzagout (se nederst i skriptet)

zigzagout<-list()

dsnm68 <- 30# between 68 and 70.5 deg latitude
dsnm705 <- 30# between 70.5 and 73.5 deg latitude
dsnm735 <- 30# between 73.5 and 76 deg latitude
dsnm76 <- 30# between 76 and 80 deg latitude

Warning messages:
1: In rbind(dyp, dold[[j]]$d, dnew[[j]]$d) :
  number of columns of result is not a multiple of vector length (arg 2)
2: In rbind(str, sold[[j]]$s, snew[[j]]$s) :
  number of columns of result is not a multiple of vector length (arg 2)
3: In rbind(dyp, dold[[j]]$d, dnew[[j]]$d) :
  number of columns of result is not a multiple of vector length (arg 2)
4: In rbind(str, sold[[j]]$s, snew[[j]]$s) :
  number of columns of result is not a multiple of vector length (arg 2)
5: In rbind(dyp, dold[[n0 + 1]]$d) :
  number of columns of result is not a multiple of vector length (arg 2)
6: In rbind(str, sold[[n0 + 1]]$s) :
  number of columns of result is not a multiple of vector length (arg 2)
7: ‘mode(title)’ differs between new and previous
	 ==> NOT changing ‘title’ 
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error: object 'drawlout' not found
Warning messages:
1: In rbind(dyp, dold[[j]]$d, dnew[[j]]$d) :
  number of columns of result is not a multiple of vector length (arg 2)
2: In rbind(str, sold[[j]]$s, snew[[j]]$s) :
  number of columns of result is not a multiple of vector length (arg 2)
3: In rbind(dyp, dold[[j]]$d, dnew[[j]]$d) :
  number of columns of result is not a multiple of vector length (arg 2)
4: In rbind(str, sold[[j]]$s, snew[[j]]$s) :
  number of columns of result is not a multiple of vector length (arg 2)
5: In rbind(dyp, dold[[j]]$d, dnew[[j]]$d) :
  number of columns of result is not a multiple of vector length (arg 2)
6: In rbind(str, sold[[j]]$s, snew[[j]]$s) :
  number of columns of result is not a multiple of vector length (arg 2)
7: In rbind(dyp, dold[[n0 + 1]]$d) :
  number of columns of result is not a multiple of vector length (arg 2)
8: In rbind(str, sold[[n0 + 1]]$s) :
  number of columns of result is not a multiple of vector length (arg 2)
Error: object 'tabatax' not found
Error: object 'dout' not found
Error: object 'tabatax' not found
Error: object 'dout' not found
Error: object 'tabdatax.pointmode' not found
Error: object 'newmode' not found
Error: object 'newmode' not found
Error in xyrnd68_76[78, ] : subscript out of bounds
Error in xyrnd68_76[77, ] : subscript out of bounds
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error in subindout(xyl, xtrawl, ytrawl, xtrawlout, ytrawlout, dtrawlout,  : 
  object 'indold2' not found
Error: object 'nyl' not found
Error in repmat(str[1], nxyl) : 
  Argument 'a' must be a numeric or complex.
Error in repmat(str[1], nxyl) : 
  Argument 'a' must be a numeric or complex.
Error in subindout(xyl, xtrawl, ytrawl, xtrawlout, ytrawlout, dtrawlout,  : 
  object 'indold2' not found
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Warning message:
‘mode(title)’ differs between new and previous
	 ==> NOT changing ‘title’ 
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error: object 'enrunoutput' not found
Error in source("zigzagbatchrevnew.R") : 
  zigzagbatchrevnew.R:24:9: unexpected symbol
23: 
24: Warning messages
            ^
Error: object 'enrunoutput' not found
Error: object 'enrunoutput' not found
cstrat76
zigzagout$xyrnd76 <- cbind(xrnd76, yrnd76)
zigzagout$xyls76 <- xyls76
zigzagout$xyrs76 <- xyrs76
zigzagout$xyln76 <- xyln76
zigzagout$xyrn76 <- xyrn76

return(zigzagout)
}


