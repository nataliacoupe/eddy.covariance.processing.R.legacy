light.max <- function(Dat,TOA) {
#Dat <- pf.clm[dummy,"netrad"]; TOA <-So[dummy];
  # Selects the maximum radiation value per month and the equivalent time TOA
  # Can be used to correct degradations on the sensor measurements...........
  #Gets a single max values per period and respective TOA
    x <- rep(NA,2);   n  <- rep(NA,2)
#    ind <- (!is.na(Dat))
    DATselect <- Dat
    TOAselect <- TOA
    y   <- Dat
    m   <- TOA
    
    #Gets the three highest Dat values per month per year and respective TOA
    for (i in seq(from=1, to=2, by=1)) {
      ind <- (y==max(y, na.rm=TRUE));
      a <- y[ind==TRUE]
      b <- m[ind==TRUE]
      x[i] <- a[1]
      n[i] <- b[1]
      y[ind==TRUE] <- NaN
    }
    #Calculates an average...................................................
    DATselect <- mean(x,na.rm=TRUE)
    TOAselect <- mean(n,na.rm=TRUE)
  
  out <- cbind(DATselect,TOAselect)
  return(out)
}