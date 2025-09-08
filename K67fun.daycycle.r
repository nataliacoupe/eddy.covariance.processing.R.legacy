daycycle.year <- function(Dat,MMnum,HRnum) {
  DatFill <- Dat
  #get the daily cycle for the month
  x <- rep(NA,12*24)
  for (k in seq(from=1, to=12, by=1)) {
    for (j in seq(from=0, to=23, by=1)) {
      i <- (24*(k-1))+(j+1)
      ind  <- ((MMnum == k) & (HRnum == j))
      x[i] <- mean(Dat[ind], na.rm=T)
    }
  }
  #get the daily cycle for the year
  z <- rep(NA,24)
  for (j in seq(from=0, to=23, by=1)) {
    i    <- j+1
    ind  <- (HRnum == j)
    z[i] <- mean(Dat[ind], na.rm=T)
  }
  
  #fill using the monthly cycle
  for (k in seq(from=1, to=12, by=1)) {
    for (j in seq(from=0, to=23, by=1)) {
      i <- k*(j+1)
      ind      <- ((MMnum==k) & (HRnum==j) & (is.na(Dat)))
      DatFill[ind] <- x[i]
    }
  }
  #fill using the anual daily cycle
  for (j in seq(from=0, to=23, by=1)) {
     i <- j+1
     ind <- ((HRnum==j) & (is.nan(Dat)) & (is.na(Dat)))
     DatFill[ind] <- z[i]
  }
    return(DatFill)
}