fill.daycycle <- function(Dat,MMnum,HRMI) {
  # This code will create a monthly average daily cycle (hour)
  # the values will be used to fill the input variable 
  # Dat is the variable that needs to be filled
  # MMnun is month as number (e.g.January==1).
  # HRnum is the hour as number (0 to 23, no pm am thing please)
  # Natalia Restrepo Coupe, Toronto, 2017/05/23
  DatFill <- Dat
  
  # this should be 24 or 48 depending if data is hourly or half hour
  HRlength = length(unique(HRMI))  
  if (HRlength==48) {
    HRnum <- HRMI*2 }
    else {
    HRnum <- HRMI
  }
  # get the daily cycle for the month
  x <- rep(NA,12*HRlength)
  for (k in seq(from=1, to=12, by=1)) {
    for (j in seq(from=0, to=HRlength-1, by=1)) {
      i    <- ((k-1)*HRlength)+j+1  
      ind  <- (MMnum==k) & (HRnum==j) & (!is.na(Dat))
      x[i] <- mean(Dat[ind==TRUE], na.rm=TRUE)
    }
  }
  #get the daily cycle for the year
  z <- rep(NA,HRlength)
  for (j in seq(from=0, to=HRlength-1, by=1)) {
    i    <- j+1
    ind  <- ((HRnum == j)&(!is.na(Dat)))
    z[i] <- mean(Dat[ind], na.rm=T)
  }
  
  #.............................................................
  #            Fill time series
  #.............................................................
  #fill using the monthly cycle
  for (k in seq(from=1, to=12, by=1)) {
    for (j in seq(from=0, to=HRlength-1, by=1)) {
      i    <- ((k-1)*HRlength)+j+1  
      ind  <- (MMnum==k) & (HRnum==j) & (is.na(Dat))
      DatFill[ind] <- x[i]
    }
  }
  #fill using the annual daily cycle
  for (j in seq(from=0, to=HRlength-1, by=1)) {
    i    <- j+1
    ind  <- ((HRnum == j)&(is.na(DatFill)))
     DatFill[ind] <- z[i]
  }
    return(DatFill)
}