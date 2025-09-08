daycycle.year <- function(dat,MMnum,HRnum) {

  #get the daily cycle for the year
  z <- rep(NA,24)
  for (j in seq(from=0, to=23, by=1)) {
    i    <- j+1
    ind  <- (HRnum == j)
    #.....................................................
    # clean
    datclean   <- dat[ind]
    dataverage <- mean(datclean, na.rm=T)
    datstd     <- sd(datclean, na.rm=T)
    
    ind      <- ((datclean<(dataverage -  3*datstd))|(datclean>(dataverage + 3*datstd)))
    datclean[ind] <- NA
    #.....................................................
    # mean for the hour
    z[i] <- mean(datclean, na.rm=T)
  }
    return(z)
}