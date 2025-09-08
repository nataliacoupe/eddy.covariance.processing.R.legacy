rm.outlier <- function(dat,treshold) {
  datclean <-dat
  dataverage <- mean(dat, na.rm=T)
  datstd     <- sd(dat, na.rm=T)
  
  ind      <- (dat<(dataverage -  (treshold*datstd)))|(dat>(dataverage + (treshold*datstd)))
  datclean[ind] <- NA
  return(datclean)
}