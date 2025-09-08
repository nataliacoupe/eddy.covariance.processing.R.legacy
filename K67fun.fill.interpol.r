fill.interpol <- function(datval)   {
  
  datfill <- datval
  datsize <- length(datval)
  for (j in seq(from=2, to=datsize-1, by=1)){
    if (is.na(datval[j])) {
      k <- (j-1)
      i <- (j+1)
      if ((!is.na(datval[i])) & (!is.na(datval[k]))) {
        datfill[j] <- (datval[k]+datval[i])/2
      }
    }
  }
  for (j in seq(from=3, to=datsize-2, by=1)){
    if (is.na(datval[j])) {
      k <- (j-2)
      i <- (j+2)
      if ((!is.na(datval[i])) & (!is.na(datval[k]))) {
        datfill[j] <- (datval[k]+datval[i])/2
      }
    }
  }
  for (j in seq(from=4, to=datsize-3, by=1)){
    if (is.na(datval[j])) {
      k <- (j-3)
      i <- (j+3)
      if ((!is.na(datval[i])) & (!is.na(datval[k]))) {
        datfill[j] <- (datval[k]+datval[i])/2
      }
    }
  }
  return(datfill)
}