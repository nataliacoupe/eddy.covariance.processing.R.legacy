bad.neighbor <- function(Dat) {
#Dat <- pf.clm[dummy,"netrad"]; TOA <-So[dummy];
  # Selects the maximum radiation value per month and the equivalent time TOA
  # Can be used to correct degradations on the sensor measurements...........
  #Gets a single max values per period and respective TOA
    bad <- is.na(Dat)
    bad.minus <- c(bad[2:length(Dat)],'FALSE')
    bad.plus  <- c('FALSE',bad[1:length(Dat)-1])
    
    Dat.clean = Dat
    Dat.clean[bad.minus=='TRUE'] <- NA
    Dat.clean[bad.plus=='TRUE']  <- NA
    
  return(Dat.clean)
}