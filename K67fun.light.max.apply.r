light.max.apply <- function(Dat,So,CALfix,CALtreshold) {
#Dat <- pf.clm[,"netrad"]; TOA <-So[]; YRnum<-YR[]; MMnum<-MM[];
#CALfix <-1.4;                  CALtreshold <- 0.01
  # Selects the maximum radiation value per month and the equivalent time TOA
  # Can be used to correct degradations on the sensor measurements...........

  DATout <- Dat
  
  table  <- light.max(Dat,So)
  DATselect <- table[,"DATselect"]
  TOAselect <- table[,"TOAselect"]
  CALselect <- (table[,"TOAselect"]/table[,"DATselect"]);    CALselect[(TOAselect==0)|(DATselect==0)] = CALfix;   

  #Per month and year........................................................
  a <- CALselect
  x <- ((a < (CALfix-CALtreshold)) | (a > (CALfix+CALtreshold)))
  if  ((x==TRUE)&(!is.nan(a))) {
    DATout <- Dat*a/CALfix
  }
  return(DATout)
}