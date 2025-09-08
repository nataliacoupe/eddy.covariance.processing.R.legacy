light.max.month.apply <- function(Dat,So,YRnum,MMnum,CALfix,CALtreshold) {
#Dat <- pf.clm[,"netrad"]; TOA <-So[]; YRnum<-YR[]; MMnum<-MM[];
#CALfix <-1.4;                  CALtreshold <- 0.01
  # Selects the maximum radiation value per month and the equivalent time TOA
  # Can be used to correct degradations on the sensor measurements...........
  YRMMnum       <- (YRnum*100) + MMnum
  YRMMnumUnique <- unique(YRMMnum)

  DATout <- Dat

  table  <- light.max.month(Dat,So,YRnum,MMnum)
  DATselect <- table[,"DATselect"]
  TOAselect <- table[,"TOAselect"]
  YYselect  <- table[,"YYselect"]
  MMselect  <- table[,"MMselect"]
  CALselect <- (table[,"TOAselect"]/table[,"DATselect"]);    CALselect[(TOAselect==0)|(DATselect==0)] = CALfix;   
  YRMMselect <- (YYselect*100) + MMselect
  
  #Per month and year........................................................
  for (w in seq(from =1, to=(length(YRMMnumUnique)), by=1)) {
    y <- (YRMMselect == YRMMnumUnique[w])
    a <- CALselect[y==TRUE]
    x <- ((a < (CALfix-CALtreshold)) | (a > (CALfix+CALtreshold)))
    z <- (YRMMnum == YRMMnumUnique[w])
    if  ((x==TRUE)&(!is.nan(a))) {
        DATout[z==TRUE] <- Dat[z==TRUE]*a/CALfix
    }
  }
  return(DATout)
  }