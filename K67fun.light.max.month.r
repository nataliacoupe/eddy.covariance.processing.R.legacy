light.max.month <- function(Dat,TOA,YRnum,MMnum) {
#Dat <- pf.clm[dummy,"netrad"]; TOA <-So[dummy]; YRnum<-YR[dummy]; MMnum<-MM[dummy]
  # Selects the maximum radiation value per month and the equivalent time TOA
  # Can be used to correct degradations on the sensor measurements...........
  YRMMnum       <- (YRnum*100) + MMnum
  YRMMnumUnique <- unique(YRMMnum)
  YYselect  <- rep(NA,length(YRMMnumUnique))
  MMselect  <- rep(NA,length(YRMMnumUnique))
  DATselect <- rep(NA,length(YRMMnumUnique))
  TOAselect <- rep(NA,length(YRMMnumUnique))
  
  #Per month and year........................................................
  for (w in seq(from =1, to=(length(YRMMnumUnique)), by=1)) {
    x <- rep(NA,3);   n  <- rep(NA,3)
    ind  <- ((YRMMnum == YRMMnumUnique[w])&(!is.na(Dat)))
    y    <- Dat[ind]
    m    <- TOA[ind]
  
    #Gets the three highest Dat values per month per year and respective TOA
    for (i in seq(from=1, to=3, by=1)) {
        ind  <- (y==max(y, na.rm=TRUE));
        a <- y[ind==TRUE]
        b <- m[ind==TRUE]
        x[i] <- a[1]
        n[i] <- b[1]
        y[ind==TRUE] <- NaN
    }
    #Calculates an average...................................................
    DATselect[w] <- mean(x,na.rm=TRUE)
    TOAselect[w] <- mean(n,na.rm=TRUE)
    YYselect[w]  <- round(YRMMnumUnique[w]/100,digits = 0)
    MMselect[w]  <- round(YRMMnumUnique[w] - (YYselect[w]*100),digits = 0)
  }
  out <- cbind(DATselect,TOAselect,YYselect,MMselect)
  return(out)
}