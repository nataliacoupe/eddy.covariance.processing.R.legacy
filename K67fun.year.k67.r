year.k67 <- function(xdat) { 

#.............................................................................
#nrc to get the year of the jdstart counter
#toronto, canada, january 7, 2017
#.............................................................................  
 yr  <- rep(NA, nrow(xdat))
 gmt <- rep(NA, nrow(xdat))

 years.list <- seq(from = 2000, to = 2040, by = 1)
 years.leap <- NA
 # years.leap = if can be divided by 4
 x = years.list/4
 years.leap[x!=round(x)]=0;  years.leap[x==round(x)]=1
 count.days = 1
 year.lenght= NA
 for (g in seq(along=years.list)) {
   year       = years.list[g]
   if (years.leap[g]==1) {
    year.lenght=366
   }else{ year.lenght=365
   }
   pick       <- (xdat[,"jdstart.gmt"]> count.days) & (xdat[,"jdstart.gmt"]<= count.days+year.lenght)
   gmt[pick]  <- xdat[pick,"jdstart.gmt"]-count.days+1                                                                         
   yr[pick]   <- year
   count.days <- count.days+year.lenght
 }

 ydat=cbind(yr,gmt)
 colnames(ydat) = c("yr", "gmt")

 return(ydat)

}
