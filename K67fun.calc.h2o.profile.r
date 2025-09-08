calc.h2o.prof = function(xdat=pfh2o){

print("Start H2O Profile Calculations")

#==========================================================================================#
#   
# This script makes the objects:
#       tower.hts -- with all tower heights  
#       pf.hts    -- with profile heights.  
# Filters out the profile set if level 1 is >450 or <350
# Filters out calculated storage if abs > 50
# Calculates the column mean concentration based on integrating the 8 profile inlets
# Calculates the storage
#   
#==========================================================================================#      

#------------- Calculate pf.hts: heights of the profile system inlets ---------------------#
tower.hts              <- as.matrix(read.table("/home/ncoupe/tapajos/R.codes/heights.txt", header = T))
colnames(tower.hts)[2] <- "ht.m"
lprof                  <- substring(tower.hts[,1], 1, 4) == "prof"
pf.hts                 <- as.numeric(tower.hts[lprof,2])
#------------------------------------------------------------------------------------------#
  
  
#------------ Construct Time Vectors ------------------------------------------------------#
hr               = (xdat[, "doy"] - trunc(xdat[, "doy"])) * 24  # decimal hour of each day
pf.hr            = round(2*(hr-.001)/2)                         # rounded hour of each day
pf.hr[pf.hr==24] = 0
hr.run           = xdat[,"jdstart.gmt"]*24                     # running hour
hr.top           = trunc(hr.run)                               # rounded running hour
#------------------------------------------------------------------------------------------#  


#------------------------------------------------------------------------------------------#
#             calculate the 20 min avg concentration for each level                        #
#------------------------------------------------------------------------------------------#
h2owt.20                <- tapply(xdat[,"h2o.ppt"]
                                  ,list(trunc(xdat[,1]*72), xdat[,"level"]) 
                                  ,mean, na.rm=T)
dimnames(h2owt.20)[[1]] <- round(tapply(xdat[,"doy"],trunc(xdat[,1]*72)
                                        ,mean, na.rm=T),3)


#-------------  If not all levels where sampled-------------------------------------------#
# 2015: levels 7 8 and 9 where missing ...................................................#
dummy <- rep(NA,nrow(xdat))          
if (("0" %in% colnames(h2owt.20))==FALSE){
  h2owt.20 <- cbind(h2owt.20,"0"=rep(NA,nrow(h2owt.20)))
}
if (("1" %in% colnames(h2owt.20))==FALSE){
  if (("2" %in% colnames(h2owt.20))==TRUE){
    h2owt.20 <- cbind(h2owt.20,"1"=h2owt.20[,"2"])
  } else {
    h2owt.20 <- cbind(h2owt.20,"1"=rep(NA,nrow(h2owt.20)))  
  }
}
if (("2" %in% colnames(h2owt.20))==FALSE){
  h2owt.20 <- cbind(h2owt.20,"2"=rep(NA,nrow(h2owt.20)))
}
if (("3" %in% colnames(h2owt.20))==FALSE){
  h2owt.20 <- cbind(h2owt.20,"3"=rep(NA,nrow(h2owt.20)))
}
if (("4" %in% colnames(h2owt.20))==FALSE){
  h2owt.20 <- cbind(h2owt.20,"4"=rep(NA,nrow(h2owt.20)))
}
if (("5" %in% colnames(h2owt.20))==FALSE){
  h2owt.20 <- cbind(h2owt.20,"5"=rep(NA,nrow(h2owt.20)))
}
if (("6" %in% colnames(h2owt.20))==FALSE){
  if (("5" %in% colnames(h2owt.20))==TRUE){
    h2owt.20 <- cbind(h2owt.20,"6"=h2owt.20[,"5"])
  } else {
    h2owt.20 <- cbind(h2owt.20,"6"=rep(NA,nrow(h2owt.20)))  
  }
}
if (("7" %in% colnames(h2owt.20))==FALSE){
  if (("6" %in% colnames(h2owt.20))==TRUE){
    h2owt.20 <- cbind(h2owt.20,"7"=h2owt.20[,"6"])
  } else {
    h2owt.20 <- cbind(h2owt.20,"7"=rep(NA,nrow(h2owt.20)))  
  }
}
if (("8" %in% colnames(h2owt.20))==FALSE){
  if (("7" %in% colnames(h2owt.20))==TRUE){
    h2owt.20 <- cbind(h2owt.20,"8"=h2owt.20[,"7"])
  } else {
    h2owt.20 <- cbind(h2owt.20,"8"=rep(NA,nrow(h2owt.20)))  
  }
}
if (("9" %in% colnames(h2owt.20))==FALSE){
  h2owt.20 <- cbind(h2owt.20,"9"=rep(NA,nrow(h2owt.20)))
}
h2owt.20 <- h2owt.20[, order(as.integer(colnames(h2owt.20)))]


#-------------  Then remove levels 0 and 9 ??????????? ------------------------------------#
h2owt.20        <- h2owt.20[,2:9]
#-------------  Remove unreasonable level 1 concentrations --------------------------------#
pick            <- ((h2owt.20[,2]>=450) | (h2owt.20[,2]<=350))
h2owt.20[pick,] <- NA

print("Pass Profile Level Averages")
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
# weights, full wt at ends 1=top and set z=0 for ground
#------------------------------------------------------------------------------------------#
pf.wts <- -1*diff(c(pf.hts, 0)) 
#------------------------------------------------------------------------------------------#


#---------- Height-weighted 20 min avg profile concentration -----------------------------#
h2owt     <- cbind(
  round(tapply(xdat[,        "doy"]   ,trunc(xdat[,1]*72), mean, na.rm=T),3)
  ,round(tapply(xdat[,"jdstart.gmt"]*24,trunc(xdat[,1]*72), mean, na.rm=T),3)
  ,(h2owt.20  %*% pf.wts  )/sum(pf.wts ), NA, NA)

dimnames(h2owt)      <- NULL
dimnames(h2owt)[[2]] <- c("doy","hours","column.wt.h2o","mean.h2o","h2o.slope")
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#      Time derivative of running window of 5 20-minute points : units of h2o/day          #
#------------------------------------------------------------------------------------------#
for(ii in 3:(nrow(h2owt)-2) ){
  nn <- (ii-2):(ii+2)  
  xx <- h2owt[nn,"doy"]
  yy <- h2owt[nn,"column.wt.h2o"]
  xx <- xx[is.finite(yy)] 
  yy <- yy[is.finite(yy)]
  bb <- sum((xx-mean(xx))*(yy-mean(yy))) / sum((xx-mean(xx))^2)   #slope through 5 points
  h2owt[ii,"mean.h2o" ] <- mean(yy)   
  h2owt[ii,"h2o.slope"] <- bb/24      
}

slopes.hr <- trunc(h2owt[,"hours"])


h2ocol.wt <- as.numeric(tapply(h2owt[,"mean.h2o"], slopes.hr, mean, na.rm=T)) 
H2Ostor.wt  <- as.numeric(tapply(h2owt[,"h2o.slope"],slopes.hr, mean, na.rm=T)) * 57.79/3600 
# * 57.79 m [eddy 1] / 3600 sec/hr <- stor.scale * ppm m/sec 

print("Pass Profile Time Derivatives")
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
# Average Hourly Data for each profile level:
#------------------------------------------------------------------------------------------#
h2o.hr = tapply(xdat[,"h2o.ppt"] ,list(hr.top, xdat[,"level"]) ,mean, na.rm=T)
rownames(h2o.hr) = NULL


#-------------  If not all levels where sampled-------------------------------------------#
# 2015: levels 7 8 and 9 where missing ...................................................#
if (("0" %in% colnames(h2o.hr))==FALSE){
  h2o.hr <- cbind(h2o.hr,"0"=rep(NA,nrow(h2o.hr)))
}
if (("1" %in% colnames(h2o.hr))==FALSE){
  if (("2" %in% colnames(h2o.hr))==TRUE){
    h2o.hr <- cbind(h2o.hr,"1"=h2o.hr[,"2"])
  } else {
    h2o.hr <- cbind(h2o.hr,"1"=rep(NA,nrow(h2o.hr)))  
  }
}
if (("2" %in% colnames(h2o.hr))==FALSE){
  h2o.hr <- cbind(h2o.hr,"2"=rep(NA,nrow(h2o.hr)))
}
if (("3" %in% colnames(h2o.hr))==FALSE){
  h2o.hr <- cbind(h2o.hr,"3"=rep(NA,nrow(h2o.hr)))
}
if (("4" %in% colnames(h2o.hr))==FALSE){
  h2o.hr <- cbind(h2o.hr,"4"=rep(NA,nrow(h2o.hr)))
}
if (("5" %in% colnames(h2o.hr))==FALSE){
  h2o.hr <- cbind(h2o.hr,"5"=rep(NA,nrow(h2o.hr)))
}
if (("6" %in% colnames(h2o.hr))==FALSE){
  if (("5" %in% colnames(h2o.hr))==TRUE){
    h2o.hr <- cbind(h2o.hr,"6"=h2o.hr[,"5"])
  } else {
    h2o.hr <- cbind(h2o.hr,"6"=rep(NA,nrow(h2o.hr)))  
  }
}
if (("7" %in% colnames(h2o.hr))==FALSE){
  if (("6" %in% colnames(h2o.hr))==TRUE){
    h2o.hr <- cbind(h2o.hr,"7"=h2o.hr[,"6"])
  } else {
    h2o.hr <- cbind(h2o.hr,"7"=rep(NA,nrow(h2o.hr)))  
  }
}
if (("8" %in% colnames(h2o.hr))==FALSE){
  if (("7" %in% colnames(h2o.hr))==TRUE){
    h2o.hr <- cbind(h2o.hr,"8"=h2o.hr[,"7"])
  } else {
    h2o.hr <- cbind(h2o.hr,"8"=rep(NA,nrow(h2o.hr)))  
  }
}
if (("9" %in% colnames(h2o.hr))==FALSE){
  h2o.hr <- cbind(h2o.hr,"9"=rep(NA,nrow(h2o.hr)))
}
h2o.hr <- h2o.hr[, order(as.integer(colnames(h2o.hr)))]


#------------------------------------------------------------------------------------------#

h2o.hr = cbind( unique(hr.top), h2o.hr[,2:9])
print("Pass Profile Level Averages")
#------------------------------------------------------------------------------------------#

ydat = cbind(unique(hr.top),
             unique(hr.top)/24,
             h2ocol.wt,
             H2Ostor.wt,
             h2o.hr[,2:9])

colnames(ydat) <- c("hours", "jdstart.gmt", "H2Ocol.wt", "H2Ostor.wt",
                    "h2o.1", "h2o.2", "h2o.3", "h2o.4",
                    "h2o.5", "h2o.6", "h2o.7", "h2o.8" )

print("End H2O Level Calcuations")

return(ydat)
}
