calc.storage <- function(xdat=pfco2){
#xdat <- pf.co2
print("Start Storage Calculations")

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

#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#tasp           <- ed1.halfhr[,"tair2"]

#fill.ta        <- is.na(tasp)
#reg.tasp.tair1 <- lm(tasp~ed1.halfhr[,"tair1.c"])
#coeffs <- coefficients(reg.tasp.tair1); coeffs
#tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"tair1.c"])+coeffs[1]        #fill using tair1
#------------------------------------------------------------------------------------------#


#------------ Construct Time Vectors ------------------------------------------------------#
hr               <- (xdat[, "doy"] - trunc(xdat[, "doy"])) * 24    # decimal hour of each day
# pf.hr            <- round(2*(hr-.001)/2)                         # rounded hour of each day
pf.hr            <- floor(hr)                                      # rounded hour of each day
pf.hr[pf.hr==24] <- 0
hr.run           <- xdat[,"jdstart.gmt"]*24                        # running hour
hr.top           <- trunc(hr.run)                                  # rounded running hour
#------------------------------------------------------------------------------------------#  


#------------------------------------------------------------------------------------------#
#             calculate the 20 min avg concentration for each level                        #
#------------------------------------------------------------------------------------------#
co2wt.20  <- tapply(xdat[,"co2.ppm"]
                                 ,list(trunc(xdat[,1]*72), xdat[,"level"]) 
                                 ,mean, na.rm=T)
                  #72 = 3 minutes every 24 hours. 
dimnames(co2wt.20)[[1]] <- round(tapply(xdat[,"doy"],trunc(xdat[,1]*72)
                                      ,mean, na.rm=T),3)

#-------------  If not all levels where sampled-------------------------------------------#
# 2015: levels 7 8 and 9 where missing ...................................................#
dummy <- rep(NA,nrow(xdat))          
if (("0" %in% colnames(co2wt.20))==FALSE){
  co2wt.20 <- cbind(co2wt.20,"0"=rep(NA,nrow(co2wt.20)))
}
if (("1" %in% colnames(co2wt.20))==FALSE){
  if (("2" %in% colnames(co2wt.20))==TRUE){
    co2wt.20 <- cbind(co2wt.20,"1"=co2wt.20[,"2"])
  } else {
    co2wt.20 <- cbind(co2wt.20,"1"=rep(NA,nrow(co2wt.20)))  
  }
}
if (("2" %in% colnames(co2wt.20))==FALSE){
  co2wt.20 <- cbind(co2wt.20,"2"=rep(NA,nrow(co2wt.20)))
}
if (("3" %in% colnames(co2wt.20))==FALSE){
  co2wt.20 <- cbind(co2wt.20,"3"=rep(NA,nrow(co2wt.20)))
}
if (("4" %in% colnames(co2wt.20))==FALSE){
  co2wt.20 <- cbind(co2wt.20,"4"=rep(NA,nrow(co2wt.20)))
}
if (("5" %in% colnames(co2wt.20))==FALSE){
  co2wt.20 <- cbind(co2wt.20,"5"=rep(NA,nrow(co2wt.20)))
}
if (("6" %in% colnames(co2wt.20))==FALSE){
  if (("5" %in% colnames(co2wt.20))==TRUE){
    co2wt.20 <- cbind(co2wt.20,"6"=co2wt.20[,"5"])
  } else {
    co2wt.20 <- cbind(co2wt.20,"6"=rep(NA,nrow(co2wt.20)))  
  }
}
if (("7" %in% colnames(co2wt.20))==FALSE){
  if (("6" %in% colnames(co2wt.20))==TRUE){
    co2wt.20 <- cbind(co2wt.20,"7"=co2wt.20[,"6"])
  } else {
    co2wt.20 <- cbind(co2wt.20,"7"=rep(NA,nrow(co2wt.20)))  
  }
}
if (("8" %in% colnames(co2wt.20))==FALSE){
  if (("7" %in% colnames(co2wt.20))==TRUE){
    co2wt.20 <- cbind(co2wt.20,"8"=co2wt.20[,"7"])
  } else {
    co2wt.20 <- cbind(co2wt.20,"8"=rep(NA,nrow(co2wt.20)))  
  }
}
if (("9" %in% colnames(co2wt.20))==FALSE){
  co2wt.20 <- cbind(co2wt.20,"9"=rep(NA,nrow(co2wt.20)))
}
co2wt.20 <- co2wt.20[, order(as.integer(colnames(co2wt.20)))]

#-------------  Then remove levels 0 and 9 (the profile average)---------------------------#
co2wt.20        <- co2wt.20[,2:9]

print("Pass Profile Level Averages")
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
# QAQC                                                                                     #
#------------------------------------------------------------------------------------------#
for (k in seq(1:8)){
  x <- co2wt.20[,k];  y <- c(NA,diff(x))
  x[abs(y)>50] <- NA
}  
#------------------------------------------------------------------------------------------#
  
#------------------------------------------------------------------------------------------#
#Fill the concentrations                                                                   #
#------------------------------------------------------------------------------------------#
for (k in seq(1:8)){
  i <- c(1:8)
  j <- i[i!=k] 
  for (i in seq(along=j)) {
    fill.co2 <- is.na(co2wt.20[,k])
    reg.co2  <- lm(co2wt.20[,k]~co2wt.20[,i])
    # plot(co2wt.20[,k],co2wt.20[,i],col="blue");         abline(model)
    coeffs <- coefficients(reg.co2);                    coeffs
    m  <- (coeffs[2]*co2wt.20[,i])+coeffs[1]       
    co2wt.20[fill.co2,k] <- m[fill.co2]
  }
}

for (k in seq(1:8)){
  i <- c(1:8);   i <- 9-i;
  j <- i[i!=k] 
  for (i in seq(along=j)) {
    fill.co2 <- is.na(co2wt.20[,k])
    reg.co2  <- lm(co2wt.20[,k]~co2wt.20[,i])
    # plot(co2wt.20[,k],co2wt.20[,i],col="blue");         abline(model)
    coeffs   <- coefficients(reg.co2);                  coeffs
    m        <- (coeffs[2]*co2wt.20[,i])+coeffs[1]      
    co2wt.20[fill.co2,k] <- m[fill.co2]
  }
}

for (k in seq(1:8)){
  i <- c(1:8)
  j <- i[i!=k] 
  for (i in seq(along=j)) {
    fill.co2 <- is.na(co2wt.20[,k])
    reg.co2  <- lm(co2wt.20[,k]~co2wt.20[,i])
    # plot(co2wt.20[,k],co2wt.20[,i],col="blue");         abline(model)
    coeffs <- coefficients(reg.co2);                    coeffs
    m  <- (coeffs[2]*co2wt.20[,i])+coeffs[1]       
    co2wt.20[fill.co2,k] <- m[fill.co2]
  }
}
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
# weights, full wt at ends 1=top and set z=0 for ground
#------------------------------------------------------------------------------------------#
pf.wts <- -1*diff(c(pf.hts, 0)) 
#------------------------------------------------------------------------------------------#

#---------- Height-weighted 20 min avg profile concentration ------------------------------#
co2wt     <- cbind(
             round(tapply(xdat[,"doy"],trunc(xdat[,1]*72), mean, na.rm=T),3)
            ,round(tapply(xdat[,"jdstart.gmt"]*24,trunc(xdat[,1]*72), mean, na.rm=T),3)
            ,(co2wt.20  %*% pf.wts  )/sum(pf.wts ), NA, NA)
# column.wt.co2: is a single concentration for the whole profile               
dimnames(co2wt)      <- NULL
dimnames(co2wt)[[2]] <- c("doy","hours","column.wt.co2","mean.co2","co2.slope")
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#      Time derivative of running window of 5 20-minute points : units of co2/day          #
#------------------------------------------------------------------------------------------#
for(ii in 3:(nrow(co2wt)-2) ){
   nn <- (ii-2):(ii+2)  
   xx <- co2wt[nn,"doy"]
   yy <- co2wt[nn,"column.wt.co2"]
   xx <- xx[is.finite(yy)]     #make sure that the cals are not included
   yy <- yy[is.finite(yy)]
   bb<-sum( (xx-mean(xx) ) * ( yy - mean(yy) ) ) / sum( (xx - mean(xx) )^2)
   # bb = linear regression slope through the 5-points in the window (time: 1:20)
   co2wt[ii,"mean.co2" ] <- mean(yy)   # running mean CO2 (ppm) 
   co2wt[ii,"co2.slope"] <- bb/24      # running slope though CO2 (ppm/hour) 
}

slopes.hr <- trunc(co2wt[,"hours"])

co2col.wt <- as.numeric(tapply(co2wt[,"mean.co2"], slopes.hr, mean, na.rm=T)) 
Fstor.wt  <- as.numeric(tapply(co2wt[,"co2.slope"],slopes.hr, mean, na.rm=T)) * 57.79/3600 
                     # * 57.79 m [eddy 1] / 3600 sec/hr <- stor.scale * ppm m/sec 

print("Pass Profile Time Derivatives")
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#QAQC
#------------------------------------------------------------------------------------------#
co2col.wt[(co2col.wt>500)|(co2col.wt<200)]  <- NA
Fstor.wt[abs(Fstor.wt)>1] <- NA
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
# Average Hourly Data for each profile level:
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
co2.hr <- tapply(xdat[,"co2.ppm"],list(hr.top, xdat[,"level"]) ,mean, na.rm=T)
rownames(co2.hr) <- NULL

#-------------  If not all levels where sampled-------------------------------------------#
# 2015: levels 7 8 and 9 where missing ...................................................#
if (("0" %in% colnames(co2.hr))==FALSE){
  co2.hr <- cbind(co2.hr,"0"=rep(NA,nrow(co2.hr)))
}
if (("1" %in% colnames(co2.hr))==FALSE){
  if (("2" %in% colnames(co2.hr))==TRUE){
    co2.hr <- cbind(co2.hr,"1"=co2.hr[,"2"])
  } else {
    co2.hr <- cbind(co2.hr,"1"=rep(NA,nrow(co2.hr)))  
  }
}
if (("2" %in% colnames(co2.hr))==FALSE){
  co2.hr <- cbind(co2.hr,"2"=rep(NA,nrow(co2.hr)))
}
if (("3" %in% colnames(co2.hr))==FALSE){
  co2.hr <- cbind(co2.hr,"3"=rep(NA,nrow(co2.hr)))
}
if (("4" %in% colnames(co2.hr))==FALSE){
  co2.hr <- cbind(co2.hr,"4"=rep(NA,nrow(co2.hr)))
}
if (("5" %in% colnames(co2.hr))==FALSE){
  co2.hr <- cbind(co2.hr,"5"=rep(NA,nrow(co2.hr)))
}
if (("6" %in% colnames(co2.hr))==FALSE){
  if (("5" %in% colnames(co2.hr))==TRUE){
    co2.hr <- cbind(co2.hr,"6"=co2.hr[,"5"])
  } else {
    co2.hr <- cbind(co2.hr,"6"=rep(NA,nrow(co2.hr)))  
  }
}
if (("7" %in% colnames(co2.hr))==FALSE){
  if (("6" %in% colnames(co2.hr))==TRUE){
    co2.hr <- cbind(co2.hr,"7"=co2.hr[,"6"])
  } else {
    co2.hr <- cbind(co2.hr,"7"=rep(NA,nrow(co2.hr)))  
  }
}
if (("8" %in% colnames(co2.hr))==FALSE){
  if (("7" %in% colnames(co2.hr))==TRUE){
    co2.hr <- cbind(co2.hr,"8"=co2.hr[,"7"])
  } else {
    co2.hr <- cbind(co2.hr,"8"=rep(NA,nrow(co2.hr)))  
  }
}
if (("9" %in% colnames(co2.hr))==FALSE){
  co2.hr <- cbind(co2.hr,"9"=rep(NA,nrow(co2.hr)))
}
co2.hr <- co2.hr[, order(as.integer(colnames(co2.hr)))]


#------------------------------------------------------------------------------------------#
co2.hr <- cbind( unique(hr.top), co2.hr[,2:9])
for (k in seq(2:9)){
  x <- co2.hr[,k];          y <- c(NA,diff(x))
  x[abs(y)>30] <- NA
} 
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#

ydat <- cbind(unique(hr.top),
             unique(hr.top)/24,
             co2col.wt,
             Fstor.wt,
             co2.hr[,2:9])

colnames(ydat) <- c("hours", "jdstart.gmt", "CO2col.wt", "Fstor.wt",
                   "co2.1", "co2.2", "co2.3", "co2.4",
                   "co2.5", "co2.6", "co2.7", "co2.8" )

print("End Storage Calcuations")

return(ydat)
#}





# Lucy .....................................................................................
# calc.storage <- function(xdat=pfco2, xdat2=ed1.hr)
# {
#   ########################################################################       
#   #   
#   # This script makes the objects: 
#   #       tower.hts -- with all tower heights  
#   #       pf.hts    -- with profile heights.  
#   # Filters out the profile set if level 1 is >450 or <350
#   # Filters out calculated storage if abs >50
#   # Calculates the column mean concentration based on "lvl '9'" data
#   # Calculates the column mean concentration based on integrating the 8 profile inlets
#   # Determines mean scaling of "lvl '9'" based on a diurnal average of levels 1-8
#   # Calculates the storage at eddy level 2
#   #   
#   ########################################################################       
#   #   
#   tower.hts <- as.matrix(read.table("heights.txt", header = T))
#   dimnames(tower.hts)[[2]] <- "ht(m)"
#   lprof <- substring(dimnames(tower.hts)[[1]], 1, 4) == "prof"
#   pf.hts <- tower.hts[lprof]
#   
#   #   
#   # recontruct hour-of-day from day.decfac
#   hr <- (xdat[, "DOY"] - trunc(xdat[, "DOY"])) * 24 	# decimal hour of each day
#   pf.hr <- round(2*(hr-.001)/2)			# hour of each day
#   pf.hr[pf.hr==24]<-0
#   hr.run<-xdat[,"JDstart(GMT)"]*24			# hourly data, hr.run, running values
#   #   
#   #===========  Calculate mean hourly CO2 concentrations each level  ===========
#   # 
#   # below the diurnal concentration for the time period is calculated.
#   pf.day <- tapply(xdat[,"co2"],list(xdat[,"level"],pf.hr), mean, na.rm = T) 
#   # this is essentially the same as using the concentration for each individual hour.luh
#   # calculate the concentration for each level, this will follow a 20 minute time step.
#   co2wt.20<-tapply(xdat[,"co2"],list(xdat[,"level"],trunc(xdat[,1]*72)), mean, na.rm=T)
#   dimnames(co2wt.20)[[2]]<-round(tapply(xdat[,"DOY"],trunc(xdat[,1]*72), mean, na.rm=T),3)
#   #
#   #remove profile sets where the level 1 concentrations are outside the reasonable range
#   pick<-co2wt.20[2,]>450 | co2wt.20[2,]<350	#luh added 3/7/05
#   co2wt.20[,pick]<-NA				#luh added 3/7/05
#   #
#   #
#   # ed2 storage, weight pf levels 2 and 3 to approximate the conc at ed2
#   co2wt.ed2<-rbind( .68*co2wt.20[3,] + .32*co2wt.20[4,],co2wt.20[5:9,])
#   
#   # levels 1-8; 1st level [0] is the calibration; this includes profile level 1, which is actually above ed1
#   pftwr.co2<-pf.day[2:9,]                       
#   co2wt.20<-co2wt.20[2:9,]
#   #
#   # weights, full wt at ends 1=top, #8 and set z=0 for ground
#   pf.wts<-(-1)*diff(c(pf.hts,0))                
#   pf.ht.ed2<-c(46.67,pf.hts[4:8])
#   pf.wt.ed2<-(-1)*diff(c(pf.ht.ed2,0))
#   #
#   # vert. mean tower concentration from the profile, matrix multiplication to scale the concent.
#   pftwr.mean<-(pf.wts%*%pftwr.co2)/sum(pf.wts)  
#   co2wt <- cbind(round(tapply(xdat[,"DOY"],trunc(xdat[,1]*72), mean, na.rm=T),3),
#                  round(tapply(xdat[,"JDstart(GMT)"]*24,trunc(xdat[,1]*72), mean, na.rm=T),3),
#                  t((pf.wts%*%co2wt.20)/sum(pf.wts)), NA, NA)
#   dimnames(co2wt)<-NULL
#   dimnames(co2wt)[[2]]<-c("DOY", "JDstart(GMT)", "column.wt.co2", "mean.co2", "co2.slope")
#   #ed2
#   co2wt.ed2 <- cbind(round(tapply(xdat[,"DOY"],trunc(xdat[,1]*72), mean, na.rm=T),3),
#                      round(tapply(xdat[,"JDstart(GMT)"]*24,trunc(xdat[,1]*72), mean, na.rm=T),3),
#                      t((pf.wt.ed2%*%co2wt.ed2)/sum(pf.wt.ed2)), NA, NA)
#   dimnames(co2wt.ed2)<-NULL
#   dimnames(co2wt.ed2)[[2]]<-c("DOY", "JDstart(GMT)", "column.wt.co2", "mean.co2", "co2.slope")
#   # 
#   # Use the 20 minute data to compute the derivative of the mean column concentration using 5 points
#   #ed1
#   for(ii in 3:(nrow(co2wt)-2) ){
#     nn<-(ii-2):(ii+2)  # 5-point centered running window (+/- 40 min)
#     xx<-co2wt[nn,"DOY"]
#     yy<-co2wt[nn,"column.wt.co2"]
#     xx<-xx[is.finite(yy)] #make sure that the cals are not included
#     yy<-yy[is.finite(yy)]
#     bb<-sum( (xx-mean(xx) ) * ( yy - mean(yy) ) ) / sum( (xx - mean(xx) )^2)
#     # bb = linear regression slope through the 5-points in the window (time: 1:20)
#     co2wt[ii,"mean.co2"]<-mean(yy)    # running mean CO2 (ppm) 
#     co2wt[ii,"co2.slope"]<-bb/24      # running slope though CO2 (ppm/hour)
#   }
#   co2col.wt<-tapply(co2wt[,"mean.co2"],trunc(co2wt[,"JDstart(GMT)"]),mean,na.rm=T) 
#   #
#   #ed2
#   for(ii in 3:(nrow(co2wt.ed2)-2) ){
#     nn<-(ii-2):(ii+2)  # 5-point centered running window (+/- 40 min)
#     xx<-co2wt.ed2[nn,"DOY"]
#     yy<-co2wt.ed2[nn,"column.wt.co2"]
#     xx<-xx[is.finite(yy)] #make sure that the cals are not included
#     yy<-yy[is.finite(yy)]
#     bb<-sum( (xx-mean(xx) ) * ( yy - mean(yy) ) ) / sum( (xx - mean(xx) )^2)
#     # bb = linear regression slope through the 5-points in the window (time: 1:20)
#     co2wt.ed2[ii,"mean.co2"]<-mean(yy)    # running mean CO2 (ppm) 
#     co2wt.ed2[ii,"co2.slope"]<-bb/24      # running slope though CO2 (ppm/hour)
#   }
#   co2col.wt.2<-tapply(co2wt.ed2[,"mean.co2"],trunc(co2wt.ed2[,"JDstart(GMT)"]),mean,na.rm=T) 
#   #
#   # the canopy storage calculated using the 8 profile conc and an integral approach.
#   Fstor.wt<-tapply(as.numeric(co2wt[,"co2.slope"]),trunc(co2wt[,"JDstart(GMT)"]),
#                    mean,na.rm=T)*57.79/3600 # * 57.79 m [eddy 1] / 3600 sec/hr = stor.scale * ppm m/sec
#   # the canopy storage at level 2 calculated using the 7 profile conc and an integral approach.
#   Fstor.wt.2<-tapply(as.numeric(co2wt.ed2[,"co2.slope"]),trunc(co2wt.ed2[,"JDstart(GMT)"]),
#                      mean,na.rm=T)*46.67/3600 # * 46.67 m [eddy 2] / 3600 sec/hr = stor.scale * ppm m/sec
#   #
#   # compare level "9", the column integral, 
#   # with weighted mean of the profile measurements for CO2
#   # find transformation for lvl "9"
#   #  
#   gig <- lsfit(as.numeric(pf.day["9",]), as.numeric(pftwr.mean)) 
#   ls.gig <- ls.print(gig)
#   #
#   #check on the R^2 of the storage scaling fit.
#   if(ls.gig$summary[2]<0.75) print("R^2 on stor.scale is unacceptable, there's a problem with the storage")
#   if(ls.gig$summary[2]<0.75) gig$coef<-NA
#   #   
#   #    
#   #=============================================================================
#   #
#   # compute the derivative of the col-mean concentration by regressing
#   #                 against a 2nd order polynomial in time, 5-points piecewise
#   #
#   #=========================================================================
#   #
#   ll9<-xdat[,"level"]==9
#   p9<-cbind(xdat[ll9,c("JDstart(GMT)","co2","h2o")],hr.run[ll9],hr[ll9])
#   dimnames(p9)<-list(NULL,c("JDstart(GMT)","co2","h2o","hr.run","hr"))
#   stor9<-rep(NA,sum(ll9))
#   dstor9<-rep(NA,sum(ll9))
#   # 
#   for(ii in 3:(sum(ll9)-2) ){
#     if(ii == trunc(ii/500)*500) print(paste("finished CO2 storage, week:",ii/500))
#     #  actually 504 20-minute segments in a week, but who's counting?
#     nn<-(ii-2):(ii+2)  # 5-point centered running window (+/- 40 min)
#     xx<-p9[nn,"JDstart(GMT)"]
#     yy<-p9[nn,"co2"]
#     bb<-sum( (xx-mean(xx) ) * ( yy - mean(yy) ) ) / sum( (xx - mean(xx) )^2)
#     # bb = linear regression slope through the 5-points in the window (time: 1:20)
#     stor9[ii]<-mean(yy)    # running mean CO2 (ppm) 
#     dstor9[ii]<-bb/24      # running slope though CO2 (ppm/hour)
#   }
#   p9.stor<-cbind(p9,stor9,dstor9)
#   co2col<-tapply(p9.stor[,"stor9"],trunc(p9.stor[,"hr.run"]),mean,na.rm=T) 
#   #
#   stor.scale<-ls.gig$coef[2] ##2nd coef from the regression of level 9 v. mean pftwt conc.
#   #level 9 based storage values
#   Fstor.1a<-stor.scale*tapply(as.numeric(p9.stor[,"dstor"]),trunc(p9.stor[,"hr.run"]),
#                               mean,na.rm=T)*57.79/3600 # * 57.79 m [eddy 1] / 3600 sec/hr = stor.scale * ppm m/sec
#   # p9.stor in ppm/hr (linear regression through 5-point moving window)
#   # Fstor.* in ppm m/s (hourly means of the the 3 p9.stor points per hour)
#   #=============================================================================
#   #
#   # make sure that the data is on the correct timestamp and write-out
#   #
#   #=============================================================================
#   # Ensure that all of the data is hourly and matched correctly.              
#   # this will get written out as hourly averages. take the hours range in ydat(ed1.hr) to 
#   # make the output in a consistent timebase relative to the ed1.hr, ed2.hr, and pfclm
#   day.range<-range(xdat2[,"hours"], as.numeric(names(co2col.wt)), na.rm=T)          
#   xdat.day<-seq(day.range[1], day.range[2],1)
#   ydat <- cbind(xdat.day,xdat.day/24,NA,NA,NA,NA, NA)
#   dimnames(ydat)[[2]]<-c("hours", "JDstart(GMT)", "co2col.l9", "co2col.wt",
#                          "Fstor.1.l9","Fstor.1.wt","Fstor.2.wt")
#   #
#   #hourly level 9 column CO2, not scaled.
#   good<-match(as.numeric(names(co2col)), xdat.day)
#   ydat[good,"co2col.l9"]<-co2col
#   #hourly column integrated CO2
#   good<-match(as.numeric(names(co2col.wt)), xdat.day)
#   ydat[good,"co2col.wt"]<-co2col.wt
#   # storage at level one, calculated from level 9 and scaled using the pf
#   good<-match(as.numeric(names(Fstor.1a)), xdat.day)
#   ydat[good,"Fstor.1.l9"]<-Fstor.1a - mean(Fstor.1a, na.rm=T) # enforce 0 mean storage/interp errs
#   # storage at level one, calculated from integral a weighted integral of the profile values
#   good<-match(as.numeric(names(Fstor.wt)), xdat.day)
#   ydat[good,"Fstor.1.wt"]<-Fstor.wt - mean(Fstor.wt, na.rm=T) # enforce 0 mean storage/interp errs
#   # storage at level 2, calculated from integral a weighted integral of the profile values
#   good<-match(as.numeric(names(Fstor.wt.2)), xdat.day)
#   ydat[good,"Fstor.2.wt"]<-Fstor.wt.2 - mean(Fstor.wt.2, na.rm=T) # enforce 0 mean storage/interp errs
#   #
#   #filter out storage with abs >50
#   ydat[abs(ydat[,"Fstor.1.l9"]>50),"Fstor.1.l9"]<-NA
#   ydat[abs(ydat[,"Fstor.1.wt"]>50),"Fstor.1.wt"]<-NA
#   ydat[abs(ydat[,"Fstor.2.wt"]>50),"Fstor.2.wt"]<-NA
#   ydat
 }