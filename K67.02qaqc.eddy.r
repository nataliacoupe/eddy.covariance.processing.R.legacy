rm(list=ls())
load("/home/ncoupe/tapajos/R.codes/out.files/eddy.bind.RData")

source("/home/ncoupe/tapajos/R.codes/K67fun.fill.interpol.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.fill.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.rm.outlier.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.year.k67.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.spike.detection.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.bad.neighbor.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.solar.rad.r")
library(zoo)
lat  <- -2.8567;           lon  <- -54.9589;           utm  <- 3;
flagH2O <- 0               # if reduced QA is required to perform H2O calibration 1. If regular output flagH2O==0

#==========================================================================================#
#                 Issues with time vector                                                  #
#==========================================================================================#
bad<- ((ed1.flx[,1] >=6408.6) & (ed1.flx[,1]<=6418.5))  #170717
ed1.flx[bad,1] <- ed1.flx[bad,1] + (3/24);         ed1.flx[bad,2] <- ed1.flx[bad,2] + (3/24)
bad<- ((ed1.cal[,1] >=6408.6) & (ed1.cal[,1]<=6418.5))  #170717
ed1.cal[bad,1] <- ed1.cal[bad,1] + (3/24);         ed1.cal[bad,2] <- ed1.cal[bad,2] + (3/24)
bad<- ((ed1.zer[,1] >=6408.6) & (ed1.zer[,1]<=6418.5))  #170717
ed1.zer[bad,1] <- ed1.zer[bad,1] + (3/24);         ed1.zer[bad,2] <- ed1.zer[bad,2] + (3/24)

#==========================================================================================#
#                 Quickly plot to check                                                    #
#==========================================================================================#
# dummy <- (ed1.flx[,1]>4370)&(ed1.flx[,1]<4388.4)
# ed1.flx[dummy,"cw"] <- -ed1.flx[dummy,"cw"]
# plot(ed1.flx[,1],ed1.flx[,"h2o.mmol.m"], xlim=range(ed1.flx[1,1]:ed1.flx[length(ed1.flx[, 1]),1]), ylim=range(0:50))
# points(ed1.flx[,1],ed1.flx[,"h2o.mmol.m"],col="blue",xlim=range(ed1.flx[1,1]:ed1.flx[length(ed1.flx[, 1]),1]), ylim=range(0:600))
gmt.vec  <- year.k67(ed1.flx)  #function gets the time series values for year and day
gmt.date <- as.Date(gmt.vec[,"gmt"],format = "%Y %j",origin=paste(gmt.vec[,"yr"],1))
# MM <- as.integer(format(gmt.date,"%m"));
# YR <- as.integer(gmt.vec[,"yr"])
JD   <- as.integer(format(gmt.date,"%j")); #floor(gmt.vec[,"gmt"])
HR   <- as.integer((gmt.vec[,"gmt"] - JD)*24);
HRMI <- round((gmt.vec[,"gmt"] - floor(gmt.vec[,"gmt"]))*24,digit = 2)

#calculates the TOA radiation
TOA     <- solar.rad(JD,HRMI-utm,lat,lon)
# points(ed1.flx[bad,1],TOA[bad]*-0.0001, ylim=range(-1:1),type="l",col="blue")
# ........................................................................................#
# bad <- (((ed1.flx[,1]>=735) & (ed1.flx[,1]<=755)))  
# plot(ed1.flx[bad,1],ed1.flx[bad,"cw"],type="l",ylim=range(-1:1))
# bad <- (((ed1.flx[,1]>=735) & (ed1.flx[,1]<=755)))  
# points(ed1.flx[bad,1],ed1.flx[bad,"cw"],col="red",ylim=range(-1:1))

#==========================================================================================#  
#                 Clean up some extreme values                                             #
#==========================================================================================#
#------------------------------------------------------------------------------------------#
# Filter times at which calibrations occur (Not apporpriately handled by fortran)          #
#   These times should have incredibly large stdev's                                       #
#------------------------------------------------------------------------------------------#
bad <- (ed1.flx[,"wspd.m.s"]  >= 9)|(ed1.flx[,"wspd.m.s"]  < 0);                 
ed1.flx[bad,"wspd.m.s"] <- NA;
ed1.flx[bad,"hw"]       <- NA;        ed1.flx[bad,"cw"]       <- NA;

bad <- ((ed1.flx[,"tu"]>= 1500)|(ed1.flx[,"tu"]< -100));  ed1.flx[bad,"tu"]       <- NA
bad <- ((ed1.flx[,"hw"]>= 1.5)|(ed1.flx[,"hw"]< -1));     ed1.flx[bad,"hw"]       <- NA

RH.keep <- ed1.flx[,"rh.tdew"];       Tair.keep <- ed1.flx[,"tamb.c"];

bad <- ((ed1.flx[,"tamb.c"]  < 18) | (ed1.flx[,"tamb.c"] >  34)) |
  (ed1.flx[,1]               > 3400)
ed1.flx[bad,"tamb.c"]        <- NA

bad <- ((ed1.flx[,"rh.tdew"]  < 15) |  (ed1.flx[,"rh.tdew"] >  35)) |
  (ed1.flx[,1]               > 1420) & (ed1.flx[,1]         < 1500) |
  (ed1.flx[,1]               > 3400)
ed1.flx[bad,"rh.tdew"]       <- NA

# bad <- ((ed1.flx[,1]<2500)); 
# plot(ed1.flx[bad,1], ed1.flx[bad,"tamb.c"],type="l")
# points(ed1.flx[bad,1], ed1.flx[bad,"rh.tdew"],type="l",col="red")

# bad <- ((ed1.flx[,1]  > 1000) & (ed1.flx[,1] <  1020))
# points(ed1.flx[bad,1], ed1.flx[bad,"rh.tdew"],type="l",col="green"); ed1.flx[bad,"rh.tdew"]        <- NA
# bad <- ((ed1.flx[,1]  > 1414) & (ed1.flx[,1] <  1500))
# points(ed1.flx[bad,1], ed1.flx[bad,"rh.tdew"],type="l",col="green"); ed1.flx[bad,"rh.tdew"]        <- NA
# bad <- ((ed1.flx[,1]  > 1980) & (ed1.flx[,1] <  2002))
# points(ed1.flx[bad,1], ed1.flx[bad,"rh.tdew"],type="l",col="green"); ed1.flx[bad,"rh.tdew"]        <- NA

bad <- ((ed1.flx[,"rh.tdew"]  < 17) | (ed1.flx[,"rh.tdew"] >  28))
ed1.flx[bad,"rh.tdew"]        <- NA

RH <- 100-(5*(ed1.flx[,"tamb.c"]-ed1.flx[,"rh.tdew"]));  RH[RH>105] <- NA
bad <- ((ed1.flx[,1]<2500));
# plot(ed1.flx[bad,1],RH[bad],type="l")

ed1.flx <- cbind(ed1.flx,RH)
#----------------------------------------------------------------------
# negative momentum flux suw
#----------------------------------------------------------------------
bad <-  ((ed1.flx[,"suw"] <= -2)|(ed1.flx[,"suw"] >= 0.05))
ed1.flx[bad,"hw"]  <- NA;                 ed1.flx[bad,"cw"]   <- NA; 
ed1.flx[bad,"suw"] <- NA;                 ed1.flx[bad,"suw"]  <- NA;

bad <-  ((ed1.flx[,"u"] <= -5)|(ed1.flx[,"u"] >= 10))
ed1.flx[bad,"u"] <- NA; 
bad <-  ((ed1.flx[,"v"] <= -5)|(ed1.flx[,"v"] >= 5))
ed1.flx[bad,"v"] <- NA;
bad <-  ((ed1.flx[,"w"] <= -1)|(ed1.flx[,"w"] >= 1))
ed1.flx[bad,"w"] <- NA;   

#----------------------------------------------------------------------
# outliers
#----------------------------------------------------------------------
# ppm2umol assuming a max of 40.... fco2 <- cw*ppm2umol
#bad <- ((ed1.flx[,"cw"]<=-1)|(ed1.flx[,"cw"]>=1));  ed1.flx[bad,"cw"] <- NA;
bad <- (ed1.flx[,"cw"] == 0.00);    ed1.flx[bad,"cw"] <- NA;

# bad <-  (ed1.flx[,"co2.v"]>=0.00)
# ed1.flx[bad,"co2.ppm"]    <- NA;    ed1.flx[bad,"sco2"] <- NA;     ed1.flx[bad,"cw"] <- NA;

# bad <-  ((ed1.flx[,"h2o.v"]<=-2.3)|(ed1.flx[,"h2o.v"]>=2.0))
# ed1.flx[bad,"h2o.mmol.m"] <- NA;    ed1.flx[bad,"sh2o"] <- NA;     ed1.flx[bad,"hw"] <- NA;

#----------------------------------------------------------------------
# full cal at 1:00 and 12:00. (2010 00:02 and 11:57) Zero 4:00, 8:00, 16:00 20:00
# selects data during calibration and fills with interpols
#----------------------------------------------------------------------
# plot(ed1.flx[,1],ed1.flx[,"h2o.mmol.m"], type='line',xlim=range(ed1.flx[1,1]:ed1.flx[1000,1]), ylim=range(0:50))

bad <-  (ed1.flx[,"cal"]>=100)
ed1.flx[bad,"co2.ppm"]    <- NA;   w <- fill.interpol(ed1.flx[,"co2.ppm"]);    ed1.flx[bad,"co2.ppm"]    <- w[bad]
ed1.flx[bad,"h2o.mmol.m"] <- NA;   x <- fill.interpol(ed1.flx[,"h2o.mmol.m"]); ed1.flx[bad,"h2o.mmol.m"] <- x[bad]
ed1.flx[bad,"sh2o"]       <- NA;   y <- fill.interpol(ed1.flx[,"sh2o"]);       ed1.flx[bad,"sh2o"]       <- y[bad]
ed1.flx[bad,"sco2"]       <- NA;   z <- fill.interpol(ed1.flx[,"sco2"]);       ed1.flx[bad,"sco2"]       <- z[bad]
ed1.flx[bad,"cw"]         <- NA;   y <- fill.interpol(ed1.flx[,"cw"]);         ed1.flx[bad,"cw"]         <- y[bad]                
ed1.flx[bad,"hw"]         <- NA;   y <- fill.interpol(ed1.flx[,"hw"]);         ed1.flx[bad,"hw"]         <- y[bad]                
ed1.flx[bad,"co2.v"]      <- NA;   w <- fill.interpol(ed1.flx[,"co2.v"]);      ed1.flx[bad,"co2.v"]      <- w[bad]
ed1.flx[bad,"h2o.v"]      <- NA;   x <- fill.interpol(ed1.flx[,"h2o.v"]);      ed1.flx[bad,"h2o.v"]      <- x[bad]

# points(ed1.flx[,1],ed1.flx[,"h2o.mmol.m"],col="blue") #,xlim=range(ed1.flx[1,1]:ed1.flx[50000,1]))
keep2 <- ed1.flx[,"co2.ppm"];


# #==========================================================================================#
# Negative fluxes 2015-2016
# #==========================================================================================#
bad<-(
  #  #   ((ed1.flx[,1]>=3618) & (ed1.flx[,1]<=3625))|   #now ok
  #  #   ((ed1.flx[,1] >=3962.5)  & (ed1.flx[,1]<=3987))|   #now ok
  #  #   ((ed1.flx[,1] >=4132) & (ed1.flx[,1]<=4176))|  #now ok
  ((ed1.flx[,1] >=4370) & (ed1.flx[,1]<=4388))|  #now ok
    #  #   ((ed1.flx[,1] >=4410) & (ed1.flx[,1]<=4455))|  #now ok
    #  # ((ed1.flx[,1] >=4710) & (ed1.flx[,1]<=4724))|  #now ok
    # ((ed1.flx[,1] >=4910) & (ed1.flx[,1]<=4940))|  #now ok
    # ((ed1.flx[,1] >=5554) & (ed1.flx[,1]<=5565))|  
    ((ed1.flx[,1] >5565) & (ed1.flx[,1]<=5572))|  
    #((ed1.flx[,1] >=5576) & (ed1.flx[,1]<=5585))|  #now ok
    ((ed1.flx[,1] >=5803) & (ed1.flx[,1]<=5806))|
    ((ed1.flx[,1] >=5846) & (ed1.flx[,1]<=5993))|
    ((ed1.flx[,1] >=6385) & (ed1.flx[,1]<=6390))
  #   ((ed1.flx[,1]>=4371.458) & (ed1.flx[,1]<=4387.75))   #2011/12/18 EB to EA half way the file needs to be deleted
)
ed1.flx[bad,"cw"] <- (-ed1.flx[bad,"cw"])
ed1.flx[bad,"co2.ppm"] <- (-ed1.flx[bad,"co2.ppm"])+(2*4.205286393414476e+02)

# bad<-((ed1.flx[,1]>=4351.458) & (ed1.flx[,1]<=4400.75)) 
# bad<-((ed1.flx[,1]>=1825) & (ed1.flx[,1]<=1885)) 
# plot(ed1.flx[bad,1],ed1.flx[bad,"cw"], ylim=range(-1:1),type="l")
# plot(ed1.flx[bad,1],ed1.flx[bad,"co2.ppm"], ylim=range(350:500),type="l")
# #==========================================================================================#


# #==========================================================================================#
# #    Fill interpol
# #==========================================================================================#
# x <- fill(ed1.flx[,"h2o.mmol.m"]);   ed1.flx[bad,"h2o.mmol.m"] <- x[bad]
# y <- fill(ed1.flx[,"sh2o"]);         ed1.flx[bad,"sh2o"]       <- y[bad]
# z <- fill(ed1.flx[,"hw"]);           ed1.flx[bad,"hw"]         <- z[bad]           
# w <- fill (ed1.flx[,"co2.ppm"]);     ed1.flx[bad,"co2.ppm"]    <- w[bad]
# y <- fill(ed1.flx[,"cw"]);           ed1.flx[bad,"cw"]         <- y[bad]                
# z <- fill(ed1.flx[,"sco2"]);         ed1.flx[bad,"sco2"]       <- z[bad]
# 
# plot(ed1.flx[,1],ed1.flx[,"h2o.mmol.m"], type='line',xlim=range(ed1.flx[1,1]:ed1.flx[1000,1]), ylim=range(0:50))
# plot(ed1.flx[,1],ed1.flx[,"hw"], type='line', xlim=range(ed1.flx[1,1]:ed1.flx[1000,1]), ylim=range(0:1))
#HR  <- ed1.flx[,"doy"]-floor(ed1.flx[,"doy"])
#HR  <- round(HR,2)*24
#bad <- (((HR>=11.92) & (HR<=12.05)) | ((HR>=0.0) & (HR<=0.08)) | (ed1.flx[,"cal"]>0))        
#bad <- (ed1.flx[,"cal"]>0)        
#ed1.flx[bad,"h2o.mmol.m"] <- NA;       

# points(ed1.flx[,1],ed1.flx[,"h2o.mmol.m"],col="blue") #,xlim=range(ed1.flx[1,1]:ed1.flx[50000,1]))

# solenoidoff <- (ed1.flx[,1]>6170)&(ed1.flx[,1]<9999)
# ed1.flx[solenoidoff,"h2o.mmol.m"] <- ed1.flx[solenoidoff,"h2o.mmol.m"]+26
# solenoidoff <- (ed1.flx[,1]>6820)&(ed1.flx[,1]<6940)
# ed1.flx[solenoidoff,"co2.ppm"] <- ed1.flx[solenoidoff,"co2.ppm"]-30
# solenoidoff <- (ed1.flx[,1]>6940)&(ed1.flx[,1]<9999)
# ed1.flx[solenoidoff,"co2.ppm"] <- ed1.flx[solenoidoff,"co2.ppm"]-60

#----------------------------------------------------------------------
# Clean by outliers  
#----------------------------------------------------------------------
if (flagH2O==0){               # if reduced QA is required to perform H2O calibration 1 = ON, 0 = OFF no QA - for regular QA
  bad <- ((ed1.flx[,"h2o.mmol.m"] >= 40) | (ed1.flx[,"h2o.mmol.m"] <= 15))
  ed1.flx[bad,"h2o.mmol.m"]      <-  NA;   ed1.flx[bad,"sh2o"]            <-  NA
  ed1.flx[bad,"co2.ppm"]         <-  NA
  ed1.flx[bad,"cw"]              <-  NA
}

ed1.flx[(ed1.flx[,"co2.ppm"] >= 600) | (ed1.flx[,"co2.ppm"] <= 350),"co2.ppm"] <- NA
ed1.flx[(ed1.flx[,"tw"]  >= 0.4)     | (ed1.flx[,"tw"]  <= -0.1),"tw"]        <- NA
ed1.flx[(ed1.flx[,"suw"] >= .5)      | (ed1.flx[,"suw"] <= -1.5),"suw"]         <- NA
ed1.flx[(ed1.flx[,"hw"]  <= -0.4)    | (ed1.flx[,"hw"]  >= 1.4),"hw"] <- NA

#----------------------------------------------------------------------
# Clean by differences
#----------------------------------------------------------------------
dummy <- c(0,diff(ed1.flx[,"h2o.mmol.m"]))
bad   <- ((dummy <= -10) | (dummy==0) | (dummy >= 10))
# points(ed1.flx[bad,1],ed1.flx[bad,"h2o.mmol.m"],col="red")#,xlim=range(ed1.flx[1,1]:ed1.flx[50000,1]))
# points(ed1.flx[bad,1],ed1.flx[bad,"hw"],col="green")#,xlim=range(ed1.flx[1,1]:ed1.flx[50000,1]))
# fill the missing value using the average of previous and next value
ed1.flx[bad,"h2o.mmol.m"] <- NA;    ed1.flx[bad,"sh2o"]    <- NA
ed1.flx[bad,"hw"]         <- NA;    ed1.flx[bad,"co2.ppm"] <- NA
ed1.flx[bad,"sco2"]       <- NA;    ed1.flx[bad,"cw"]      <- NA          

# .....................................................................
bad <- c(0,diff(ed1.flx[,"cw"]));         ed1.flx[(bad==0.0),"cw"] <- NA; 

# .....................................................................
# plot(ed1.flx[,1],ed1.flx[,"co2.ppm"],col="black")#,xlim=range(ed1.flx[1,1]:ed1.flx[50000,1]))
dummy <- c(0,diff(ed1.flx[,"co2.ppm"]));  bad <- ((dummy<=-100)  | (dummy>=100))
# points(ed1.flx[bad,1],ed1.flx[bad,"co2.ppm"],col="green")#,xlim=range(ed1.flx[1,1]:ed1.flx[50000,1]))
#fill the missing value using the average of previous and next value
ed1.flx[bad,"co2.ppm"] <- NA;             ed1.flx[bad,"sco2"]       <- NA
ed1.flx[bad,"cw"]      <- NA;             # ed1.flx[bad,"h2o.mmol.m"] <- NA
# ed1.flx[bad,"sh2o"]    <- NA;           ed1.flx[bad,"hw"]         <- NA;          

#----------------------------------------------------------------------
# Clean by standard deviation
#----------------------------------------------------------------------
bad.sco2 = (ed1.flx[,"sco2"] <= -5) | (ed1.flx[,"sco2"] >= 500) | (is.na(ed1.flx[,"sco2"]))
ed1.flx[bad.sco2,"sco2"]     <- NA;        ed1.flx[bad.sco2,"cw"]         <- NA                
ed1.flx[bad.sco2,"co2.ppm"]  <- NA;        ed1.flx[bad.sco2,"plicor.t"]   <- NA

#   bad.sh2o = (ed1.flx[,"sh2o"]   > 8)  | (ed1.flx[,"sh2o"] < 0.001)  | (is.na(ed1.flx[,"sh2o"]))
bad.sh2o = ((ed1.flx[,"sh2o"]  <= -1)  | (ed1.flx[,"sh2o"] >= 100)  | (is.na(ed1.flx[,"sh2o"])))
ed1.flx[bad.sh2o,"sh2o"]       <- NA;      
# ed1.flx[bad.sh2o,"hw"]       <- NA           
ed1.flx[bad.sh2o,"h2o.mmol.m"] <- NA;      ed1.flx[bad.sco2,"sco2"]       <- NA
ed1.flx[bad.sco2,"cw"]         <- NA;      ed1.flx[bad.sco2,"co2.ppm"]    <- NA

bad.st   = is.na(ed1.flx[,"st"])
ed1.flx[bad.st,"t.c"]          <- NA;       ed1.flx[bad.st,"st"]           <- NA  
ed1.flx[bad.st,"tw"]           <- NA;        
#==========================================================================================#

#==========================================================================================#
# Clean up the CO2 Time Series. Now that extreme calibrations have been thrown out,        #
# the CO2 siginal is assumed to match the raw voltages more closely.                       #
# NOTE: Only throw out obvious failures in the LICOR!                                      #
#==========================================================================================#
co2flx    <- ed1.flx[,"co2.ppm"]
jd.flx    <- ed1.flx[,1]
bad.licor <- rep(FALSE,nrow(ed1.flx))

#t.lims   <- c(4370, 4400)
t.lims    <- c(4950, 5400)
bad       <- jd.flx>min(t.lims) & jd.flx<max(t.lims)
bad.licor <- (bad.licor | bad)

# # plot(jd.flx ,ed1.flx[,"co2.ppm"])
# # points(jd.flx[bad.licor],ed1.flx[bad.licor,"co2.ppm"],col="cyan")
# # plot(jd.flx ,ed1.flx[,"cw"])
# # points(jd.flx[bad.licor],ed1.flx[bad.licor,"cw"],col="cyan")
# 
ed1.flx[bad.licor,"co2.ppm"]    <- NA;    ed1.flx[bad.licor,"cw"]         <- NA
ed1.flx[bad.licor,"sco2"]       <- NA;    ed1.flx[bad.licor,"h2o.mmol.m"] <- NA
# ed1.flx[bad.licor,"hw"]       <- NA;    
ed1.flx[bad.licor,"sh2o"]       <- NA
#==========================================================================================#

#==========================================================================================#
#        Look for outlying standard deviations
#==========================================================================================#
bad.sww  <- rep(FALSE,nrow(ed1.cal))

lims <- c(1e-4,3)
# lims <- c(1e-4,2)
bad.sww = ed1.flx[,"sww"]<min(lims) | ed1.flx[,"sww"]>max(lims)
#pick = identify(ed1.flx[,"suu"],ed1.flx[,"sww"])
#bad.sww[pick] = TRUE

lims  = c(-5,500)
# lims  = c(3e-2,100)
bad.sco2 = ed1.flx[,"sco2"]<min(lims) | ed1.flx[,"sco2"]>max(lims)

lims = c(1e-5,20)
# lims = c(1e-5,2)
bad.sh2o = ed1.flx[,"sh2o"]<min(lims) | ed1.flx[,"sh2o"]>max(lims)

lims = c(5e-4,1800)
bad.st = ed1.flx[,"st"]<min(lims) | ed1.flx[,"st"]>max(lims)

#-------------- Plot the points that are getting removed ----------------------------------#
#if (is.null(ncol(ed1.flx[!is.na(ed1.flx[,"cw"])]))) {
#  ed1.flx[,"cw"]=ed1.flx[,1]*0
#}
#if (is.null(ncol(ed1.flx[!is.na(ed1.flx[,"hw"])]))) {
#  ed1.flx[,"hw"]=ed1.flx[,1]*0
#}
# if (is.null(ncol(ed1.flx[!is.na(ed1.flx[,"h2o.mmol.m"])]))) {
#   ed1.flx[,"h2o.mmol.m"]=ed1.flx[,1]*0
# }
# if (is.null(ncol(ed1.flx[!is.na(ed1.flx[,"co2.ppm"])]))) {
#   ed1.flx[,"co2.ppm"]=ed1.flx[,1]*0
# }
 
 #-------------- Plot the points that are getting removed ----------------------------------#
 plot(ed1.flx[,1],ed1.flx[,"cw"])
 points(ed1.flx[bad.sww,1]  ,ed1.flx[bad.sww  ,"cw"],col="green")
 points(ed1.flx[bad.sco2,1] ,ed1.flx[bad.sco2 ,"cw"],col="cyan" )

 plot(ed1.flx[,1],ed1.flx[,"tw"])
 points(ed1.flx[bad.sww,1]  ,ed1.flx[bad.sww  ,"tw"],col="green")
 points(ed1.flx[bad.st,1]   ,ed1.flx[bad.st   ,"tw"],col="cyan" )

 plot(ed1.flx[,1],ed1.flx[,"hw"])
 points(ed1.flx[bad.sww,1]  ,ed1.flx[bad.sww  ,"hw"],col="green")
 points(ed1.flx[bad.sh2o,1] ,ed1.flx[bad.sh2o ,"hw"],col="cyan" )

#-------------- Remove corresponding calculated variables ---------------------------------#
ed1.flx[bad.sww,"sww" ]       <- NA                 # Variables Affected by W
ed1.flx[bad.sww,"suw" ]       <- NA
ed1.flx[bad.sww,"cw"]         <- NA
ed1.flx[bad.sww,"tw"]         <- NA
ed1.flx[bad.sww,"hw"]         <- NA

ed1.flx[bad.sco2,"co2.ppm"]   <- NA                 # Variables Affected by CO2
ed1.flx[bad.sco2,"cw"]        <- NA
ed1.flx[bad.sco2,"sco2"]      <- NA

ed1.flx[bad.sh2o,"h2o.mmol.m"] <- NA                 # Variables Affected by H2O
ed1.flx[bad.sh2o,"hw"]         <- NA
ed1.flx[bad.sh2o,"sh2o"]       <- NA

ed1.flx[bad.st,"t.c"]         <- NA                 # Variables Affected by T
ed1.flx[bad.st,"tw"]          <- NA
ed1.flx[bad.st,"st"]          <- NA
#==========================================================================================#

#==========================================================================================#
#   Dew point and ambient temperature
#==========================================================================================#
bad <- (ed1.flx[,1]>=3144) & (ed1.flx[,1]<=6510)
ed1.flx[bad,"tamb.c"]  <- NA
ed1.flx[bad,"rh.tdew"] <- NA  #rh.tdew
bad <- (ed1.flx[,"tamb.c"]>=50);     ed1.flx[bad,"tamb.c"]  <- NA
bad <- (ed1.flx[,"rh.tdew"]>=150);   ed1.flx[bad,"rh.tdew"] <- NA  #rh.tdew

bad <- (ed1.flx[,"t.c"]<20)|(ed1.flx[,"t.c"]>37);
ed1.flx[bad,"t.c"]     <- NA
#==========================================================================================#

# #==========================================================================================#
# #    Remove by outliers
# #==========================================================================================#
# x <- rm.outlier(ed1.flx[,"h2o.mmol.m"],5);    ed1.flx[,"h2o.mmol.m"] <- x
# x <- rm.outlier(ed1.flx[,"co2.ppm"],5);       ed1.flx[,"co2.ppm"]    <- x
# #==========================================================================================#

#==========================================================================================#
#   Put logicals for all removed points into a table and write out                         #
#==========================================================================================#
qaqc.mat <- data.frame(jd = ed1.flx[,1]
                       ,bad.coef.ed = as.numeric(bad.licor)
                       ,bad.sww     = as.numeric(bad.sww)
                       ,bad.sco2    = as.numeric(bad.sco2)
                       ,bad.sh2o    = as.numeric(bad.sh2o)
                       ,bad.st      = as.numeric(bad.st)
)
qaqc.mat[is.na(qaqc.mat)] <- 0

#write.table(qaqc.mat, file="/home/ncoupe/tapajos/R.codes/eddy.qaqc.txt",row.names=FALSE)
#==========================================================================================#

#==========================================================================================#
# Remove by timing
#==========================================================================================#
plot(ed1.flx[,1],ed1.flx[,"h2o.mmol.m"],col="blue",pch=18) #,xlim=range(ed1.flx[1,1]:ed1.flx[500,1])#)
bad <- 
  ((ed1.flx[,1] >=0)       & (ed1.flx[,1]<=709))|     # 2001
  ((ed1.flx[,1] >=1268.7)  & (ed1.flx[,1]<=1274.5))|
#  ((ed1.flx[,1] >=1424.5)  & (ed1.flx[,1]<=1429))|
  ((ed1.flx[,1] >=1473.8)  & (ed1.flx[,1]<=1474))|
  ((ed1.flx[,1] >=1588.7)    & (ed1.flx[,1]<=1600))|
  ((ed1.flx[,1] >=1802.5)  & (ed1.flx[,1]<=1805.8))|
  ((ed1.flx[,1] >=1806.7)  & (ed1.flx[,1]<=1812))|
  ((ed1.flx[,1] >=1816.5)  & (ed1.flx[,1]<=1821))|
  ((ed1.flx[,1] >=1827)    & (ed1.flx[,1]<=1840))|      # 2005
  ((ed1.flx[,1] >=1848.3)  & (ed1.flx[,1]<=1851.7))|
  ((ed1.flx[,1] >=1858.5)  & (ed1.flx[,1]<=1859.6))|
  ((ed1.flx[,1] >=1874.5)  & (ed1.flx[,1]<=1880))|
  ((ed1.flx[,1] >=3244)    & (ed1.flx[,1]<=3251))|        # 2008
  ((ed1.flx[,1] >=3259.5)  & (ed1.flx[,1]<=3261))|
  # ((ed1.flx[,1] >=3264)    & (ed1.flx[,1]<=3280))|      # Ameriflux was ok 081205
  ((ed1.flx[,1] >=3279)    & (ed1.flx[,1]<=3283))|      # Ameriflux was ok 081205
  ((ed1.flx[,1] >=3344)    & (ed1.flx[,1]<=3347.5))|      # 2009
  ((ed1.flx[,1] >=3426.5)  & (ed1.flx[,1]<=3429.7))|
  ((ed1.flx[,1] >=3511)    & (ed1.flx[,1]<=3518))|
  ((ed1.flx[,1] >=3577)    & (ed1.flx[,1]<=3581.292))|
  ((ed1.flx[,1] >=3608)    & (ed1.flx[,1]<=3617))|
  ((ed1.flx[,1] >=3855.708) & (ed1.flx[,1]<=3864.604))| # 2010
  ((ed1.flx[,1] >=4100) & (ed1.flx[,1]<=4102))|  # 2011
  ((ed1.flx[,1] >=4156) & (ed1.flx[,1]<=4180))|   
  ((ed1.flx[,1] >=4273.5) & (ed1.flx[,1]<=4277.9))|
  ((ed1.flx[,1] >=4282.5) & (ed1.flx[,1]<=4288))|
  ((ed1.flx[,1] >=4289.5) & (ed1.flx[,1]<=4292))|
  ((ed1.flx[,1] >=4296.542) & (ed1.flx[,1]<=4298.708))|
  ((ed1.flx[,1] >=4310.55)  & (ed1.flx[,1]<=4312.5))|
  ((ed1.flx[,1] >=4319.5) & (ed1.flx[,1]<=4323))|
  ((ed1.flx[,1] >=4325) & (ed1.flx[,1]<=4326))|
  ((ed1.flx[,1] >=4342.) & (ed1.flx[,1]<=4344))|
  ((ed1.flx[,1] >=4398) & (ed1.flx[,1]<=4399))|
  # ((ed1.flx[,1] >=4597)  & (ed1.flx[,1]<=4603))|   # 2012
  ((ed1.flx[,1] >=4704.5) & (ed1.flx[,1]<=4716))|    # november 2012
  
  ((ed1.flx[,1] >=4715)  & (ed1.flx[,1]<=4745))|     # abnormally low
  
  ((ed1.flx[,1] >=4738.)  & (ed1.flx[,1]<=5498.))|   # 2013 all out
  # ((ed1.flx[,1] >=5400)   & (ed1.flx[,1]<=5520))|  # 2015
  ((ed1.flx[,1] >=5560) & (ed1.flx[,1]<=5566))|
  ((ed1.flx[,1] >=5588) & (ed1.flx[,1]<=5600))|
  ((ed1.flx[,1] >=5635) & (ed1.flx[,1]<=5650))|
  ((ed1.flx[,1] >=5660) & (ed1.flx[,1]<=5677))|
  ((ed1.flx[,1] >=5683.5) & (ed1.flx[,1]<=5685.5))|
  ((ed1.flx[,1] >=5708)   & (ed1.flx[,1]<=5715))|
  # ((ed1.flx[,1] >=5722.5) & (ed1.flx[,1]<=5726.5))|
  ((ed1.flx[,1] >=5796) & (ed1.flx[,1]<=5799))|
  ((ed1.flx[,1] >=5805) & (ed1.flx[,1]<=5807))|
  # ((ed1.flx[,1] >=5829) & (ed1.flx[,1]<=5835))|
  ((ed1.flx[,1] >=5872) & (ed1.flx[,1]<=5879))|    # 2016
  ((ed1.flx[,1] >=5964.3) & (ed1.flx[,1]<=5965))|  # rain?
  ((ed1.flx[,1] >=5990) & (ed1.flx[,1]<=6000))|
  # ((ed1.flx[,1] >=6012) & (ed1.flx[,1]<=6018))|
  ((ed1.flx[,1] >=6121) & (ed1.flx[,1]<=6129))|
  ((ed1.flx[,1] >=6170.5) & (ed1.flx[,1]<=6200))|    # abnormaly low
  ((ed1.flx[,1] >=6200)   & (ed1.flx[,1]<=6221))|    # 2017
  ((ed1.flx[,1] >=6305) & (ed1.flx[,1]<=6309))|
  ((ed1.flx[,1] >=6371) & (ed1.flx[,1]<=6379))|
  ((ed1.flx[,1] >=6553) & (ed1.flx[,1]<=6558))|
  ((ed1.flx[,1] >=6535) & (ed1.flx[,1]<=6536))|
  ((ed1.flx[,1] >=6694) & (ed1.flx[,1]<=6701))|    # 2018
  #((ed1.flx[,1] >=6740) & (ed1.flx[,1]<=6951))|   #lets get it over
  # ((ed1.flx[,1] >=6748) & (ed1.flx[,1]<=6766))|
  # ((ed1.flx[,1] >=6792) & (ed1.flx[,1]<=6852))|
  # ((ed1.flx[,1] >=6852) & (ed1.flx[,1]<=6870))|     # flux is too high solenoid is still damaged
  #((ed1.flx[,1] >=6870) & (ed1.flx[,1]<=6902))|
  #((ed1.flx[,1] >=6905) & (ed1.flx[,1]<=6915))|     # flux is too high solenoid is still damaged
  #((ed1.flx[,1] >=6915) & (ed1.flx[,1]<=6924))|
  #((ed1.flx[,1] >=6931) & (ed1.flx[,1]<=6951))|
  # ((ed1.flx[,1] >=6937.5) & (ed1.flx[,1]<=6956))|   # 2019
  #((ed1.flx[,1] >=6950) & (ed1.flx[,1]<=7005.5))|
  ((ed1.flx[,1] >=7147) & (ed1.flx[,1]<=7151))|
  ((ed1.flx[,1] >=7281) & (ed1.flx[,1]<=7282))|
  ((ed1.flx[,1] >=7286) & (ed1.flx[,1]<=7287))|
  ((ed1.flx[,1] >=7310) & (ed1.flx[,1]<=7316))|
  ((ed1.flx[,1] >=7344) & (ed1.flx[,1]<=7349))|
  ((ed1.flx[,1] >=7355) & (ed1.flx[,1]<=7360))|
  ((ed1.flx[,1] >=7409) & (ed1.flx[,1]<=7420))|
  ((ed1.flx[,1] >=7620) & (ed1.flx[,1]<=7621))|
  ((ed1.flx[,1] >=7634) & (ed1.flx[,1]<=7637))|
  ((ed1.flx[,1] >=7720) & (ed1.flx[,1]<=7735))|
  #((ed1.flx[,1] >=7175) & (ed1.flx[,1]<=7250))|
  (ed1.flx[,1] >=7724)  # & (ed1.flx[,1]<=7734))|
  #((ed1.flx[,1] >=7845))

points(ed1.flx[bad,1],ed1.flx[bad,"h2o.mmol.m"],col="red",pch=18)     #,xlim=range(ed1.flx[1,1]:ed1.flx[500,1]))
ed1.flx[bad,"h2o.mmol.m"] <- NA                     # Variables Affected by H2O
ed1.flx[bad,"hw"]         <- NA
#
if (flagH2O==0){   
  plot(ed1.flx[,1],ed1.flx[,"hw"],col="blue",xlim=range(ed1.flx[1,1]:ed1.flx[100,1]))
}
ed1.flx[bad,"hw"]         <- NA
if (flagH2O==0){   
  points(ed1.flx[,1],ed1.flx[,"hw"],col="magenta")  #,xlim=range(ed1.flx[1,1]:ed1.flx[500,1]))
}
ed1.flx[bad,"sh2o"]       <- NA

bad = ((ed1.flx[,"hw"] >=1) | (ed1.flx[,"hw"]<=-.5))
ed1.flx[bad,"hw"]         <- NA
if (flagH2O==0){   
  points(ed1.flx[,1],ed1.flx[,"hw"],col="orange")
}

#==========================================================================================#
bad <- 
  ((ed1.flx[,1] >=4045.5)  & (ed1.flx[,1]<=4047.5))|
  ((ed1.flx[,1] >=4110)  & (ed1.flx[,1]<=4111.5))|
  ((ed1.flx[,1] >=4115)  & (ed1.flx[,1]<=4116.5))|
  ((ed1.flx[,1] >=5530)  & (ed1.flx[,1]<=5544))|
  ((ed1.flx[,1] >=6996.3)  & (ed1.flx[,1]<=6998.5))
ed1.flx[bad,"t.c"] <- NA
ed1.flx[bad,"tw"]  <- NA

bad <- 
  ((ed1.flx[,1] >=1510) &(ed1.flx[,1]<=1513))|
  ((ed1.flx[,1] >=4689) & (ed1.flx[,1]<=4692))|
  ((ed1.flx[,1] >=4704.5) & (ed1.flx[,1]<=4716))|    # november 2012
  ((ed1.flx[,1] >=4715) & (ed1.flx[,1]<=4735))|
  ((ed1.flx[,1] >=4738) & (ed1.flx[,1]<=4850))|      # 2012 - 2013 CSAT out
  ((ed1.flx[,1] >=4800) & (ed1.flx[,1]<=5000))|     # data is available. However profile and H2O-CO2 measurements are missing
  ((ed1.flx[,1] >=5000) & (ed1.flx[,1]<=5498))|
  ((ed1.flx[,1] >=5536) & (ed1.flx[,1]<=5544))|
  ((ed1.flx[,1] >=5989) & (ed1.flx[,1]<=6000))
ed1.flx[bad,"tw"]       <- NA

#==========================================================================================#
# bad<-((ed1.flx[,1] >=3230)  & (ed1.flx[,1]<=3260))
# plot(ed1.flx[bad,1],ed1.flx[bad,"co2.ppm"],col="orange",type="l")
# bad<-((ed1.flx[,1] >=3244)  & (ed1.flx[,1]<=3249.5))
# points(ed1.flx[bad,1],ed1.flx[bad,"co2.ppm"],col="green",type="l")
plot(ed1.flx[,1],ed1.flx[,"co2.ppm"],col="black",type="l",ylim=range(300:500))
bad <- 
  (((ed1.flx[,1] >=0)       & (ed1.flx[,1]<=703))|    # 2001
  # ((ed1.flx[,1] >=1095.6)  & (ed1.flx[,1]<=1098))|
  ((ed1.flx[,1] >=1662.6)  & (ed1.flx[,1]<=1666.8))|
  ((ed1.flx[,1] >=1807)  & (ed1.flx[,1]<=1810.5))|    # already out 
  ((ed1.flx[,1] >=1849)  & (ed1.flx[,1]<=1852))|
  ((ed1.flx[,1] >=1935)  & (ed1.flx[,1]<=1936))|
  ((ed1.flx[,1] >=2146)  & (ed1.flx[,1]<=2147))|
  ((ed1.flx[,1] >=2191.5)  & (ed1.flx[,1]<=2196))|
  ((ed1.flx[,1] >=3000)  & (ed1.flx[,1]<=3135))|
  # ((ed1.flx[,1] >=3244)  & (ed1.flx[,1]<=3249.5))|
  # ((ed1.flx[,1] >=3262.5)  & (ed1.flx[,1]<=3282))|   ## check this
  ((ed1.flx[,1] >=3607)   & (ed1.flx[,1]<=3618.8))|
  ((ed1.flx[,1] >=3855) & (ed1.flx[,1]<=3864.604))|
  ((ed1.flx[,1] >=4089)  & (ed1.flx[,1]<=4092))|
  ((ed1.flx[,1]>=4371.458) & (ed1.flx[,1]<=4387.75))|
  # ((ed1.flx[,1] >=4372)  & (ed1.flx[,1]<=4388))|
  ((ed1.flx[,1] >=4627.646) & (ed1.flx[,1]<=4653.938))|  
  ((ed1.flx[,1] >=4655.5) & (ed1.flx[,1]<=4656))|
  
  ((ed1.flx[,1] >=4690) & (ed1.flx[,1]<=4740))| 
   ((ed1.flx[,1]>=4738.) & (ed1.flx[,1]<=4924))|     # 2013 all out
  
  ((ed1.flx[,1] >=4900.) & (ed1.flx[,1]<=4935))|     # 2014 all out
  
  ((ed1.flx[,1] >=5520)  & (ed1.flx[,1]<=5537))|   # 2015

  ((ed1.flx[,1] >=5565)  & (ed1.flx[,1]<=5568))|   # 2015
  ((ed1.flx[,1] >=5634)  & (ed1.flx[,1]<=5648))|
  ((ed1.flx[,1] >=5659)  & (ed1.flx[,1]<=5676))|
  ((ed1.flx[,1] >=5702)  & (ed1.flx[,1]<=5708))|
  ((ed1.flx[,1] >=5752)  & (ed1.flx[,1]<=5754))|
  ((ed1.flx[,1] >=5830)  & (ed1.flx[,1]<=5835))|
  ((ed1.flx[,1] >=5872)  & (ed1.flx[,1]<=5892))|
  
  ((ed1.flx[,1] >=5990)   & (ed1.flx[,1]<=5997))|    # 2016
  ((ed1.flx[,1] >=6011)   & (ed1.flx[,1]<=6018))|
  ((ed1.flx[,1] >=6095)   & (ed1.flx[,1]<=6102))|
  ((ed1.flx[,1] >=6147)   & (ed1.flx[,1]<=6150))|
  ((ed1.flx[,1] >=6172)   & (ed1.flx[,1]<=6203))|    # CO2 off
  
  ((ed1.flx[,1] >=6211)  & (ed1.flx[,1]<=6219))|     # 2017
  ((ed1.flx[,1] >=6259)  & (ed1.flx[,1]<=6266))|
  # ((ed1.flx[,1] >=6313)  & (ed1.flx[,1]<=6325))|
  ((ed1.flx[,1] >=6333)  & (ed1.flx[,1]<=6334))|
  ((ed1.flx[,1] >=6352)  & (ed1.flx[,1]<=6360))|
  ((ed1.flx[,1] >=6370)  & (ed1.flx[,1]<=6380))|
  # ((ed1.flx[,1] >=6481)  & (ed1.flx[,1]<=6490))|
  ((ed1.flx[,1] >=6510) & (ed1.flx[,1]<=6515))|
  # ((ed1.flx[,1] >=6547)  & (ed1.flx[,1]<=6562))|
  ((ed1.flx[,1] >=6570) & (ed1.flx[,1]<=6580))|
  
  ((ed1.flx[,1] >=6570)  & (ed1.flx[,1]<=6580))|     # 2017 - 2018
  #((ed1.flx[,1] >=6571)  & (ed1.flx[,1]<=6767))|      
  ((ed1.flx[,1] >=6640)  & (ed1.flx[,1]<=6643))|
  ((ed1.flx[,1] >=6719)  & (ed1.flx[,1]<=6722))|
  ((ed1.flx[,1] >=6750) & (ed1.flx[,1]<= 6770))|
  #((ed1.flx[,1] >=6790) & (ed1.flx[,1]<= 6909))|     # 2018
  ((ed1.flx[,1] >=6802) & (ed1.flx[,1]<=6806))|      # august 9, 2018
  #((ed1.flx[,1] >=6915) & (ed1.flx[,1]<= 6924))|     
  #((ed1.flx[,1] >=6789) & (ed1.flx[,1]<= 7008))|     # 2019
  #((ed1.flx[,1] >=6943) & (ed1.flx[,1]<= 7008))|     # 2019
  ((ed1.flx[,1] >=7123) & (ed1.flx[,1]<= 7137))|
  ((ed1.flx[,1] >=7177) & (ed1.flx[,1]<= 7183))|
  ((ed1.flx[,1] >=7178) & (ed1.flx[,1]<= 7182))|
  ((ed1.flx[,1] >=7212) & (ed1.flx[,1]<= 7215))|
  ((ed1.flx[,1] >=7286) & (ed1.flx[,1]<= 7315))|
  ((ed1.flx[,1] >=7634) & (ed1.flx[,1]<= 7636))|
  (ed1.flx[,1] >= 7720))

points(ed1.flx[,1],ed1.flx[,"co2.ppm"],col="blue",type="l",ylim=range(300:600))
ed1.flx[bad,"co2.ppm"] <- NA

plot(ed1.flx[,1],ed1.flx[,"cw"],col="blue",type="l",ylim=range(-3:3))
bad = ((ed1.flx[,"cw"] <= -3)|(ed1.flx[,"cw"] >= 3) | (ed1.flx[,"cw"] == 0.00))
ed1.flx[bad,"cw"]      <- NA

# bad<- ((ed1.flx[,1] >=4270) & (ed1.flx[,1]<=4295))
# plot(ed1.flx[bad,1],ed1.flx[bad,"cw"],col="orange",type="l")
# points(ed1.flx[bad,1],-TOA[bad]/2000,col="red",type="l")
# bad<- ((ed1.flx[,1] >=4283) & (ed1.flx[,1]<=4287.188))
# points(ed1.flx[bad,1],ed1.flx[bad,"cw"],col="blue",type="l")

points(ed1.flx[,1],ed1.flx[,"cw"],col="orange",type="l")
bad <- 
  ((ed1.flx[,1] >=0)       & (ed1.flx[,1]<=709))|     # 2001
  ((ed1.flx[,1] >=994.5)  & (ed1.flx[,1]<=995.8))|
  # ((ed1.flx[,1] >=1071)  & (ed1.flx[,1]<=1072))|
  ((ed1.flx[,1] >=1268)  & (ed1.flx[,1]<=1274))|      # already out 
  ((ed1.flx[,1] >=1337)  & (ed1.flx[,1]<=1350))| 
  # ((ed1.flx[,1] >=1462)  & (ed1.flx[,1]<=1463))|    # idem
  ((ed1.flx[,1] >=1575)  & (ed1.flx[,1]<=1576))|      # idem
  ((ed1.flx[,1] >=1589.2)  & (ed1.flx[,1]<=1600))|
  ((ed1.flx[,1] >=1803)  & (ed1.flx[,1]<=1810))|      # most already out
  ((ed1.flx[,1] >=1807)  & (ed1.flx[,1]<=1810.5))|    # already out 
  # ((ed1.flx[,1] >=1817)  & (ed1.flx[,1]<=1821))|
  ((ed1.flx[,1] >=1830)  & (ed1.flx[,1]<=1840))|      # co2 a bit off
  ((ed1.flx[,1] >=2002.1)  & (ed1.flx[,1]<=2002.4))|
  ((ed1.flx[,1] >=2192.8)  & (ed1.flx[,1]<=2194))|
  ((ed1.flx[,1] >=2195.8)  & (ed1.flx[,1]<=2197.7))|
  ((ed1.flx[,1] >=2200)  & (ed1.flx[,1]<=2201))|
  # ((ed1.flx[,1] >=3156)  & (ed1.flx[,1]<=3157.3))|  # zero daytime
  # ((ed1.flx[,1] >=3167.3)  & (ed1.flx[,1]<=3168))|
  # ((ed1.flx[,1] >=3179.5)  & (ed1.flx[,1]<=3180))|
  # ((ed1.flx[,1] >=3183)  & (ed1.flx[,1]<=3185.5))|
  # ((ed1.flx[,1] >=3234.6)  & (ed1.flx[,1]<=3235))|
  ((ed1.flx[,1] >=3244.4)  & (ed1.flx[,1]<=3252))|
  ((ed1.flx[,1] >=3344.5)  & (ed1.flx[,1]<=3346))|    # most off
  ((ed1.flx[,1] >=3427)  & (ed1.flx[,1]<=3428))|      # most off
  ((ed1.flx[,1] >=3432.9)  & (ed1.flx[,1]<=3433.2))|
  ((ed1.flx[,1] >=3577)     & (ed1.flx[,1]<=3581.292))|
  ((ed1.flx[,1] >=3608.5)   & (ed1.flx[,1]<=3610))|
  ((ed1.flx[,1] >=3611)   & (ed1.flx[,1]<=3615))|
  ((ed1.flx[,1] >=3625)   & (ed1.flx[,1]<=3626))|
  ((ed1.flx[,1] >=3689)   & (ed1.flx[,1]<=3691))|
  ((ed1.flx[,1] >=3695)   & (ed1.flx[,1]<=3696.7))|
  ((ed1.flx[,1] >=3855.4) & (ed1.flx[,1]<=3864.8))|   # already out
  ((ed1.flx[,1] >=3879)  & (ed1.flx[,1]<=3882.5))|
  ((ed1.flx[,1] >=3888)  & (ed1.flx[,1]<=3894))|      #  almost out
  # ((ed1.flx[,1] >=4024.) & (ed1.flx[,1]<=4025.))|
  # ((ed1.flx[,1] >=4029.) & (ed1.flx[,1]<=4030.))|   # maybe not needed
  ((ed1.flx[,1] >=4090.3) & (ed1.flx[,1]<=4091.8))|
  # ((ed1.flx[,1] >=4142) & (ed1.flx[,1]<=4143))|
  ((ed1.flx[,1] >=4144.5) & (ed1.flx[,1]<=4147))|     # looks like rain
  ((ed1.flx[,1] >=4156) & (ed1.flx[,1]<=4176))|       # most off
  ((ed1.flx[,1] >=4310.3)  & (ed1.flx[,1]<=4312.5))|
  ((ed1.flx[,1] >=4319.6) & (ed1.flx[,1]<=4322.75))|
  ((ed1.flx[,1] >=4341)  & (ed1.flx[,1]<=4344))|
  ((ed1.flx[,1] >=4398)  & (ed1.flx[,1]<=4399.7))|
  # ((ed1.flx[,1] >=4401)  & (ed1.flx[,1]<=4402.5))|
  ((ed1.flx[,1] >=4413.8)  & (ed1.flx[,1]<=4416))|
  ((ed1.flx[,1] >=4599) & (ed1.flx[,1]<=4603.5))|     # abnormaly low
  ((ed1.flx[,1] >=4627)  & (ed1.flx[,1]<=4663))|
  ((ed1.flx[,1] >=4704.792) & (ed1.flx[,1]<=4710.708))|
  # 
  ((ed1.flx[,1] >=4920.) & (ed1.flx[,1]<=4934.))|    # 2013 all out
  ((ed1.flx[,1] >=5521.5) & (ed1.flx[,1]<=5535))|
  ((ed1.flx[,1] >=5536)  & (ed1.flx[,1]<=5569))|     # 2015 CSAT off
  ((ed1.flx[,1] >=5575.9)  & (ed1.flx[,1]<=5585.6))|     # co2 off
  
  ((ed1.flx[,1] >=5585)   & (ed1.flx[,1]<=5620))|   
  ((ed1.flx[,1] >=5635)   & (ed1.flx[,1]<=5650))|    # co2 >=5704.5) & (ed1.flx[,1]<=5709))|    # co2 off and sparce
  ((ed1.flx[,1] >=5658)   & (ed1.flx[,1]<=5677))|    # co2 off
  ((ed1.flx[,1] >=5751.7) & (ed1.flx[,1]<=5759))|    # co2 off
  ((ed1.flx[,1] >=5799)   & (ed1.flx[,1]<=5805))|    # 2016
  ((ed1.flx[,1] >=5910)   & (ed1.flx[,1]<=5912.8))|
  
  ((ed1.flx[,1] >=5990)   & (ed1.flx[,1]<=5992))|
  ((ed1.flx[,1] >=5999)   & (ed1.flx[,1]<=6000.5))|
  
  ((ed1.flx[,1] >=6093.8)   & (ed1.flx[,1]<=6101))|
  ((ed1.flx[,1] >=6121)   & (ed1.flx[,1]<=6129))|
  # ((ed1.flx[,1] >=6165) & (ed1.flx[,1]<=6203))|        # CO2 off 
  
  ((ed1.flx[,1] >=6213) & (ed1.flx[,1]<=6221))|          # 2017
  ((ed1.flx[,1] >=6370) & (ed1.flx[,1]<=6383))|
  ((ed1.flx[,1] >=6394.5) & (ed1.flx[,1]<=6396.55))|
  ((ed1.flx[,1] >=6477.5) & (ed1.flx[,1]<=6480))|
  ((ed1.flx[,1] >=6486.1) & (ed1.flx[,1]<=6487.9))|
  ((ed1.flx[,1] >=6510) & (ed1.flx[,1]<=6515))|
  ((ed1.flx[,1] >=6541.55) & (ed1.flx[,1]<=6542.9))|
  
  ((ed1.flx[,1] >=6551.5) & (ed1.flx[,1]<=6561))|
  ((ed1.flx[,1] >=6566.5) & (ed1.flx[,1]<=6567.5))|
  ((ed1.flx[,1] >=6571) & (ed1.flx[,1]<=6580))|
  ((ed1.flx[,1] >=6590) & (ed1.flx[,1]<=6594))|     # 2018
  ((ed1.flx[,1] >=6595.5) & (ed1.flx[,1]<=6599))| 
  
  ((ed1.flx[,1] >=6618) & (ed1.flx[,1]<=6619.5))|
  ((ed1.flx[,1] >=6625) & (ed1.flx[,1]<=6627))|
  ((ed1.flx[,1] >=6639) & (ed1.flx[,1]<=6645))|
  ((ed1.flx[,1] >=6657) & (ed1.flx[,1]<=6662))|
  
  ((ed1.flx[,1] >=6681.7) & (ed1.flx[,1]<=6684))|
  ((ed1.flx[,1] >=6686) & (ed1.flx[,1]<=6690.5))|
  
  ((ed1.flx[,1] >=6698) & (ed1.flx[,1]<=6702))|
  
  ((ed1.flx[,1] >=6719) & (ed1.flx[,1]<=6725))|
  ((ed1.flx[,1] >=6737) & (ed1.flx[,1]<=6742.5))|
  ((ed1.flx[,1] >=6750) & (ed1.flx[,1]<= 6770))|
  
  ((ed1.flx[,1] >=6789) & (ed1.flx[,1]<=6793))|   # august 9, 2018
  ((ed1.flx[,1] >=6791) & (ed1.flx[,1]<=6804))|
  
  ((ed1.flx[,1] >= 6805.9) & (ed1.flx[,1]<= 6890))|
  ((ed1.flx[,1] >= 6890) & (ed1.flx[,1]<= 6905))|
  ((ed1.flx[,1] >= 6908) & (ed1.flx[,1]<= 6909))|    # date 2018,10,29
  ((ed1.flx[,1] >= 6916) & (ed1.flx[,1]<= 6923.5))|
  ((ed1.flx[,1] >= 6926.35) & (ed1.flx[,1]<= 6956.2))|  # 2018,11,16
  ((ed1.flx[,1] >= 6930) & (ed1.flx[,1]<= 6945))|    # 2019
  
  ((ed1.flx[,1] >= 7000) & (ed1.flx[,1]<= 7009))|    #2019,1,29

  ((ed1.flx[,1] >= 7123) & (ed1.flx[,1]<= 7137))|
  ((ed1.flx[,1] >= 7146.5) & (ed1.flx[,1]<= 7150))|
  ((ed1.flx[,1] >= 7175) & (ed1.flx[,1]<= 7218))|   #2019,7,23 to 09 04
  ((ed1.flx[,1] >= 7179) & (ed1.flx[,1]<= 7185))|
  ((ed1.flx[,1] >= 7212) & (ed1.flx[,1]<= 7215))|
  #((ed1.flx[,1] >= 7288) & (ed1.flx[,1]<= 7302.5))|  
  ((ed1.flx[,1] >= 7305.5) & (ed1.flx[,1]<= 7307))|   #7305 is 2020
  (ed1.flx[,1]  >=7720)
  # ((ed1.flx[,1] >=7760) & (ed1.flx[,1]<=7795))|       # 2021,2,27
  # ((ed1.flx[,1] >=7809) & (ed1.flx[,1]<=7814))|       # 2021,4,17
  # ((ed1.flx[,1] >=7836.21) & (ed1.flx[,1]<=7841))|
  # ((ed1.flx[,1] >=7836.2) & (ed1.flx[,1]<=7841.2))

ed1.flx[bad,"cw"]       <- NA

points(ed1.flx[,1],ed1.flx[,"cw"],col="green",type="l")
# ed1.flx[bad,"co2.ppm"]       <- NA

# points(ed1.flx[dummy,1],ed1.flx[dummy,"co2.ppm"],col="magenta",type="l") #cw
#==========================================================================================#

# plot(ed1.flx[,1],ed1.flx[,"cw"],col="blue",type="l")

#==========================================================================================#
# Vertical wind speed
#==========================================================================================#
bad <-  ((ed1.flx[,"w"]<=-2) | (ed1.flx[,"w"]>=2))
ed1.flx[bad,"hw"] <- NA;       ed1.flx[bad,"cw"]  <- NA; 
ed1.flx[bad,"tw"] <- NA;       ed1.flx[bad,"suw"] <- NA;
ed1.flx[bad,"w"]  <- NA;

bad <-  ((ed1.flx[,"w_std"]>=5))   #std 0.6341547   mean  0.2415782
ed1.flx[bad,"hw"]    <- NA;       ed1.flx[bad,"cw"]  <- NA; 
ed1.flx[bad,"tw"]    <- NA;       ed1.flx[bad,"suw"] <- NA;
ed1.flx[bad,"w_std"] <- NA;

#==========================================================================================#
# Spike removal and interpols of bad(missing) values
#==========================================================================================#
# x <- spike.detection(ed1.flx[,"h2o.mmol.m"],7);  ed1.flx[,"h2o.mmol.m"] <- x;
# x <- spike.detection(ed1.flx[,"hw"],7);          ed1.flx[,"hw"]      <- x;
# x <- spike.detection(ed1.flx[,"sh2o"],7);        ed1.flx[,"sh2o"]    <- x;
# x <- spike.detection(ed1.flx[,"co2.ppm"],7);     ed1.flx[,"co2.ppm"] <- x;
# x <- spike.detection(ed1.flx[,"cw"],7);          ed1.flx[,"cw"]      <- x;
# x <- spike.detection(ed1.flx[,"tw"],7);          ed1.flx[,"tw"]      <- x;
# points(ed1.flx[,1],ed1.flx[,"cw"],col="magenta",type="l")

x <- bad.neighbor(ed1.flx[,"h2o.mmol.m"]);  ed1.flx[,"h2o.mmol.m"] <- x;
x <- bad.neighbor(ed1.flx[,"hw"]);          ed1.flx[,"hw"]      <- x;
x <- bad.neighbor(ed1.flx[,"sh2o"]);        ed1.flx[,"sh2o"]    <- x;
x <- bad.neighbor(ed1.flx[,"co2.ppm"]);     ed1.flx[,"co2.ppm"] <- x;
x <- bad.neighbor(ed1.flx[,"cw"]);          ed1.flx[,"cw"]      <- x;
x <- bad.neighbor(ed1.flx[,"tw"]);          ed1.flx[,"tw"]      <- x;
x <- bad.neighbor(ed1.flx[,"suw"]);         ed1.flx[,"suw"]     <- x;

# #==========================================================================================#
# #    Fill
# #==========================================================================================#
# fill(ed1.flx[,"h2o.mmol.m"]);                 fill(ed1.flx[,"hw"])
# fill(ed1.flx[,"sh2o"]);                       fill(ed1.flx[,"co2.ppm"])
# fill(ed1.flx[,"cw"]);                         fill(ed1.flx[,"tw"])
# fill(ed1.flx[,"suw"])

w <- fill.interpol(ed1.flx[,"co2.ppm"]);    ed1.flx[,"co2.ppm"]    <- w
x <- fill.interpol(ed1.flx[,"h2o.mmol.m"]); ed1.flx[,"h2o.mmol.m"] <- x
y <- fill.interpol(ed1.flx[,"sh2o"]);       ed1.flx[,"sh2o"]       <- y
z <- fill.interpol(ed1.flx[,"sco2"]);       ed1.flx[,"sco2"]       <- z
z <- fill.interpol(ed1.flx[,"hw"]);         ed1.flx[,"hw"]         <- z           
y <- fill.interpol(ed1.flx[,"cw"]);         ed1.flx[,"cw"]         <- y                
y <- fill.interpol(ed1.flx[,"suw"]);        ed1.flx[,"suw"]        <- y                
w <- fill.interpol(ed1.flx[,"co2.v"]);      ed1.flx[,"co2.v"]      <- w
x <- fill.interpol(ed1.flx[,"h2o.v"]);      ed1.flx[,"h2o.v"]      <- x

ed1.flx[,"rh.tdew"] <- RH;

cal <- (ed1.flx[,1]>=7100) 
a   <- (Tair.keep*-78.854)-1517.127;   a[(a<20)|(a>45)] <- NA
Tair.keep[cal] <- a[cal]
b   <- (RH.keep*360.934)+7129.47;      b[(b<20)|(b>=102)] <- NA
RH.keep[cal]   <- b[cal];

cal <- (ed1.flx[,1]     <= 7100)
RH.keep[cal] <- NA;     Tair.keep[cal] <- NA;

cal <- (ed1.flx[,1]     >= 7000)
ed1.flx[cal,"rh.tdew"]  <- RH.keep[cal]
ed1.flx[cal,"tamb.c"]   <- Tair.keep[cal]

# #==========================================================================================#
# bad<-((ed1.flx[,1]>=8500) & (ed1.flx[,1]<=9000))
# plot(ed1.flx[bad,1],keep2[bad],col="magenta",,type="l", ylim=range(-1,1))
# points(ed1.flx[,1],ed1.flx[,"cw"],col="black",type="l", ylim=range(-3,3))
# points(ed1.flx[,1],TOA*-0.0005,col="blue",type="l", ylim=range(-3,3))

#save.image("~/tapajos/R.codes/out.files/eddy.bind.RData")

print("End eddy QAQC")