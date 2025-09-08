# # rm(list=ls())
# uncomment tables save operations if working with non-calibrated files

source("/home/ncoupe/tapajos/R.codes/K67fun.year.k67.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.daycycle.year.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.fill.interpol.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.fill.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.rm.outlier.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.spike.detection.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.bad.neighbor.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.solar.rad.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.fill.daycycle.r")
#
library(zoo)
lat  <- -2.8567;           lon  <- -54.9589;           utm  <- 3;
out.dir    <- "/home/ncoupe/tapajos/R.codes/out.files/"
# flagH2O <- 0               # if reduced QA is required to perform H2O calibration 1. If regular output flagH2O==0
#

flagEB=1       # flagEA = 0, EB = 1
if (flagEB==1) {
  load("/home/ncoupe/tapajos/R.codes/out.files/eddy.h2ocalEB.RData")
  flagPF=1       # flagPF= 0 on
} else {
  load("/home/ncoupe/tapajos/R.codes/out.files/eddy.h2ocalEA.RData")
  flagPF=1       # flagPF= 0 off
}
# commented 20240108 as I do not remember where this comes from
#load("/home/ncoupe/tapajos/R.codes/out.files/prof.h2ocal.RData")
load ("/home/ncoupe/tapajos/R.codes/out.files/eddy.hr.RData")

#==========================================================================================#
#                 Date vectors and calculations                                            #
#==========================================================================================#
#iq <- (ed1.flx[,1]<=500);               ed1.flx[iq==TRUE,1]<-NA 

#gmt.vec   <- year.k67(ed1.flx)  #function gets the time series values for year and day
#gmt.date  <- as.Date(gmt.vec[,"gmt"],format = "%Y %j",origin=paste(gmt.vec[,"yr"],1))
JD <- as.integer(format(gmt.date,"%j"));          # floor(gmt.vec[,"gmt"])
HR <- as.integer((gmt.vec[,"gmt"] - JD)*24);
HRMI  <- round((gmt.vec[,"gmt"] - floor(gmt.vec[,"gmt"]))*24,digit = 2)
MM    <- as.integer(format(gmt.date,"%m"));
gmt.date.count  <- unique(floor(ed1.flx[,1]));    # count day

#calculates the TOA radiation
So     <- solar.rad(JD,HRMI-utm,lat,lon)

bad <- ((ed1.flx[,"cal"]==0)&(ed1.flx[,1]>=0) & (ed1.flx[,1]<=8000));
x<-ed1.flx[bad,1];                             y<-ed1.flx[bad,"h2o.v"]
plot(ed1.flx[bad,1],ed1.flx[bad,"h2o.v"],type="l",ylim=range(-3:0))
# identify(x,y,type="l",ylim=range(-3:1))
bad <- ((ed1.flx[,"cal"]==0)&((ed1.flx[,1] >=750) & (ed1.flx[,1]<=1000)))
points(ed1.flx[bad,1],ed1.flx[bad,"h2o.v"],type="l",ylim=range(-3:0),col="blue")
points(pf.clm[,1],pf.clm[,"rain"]*-0.2,type="l",ylim=range(-3:0),col="green")

# bad <- ((ed1.flx[,"cal"]==0)&((ed1.flx[,1]>=1900) & (ed1.flx[,1]<=2200)))
# plot(ed1.flx[bad,1],ed1.flx[bad,"h2o.mmol.m"],type="l",ylim=range(0:50))
# identify(ed1.flx[bad,1],ed1.flx[bad,"h2o.mmol.m"],type="l",ylim=range(0:50))
# bad <- ((ed1.flx[,"cal"]==0)&((ed1.flx[,1] >=7002.5) & (ed1.flx[,1]<=7156)))
# points(ed1.flx[bad,1],ed1.flx[bad,"h2o.mmol.m"],type="l",col="blue")

#==========================================================================================#
#                 Set the segments values for ed1.flx[,1]                                  #
#==========================================================================================#
if (flagEB==1) {
  segment <- c(730, 900, 1069, 1275, 1820, 1830, 1900, 1952, 2150, 3000,
               3148.8, 3153.7, 3177, 3261,      # 2008
               3347, 3427.4, 3429.7, 3511, 3518, 3581.292, 3588, 3617, # 2009
               3803, 3830, 3897,     # 2010
               4176.7, 4277.9,       # 2011
               4428, 4567, 4603, 4650, 4710.8, 4734,                              # 2012
               5500, 5578.8, 5600, 5625.625, 5628.458,  5639.979, 5641.438, 5650, # 2015
               5663.708, 5663.608,5666.521, 5702.725, 5704.746,5723.521,5725.571,
               5799.458, 5806.5, 5820.579, 5831.708, 5834.5,
               5932.5, 5935.8, 5968.6, 5970.7, 5987.8, 5989.6, # 2016
               6220, 6309, 6379, 6558,                         # 2017
               6800, 6907.1, 6915.5, 6950, 6956.2, 7002.5, 7004, # 2018
               7011, 7151, 7211,                               # 2019
               7309,7314.5, 7344, 7349, 7355, 7360, 7386,
               7419,
               7672,7724,7726,7731.5,7735,7742.5,7745.5,7748.5,7752.6,7762.5,7766.5, #2021
               7769.5,7774,7787.5,7789.5,7790.7,
               7795.7,7797,7811.8,7815.7,7836.9,7843.5,7844.5,7845.1,7882,7950,
               8000,8500,9000            
  )
} else {
  segment <- c(730, 861.6, 886.6, 900.0208, 902.208, 1074.208, 1095,   # 2002
               1274.5, 1358.271, 1429, 1448,                           # 2003
               1622.104, 1802.5, 1805.8, 1806.7, 1811, 1816.5, 1821,   # 2004
               1827, 1840, 1848.3, 1851.7, 1858.5, 1859.6, 1874.5, 1880, 1952,
               1973.5, 2084.7, 2086.5, 2180,    # 2005
               2300, 3100                      # 2006 to 2008
  )
}
#
#==========================================================================================#
plot(ed1.flx[,1],ed1.flx[,"h2o.mmol.m"],ylim=range(0:50),col="black") #,xlim=range(ed1.flx[1,1]:ed1.flx[500,1])#)
if (flagEB==1) {
  bad <- ((ed1.flx[,1]>=1069) & (ed1.flx[,1]<=1084))|
    ((ed1.flx[,1]>=1267) & (ed1.flx[,1]<=1275))|
    ((ed1.flx[,1]>=1425) & (ed1.flx[,1]<=1433))|
    ((ed1.flx[,1]>=1660) & (ed1.flx[,1]<=1667))|
    ((ed1.flx[,1]>=1700) & (ed1.flx[,1]<=1840)) & (ed1.flx[,"h2o.mmol.m"]>33)|
    ((ed1.flx[,1]>=1700) & (ed1.flx[,1]<=1820)) & (ed1.flx[,"h2o.mmol.m"]<23)|
    ((ed1.flx[,1]>=1952) & (ed1.flx[,1]<=1974.5))|
    ((ed1.flx[,1]>=2146) & (ed1.flx[,1]<=2148.5))|
    
    ((ed1.flx[,1] >=3244)  & (ed1.flx[,1]<=3251))|        # 2008
    ((ed1.flx[,1] >=3259.5)  & (ed1.flx[,1]<=3261))|
    
    ((ed1.flx[,1] >=3344)  & (ed1.flx[,1]<=3347.5))|      # 2009
    ((ed1.flx[,1]>=3426.5) & (ed1.flx[,1]<=3429.7))|
    ((ed1.flx[,1] >=3512)  & (ed1.flx[,1]<=3518))|
    ((ed1.flx[,1] >=3577)  & (ed1.flx[,1]<=3581.292))|
    ((ed1.flx[,1] >=3608)  & (ed1.flx[,1]<=3617))|
    
    ((ed1.flx[,1] >=3855.708) & (ed1.flx[,1]<=3864.604))| # 2010
    
    ((ed1.flx[,1] >=4156.5) & (ed1.flx[,1]<=4176.7))|     # 2011
    ((ed1.flx[,1] >=4273.5) & (ed1.flx[,1]<=4277.9))|
    ((ed1.flx[,1] >=4282.5) & (ed1.flx[,1]<=4288))|
    ((ed1.flx[,1] >=4289.5) & (ed1.flx[,1]<=4292))|
    ((ed1.flx[,1] >=4296.542) & (ed1.flx[,1]<=4298.708))|
    ((ed1.flx[,1] >=4310.55)  & (ed1.flx[,1]<=4312.5))|
    ((ed1.flx[,1] >=4320.) & (ed1.flx[,1]<=4323))|
    
    ((ed1.flx[,1] >=4597) & (ed1.flx[,1]<=4603))|     # 2012
    ((ed1.flx[,1] >=4704.5) & (ed1.flx[,1]<=4710.8))|
    
    ((ed1.flx[,1] >=4738.) & (ed1.flx[,1]<=5000.))|   # 2013 all out
    
    ((ed1.flx[,1] >=5400) & (ed1.flx[,1]<=5570))|     # 2015
    ((ed1.flx[,1] >=5586) & (ed1.flx[,1]<=5600))|
    ((ed1.flx[,1] >=5635) & (ed1.flx[,1]<=5650))|
    ((ed1.flx[,1] >=5659) & (ed1.flx[,1]<=5677))|
    ((ed1.flx[,1] >=5683.5) & (ed1.flx[,1]<=5685.5))|
    ((ed1.flx[,1] >=5702) & (ed1.flx[,1]<=5715))|
    ((ed1.flx[,1] >=5722.5) & (ed1.flx[,1]<=5726.5))|
    ((ed1.flx[,1] >=5796) & (ed1.flx[,1]<=5807))|
    ((ed1.flx[,1] >=5817) & (ed1.flx[,1]<=5821))|
    ((ed1.flx[,1] >=5829) & (ed1.flx[,1]<=5835))|
    
    ((ed1.flx[,1] >=5869.5) & (ed1.flx[,1]<=5892))|     # 2016
    ((ed1.flx[,1] >=6012) & (ed1.flx[,1]<=6018))|
    ((ed1.flx[,1] >=6116) & (ed1.flx[,1]<=6129))|
    ((ed1.flx[,1] >=6116) & (ed1.flx[,1]<=6129))|
    ((ed1.flx[,1] >=6170.5) & (ed1.flx[,1]<=6200))|
    
    ((ed1.flx[,1] >=6200) & (ed1.flx[,1]<=6220))|   # 2017
    ((ed1.flx[,1] >=6305) & (ed1.flx[,1]<=6309))|
    ((ed1.flx[,1] >=6371) & (ed1.flx[,1]<=6379))|
    ((ed1.flx[,1] >=6553) & (ed1.flx[,1]<=6558))|
    
    ((ed1.flx[,1] >=6695) & (ed1.flx[,1]<=6701))|   # 2018
    ((ed1.flx[,1] >=6748) & (ed1.flx[,1]<=6766))|
    ((ed1.flx[,1] >=6792) & (ed1.flx[,1]<=6852))|
    ((ed1.flx[,1] >=6870) & (ed1.flx[,1]<=6907))|
    ((ed1.flx[,1] >=6870) & (ed1.flx[,1]<=6907))|
    ((ed1.flx[,1] >=6923.5) & (ed1.flx[,1]<=6937.5))|
    ((ed1.flx[,1] >=6691) & (ed1.flx[,1]<=6693))|
    
    ((ed1.flx[,1] >=6937.5) & (ed1.flx[,1]<=6956))|   # 2019
    ((ed1.flx[,1] >=7002.5) & (ed1.flx[,1]<=7005.5))|
    ((ed1.flx[,1] >=7147) & (ed1.flx[,1]<=7151))|
    ((ed1.flx[,1] >=7281) & (ed1.flx[,1]<=7282))|
    ((ed1.flx[,1] >=7286) & (ed1.flx[,1]<=7287))|
    ((ed1.flx[,1] >=7310) & (ed1.flx[,1]<=7316))|
    ((ed1.flx[,1] >=7344) & (ed1.flx[,1]<=7349))|
    ((ed1.flx[,1] >=7355) & (ed1.flx[,1]<=7360))|
    ((ed1.flx[,1] >=7409) & (ed1.flx[,1]<=7420))|
    ((ed1.flx[,1] >=7620) & (ed1.flx[,1]<=7621))|
    ((ed1.flx[,1] >=7634) & (ed1.flx[,1]<=7637))
}else{
  bad <- ((ed1.flx[,1] >=1268.7)  & (ed1.flx[,1]<=1274.5))|   #EA
    ((ed1.flx[,1] >=1424.5)  & (ed1.flx[,1]<=1429))|
    ((ed1.flx[,1] >=1589)    & (ed1.flx[,1]<=1600))|
    ((ed1.flx[,1] >=1802.5)  & (ed1.flx[,1]<=1805.8))|
    ((ed1.flx[,1] >=1806.7)  & (ed1.flx[,1]<=1811))|
    ((ed1.flx[,1] >=1816.5)  & (ed1.flx[,1]<=1821))|
    
    ((ed1.flx[,1] >=1827)    & (ed1.flx[,1]<=1840))|      # 2005
    ((ed1.flx[,1] >=1848.3)  & (ed1.flx[,1]<=1851.7))|
    ((ed1.flx[,1] >=1858.5)  & (ed1.flx[,1]<=1859.6))|
    ((ed1.flx[,1] >=1874.5)    & (ed1.flx[,1]<=1880))
}
points(ed1.flx[bad,1],ed1.flx[bad,"h2o.mmol.m"],type="l",col="blue",pch=18)#,xlim=range(ed1.flx[1,1]:ed1.flx[500,1]))
ed1.flx[bad,"h2o.mmol.m"] <- NA
ed1.flx[bad,"h2o.v"] <- NA

bad <- ((ed1.flx[,"h2o.mmol.m"] >=48)|(ed1.flx[,"h2o.mmol.m"] <=0))
ed1.flx[bad,"h2o.mmol.m"] <- NA

#==========================================================================================#
# ## RH and tair.c
# #==========================================================================================#
# bad <- ((ed1.flx[,"tamb.c"]  < 18) | (ed1.flx[,"tamb.c"] >  34)) |
#   (ed1.flx[,1]               > 3400)
# ed1.flx[bad,"tamb.c"]        <- NA
# 
# bad <- ((ed1.flx[,"rh.tdew"]  < 15) | (ed1.flx[,"rh.tdew"] >  35)) |
#   (ed1.flx[,1]                > 3400)
# ed1.flx[bad,"rh.tdew"]        <- NA

bad <- ((flagEB==1)&(ed1.flx[,1]<1952))
ed1.flx[bad,"rh.tdew"] <- NA
ed1.flx[bad,"tamb.c"]  <- NA # air temperature is incorrect

if (flagEB!=1){
  bad <- ((ed1.flx[,1]>1)&(ed1.flx[,1]<2500));
  plot(ed1.flx[bad,1], ed1.flx[bad,"rh.tdew"],type="l",col="red")
  # points(ed1.flx[bad,1], ed1.flx[bad,"tamb.c"],type="l")
  
  bad <- ((ed1.flx[,1]  > 1000) & (ed1.flx[,1] <  1020))
  points(ed1.flx[bad,1], ed1.flx[bad,"rh.tdew"],type="l",col="green"); ed1.flx[bad,"rh.tdew"]        <- NA
  bad <- ((ed1.flx[,1]  > 1414) & (ed1.flx[,1] <  1500))
  points(ed1.flx[bad,1], ed1.flx[bad,"rh.tdew"],type="l",col="green"); ed1.flx[bad,"rh.tdew"]        <- NA
  bad <- ((ed1.flx[,1]  > 1980) & (ed1.flx[,1] <  2002))
  points(ed1.flx[bad,1], ed1.flx[bad,"rh.tdew"],type="l",col="green"); ed1.flx[bad,"rh.tdew"]        <- NA

  bad <- ((ed1.flx[,"rh.tdew"]  < 17) | (ed1.flx[,"rh.tdew"] >  28))
  ed1.flx[bad,"rh.tdew"]        <- NA
}

#==========================================================================================#
#                Air Temperature                                                           #
#==========================================================================================#
pf.clm.gmt.vec   <- year.k67(pf.clm)  #function gets the time series values for year and day
pf.clm.gmt.date  <- as.Date(pf.clm.gmt.vec[,"gmt"],format = "%Y %j",origin=paste(pf.clm.gmt.vec[,"yr"],1))
pf.clm.JD    <- as.integer(format(pf.clm.gmt.date,"%j"));          # floor(gmt.vec[,"gmt"])
pf.clm.HR    <- as.integer((pf.clm.gmt.vec[,"gmt"] - pf.clm.JD)*24);
pf.clm.HRMI  <- round((pf.clm.gmt.vec[,"gmt"] - floor(pf.clm.gmt.vec[,"gmt"]))*24,digit = 2)
pf.clm.MM    <- as.integer(format(pf.clm.gmt.date,"%m"));

bad <- is.infinite(pf.clm[,"tair1.c"]);    pf.clm[bad,"tair1.c"] <- NA
bad <- is.infinite(pf.clm[,"tair2"]);      pf.clm[bad,"tair2"] <- NA
bad <- is.infinite(pf.clm[,"tair3"]);      pf.clm[bad,"tair3"] <- NA
bad <- is.infinite(pf.clm[,"tair4"]);      pf.clm[bad,"tair4"] <- NA
bad <- is.infinite(pf.clm[,"tair5"]);      pf.clm[bad,"tair5"] <- NA
bad <- is.infinite(pf.clm[,"tair6"]);      pf.clm[bad,"tair6"] <- NA
bad <- is.infinite(pf.clm[,"tair7"]);      pf.clm[bad,"tair7"] <- NA
bad <- is.infinite(pf.clm[,"tair8"]);      pf.clm[bad,"tair8"] <- NA

bad <- (pf.clm[,"tair1.c"] <= 20) | (pf.clm[,"tair1.c"] >=  38)
pf.clm[bad,"tair1.c"]     <- NA
bad <- (pf.clm[,"tair2"]  <= 20) | (pf.clm[,"tair2"] >=  38)
pf.clm[bad,"tair2"]       <- NA
bad <- (pf.clm[,"tair3"]  <= 20) | (pf.clm[,"tair3"] >= 38)
pf.clm[bad,"tair3"]       <- NA
bad <- (pf.clm[,"tair4"]  <= 20) | (pf.clm[,"tair4"] >= 38) 
pf.clm[bad,"tair4"]       <- NA
bad <- (pf.clm[,"tair5"]  <= 20) | (pf.clm[,"tair5"] >= 38) 
pf.clm[bad,"tair5"]       <- NA
bad <- (pf.clm[,"tair6"]  <= 20) | (pf.clm[,"tair6"] >= 38) 
pf.clm[bad,"tair6"]       <- NA
bad <- (pf.clm[,"tair7"]  <= 20) | (pf.clm[,"tair7"] >= 38)
pf.clm[bad,"tair7"]       <- NA
bad <- (pf.clm[,"tair8"]  <= 20) | (pf.clm[,"tair8"] >= 38)
pf.clm[bad,"tair8"]       <- NA

bad <- (pf.clm[,1]        >= 576  & pf.clm[,1]          <= 596) |
  (pf.clm[,1]             >= 855  & pf.clm[,1]          <= 865) |
  (pf.clm[,1]             >= 3400 & pf.clm[,1]          <= 3433) |
  (pf.clm[,1]             >= 4118 & pf.clm[,1]          <= 4240) |
  (pf.clm[,1]             >= 6150 & pf.clm[,1]          <= 6160) |
  (pf.clm[,1]             >= 6507 & pf.clm[,1]          <= 6509) |
  (pf.clm[,1]             >= 6812.8 & pf.clm[,1]        <= 6825) |
  (pf.clm[,1]             >= 6894 & pf.clm[,1]          <= 6899) |
  (pf.clm[,1]             >= 7020 & pf.clm[,1]          <= 7160) 
pf.clm[bad,"tair1.c"]     <- NA
bad <-  (pf.clm[,1]        >= 493  & pf.clm[,1]        <= 500) |
  (pf.clm[,1]             >= 576  & pf.clm[,1]         <= 596) |
  (pf.clm[,1]             >= 3973 & pf.clm[,1]         <= 3985) |
  (pf.clm[,1]             >= 4528 & pf.clm[,1]         <= 4560) |
  (pf.clm[,1]             >= 4851 & pf.clm[,1]         <= 4861) |
  (pf.clm[,1]             >= 6145 & pf.clm[,1]         <= 6160) |
  (pf.clm[,1]             >= 6035 & pf.clm[,1]         <= 6037) |
  (pf.clm[,1]             >= 6507 & pf.clm[,1]         <= 6509) 
pf.clm[bad,"tair2"]       <- NA
bad <- (pf.clm[,1]        >= 576  & pf.clm[,1]          <= 596) |
  (pf.clm[,1]             >= 3973 & pf.clm[,1]        <= 3985) |
  (pf.clm[,1]             >= 4127 & pf.clm[,1]        <= 4185) |
  (pf.clm[,1]             >= 6096 & pf.clm[,1]        <= 6104) |
  (pf.clm[,1]             >= 6145 & pf.clm[,1]        <= 6160) |
  (pf.clm[,1]             >= 6507 & pf.clm[,1]        <= 6509) 
pf.clm[bad,"tair3"]       <- NA
bad <- (pf.clm[,"tair4"]        >= 36)|
  (pf.clm[,1]             >= 540  & pf.clm[,1]        <= 542) |
  (pf.clm[,1]             >= 576  & pf.clm[,1]        <= 596) |
  (pf.clm[,1]             >= 3973 & pf.clm[,1]        <= 3985) |
  (pf.clm[,1]             >= 4127 & pf.clm[,1]        <= 4185) |
  (pf.clm[,1]             >= 6096 & pf.clm[,1]        <= 6104) |
  (pf.clm[,1]             >= 6145 & pf.clm[,1]        <= 6160) |
  (pf.clm[,1]             >= 6507 & pf.clm[,1]        <= 6509) 
pf.clm[bad,"tair4"]       <- NA
bad <- (pf.clm[,1]        >= 576  & pf.clm[,1]        <= 596) |
  (pf.clm[,1]             >= 3973 & pf.clm[,1]        <= 3985) |
  (pf.clm[,1]             >= 4127 & pf.clm[,1]        <= 4185) |
  (pf.clm[,1]             >= 4250 & pf.clm[,1]        <= 4270) |
  (pf.clm[,1]             >= 4370 & pf.clm[,1]        <= 4900) |
  (pf.clm[,1]             >= 6039 & pf.clm[,1]        <= 6044) |
  (pf.clm[,1]             >= 6096 & pf.clm[,1]        <= 6104) |
  (pf.clm[,1]             >= 6145 & pf.clm[,1]        <= 6160) |
  (pf.clm[,1]             >= 6318 & pf.clm[,1]        <= 6321) |
  (pf.clm[,1]             >= 6507 & pf.clm[,1]        <= 6509)  
pf.clm[bad,"tair5"]       <- NA
bad <- (pf.clm[,1]        >= 493  & pf.clm[,1]        <= 500) |
  (pf.clm[,1]             >= 576  & pf.clm[,1]        <= 596) |
  (pf.clm[,1]             >= 3973 & pf.clm[,1]        <= 3985) |
  (pf.clm[,1]             >= 4127 & pf.clm[,1]        <= 4185) |
  (pf.clm[,1]             >= 4416 & pf.clm[,1]        <= 4447) |
  (pf.clm[,1]             >= 4570 & pf.clm[,1]        <= 4630) |
  (pf.clm[,1]             >= 5668 & pf.clm[,1]        <= 5678) |
  (pf.clm[,1]             >= 6096 & pf.clm[,1]        <= 6104) |
  (pf.clm[,1]             >= 6145 & pf.clm[,1]        <= 6160) |
  (pf.clm[,1]             >= 6318 & pf.clm[,1]        <= 6321) |
  (pf.clm[,1]             >= 6507 & pf.clm[,1]        <= 6509) |
  (pf.clm[,1]             >= 7457 & pf.clm[,1]        <= 7518) 
pf.clm[bad,"tair6"]       <- NA
bad <- (pf.clm[,1]        >= 576  & pf.clm[,1]        <= 596) |
  (pf.clm[,1]             >= 3658 & pf.clm[,1]        <= 3668) |
  (pf.clm[,1]             >= 3907 & pf.clm[,1]        <= 3985) |
  (pf.clm[,1]             >= 3980 & pf.clm[,1]        <= 4300) |
  (pf.clm[,1]             >= 6096 & pf.clm[,1]        <= 6104) |
  (pf.clm[,1]             >= 6145 & pf.clm[,1]        <= 6160) |
  (pf.clm[,1]             >= 6507 & pf.clm[,1]        <= 6509) |
  (pf.clm[,1]             >= 7180 & pf.clm[,1]        <= 7530)
pf.clm[bad,"tair7"]       <- NA
bad <- (pf.clm[,1]        >= 504  & pf.clm[,1]        <= 505) |
  (pf.clm[,1]             >= 576  & pf.clm[,1]        <= 596) |
  (pf.clm[,1]             >= 3973 & pf.clm[,1]        <= 3985) |
  (pf.clm[,1]             >= 4127 & pf.clm[,1]        <= 4185) |
  (pf.clm[,1]             >= 5538 & pf.clm[,1]        <= 5544) |
  (pf.clm[,1]             >= 6017 & pf.clm[,1]        <= 6021) |
  (pf.clm[,1]             >= 6096 & pf.clm[,1]        <= 6104) |
  (pf.clm[,1]             >= 6145 & pf.clm[,1]        <= 6160) |
  (pf.clm[,1]             >= 6507 & pf.clm[,1]        <= 6509) |
  (pf.clm[,1]             >= 6100)
pf.clm[bad,"tair8"]       <- NA

#---------------------------------------------------------------------------------------#
#tasp fill and clean
#---------------------------------------------------------------------------------------#
vars.pfclm = c("tair1.c"          # PROFILE       # Tair1
               ,"tair2"           #               # Tair2, Tasp
               ,"tair3"           #               # Tair3
               ,"tair4"           #               # Tair4
               ,"tair5"           #               # Tair5
               ,"tair6"           #               # Tair6
               ,"tair7"           #               # Tair7
               ,"tair8"           #               # Tair8
)

ll <- ncol(ed1.flx)
kk = match(trunc(ed1.flx[,1]*1000), trunc(pf.clm[,1]*1000))
for (k in seq(along=vars.pfclm)){
  ed1.flx = cbind(ed1.flx,pf.clm[kk,vars.pfclm[k]])
  colnames(ed1.flx)[k+ll]  = vars.pfclm[k]
}

# 20241208 commented
#if (flagEB==1) {   # air temperature is incorrect
#  bad <- ((ed1.flx[,1]<2500));
#  ed1.flx[bad,"tamb.c"] <- ed1.flx[bad,"tair2"]
#}


#---------------------------------------------------------------------------------------#
#    Calculate RH                                                                       #
#---------------------------------------------------------------------------------------#
#RH <- 100-(5*(ed1.flx[,"tamb.c"]-ed1.flx[,"rh.tdew"]));    RH[RH>105] <- NA
#RH[is.na(ed1.flx[,"rh.tdew"])] <- NA;                      
RH.keep <- ed1.flx[,"rh.tdew"];                            Tair.keep <- ed1.flx[,"tamb.c"];

if (flagEB==1){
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
  
  }else{
  bad <- ((ed1.flx[,1]<2500));
  plot(ed1.flx[bad,1],RH[bad],type="l")
}

RH <- RH.keep
RH <- RH/100
ed1.flx <- cbind(ed1.flx,RH)

## ............................................................
# tasp             <- ed1.flx[,"tamb.c"]
tasp             <- ed1.flx[,"tair2"]

if (length(ed1.flx[!is.na(ed1.flx[,"tamb.c"]),"tamb.c"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair2 <- lm(tasp~ed1.flx[,"tamb.c"])
  coeffs <- coefficients(reg.tasp.tair2); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.flx[fill.ta,"tamb.c"])+coeffs[1]         #fill using tair2
}

if (length(ed1.flx[!is.na(ed1.flx[,"tair1.c"]),"tair1.c"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair1 <- lm(tasp~ed1.flx[,"tair1.c"])
  coeffs <- coefficients(reg.tasp.tair1); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.flx[fill.ta,"tair1.c"])+coeffs[1]        #fill using tair1
}

if (length(ed1.flx[!is.na(ed1.flx[,"tair3"]),"tair3"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair3 <- lm(tasp~ed1.flx[,"tair3"])
  coeffs <- coefficients(reg.tasp.tair3); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.flx[fill.ta,"tair3"])+coeffs[1]         #fill using tair3
}

if (length(ed1.flx[!is.na(ed1.flx[,"tair4"]),"tair4"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair4 <- lm(tasp~ed1.flx[,"tair4"])
  coeffs <- coefficients(reg.tasp.tair4); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.flx[fill.ta,"tair4"])+coeffs[1]         #fill using tair4
}

if (length(ed1.flx[!is.na(ed1.flx[,"tair5"]),"tair5"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair5 <- lm(tasp~ed1.flx[,"tair5"])
  coeffs <- coefficients(reg.tasp.tair5); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.flx[fill.ta,"tair5"])+coeffs[1]         #fill using tair5
}

if (length(ed1.flx[!is.na(ed1.flx[,"tair6"]),"tair6"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair6 <- lm(tasp~ed1.flx[,"tair6"])
  coeffs <- coefficients(reg.tasp.tair6); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.flx[fill.ta,"tair6"])+coeffs[1]         #fill using tair6
}

# if (length(ed1.flx[!is.na(ed1.flx[,"t.c"]),"t.c"])) {
#   fill.ta        <- ((is.na(tasp))&(ed1.flx[,1]>6200))
#   reg.tasp.tcsat <- lm(tasp~ed1.flx[,"t.c"])
#   coeffs <- coefficients(reg.tasp.tcsat); coeffs
#   tasp[fill.ta]  <- (coeffs[2]*ed1.flx[fill.ta,"t.c"])+coeffs[1]           #fill using temp anemometer
# }
#
# if (length(ed1.flx[!is.na(ed1.flx[,"t.c"]),"t.c"])) {
#   fill.ta        <- ((is.na(tasp))&(ed1.flx[,1]>5900)&(ed1.flx[,1]<6200))
#   reg.tasp.tcsat <- lm(tasp~ed1.flx[,"t.c"])
#   coeffs <- coefficients(reg.tasp.tcsat); coeffs
#   tasp[fill.ta]  <- (coeffs[2]*ed1.flx[fill.ta,"t.c"])+coeffs[1]           #fill using tanemometer
# }
#
# fill.ta        <- ((is.na(tasp))&(ed1.flx[,1]<5300))
# reg.tasp.tcsat <- lm(tasp~ed1.flx[,"t.c"])
# coeffs <- coefficients(reg.tasp.tcsat); coeffs
# tasp[fill.ta]  <- (coeffs[2]*ed1.flx[fill.ta,"t.c"])+coeffs[1]           #fill using tanemometer

tasp[(tasp < 15) | (tasp > 50)]  <- NA
tasp.fill <- tasp;                   #tasp.fill      <- fill.daycycle(tasp,MM,HRMI)
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
#    Calculate VPD                                                                      #
#---------------------------------------------------------------------------------------#
A0 = 6.107799961;       A1 = 4.436518521e-1;        A2 = 1.428945805e-2;
A3 = 2.650648471e-4;    A4 = 3.031240396e-6;        A5 = 2.034080948e-8;
A6 = 6.136820929e-11;
R  = 0.28704                                  #R specific gas constant = 0.287 kJ kg-1 K-1
e_sat <- 0.1*(A0+tasp.fill*(A1+tasp.fill*(A2+tasp.fill*(A3+tasp.fill*(A4+tasp.fill*(A5+tasp.fill*A6))))))
xout  <- ed1.flx[,"jdstart.gmt"]
x     <- ed1.flx[,"jdstart.gmt"];         y <- e_sat
e_sat <- approx(x, y, xout, method="constant", n=50,rule = 1, f = 0, ties = mean)$y

#  atmospheric pressure ...................................................
bad   <- ((gd.clm[,"pamb"]  <= 720)  | (gd.clm[,"pamb"] >= 740) | (gd.clm[,"pamb"] ==0))
gd.clm[bad,"pamb"]          <-  NA

vars.clm <- c("pamb")
ll <- ncol(ed1.flx)
kk = match(trunc(ed1.flx[,1]*1000), trunc(gd.clm[,1]*1000))
for (k in seq(along=vars.clm)){
  ed1.flx = cbind(ed1.flx,gd.clm[kk,vars.clm[k]])
  colnames(ed1.flx)[k+ll]  = vars.clm[k]
}

pamb.pa <- ed1.flx[,"pamb"] * 133.32237                                    # Torr to pascals
dummy1  <- mean(pamb.pa[(ed1.flx[,1]>5800)&(ed1.flx[,1]<6150)], na.rm=T);
dummy2  <- mean(pamb.pa[(ed1.flx[,1]>6300)&(ed1.flx[,1]<7050)], na.rm=T);
pamb.pa[(ed1.flx[,1]>5800)&(ed1.flx[,1]<6150)] <- dummy2-dummy1+pamb.pa[(ed1.flx[,1]>5800)&(ed1.flx[,1]<6150)]

pamb.pa <- fill.interpol(pamb.pa)
pamb.pa <- fill.daycycle(pamb.pa,MM,HRMI)
#.......................................................................................#


#.......Calculate water vapor pressure using IRGASON measurements.......................#
bad <-  (ed1.flx[,"cal"]>10)
ed1.flx[bad,"h2o.mmol.m"] <- NA;   
x   <- fill.interpol(ed1.flx[,"h2o.mmol.m"]); ed1.flx[bad,"h2o.mmol.m"] <- x[bad]

x <- spike.detection(ed1.flx[,"h2o.mmol.m"],7);    ed1.flx[,"h2o.mmol.m"] <- x;
x <- fill.interpol(ed1.flx[,"h2o.mmol.m"]);        ed1.flx[bad,"h2o.mmol.m"] <- x[bad]
points(ed1.flx[,1],ed1.flx[,"h2o.mmol.m"],type="l",col="red") #,xlim=range(ed1.flx[1,1]:ed1.flx[500,1]))

h2o.mix <- ed1.flx[,"h2o.mmol.m"] * 1e-3*18.016/0.02895;      # (g h2o/ kg dry air)

plot(ed1.flx[,1],h2o.mix, pch=18,ylim=range(0:40),xlim=range(min(ed1.flx[,1],rm.na=TRUE):max(ed1.flx[,1],rm.na=TRUE)))
if (flagEB==1) {
  h2o.mix[(h2o.mix>27)&(ed1.flx[,1]>=1200)&(ed1.flx[,1]<=1600)] <- NA
  h2o.mix[(h2o.mix>26)&(ed1.flx[,1]>=1600)&(ed1.flx[,1]<=1800)] <- NA
  h2o.mix[(h2o.mix>25)&(ed1.flx[,1]>=1800)&(ed1.flx[,1]<=1900)] <- NA
  h2o.mix[(h2o.mix>30)&(ed1.flx[,1]<=3000)] <- NA
  h2o.mix[(h2o.mix>22.5)&(ed1.flx[,1]>=3000)&(ed1.flx[,1]<=4000)] <- NA
  h2o.mix[(h2o.mix>21.5)&(ed1.flx[,1]>=4000)&(ed1.flx[,1]<=5000)] <- NA
  h2o.mix[(h2o.mix>23)&(ed1.flx[,1]>=5000)&(ed1.flx[,1]<=6000)] <- NA
  h2o.mix[(h2o.mix>20)&(ed1.flx[,1]>=6000)&(ed1.flx[,1]<=6800)] <- NA
  h2o.mix[(h2o.mix>8)&(ed1.flx[,1]>=6800)&(ed1.flx[,1]<=6917)] <- NA
  h2o.mix[(h2o.mix>25)&(ed1.flx[,1]>=6917)&(ed1.flx[,1]<=6930)] <- NA
  h2o.mix[(h2o.mix>8)&(ed1.flx[,1]>=6930)&(ed1.flx[,1]<=7003)] <- NA
  h2o.mix[(ed1.flx[,1]>=7310)&(ed1.flx[,1]<=7316)] <- NA
  h2o.mix[(ed1.flx[,1]>=7300)&(ed1.flx[,1]<=7305)] <- NA
  h2o.mix[(ed1.flx[,1]>=7409)&(ed1.flx[,1]<=7420)] <- NA
  h2o.mix[((ed1.flx[,1] >=7634) & (ed1.flx[,1]<=7637))] <- NA
  h2o.mix[(h2o.mix>6.5)&(ed1.flx[,1]>=7845.1)&(ed1.flx[,1]<=7882)] <- NA
  h2o.mix[(h2o.mix>6)&(ed1.flx[,1]>=7930)&(ed1.flx[,1]<=7950)] <- NA
}else{
  h2o.mix[(h2o.mix>27)&(ed1.flx[,1]>=1200)&(ed1.flx[,1]<=1600)] <- NA
  h2o.mix[(h2o.mix>26)&(ed1.flx[,1]>=1600)&(ed1.flx[,1]<=1800)] <- NA
  h2o.mix[(h2o.mix>25)&(ed1.flx[,1]>=1800)&(ed1.flx[,1]<=1900)] <- NA
  h2o.mix[(h2o.mix>30)&(ed1.flx[,1]<=3000)] <- NA
}
points(ed1.flx[,1],h2o.mix,ylim=range(0:28),pch=18,col="orange")

e_air <- (h2o.mix*((pamb.pa/1000)/100)/(h2o.mix+622))*10^2   # vapor pressure (mb) then x10^6
RH.noncal <- e_air/e_sat;                   RH.noncal[RH.noncal>1.5] <- NA;
x <- spike.detection(RH.noncal,7);          RH.noncal <- x;
x <- bad.neighbor(RH.noncal);               RH.noncal <- x;
RH.noncal <- fill.interpol(x)

VPD       <- e_sat*(1-RH);                      # vapour pressure deficit;
#---------------------------------------------------------------------------------------#
#
#
#---------------------------------------------------------------------------------------#
plot(ed1.flx[,1],e_sat,type="l",ylim=range(2:6),xlim=range(min(ed1.flx[,1],na.rm=TRUE):max(ed1.flx[,1],na.rm=TRUE)))
points(ed1.flx[,1],e_air,col="cyan",type="l",ylim=range(2:6),xlim=range(min(ed1.flx[,1],na.rm=TRUE):max(ed1.flx[,1],na.rm=TRUE)))

e_air.max <- rep(NA,length(gmt.date.count));         e_sat.min <- rep(NA,length(gmt.date.count))
for  (k in seq(along=gmt.date.count)){
  e_sat.min[k] <- min(e_air[floor(ed1.flx[,1])==gmt.date.count[k]], na.rm=T)
  e_air.max[k] <- max(e_air[floor(ed1.flx[,1])==gmt.date.count[k]], na.rm=T)
}
points(gmt.date.count,e_sat.min,col="red")
points(gmt.date.count,e_air.max,col="orange")
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
h2o.mix_sat = (621.9907*e_sat)/((pamb.pa/1000)-e_sat)

plot(ed1.flx[,1],h2o.mix_sat,type="l",ylim=range(0:60),xlim=range(min(ed1.flx[,1],na.rm=TRUE):max(ed1.flx[,1],na.rm=TRUE)))
points(ed1.flx[,1],h2o.mix,col="cyan",type="l",ylim=range(0:60),xlim=range(min(ed1.flx[,1],na.rm=TRUE):max(ed1.flx[,1],na.rm=TRUE)))

h2o.mix.max <- rep(NA,length(gmt.date.count));       h2o.mix_sat.min <- rep(NA,length(gmt.date.count))
for  (k in seq(along=gmt.date.count)){
  h2o.mix_sat.min[k] <- min(h2o.mix_sat[floor(ed1.flx[,1])==gmt.date.count[k]], na.rm=T)
  h2o.mix.max[k]     <- max(h2o.mix[floor(ed1.flx[,1])==gmt.date.count[k]], na.rm=T)
}
points(gmt.date.count,h2o.mix_sat.min,col="red")
points(gmt.date.count,h2o.mix.max,col="orange")
#---------------------------------------------------------------------------------------#

#---------------------------------------------------------------------------------------#
# Compare with RH measured if available
plot(ed1.flx[,1],RH.noncal,type="l",ylim=range(0:2),xlim=range(min(ed1.flx[,1],rm.na=TRUE):max(ed1.flx[,1],rm.na=TRUE)))
points(ed1.flx[,1],RH,type="l",ylim=range(0:2),col="green")

RH.max <- rep(NA,length(gmt.date.count));   RH.measured <- rep(NA,length(gmt.date.count));
for  (k in seq(along=gmt.date.count)){
  k+1
  RH.max[k]      <- max(RH.noncal[floor(ed1.flx[,1])==gmt.date.count[k]], na.rm=T)
  RH.measured[k] <- max(RH[floor(ed1.flx[,1])==gmt.date.count[k]], na.rm=T)
}
points(gmt.date.count,RH.max,col="orange")
points(gmt.date.count,RH.measured,col="red")

RH.segment <- rep(NA,length(segment));          RH.segment.measured <- rep(NA,length(segment));
for  (k in seq(from = 1, to = length(segment)-1, along=segment)){
  x <- (gmt.date.count>segment[k])&(gmt.date.count<segment[k+1])
  y <- (ed1.flx[,1]>segment[k])&(ed1.flx[,1]<segment[k+1])
  z <- rm.outlier(RH.max[x],2);
  RH.segment[k]     <- max(z, na.rm=TRUE)
  z <- rm.outlier(RH.measured[x],2);
  RH.segment.measured[k]     <- max(z, na.rm=TRUE)
  plot(ed1.flx[y,1],RH[y],type="l",ylim=range(0:2),xlim=range(segment[k]:segment[k+1]))
  points(gmt.date.count[x],RH.max[x],col="orange")
  points(gmt.date.count[x],z,col="red")
  points(segment[k]+10,RH.segment[k],col="cyan",pch=19)
}

bad <- ((is.infinite(RH.segment))|(is.na(RH.segment)));                      RH.segment[bad] <- 1
bad <- ((is.infinite(RH.segment.measured))|(is.na(RH.segment.measured)));    RH.segment.measured[bad] <- 1
plot( RH.segment.measured); points( RH.segment,col="red")

RH.multipler <- RH.segment.measured/RH.segment        # measured by the system
x <- ((RH.segment<=1.1)|(RH.segment>=0.98));         RH.multipler[x] <- 1
RH.multipler[RH.segment>=1.1] <- RH.segment.measured[RH.segment>=1.1]/RH.segment[RH.segment>=1.1]
RH.multipler[RH.segment<=0.98] <- RH.segment.measured[RH.segment<=0.98]/RH.segment[RH.segment<=0.98]
points(RH.multipler,col="green")
# x <- ((RH.segment>1.02)&(RH.segment<0.98));    RH.multipler[x] <- 1
# y <- RH.segment.measured;          y[(is.na(RH.segment.measured))|(is.infinite(RH.segment.measured))] <- 1.05
# x <- RH.segment>=1.02;             RH.multipler[x] <- y/RH.segment[x]
# y <- RH.segment.measured;          y[(is.na(RH.segment.measured))|(is.infinite(RH.segment.measured))] <- 0.98
# x <- RH.segment<=0.98;             RH.multipler[x] <- y/RH.segment[x]

h2o.mix       <- ed1.flx[,"h2o.mmol.m"] * 1e-3*18.016/0.02895      # (g h2o/ kg dry air)
h2o.corrected <- rep(NA,length(h2o.mix));
RH.cal        <- RH.noncal
for  (k in seq(from = 1, to = length(segment)-1, along=segment)){
  # x <- (gmt.date.count>segment[k])&(gmt.date.count<segment[k+1])
  y <- (ed1.flx[,1]>segment[k])&(ed1.flx[,1]<segment[k+1])
  z <- rm.outlier(h2o.mix[y],3);
  w <- RH.noncal[y];
  h2o.corrected[y]   <- z*RH.multipler[k]
  RH.cal[y]          <- w*RH.multipler[k]
}

plot(ed1.flx[,1],RH.noncal,type="l",ylim=range(0:1.1),xlim=range(min(ed1.flx[,1],na.rm=TRUE):max(ed1.flx[,1],na.rm=TRUE)))
points(ed1.flx[,1],RH.cal,col="orange",pch=18)
bad<-((ed1.flx[,1]>7309)&(ed1.flx[,1]<7314.5))
# bad<-((ed1.flx[,1]>7344)&(ed1.flx[,1]<7349))
# bad<-((ed1.flx[,1]>7355)&(ed1.flx[,1]<7360))
points(ed1.flx[bad,1],RH.cal[bad],col="green",pch=18)

plot(ed1.flx[,1],h2o.mix,type="l",ylim=range(0:50))
points(ed1.flx[,1],h2o.corrected,col="orange",pch=9)
points(ed1.flx[,1],h2o.mix,pch=19,col="red",ylim=range(0:50))

# Force
# 3100     0.903098544467211
# 3148.8     0.903098544467211
# 3153.7     0.903098544467211
# 6916     2.18043884033818
#
table.ebH2O.multiply <- cbind(segment,RH.multipler)
if (flagEB==1) {
  out.file <- "EBh2ocal.inp"
}else{
  out.file <- "EAh2ocal.inp"
}
write.table(table.ebH2O.multiply,paste(out.dir,out.file,sep=""),sep=",",row.names=F)

print("End eddy QAQC H2O")
# -----------------------------------------------------------------------------------------#

# -----------------------------------------------------------------------------------------#
# -----------------------------------------------------------------------------------------#
# Profile
# -----------------------------------------------------------------------------------------#
# -----------------------------------------------------------------------------------------#
if (flagPF==1) {
  #==========================================================================================#
  #                 Date vectors and calculations                                            #
  #==========================================================================================#
  #remove level other than 2.................................................................#
  nt  <- (pf.co2[,"level"] == 2);
  x   <- pf.co2[nt,];                      pf.co2 <- x;
  #..........................................................................................#
  pf.co2.gmt.vec   <- year.k67(pf.co2)  #function gets the time series values for year and day
  pf.co2.gmt.date  <- as.Date(pf.co2.gmt.vec[,"gmt"],format = "%Y %j",origin=paste(pf.co2.gmt.vec[,"yr"],1))
  pf.co2.JD <- as.integer(format(pf.co2.gmt.date,"%j"));          # floor(gmt.vec[,"gmt"])
  pf.co2.HR <- as.integer((pf.co2.gmt.vec[,"gmt"] - pf.co2.JD)*24);
  pf.co2.HRMI <- round((pf.co2.gmt.vec[,"gmt"] - floor(pf.co2.gmt.vec[,"gmt"]))*24,digit = 2)
  pf.co2.MM   <- as.integer(format(pf.co2.gmt.date,"%m"));
  pf.co2.gmt.day.count  <- unique(floor(pf.co2[,1]));    # count day
  
  #calculates the TOA radiation
  So  <- solar.rad(pf.co2.JD,pf.co2.HRMI-utm,lat,lon)
  
  #remove calibration values.................................................................#
  ll <- ncol(pf.co2)
  kk <- match(trunc(pf.co2[,1]*100),trunc(ed1.flx[,1]*100))
  x  <- ed1.flx[kk,"cal"]
  pf.co2 <- cbind(pf.co2,x);
  colnames(pf.co2)[ll+1] <- "cal"
  # }
  
  xout   <- pf.co2[,"jdstart.gmt"]
  x      <- pf.co2[,"jdstart.gmt"];               y <- pf.co2[,"cal"]
  # pf.cal <- approx(x, y, xout, method="linear", n=50,
  #                  rule = 1, f = 0, ties = mean)$y
  for  (k in seq(from = 2, to = length(y))) {
    w = y[k];       kk = 1;
    if (is.na(w)) {
      w  = y[k-kk]
      kk = kk+1;
    }
    y[k] = w;
  }
  pf.co2[,"cal"] <- y
  
  nt     <- (pf.co2[,"cal"]>=10)
  plot(pf.co2[,1],pf.co2[,"h2o.ppt"], pch=18, xlim=range(900:1000),ylim=range(0:50))
  points(pf.co2[nt,1],pf.co2[nt,"h2o.ppt"], pch=18, col="red")
  points(pf.co2[,1],pf.co2[,"cal"], pch=18, col="red")
  
  pf.co2[nt,"h2o.ppt"]  <- NA;                 pf.co2[nt,"h2o.v"] <- NA
  x <- fill.interpol(pf.co2[,"h2o.ppt"]);      pf.co2[,"h2o.ppt"] <- x
  points(pf.co2[,1],pf.co2[,"h2o.ppt"],col="green",xlim=range(800:820))
  #...........................................................................................#
  
  #...........................................................................................#
  # good  <- !is.na(pf.co2[,"h2o.ppt"])
  # h2o.v <- pf.co2[good,"h2o.v"];          h2o.mmol.m <- pf.co2[good,"h2o.ppt"];
  # pf.gmt.date <- pf.co2[good,1];
  # pf.co2.JD <- pf.co2.JD[good];           pf.co2.HR <- pf.co2.HR[good];
  # pf.co2.HRMI <- pf.co2.HRMI[good];       pf.co2.MM <- pf.co2.MM[good];
  # pf.cal    <- pf.cal[good];
  h2o.v <- pf.co2[,"h2o.v"];                h2o.mmol.m <- pf.co2[,"h2o.ppt"];
  #...........................................................................................#
  
  #...........................................................................................#
  bad <- ((pf.co2[,1]>min(pf.co2[,1],na.rm=TRUE)) & (pf.co2[,1]<=max(pf.co2[,1],na.rm=TRUE)));
  plot(pf.co2[bad,1],h2o.v[bad],pch = 18,ylim=range(-3:-1))
  # identify(x,y,type="l",ylim=range(-3:1))
  bad  <- ((pf.co2[,"cal"]<=80)&((pf.co2[,1] >=1072) & (pf.co2[,1]<=2003)))
  points(pf.co2[bad,1],h2o.v[bad],type="p",ylim=range(-3:0),col="green")
  points(pf.clm[,1],pf.clm[,"rain"]*-0.2,type="l",ylim=range(-3:0),col="green")
  
  bad <- ((pf.co2[,"cal"]<=10)&((pf.co2[,1]>=730) & (pf.co2[,1]<=8000)))
  plot(pf.co2[bad,1],h2o.mmol.m[bad],pch = 18,ylim=range(10:40))
  # identify(pf.co2.gmt.date[bad],h2o.mmol.m[bad],type="l",ylim=range(0:50))
  bad <- ((pf.co2[,"cal"]<=80)&((pf.co2[,1] >=7056)&(pf.co2[,1]<=7068)))
  points(pf.co2[bad,1],h2o.mmol.m[bad],pch = 18,col="cyan")
  # bad <- ((ed1.flx[,"cal"]==0)&((ed1.flx[,1] >=900) & (ed1.flx[,1]<=1900)))
  # points(ed1.flx[bad,1],ed1.flx[bad,"h2o.mmol.m"],type="l",col="blue")
  points(pf.clm[,1],pf.clm[,"rain"]+10,type="l",ylim=range(-3:0),col="red")
  
  #==========================================================================================#
  #                 Set the segments values for pf.co2[,1]                                   #
  #==========================================================================================#
  segment <- c(730, 903, 978.7, 1062.3, 1072, 1185,         # 2002
               1274.5, 1341, 1358.271, 1426.7, 1557.8,      # 2003
               1597.891, 1601.739, 1612.683, 1615.655, 1628.197, 1629.641, 1634.711, 1638.558, 1651.78,
               1657.572, 1666.947, 1673.641,                # 2004
               1823, # 1827, 1840, 1848.3, 1851.7, 1858.5, 1859.6, 1874.5, 1880, 1973.5, 2180,    # 2005
               # 2300, 3100,                         # 2006 to 2008
               # 3148.8, 3153.7, 3177, 3261,         # 2008
               # 3347, 3427.4, 3429.7, 3511, 3518, 3581.292, 3588, 3617, # 2009
               3985, 3987.8, # 3803, 3830, 3897,     # 2010
               4177, 4278,                           # 2011
               4354, 4402.6, 4570, 4603, 4650, 4710.8, # , 4734,                     # 2012
               5803.4, 5803, 5895, # 5932.5, 5935.8, 5968.6, 5970.7, 5987.8, 5989.6, # 2016
               6200, #6309, 6379,6558,                      # 2017
               #             # 6923.5, 6937.5, 7002.5,7156,              # 2018
               7056, 7068,                                  # 2019
               7100, 7316, 7386,                             # 2020
               7600, 7800, 8000, 9000
  )

  #==========================================================================================#
  #plot(pf.co2.gmt.date,pf.co2[,"h2o.mmol.m"],col="blue") #,xlim=range(pf.co2[1,1]:pf.co2[500,1])#)
  bad <- (((pf.co2[,1] >=815) & (pf.co2[,1]<=817))|
            ((pf.co2[,1] >=900) & (pf.co2[,1]<=903))|
            ((pf.co2[,1] >=1061) & (pf.co2[,1]<=1062.3))|
            ((pf.co2[,1]>=1245.4)&(pf.co2[,1]<=1245.6))|
            ((pf.co2[,1] >=1267) & (pf.co2[,1]<=1274))|
            #
            ((pf.co2[,1] >=1816)    & (pf.co2[,1]<=1823))|      # 2005
            ((pf.co2[,1]>=1248.5)&(pf.co2[,1]<=1249))|
            #
            # ((pf.co2[,1] >=3244)  & (pf.co2[,1]<=3251))|        # 2008
            #
            # ((pf.co2[,1] >=3344)  & (pf.co2[,1]<=3347.5))|      # 2009
            #
            ((pf.co2[,1] >=3970) & (pf.co2[,1]<=3985))| # 2010
            #
            ((pf.co2[,1] >=4156.5) & (pf.co2[,1]<=4177))|     # 2011
            ((pf.co2[,1] >=4273.5) & (pf.co2[,1]<=4278))|
            ((pf.co2[,1] >=4342) & (pf.co2[,1]<=4354))|
            #
            ((pf.co2[,1] >=4597) & (pf.co2[,1]<=4603))|       # 2012
            ((pf.co2[,1] >=4704.5) & (pf.co2[,1]<=4710.8))|
            #
            ((pf.co2[,1] >=4738.) & (pf.co2[,1]<=5000.))|     # 2013 all out
            #
            ((pf.co2[,1] >=5565) & (pf.co2[,1]<=5569))|       # 2015
            ((pf.co2[,1] >=5677.5) & (pf.co2[,1]<=5803.4))|
            #
            ((pf.co2[,1] >=5840) & (pf.co2[,1]<=5892))|       # 2016
            #
            ((pf.co2[,1] >=6200) & (pf.co2[,1]<=6231))|       # 2017
            ((pf.co2[,1] >=7570) & (pf.co2[,1]<=7574)))   # 2019
  #
  # ((pf.co2[,1] >=6695) & (pf.co2[,1]<=6701))|     # 2018
  #
  # ((pf.co2[,1] >=6937.5) & (pf.co2[,1]<=6956))|   # 2019

  points(pf.co2[bad,1],h2o.mmol.m[bad],pch = 18,col="cyan")
  h2o.mmol.m[bad] <- NA;     pf.co2[bad,"h2o.v"] <- NA
  
  bad <- ((h2o.mmol.m >=48)|(h2o.mmol.m<=0))
  h2o.mmol.m[bad] <- NA
  
  x <- spike.detection(h2o.mmol.m,7);                 h2o.mmol.m <- x;
  x <- fill.interpol(h2o.mmol.m);                     h2o.mmol.m <- x
  points(pf.co2[,1],h2o.mmol.m,pch = 18,col="blue")#,xlim=range(pf.co2[1,1]:pf.co2[500,1]))
  #---------------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------------#
  #    Calculate VPD                                                                      #
  #---------------------------------------------------------------------------------------#
  xout  <- pf.co2[,"jdstart.gmt"]
  x     <- ed1.flx[,"jdstart.gmt"];         y <- tasp.fill
  pf.tasp.fill <- approx(x, y, xout, method="constant", n=50,
                         rule = 1, f = 0, ties = mean)$y
  pf.e_sat <- 0.1*(A0+pf.tasp.fill*(A1+pf.tasp.fill*(A2+pf.tasp.fill*(A3+pf.tasp.fill*(A4+pf.tasp.fill*(A5+pf.tasp.fill*A6))))))
  
  # if (flagEB==1) {RH >- RH.cal}
  if (flagEB==1) {
    pf.RH <- rep(1,length(pf.co2[,1]))
  } else {
    pf.RH <- approx(x, RH, xout, method="constant", n=50,
                    rule = 1, f = 0, ties = mean)$y
    pf.RH[is.infinite(pf.RH)] <- NA;
  };
  
  #  atmospheric pressure ...................................................
  bad     <- ((gd.clm[,"pamb"]  <= 720)  | (gd.clm[,"pamb"] >= 740) | (gd.clm[,"pamb"] ==0))
  gd.clm[bad,"pamb"]          <-  NA
  pamb.pa <- gd.clm[,"pamb"] * 133.32237        # Torr to pascals
  dummy   <- mean(pamb.pa[(gd.clm[,1]>5800)&(gd.clm[,1]<6150)], na.rm=T);
  dummy2  <- mean(pamb.pa[(gd.clm[,1]>6300)&(gd.clm[,1]<7050)], na.rm=T);
  pamb.pa[(gd.clm[,1]>5800)&(gd.clm[,1]<6150)]<-pamb.pa[(gd.clm[,1]>5800)&(gd.clm[,1]<6150)]+dummy2-dummy
  x       <- gd.clm[,"jdstart.gmt"];                                   y <- pamb.pa
  xout    <- pf.co2[,"jdstart.gmt"];
  pamb.pa <- approx(x, y, xout, method="constant", n=50,
                    rule = 1, f = 0, ties = mean)$y
  pamb.pa <- fill.daycycle(pamb.pa,pf.co2.MM,pf.co2.HRMI)
  #.......................................................................................#
  
  #.......Calculate water vapor pressure using IRGASON measurements.......................#
  h2o.mix <- h2o.mmol.m * 1e-3*18.016/0.02895      # (g h2o/ kg dry air)
  
  h2o.mix[(h2o.mix>22)&(pf.co2[,1]>=700)&(pf.co2[,1]<=1000)] <- NA
  h2o.mix[(h2o.mix>23)&(pf.co2[,1]>=1000)&(pf.co2[,1]<=1900)] <- NA
  h2o.mix[(h2o.mix>23)&(pf.co2[,1]>=1900)&(pf.co2[,1]<=3000)] <- NA
  h2o.mix[(h2o.mix>23)&(pf.co2[,1]>=3000)&(pf.co2[,1]<=4000)] <- NA
  h2o.mix[(h2o.mix>22)&(pf.co2[,1]>=4000)&(pf.co2[,1]<=4300)] <- NA
  h2o.mix[(h2o.mix>19)&(pf.co2[,1]>=4300)&(pf.co2[,1]<=5000)] <- NA
  h2o.mix[(h2o.mix>22.5)&(pf.co2[,1]>=5000)&(pf.co2[,1]<=5800)] <- NA
  h2o.mix[(h2o.mix>18.5)&(pf.co2[,1]>=5800)&(pf.co2[,1]<=7000)] <- NA
  h2o.mix[(h2o.mix>21)&(pf.co2[,1]>=7000)&(pf.co2[,1]<=8000)] <- NA
  
  pf.e_air <- (h2o.mix*((pamb.pa/1000)/100)/(h2o.mix+622))*10^2            # vapor pressure (mb) then x10^6
  pf.e_air[is.infinite(pf.e_air)] <- NA
  pf.RH.noncal <- pf.e_air/pf.e_sat;                pf.RH.noncal[pf.RH.noncal>1.5] <- NA;
  pf.RH.noncal[is.infinite(pf.RH.noncal)] <- NA;
  x <- spike.detection(pf.RH.noncal,7);          pf.RH.noncal <- x;
  x <- bad.neighbor(pf.RH.noncal);               pf.RH.noncal <- x;
  # pf.RH.noncal <- fill.daycycle(x,MM,HRMI)
  #---------------------------------------------------------------------------------------#
  
  #---------------------------------------------------------------------------------------#
  plot(pf.co2.gmt.date,pf.e_sat,type="l",ylim=range(2:6))#,xlim=range(700:1000))
  points(pf.co2.gmt.date,pf.e_air,col="cyan",pch=18,ylim=range(2:6))
  
  pf.e_air.max <- rep(NA,length(pf.co2.gmt.day.count));         pf.e_sat.min <- rep(NA,length(pf.co2.gmt.day.count))
  for  (k in seq(along=pf.co2.gmt.day.count)){
    pf.e_sat.min[k] <- min(pf.e_air[floor(pf.co2[,1])==pf.co2.gmt.day.count[k]], na.rm=T)
    pf.e_air.max[k] <- max(pf.e_air[floor(pf.co2[,1])==pf.co2.gmt.day.count[k]], na.rm=T)
  }
  pf.e_sat.min[is.infinite(pf.e_sat.min)] <- NA;            pf.e_air.max[is.infinite(pf.e_air.max)] <- NA;
  points(pf.co2.gmt.day.count,pf.e_sat.min,col="red",pch=18)
  points(pf.co2.gmt.day.count,pf.e_air.max,col="orange",pch=18)
  # #---------------------------------------------------------------------------------------#
  #
  #
  # #---------------------------------------------------------------------------------------#
  h2o.mix_sat = (621.9907*pf.e_sat)/((pamb.pa/1000)-pf.e_sat)
  h2o.mix_sat[is.infinite(h2o.mix_sat)] <- NA
  
  plot(pf.co2.gmt.date,h2o.mix_sat,type="l",ylim=range(0:60))
  points(pf.co2.gmt.date,h2o.mix,col="cyan",pch=18,ylim=range(0:60))
  
  h2o.mix.max <- rep(NA,length(pf.co2.gmt.day.count));       h2o.mix_sat.min <- rep(NA,length(gmt.date.count))
  for  (k in seq(along=pf.co2.gmt.day.count)){
    h2o.mix_sat.min[k] <- min(h2o.mix_sat[floor(pf.co2[,1])==pf.co2.gmt.day.count[k]], na.rm=T)
    h2o.mix.max[k]     <- max(h2o.mix[floor(pf.co2[,1])==pf.co2.gmt.day.count[k]], na.rm=T)
  }
  points(pf.co2.gmt.day.count,h2o.mix_sat.min,pch=18,col="red")
  points(pf.co2.gmt.day.count,h2o.mix.max,pch=18,col="orange")
  #---------------------------------------------------------------------------------------#
  
  #---------------------------------------------------------------------------------------#
  # Compare with RH measured if available
  #---------------------------------------------------------------------------------------#
  plot(pf.co2[,1],pf.RH.noncal,type="l",ylim=range(0:2),xlim=range(830:850),pch=18)
  points(pf.co2[,1],pf.RH,type="l",pch=18,ylim=range(0:2),col="green")
  
  # per day ..............................................................................#
  pf.RH.max <- rep(NA,length(pf.co2.gmt.day.count));   pf.RH.measured <- rep(NA,length(pf.co2.gmt.day.count));
  for  (k in seq(along=pf.co2.gmt.day.count)){
    k+1
    pf.RH.max[k]      <- max(pf.RH.noncal[floor(pf.co2[,1])==pf.co2.gmt.day.count[k]], na.rm=T)
    pf.RH.measured[k] <- max(pf.RH[floor(pf.co2[,1])==pf.co2.gmt.day.count[k]], na.rm=T)
  }
  points(pf.co2.gmt.day.count,pf.RH.max,col="orange")
  points(pf.co2.gmt.day.count,pf.RH.measured,col="red")
  
  pf.RH.segment <- rep(NA,length(segment));   pf.RH.segment.measured <- rep(NA,length(segment));
  for  (k in seq(from = 1, to = length(segment)-1, along=segment)){
    x <- (pf.co2.gmt.day.count>segment[k])&(pf.co2.gmt.day.count<segment[k+1])
    y <- (pf.co2[,1]>segment[k])&(pf.co2[,1]<segment[k+1])
    z <- rm.outlier(pf.RH.max[x],2);
    pf.RH.segment[k]     <- max(z, na.rm=TRUE)
    z <- rm.outlier(pf.RH.measured[x],2);
    pf.RH.segment.measured[k]     <- max(z, na.rm=TRUE)
    plot(pf.co2[y,1],pf.RH[y],type="l",ylim=range(0:2),xlim=range(segment[k]:segment[k+1]))
    points(pf.co2.gmt.day.count[x],pf.RH.max[x],col="orange")
    points(pf.co2.gmt.day.count[x],z,col="red")
    points(segment[k]+10,pf.RH.segment[k],col="cyan",pch=19)
  }
  
  bad <- ((is.infinite(pf.RH.segment))|(is.na(pf.RH.segment)));                      pf.RH.segment[bad] <- 1
  bad <- ((is.infinite(pf.RH.segment.measured))|(is.na(pf.RH.segment.measured)));    pf.RH.segment.measured[bad] <- 1
  plot( pf.RH.segment.measured);                                                     points( pf.RH.segment,col="red")
  
  pf.RH.multipler <- pf.RH.segment.measured/pf.RH.segment        # measured by the system
  x <- ((pf.RH.multipler<=1.05)|(pf.RH.multipler>=0.98));         pf.RH.multipler[x] <- 1.
  ip <- pf.RH.segment.measured/pf.RH.segment
  iq <- pf.RH.multipler>=1.05
  pf.RH.multipler[iq]  <- pf.RH.segment.measured[iq]/pf.RH.segment[iq]
  iq <- pf.RH.multipler<=0.98
  pf.RH.multipler[iq] <- pf.RH.segment.measured[iq]/pf.RH.segment[iq]
  
  points(pf.RH.multipler,col="green")
  
  h2o.mix <- h2o.mmol.m * 1e-3*18.016/0.02895      # (g h2o/ kg dry air)
  h2o.corrected <- rep(NA,length(h2o.mix));
  pf.RH.cal     <- pf.RH.noncal;
  for  (k in seq(from = 1, to = length(segment)-1, along=segment)){
    y <- (pf.co2[,1]>=segment[k])&(pf.co2[,1]<=segment[k+1])
    z <- rm.outlier(h2o.mix[y],3);
    w <- pf.RH.noncal[y];
    h2o.corrected[y]   <- z*pf.RH.multipler[k]
    pf.RH.cal[y]       <- w*pf.RH.multipler[k]
  }
  
  plot(pf.co2[,1],pf.RH.noncal,type="l",ylim=range(0:1.1),xlim=range(7250:7400))
  points(pf.co2[,1],pf.RH.cal,col="orange",pch=18)
  # bad<-((pf.co2[,1]>7309)&(pf.co2[,1]<7314.5))
  # # bad<-((pf.co2[,1]>7344)&(pf.co2[,1]<7349))
  # # bad<-((pf.co2[,1]>7355)&(pf.co2[,1]<7360))
  # points(pf.co2[bad,1],pf.RH.cal[bad],col="green",pch=18)
  
  plot(pf.co2.gmt.date,h2o.mix,type="l",ylim=range(0:50))
  points(pf.co2.gmt.date,h2o.corrected,col="orange",pch=19)
  points(pf.co2.gmt.date,h2o.mix,pch=19,col="red",ylim=range(0:50))
  
  table.pfH2O.multiply <- cbind(segment,pf.RH.multipler)
  out.file   <- "PFh2ocal.inp"
  write.table(table.pfH2O.multiply,paste(out.dir,out.file,sep=""),sep=",",row.names=F)
  
  print("End profile QAQC H2O")
  #---------------------------------------------------------------------------------------#
}