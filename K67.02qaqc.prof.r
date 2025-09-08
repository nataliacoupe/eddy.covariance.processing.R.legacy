load("/home/ncoupe/tapajos/R.codes/out.files/prof.bind.RData")

source("/home/ncoupe/tapajos/R.codes/K67fun.fill.interpol.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.year.k67.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.daycycle.year.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.solar.rad.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.light.max.month.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.light.max.month.apply.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.light.max.apply.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.light.max.r")
lat  <- -2.8567;           lon  <- -54.9589;           utm  <- 3;
flagH2O <- 0;              # if reduced QA is required to perform H2O calibration
# flagH2O==1 = if calibrating, flagH2O==0 regular output

#==========================================================================================#
#                 Issues with time vector                                                  #
#==========================================================================================#
bad<- ((pf.clm[,1] >=6408.6) & (pf.clm[,1]<=6418.5))  #170717
pf.clm[bad,1] <- pf.clm[bad,1] + (3/24);            pf.clm[bad,2] <- pf.clm[bad,2] + (3/24)
bad<- ((pf.co2[,1] >=6408.6) & (pf.co2[,1]<=6418.5))  #170717
pf.co2[bad,1] <- pf.co2[bad,1] + (3/24);            pf.co2[bad,2] <- pf.co2[bad,2] + (3/24)
bad<- ((pf.zer[,1] >=6408.6) & (pf.zer[,1]<=6418.5))  #170717
pf.zer[bad,1] <- pf.zer[bad,1] + (3/24);            pf.zer[bad,2] <- pf.zer[bad,2] + (3/24)
bad<- ((pf.cal[,1] >=6408.6) & (pf.cal[,1]<=6418.5))  #170717
pf.cal[bad,1] <- pf.cal[bad,1] + (3/24);            pf.cal[bad,2] <- pf.cal[bad,2] + (3/24)
bad<- ((pf.sun[,1] >=6408.6) & (pf.sun[,1]<=6418.5))  #170717
pf.sun[bad,1] <- pf.sun[bad,1] + (3/24);            pf.sun[bad,2] <- pf.sun[bad,2] + (3/24)
bad<- ((gd.clm[,1] >=6408.6) & (gd.clm[,1]<=6418.5))  #170717
gd.clm[bad,1] <- gd.clm[bad,1] + (3/24);            gd.clm[bad,2] <- gd.clm[bad,2] + (3/24)

#==========================================================================================#
#  Time vectors
#==========================================================================================#
bad <- (is.nan(pf.clm[,"jdstart.gmt"]));         pf.clm <- pf.clm[!bad,]

gmt.vec <- year.k67(pf.clm)  #function gets the time series values for year and day
gmt.date  <- as.Date(gmt.vec[,"gmt"],format = "%Y %j",origin=paste(gmt.vec[,"yr"],1))
MM <- as.integer(format(gmt.date,"%m"));
YR <- as.integer(gmt.vec[,"yr"])
JD <- as.integer(format(gmt.date,"%j")); #floor(gmt.vec[,"gmt"])
HR <- floor((gmt.vec[,"gmt"] - floor(gmt.vec[,"gmt"]))*24);
HRMI   <- round((gmt.vec[,"gmt"] - floor(gmt.vec[,"gmt"]))*24,digit = 2)

#calculates the TOA radiation
TOA     <- solar.rad(JD,(HRMI-utm),lat,lon)
# for night-time remove the 2 hours before and after sunrise and sunset
dummy0 <- rep(0, length(TOA));                dummy0[TOA==0] <- 1
dummy1 <- c( matrix(c(dummy0[3:length(TOA)],dummy0[1:2]), nrow=1, byrow=TRUE) )
dummy2 <- c(dummy0[1:2],dummy0[1:(length(TOA)-2)])
night  <- dummy0*dummy1*dummy2;   night[night==0] <- NA

# Time vector 6409 to 6419 seems to be lagged -2 hours (needs +2 to match TOA)
#==========================================================================================#

#==========================================================================================#
#      PAR wiring correction
#==========================================================================================#
bad <- (pf.clm[,"netrad"]==-999.990);        pf.clm[bad,"netrad" ]     <- NA;     pf.clm[bad,"snetrad" ] <- NA
bad <- (pf.clm[,"netrad_cal"]==-999.990);    pf.clm[bad,"netrad_cal" ] <- NA;
bad <- (pf.clm[,"par1dn"]==-999.990);        pf.clm[bad,"par1dn" ]     <- NA;     pf.clm[bad,"spar1dn" ] <- NA
bad <- (pf.clm[,"par2up"]==-999.990);        pf.clm[bad,"par2up" ]     <- NA;     pf.clm[bad,"spar2up" ] <- NA
bad <- (pf.clm[,"par1up"]==-999.990);        pf.clm[bad,"par1up" ]     <- NA;     pf.clm[bad,"spar1up" ] <- NA
bad <- (pf.clm[,"par_cal"]==-999.990);       pf.clm[bad,"par_cal" ]    <- NA;
bad <- (pf.sun[,"difrad.umol"] == -999.99);  pf.sun[bad,"difrad.umol"] <- NA
bad <- (pf.sun[,"totrad.umol"] == -999.99);  pf.sun[bad,"totrad.umol"] <- NA

cal <- (pf.clm[,"par1up" ]<= -20)
pf.clm[cal,"spar1up" ]   <- NA
pf.clm[cal,"par1up"]     <- NA
# cal <- ((pf.clm[,"jdstart.gmt"]>=891.7)  & (pf.clm[,"jdstart.gmt"]<=901.)) 
# pf.clm[cal,"spar1up" ]   <- NA
# pf.clm[cal,"par1up"]     <- NA
# cal <- ((pf.clm[,"jdstart.gmt"]>=1340)  & (pf.clm[,"jdstart.gmt"]<=1360)) 
# pf.clm[cal,"spar1up" ]   <- NA
# pf.clm[cal,"par1up"]     <- NA
# cal <- ((pf.clm[,"jdstart.gmt"]>=2050) & (pf.clm[,"jdstart.gmt"]<=2147))
# pf.clm[cal,"spar1up" ]   <- NA
# pf.clm[cal,"par1up"]     <- NA
cal <- ((pf.clm[,"jdstart.gmt"]>=3000.) & (pf.clm[,"jdstart.gmt"]<=9995.729))
pf.clm[cal,"par1up" ]    <- pf.clm[cal,"par1up" ] *  1     
pf.clm[cal,"spar1up"]    <- pf.clm[cal,"spar1up"] *  1

cal <- ((pf.clm[,"par2up" ]<=-200) | (pf.clm[,"par2up" ]>=2000))
pf.clm[cal,"spar2up" ]   <- NA
pf.clm[cal,"par2up"]     <- NA
# cal <- ((pf.clm[,"jdstart.gmt"]>=891.7)  & (pf.clm[,"jdstart.gmt"]<=901.)) 
# pf.clm[cal,"spar2up" ]   <- NA
# pf.clm[cal,"par2up"]     <- NA
# cal <- ((pf.clm[,"jdstart.gmt"]>=2050) & (pf.clm[,"jdstart.gmt"]<=2147))
# pf.clm[cal,"spar2up" ]   <- NA
# pf.clm[cal,"par2up"]     <- NA
cal <- ((pf.clm[,"jdstart.gmt"]>=3000.)&(pf.clm[,"jdstart.gmt"]<=5990.5))
pf.clm[cal,"par2up" ]    <- pf.clm[cal,"par2up" ]*1                    #2570.9
pf.clm[cal,"spar2up"]    <- pf.clm[cal,"spar2up"]*1
cal <- ((pf.clm[,"jdstart.gmt"]>=3973.8)& (pf.clm[,"jdstart.gmt"]<=3985))
pf.clm[cal,"par2up" ]    <- pf.clm[cal,"par2up" ]*-1 #2570.o9
pf.clm[cal,"spar2up"]    <- pf.clm[cal,"spar2up"]*-1
cal <- ((pf.clm[,"jdstart.gmt"]>5990.5) & (pf.clm[,"jdstart.gmt"]<=8500))
pf.clm[cal,"par2up" ]    <- pf.clm[cal,"par2up" ]*-1 #2570.9
pf.clm[cal,"spar2up"]    <- pf.clm[cal,"spar2up"]*-1
cal <- (pf.clm[,"jdstart.gmt"]>8500)
pf.clm[cal,"par2up" ]    <- pf.clm[cal,"par2up" ]*1 #2570.9
pf.clm[cal,"spar2up"]    <- pf.clm[cal,"spar2up"]*1
#cal <- (pf.clm[,"par2up" ]<= -1) 
#pf.clm[cal,"spar2up" ]  <- NA;        pf.clm[cal,"par2up" ]  <- NA

cal <- (pf.clm[,"par1dn" ]<=-300)
pf.clm[cal,"spar1dn" ]   <- NA
pf.clm[cal,"par1dn"]     <- NA
# cal <- ((pf.clm[,"jdstart.gmt"]>=891.7)  & (pf.clm[,"jdstart.gmt"]<=901.)) 
# pf.clm[cal,"par1dn" ]    <- NA
# pf.clm[cal,"spar1dn"]    <- NA
# cal <- ((pf.clm[,"jdstart.gmt"]>=1340)  & (pf.clm[,"jdstart.gmt"]<=1360)) 
# pf.clm[cal,"par1dn" ]    <- NA
# pf.clm[cal,"spar1dn"]    <- NA
cal <- (pf.clm[,"jdstart.gmt"]>=3000)& (pf.clm[,"jdstart.gmt"]<=3360.970)
pf.clm[cal,"par1dn" ]    <- pf.clm[cal,"par1dn" ] *  1
pf.clm[cal,"spar1dn"]    <- pf.clm[cal,"spar1dn"] *  1
cal <- (pf.clm[,"jdstart.gmt"]>=3360.979)& (pf.clm[,"jdstart.gmt"]<=3382.7)
pf.clm[cal,"par1dn" ]    <- pf.clm[cal,"par1dn" ] *  -1
pf.clm[cal,"spar1dn"]    <- pf.clm[cal,"spar1dn"] *  -1
cal <- (pf.clm[,"jdstart.gmt"]>=3382.7)& (pf.clm[,"jdstart.gmt"]<=3390.700)
pf.clm[cal,"par1dn" ]    <- 100 -pf.clm[cal,"par1dn" ] 
pf.clm[cal,"spar1dn"]    <- 100 -pf.clm[cal,"spar1dn"] 
cal <- (pf.clm[,"jdstart.gmt"]>=3390.700 )& (pf.clm[,"jdstart.gmt"]<=3500.271)
pf.clm[cal,"par1dn" ]    <- pf.clm[cal,"par1dn" ] * 1
pf.clm[cal,"spar1dn"]    <- pf.clm[cal,"spar1dn"] * 1
cal <- (pf.clm[,"jdstart.gmt"]>=3500.271)& (pf.clm[,"jdstart.gmt"]<=3973.700)
pf.clm[cal,"par1dn" ]    <- pf.clm[cal,"par1dn" ] *  1
pf.clm[cal,"spar1dn"]    <- pf.clm[cal,"spar1dn"] *  1
cal <- (pf.clm[,"jdstart.gmt"]>=3973.729)& (pf.clm[,"jdstart.gmt"]<=3985.254)
pf.clm[cal,"par1dn" ]    <- pf.clm[cal,"par1dn" ] * -1
pf.clm[cal,"spar1dn"]    <- pf.clm[cal,"spar1dn"] * -1
cal <- (pf.clm[,"jdstart.gmt"]>=3985.354)& (pf.clm[,"jdstart.gmt"]<=4579.900)
pf.clm[cal,"par1dn" ]    <- pf.clm[cal,"par1dn" ] *  1
pf.clm[cal,"spar1dn"]    <- pf.clm[cal,"spar1dn"] *  1
cal <- (pf.clm[,"jdstart.gmt"]>=4579.917)& (pf.clm[,"jdstart.gmt"]<=4819.838)
pf.clm[cal,"par1dn" ]    <- pf.clm[cal,"par1dn" ] * -1
pf.clm[cal,"spar1dn"]    <- pf.clm[cal,"spar1dn"] * -1
cal <- (pf.clm[,"jdstart.gmt"]>=4819.938)& (pf.clm[,"jdstart.gmt"]<=6222)
pf.clm[cal,"par1dn" ]    <- pf.clm[cal,"par1dn" ] * 1
pf.clm[cal,"spar1dn"]    <- pf.clm[cal,"spar1dn"] * 1
cal <- (pf.clm[,"jdstart.gmt"]>=6222)& (pf.clm[,"jdstart.gmt"]<=9300)
pf.clm[cal,"par1dn" ]    <- pf.clm[cal,"par1dn" ] * -1
pf.clm[cal,"spar1dn"]    <- pf.clm[cal,"spar1dn"] * -1

cal <- ((pf.clm[,"jdstart.gmt"]>=3000.)&(pf.clm[,"jdstart.gmt"]<=3576.167))
pf.clm[cal,"par_cal" ] <- pf.clm[cal,"par_cal" ] *  1 #1/.61
cal <- (pf.clm[,"jdstart.gmt"]>=3576.167  & pf.clm[,"jdstart.gmt"]<=4275.771)
pf.clm[cal,"par_cal" ] <- pf.clm[cal,"par_cal" ] * -1 #1/.61
cal <- (pf.clm[,"jdstart.gmt"]>=4275.812  & pf.clm[,"jdstart.gmt"]<=4378.062)
pf.clm[cal,"par_cal" ] <- pf.clm[cal,"par_cal" ] *  1 #1/.61
cal <- (pf.clm[,"jdstart.gmt"]>=4378.062  & pf.clm[,"jdstart.gmt"]<=4625.792)
pf.clm[cal,"par_cal" ] <- pf.clm[cal,"par_cal" ] * -1 #1/.61
cal <- (pf.clm[,"jdstart.gmt"]>=4688.604  & pf.clm[,"jdstart.gmt"]<=4969.562)
pf.clm[cal,"par_cal" ] <- NA
cal <- (pf.clm[,"jdstart.gmt"]>=4969.562  & pf.clm[,"jdstart.gmt"]<=5681.188)
pf.clm[cal,"par_cal" ] <- pf.clm[cal,"par_cal" ] *  1 #1/.61
cal <- (pf.clm[,"jdstart.gmt"]>= 5660.208  & pf.clm[,"jdstart.gmt"]<=5688.646)
pf.clm[cal,"par_cal" ] <- pf.clm[cal,"par_cal" ] * -1 #1/.61
cal <- (pf.clm[,"jdstart.gmt"]>=5688.646  & pf.clm[,"jdstart.gmt"]<=5990.479)
pf.clm[cal,"par_cal" ] <- pf.clm[cal,"par_cal" ] *  1 #1/.61
cal <- (pf.clm[,"jdstart.gmt"]>=5990.5   & pf.clm[,"jdstart.gmt"]<=9192.771)
pf.clm[cal,"par_cal" ] <- pf.clm[cal,"par_cal" ] * -1 #1/.61
#========================================================================================#


#-------------- Plot the points that are getting removed ----------------------------------#
#if (is.null(ncol(pf.clm[!is.na(pf.clm[,"par1up"])]))) {
#  pf.clm[,"par1up"]=pf.clm[,1]*0
#}
#if (is.null(ncol(pf.clm[!is.na(pf.clm[,"par1dn"])]))) {
#  pf.clm[,"par1dn"]=pf.clm[,1]*0
#}
#if (is.null(ncol(pf.clm[!is.na(pf.clm[,"par2up"])]))) {
#  pf.clm[,"par2up"]=pf.clm[,1]*0
#}

#========================================================================================#
#   Correct zero offset in PAR time series                                               #
#========================================================================================#
tt           <- pf.clm[,"jdstart.gmt"]
hr           <- (tt-floor(tt))*24
nt           <- hr >=0.5 & hr <= 3.5
n.tt         <- tt[nt]
par1up.rad   <- pf.clm[,"par1up"]*3.0
n.par1up.val <- par1up.rad[nt]
par1up.off   <- approx(n.tt,n.par1up.val,xout=tt,rule=2)$y
par1up.adj   <- par1up.rad - par1up.off
#bad         <- (xxxx.rad <=0);  par1up.adj[bad]  = 0
pf.clm[,"par1up"] <- par1up.adj/3.0

par1dn.rad   <- pf.clm[,"par1dn"]*4.0
n.par1dn.val <- par1dn.rad[nt]
par1dn.off   <- approx(n.tt,n.par1dn.val,xout=tt,rule=2)$y
par1dn.adj   <- par1dn.rad - par1dn.off
#bad         <- (xxxx.rad <=0);  par1up.adj[bad]  = 0
pf.clm[,"par1dn"] <- par1dn.adj/4.0

par2up.rad   <- pf.clm[,"par2up"]*3.0
n.par2up.val <- par2up.rad[nt]
par2up.off   <- approx(n.tt,n.par2up.val,xout=tt,rule=2)$y
par2up.adj   <- par2up.rad - par2up.off
pf.clm[,"par2up"] <- par2up.adj/3.0

parcal.rad   <- pf.clm[,"par_cal"]*2.0
n.parcal.val <- parcal.rad[nt]
parcal.off   <- approx(n.tt,n.parcal.val,xout=tt,rule=2)$y
parcal.adj   <- parcal.rad - parcal.off
pf.clm[,"par_cal"] <- parcal.adj/2.0
#==========================================================================================#


#==========================================================================================#
# Remove by timing radiation                                                               #
# Total/Diffuse Radiometer                                                                 #
#==========================================================================================#
bad <- 
  ((pf.sun[,"jdstart.gmt"]>=1)      & (pf.sun[,"jdstart.gmt"]<=1315.958))|
  ((pf.sun[,"jdstart.gmt"]>=1318.5) & (pf.sun[,"jdstart.gmt"]<=1322.5))|
  ((pf.sun[,"jdstart.gmt"]>=1340)   & (pf.sun[,"jdstart.gmt"]<=1500))|
  ((pf.sun[,"jdstart.gmt"]>=1586)   & (pf.sun[,"jdstart.gmt"]<=1620))|
  # ((pf.sun[,"jdstart.gmt"]>=1601)   & (pf.sun[,"jdstart.gmt"]<=1612.8))|
  ((pf.sun[,"jdstart.gmt"]>=3560)   & (pf.sun[,"jdstart.gmt"]<=3570))|
  ((pf.sun[,"jdstart.gmt"]>=6316)   & (pf.sun[,"jdstart.gmt"]<=6787))|
  ((pf.sun[,"jdstart.gmt"]>=6900)   & (pf.sun[,"jdstart.gmt"]<=6917))|
  ((pf.sun[,"jdstart.gmt"]>=7458)   & (pf.sun[,"jdstart.gmt"]<=7461))|
  ((pf.sun[,"jdstart.gmt"]>=7384)   & (pf.sun[,"jdstart.gmt"]<=7385))
pf.sun[bad,"difrad.umol"]     <- NA
pf.sun[bad,"totrad.umol"]     <- NA

cal <- (pf.sun[,"jdstart.gmt"]>=1400)&(pf.sun[,"jdstart.gmt"]<=1586)
pf.sun[cal,"difrad.umol"]     <- NA
pf.sun[cal,"totrad.umol"]     <- NA
# pf.sun[cal,"totrad.umol"]     <- ((pf.sun[cal,"totrad.umol"]*-1)+6999)/3.2

cal <- (pf.sun[,"jdstart.gmt"]>=1500.042)&(pf.sun[,"jdstart.gmt"]<=1601.438)
pf.sun[cal,"difrad.umol"]     <- (-pf.sun[cal,"difrad.umol"]-7000)/3.1
pf.sun[cal,"totrad.umol"]     <- (-pf.sun[cal,"totrad.umol"]-7000)/3.1
cal <- (pf.sun[,"jdstart.gmt"]>=1586)&(pf.sun[,"jdstart.gmt"]<=1601.438)
pf.sun[cal,"totrad.umol"]     <- pf.sun[cal,"totrad.umol"]/1.5
cal <- (pf.sun[,"jdstart.gmt"]>=1)&(pf.sun[,"jdstart.gmt"]<=3000)
pf.sun[cal,"difrad.umol"]     <- pf.sun[cal,"difrad.umol"]/2
pf.sun[cal,"totrad.umol"]     <- pf.sun[cal,"totrad.umol"]/2

bad <- (pf.sun[,"difrad.umol"] <= -50) | (pf.sun[,"difrad.umol"] >= 1000)
pf.sun[bad,"difrad.umol"]      <- NA
bad <- (pf.sun[,"totrad.umol"] <= -50) | (pf.sun[,"totrad.umol"] >= 1200)
pf.sun[bad,"totrad.umol"]      <- NA
#==========================================================================================#


#==========================================================================================#
bad <- (pf.sun[,"jdstart.gmt"]>=3133.958)&(pf.sun[,"jdstart.gmt"]<=3497.625)|
  (pf.sun[,"jdstart.gmt"]>=3715.771)&(pf.sun[,"jdstart.gmt"]<=3755.021)|
  (pf.sun[,"jdstart.gmt"]>=3837.625)&(pf.sun[,"jdstart.gmt"]<=3848.104)|
  (pf.sun[,"jdstart.gmt"]>=3967.958)&(pf.sun[,"jdstart.gmt"]<=3984.729)|     
  (pf.sun[,"jdstart.gmt"]>=3982.646)&(pf.sun[,"jdstart.gmt"]<=3989.958)|     
  (pf.sun[,"jdstart.gmt"]>=4098.542)&(pf.sun[,"jdstart.gmt"]<=4106.521)|   
  (pf.sun[,"jdstart.gmt"]>=4192.062)&(pf.sun[,"jdstart.gmt"]<=4221.688)|   
  (pf.sun[,"jdstart.gmt"]>=4256.771)&(pf.sun[,"jdstart.gmt"]<=4271.875)|
  (pf.sun[,"jdstart.gmt"]>=4280.208)&(pf.sun[,"jdstart.gmt"]<=4321.104)|
  (pf.sun[,"jdstart.gmt"]>=4628.938)&(pf.sun[,"jdstart.gmt"]<=6161.417)|
  (pf.sun[,"jdstart.gmt"]>=6315)&(pf.sun[,"jdstart.gmt"]<=6560)|
  (pf.sun[,"jdstart.gmt"]>=6590)&(pf.sun[,"jdstart.gmt"]<=6600)
pf.sun[bad,"difrad.umol"] <- NA

bad <- (pf.sun[,"jdstart.gmt"]>=3133.958)&(pf.sun[,"jdstart.gmt"]<=3452)|
  (pf.sun[,"jdstart.gmt"]>=3701.771)&(pf.sun[,"jdstart.gmt"]<=3763.708)|
  (pf.sun[,"jdstart.gmt"]>=3963.479)&(pf.sun[,"jdstart.gmt"]<=3763.708)|
  (pf.sun[,"jdstart.gmt"]>=3947.708)&(pf.sun[,"jdstart.gmt"]<=3963.312)|
  (pf.sun[,"jdstart.gmt"]>=3984.292)&(pf.sun[,"jdstart.gmt"]<=3987.667)|
  (pf.sun[,"jdstart.gmt"]>=4002.875)&(pf.sun[,"jdstart.gmt"]<=4091.562)|
  (pf.sun[,"jdstart.gmt"]>=4115.625)&(pf.sun[,"jdstart.gmt"]<=4185.667)|
  (pf.sun[,"jdstart.gmt"]>=4298.292)&(pf.sun[,"jdstart.gmt"]<=4352.708)|
  (pf.sun[,"jdstart.gmt"]>=4576.250)&(pf.sun[,"jdstart.gmt"]<=4764.542)|
  (pf.sun[,"jdstart.gmt"]>=4764.542)&(pf.sun[,"jdstart.gmt"]<=5895.688)| #5795.688
  (pf.sun[,"jdstart.gmt"]>=5839.688)&(pf.sun[,"jdstart.gmt"]<=6158.521)
pf.sun[bad,"totrad.umol"] <- NA
#==========================================================================================#


#==========================================================================================#
#                Net Radiometer                                                            #
#==========================================================================================#
#22-25 November 2008
# Installed two new domeless Kipp & Zonen NetRads at tower top:main (SN: 082847)and Cal (SN:072788) .
# NetRadiometer Serial no:082847 Sensitivity 14 uV/Wm-2
# NetRadiometerCal Serial no:072788 Sensitivity 15.40 uV/Wm-2
# Mult.  Offset   #  Variable            Description
# 1.0   1.     15  NetRad              Net radiation (W/m2)  [nb:  if input V>0, Q=mult*V, else Q=offset*V]
dummy <- ((pf.clm[,"netrad" ]< -20) | (pf.clm[,"netrad" ]> 50))
pf.clm[dummy,"netrad" ]  <- NA; 

# pf.clm[,"netrad" ] <- (pf.clm[,"netrad" ]/10)
cal        <- (pf.clm[,"jdstart.gmt"]>=0)&(pf.clm[,"jdstart.gmt"]<=3130.)       # 2002 to 2008
pf.clm[cal,"netrad"]       <- pf.clm[cal,"netrad"]*100                          # or 109 (?)
pf.clm[cal,"netrad_cal"]   <- pf.clm[cal,"netrad_cal"]*100
pf.clm[cal,"snetrad"]      <- pf.clm[cal,"snetrad"]*100                         # or 109 (?)
# pf.clm[dummy,"netrad" ] <- (((pf.clm[dummy,"netrad" ])/10)*9.12)+11.12
# pf.clm[dummy,"snetrad" ] <- (((pf.clm[dummy,"snetrad" ])/10)*9.12)+11.12


# # Multiplier from 100 to 1540 8 July 2009
# # NetRadiometer Serial no:082847 Sensitivity 14 uV/Wm-2
# if (year>=2008) {
#   xdat[,"netrad_cal"] = xdat[,"netrad_cal"]*10000/14
#   # NetRadiometer Serial no:072788 Sensitivity 15.40 uV/Wm-2 calibration
#   # NetRadiometer S14 uV/Wm-2 calibration  
#   xdat[,"netrad"] = xdat[,"netrad"]*10000/14
# }

cal        <- (pf.clm[,"jdstart.gmt"]>3130.)&(pf.clm[,"jdstart.gmt"]<=5480.) # 2008 to 2015
pf.clm[cal,"netrad"]       <- pf.clm[cal,"netrad"] * 10000/15.40
pf.clm[cal,"snetrad"]      <- pf.clm[cal,"snetrad"] * 10000/15.40
cal        <- (pf.clm[,"jdstart.gmt"]>5480.)&(pf.clm[,"jdstart.gmt"]<=6640)    # 2015 onward 
pf.clm[cal,"netrad"]       <- pf.clm[cal,"netrad"] * 10000/15.40
pf.clm[cal,"snetrad"]      <- pf.clm[cal,"snetrad"] * 10000/15.40
cal        <- (pf.clm[,"jdstart.gmt"]>6640.)&(pf.clm[,"jdstart.gmt"]<=6840.)      # Jan 2 8, 2018   
pf.clm[cal,"netrad"]       <- pf.clm[cal,"netrad"] * 10000/15.4
pf.clm[cal,"snetrad"]      <- pf.clm[cal,"snetrad"] * 10000/15.4
cal        <- (pf.clm[,"jdstart.gmt"]>6840.)&(pf.clm[,"jdstart.gmt"]<=7454.)      # March 8, 2018 
pf.clm[cal,"netrad"]       <- pf.clm[cal,"netrad"] * 10000/14.5                   # It was originally 15.4 however values are low if compared to cal
pf.clm[cal,"snetrad"]      <- pf.clm[cal,"snetrad"] * 10000/15
cal        <- (pf.clm[,"jdstart.gmt"]>7454.)&(pf.clm[,"jdstart.gmt"]<=9999.)      # March 8, 2018 
pf.clm[cal,"netrad"]       <- pf.clm[cal,"netrad"] * 10000/13.1                  
pf.clm[cal,"snetrad"]      <- pf.clm[cal,"snetrad"] * 10000/13.1

# cal <- (pf.clm[,"jdstart.gmt"]>=0  & pf.clm[,"jdstart.gmt"]<=2000)
# pf.clm[cal,"netrad_cal" ] <- (pf.clm[cal,"netrad_cal" ]*91.6)+10.95
cal <- (pf.clm[,"jdstart.gmt"]>=3134  & pf.clm[,"jdstart.gmt"]<=6840.)
pf.clm[cal,"netrad_cal"]   <- pf.clm[cal,"netrad_cal"] * 10000/14     # 2008 onwards
cal <- (pf.clm[,"jdstart.gmt"]>=6840.  & pf.clm[,"jdstart.gmt"]<=7000.)
pf.clm[cal,"netrad_cal"]   <- pf.clm[cal,"netrad_cal"] * 10000/13.1    # original 13.1 Calibration seems too low compared to net rad
cal <- (pf.clm[,"jdstart.gmt"]>=7000.  & pf.clm[,"jdstart.gmt"]<=9999.)
pf.clm[cal,"netrad_cal"]   <- pf.clm[cal,"netrad_cal"] * 10000/13.1     # original 13.1 Calibration seems too low compared to net rad

#  Remove outlier ..............................................................
dummy <- ((pf.clm[,"netrad" ]< -150) | (pf.clm[,"netrad" ]> 1500))
pf.clm[dummy,"netrad"]  <- NA; 

dummy <- ((pf.clm[,"netrad_cal" ]< -150) | (pf.clm[,"netrad_cal" ]> 1500))
pf.clm[dummy,"netrad_cal"]  <- NA; 

# Remove by timing .............................................................
bad <- 
  ((pf.clm[,"jdstart.gmt"]>=577)   & (pf.clm[,"jdstart.gmt"]<=596)) |
  (pf.clm[,"jdstart.gmt"]>=732)    & (pf.clm[,"jdstart.gmt"]<=790)|
  (pf.clm[,"jdstart.gmt"]>=773)    & (pf.clm[,"jdstart.gmt"]<=780)|
  (pf.clm[,"jdstart.gmt"]>=1038)    & (pf.clm[,"jdstart.gmt"]<=1053)|
  (pf.clm[,"jdstart.gmt"]>=1499)    & (pf.clm[,"jdstart.gmt"]<=1500)|
  (pf.clm[,"jdstart.gmt"]>=1821)    & (pf.clm[,"jdstart.gmt"]<=1835)|
  (pf.clm[,"jdstart.gmt"]>=1844)    & (pf.clm[,"jdstart.gmt"]<=1891)|   #maybe some of it is recoverable... however it is better to use the totsun
  #nighttime is terribly low or high
  (pf.clm[,"jdstart.gmt"]>=1870)    & (pf.clm[,"jdstart.gmt"]<=1888)|
  (pf.clm[,"jdstart.gmt"]>=1890)    & (pf.clm[,"jdstart.gmt"]<=1992)|    #again nighttime is off
  (pf.clm[,"jdstart.gmt"]>=2146.5) & (pf.clm[,"jdstart.gmt"]<=2149)|
  (pf.clm[,"jdstart.gmt"]>=6640)   & (pf.clm[,"jdstart.gmt"]<=6641)|
  ((pf.clm[,"jdstart.gmt"]>=1340)  & (pf.clm[,"jdstart.gmt"]<=1360))|
  ((pf.clm[,"jdstart.gmt"]>=1570)  & (pf.clm[,"jdstart.gmt"]<=1575))|
  (pf.clm[,"jdstart.gmt"]>=3000.1) & (pf.clm[,"jdstart.gmt"]<=3251)|       # 2008 to 2015
  (pf.clm[,"jdstart.gmt"]>=3962)   & (pf.clm[,"jdstart.gmt"]<=3980)|       # 2008 to 2015
  (pf.clm[,"jdstart.gmt"]>=4091) & (pf.clm[,"jdstart.gmt"]<=4186)|
  (pf.clm[,"jdstart.gmt"]>=4567) & (pf.clm[,"jdstart.gmt"]<=4750)|         # 2012 failure.. maybe some recoverable. Nighttime is incorrect 
  (pf.clm[,"jdstart.gmt"]>=4735)   & (pf.clm[,"jdstart.gmt"]<=4982)|       # 2008 to 2015
  (pf.clm[,"jdstart.gmt"]>=5989) & (pf.clm[,"jdstart.gmt"]<=6061)|         # 2008 to 2015
  (pf.clm[,"jdstart.gmt"]>=6836.5) & (pf.clm[,"jdstart.gmt"]<=6839)|       # 2008 to 2015
  (pf.clm[,"jdstart.gmt"]>=6262) & (pf.clm[,"jdstart.gmt"]<=6276.5)|
  (pf.clm[,"jdstart.gmt"]>=7305) & (pf.clm[,"jdstart.gmt"]<=7310)|
  (pf.clm[,"jdstart.gmt"]>=7405) & (pf.clm[,"jdstart.gmt"]<=7412)
pf.clm[bad,"netrad"] <- NA

bad <-  
  ((pf.clm[,"jdstart.gmt"]>=0)  & (pf.clm[,"jdstart.gmt"]<=1000)) |
  ((pf.clm[,"jdstart.gmt"]>=1100)  & (pf.clm[,"jdstart.gmt"]<=1499.7)) |
  ((pf.clm[,"jdstart.gmt"]>=1500.8)  & (pf.clm[,"jdstart.gmt"]<=1570)) |
  ((pf.clm[,"jdstart.gmt"]>=2000)  & (pf.clm[,"jdstart.gmt"]<=2147)) |
  (pf.clm[,"jdstart.gmt"]>=2150)   & (pf.clm[,"jdstart.gmt"]<=3252.5)|
  (pf.clm[,"jdstart.gmt"]>=3262.5) & (pf.clm[,"jdstart.gmt"]<=3612)|
  (pf.clm[,"jdstart.gmt"]>=3652)   & (pf.clm[,"jdstart.gmt"]<=3658)|
  (pf.clm[,"jdstart.gmt"]>=3683)   & (pf.clm[,"jdstart.gmt"]<=5993.5)|
  (pf.clm[,"jdstart.gmt"]>=6100)   & (pf.clm[,"jdstart.gmt"]<=6109)|
  (pf.clm[,"jdstart.gmt"]>=6115)   & (pf.clm[,"jdstart.gmt"]<=6840)|
  (pf.clm[,"jdstart.gmt"]>=6853)   & (pf.clm[,"jdstart.gmt"]<=7424.5)|
  (pf.clm[,"jdstart.gmt"]>=7455)   & (pf.clm[,"jdstart.gmt"]<=7800)
pf.clm[bad,"netrad_cal"] <- NA
#==========================================================================================#


#==========================================================================================#
# Net radiation
#==========================================================================================#
dummy0 <- pf.clm[,"netrad"]

# # To be used as reference
# cal          <- (pf.clm[,"jdstart.gmt"]>=740)&(pf.clm[,"jdstart.gmt"]<=750)&
#   (!is.nan(pf.clm[,"netrad"]))   
# xcycle <- daycycle.year(pf.clm[cal,"netrad"],MM[cal],HR[cal]);
# cal = mean(xcycle[xcycle>100],rm.na=TRUE)
# 
# # needs to be fixed. Very high values
# # bad         <- (pf.clm[,"jdstart.gmt"]>=1850)&(pf.clm[,"jdstart.gmt"]<=2100);         
# bad  <- (pf.clm[,"jdstart.gmt"] >= 759) & (pf.clm[,"jdstart.gmt"] < 769)&
#   (!is.na(pf.clm[,"netrad"])) & (!is.infinite(pf.clm[,"netrad"])& (pf.clm[,"netrad"]>100));
# x  <- mean(pf.clm[bad,"netrad"],rm.na=TRUE);
# dummy0[bad] <- (dummy0[bad]*cal)/x
# 
# # needs to be fixed. Very high values
# # bad         <- (pf.clm[,"jdstart.gmt"]>=1850)&(pf.clm[,"jdstart.gmt"]<=2100);         
# bad  <- (pf.clm[,"jdstart.gmt"] >= 772) & (pf.clm[,"jdstart.gmt"] < 775)&
#   (!is.na(pf.clm[,"netrad"])) & (!is.infinite(pf.clm[,"netrad"])& (pf.clm[,"netrad"]>100));
# x  <- mean(pf.clm[bad,"netrad"],rm.na=TRUE);
# dummy0[bad] <- (dummy0[bad]*cal)/x

# .................................................................................
# To be used as reference
cal          <- (pf.clm[,"jdstart.gmt"]>=1020)&(pf.clm[,"jdstart.gmt"]<=1030)&
  (!is.nan(pf.clm[,"netrad"]))   # more or less one year ago
xcycle <- daycycle.year(pf.clm[cal,"netrad"],MM[cal],HR[cal]);
cal = mean(xcycle[xcycle>100],rm.na=TRUE)

# needs to be fixed. Very high values
# bad         <- (pf.clm[,"jdstart.gmt"]>=1850)&(pf.clm[,"jdstart.gmt"]<=2100);         
bad  <- (pf.clm[,"jdstart.gmt"] >= 1040) & (pf.clm[,"jdstart.gmt"] < 1053)&
  (!is.na(pf.clm[,"netrad"])) & (!is.infinite(pf.clm[,"netrad"])& (pf.clm[,"netrad"]>100));
x  <- mean(pf.clm[bad,"netrad"],rm.na=TRUE);
dummy0[bad] <- (dummy0[bad]*cal)/x

# To be used as reference
cal          <- (pf.clm[,"jdstart.gmt"]>=1445)&(pf.clm[,"jdstart.gmt"]<=1480)&
  (!is.nan(pf.clm[,"netrad"]))   # more or less one year ago
xcycle <- daycycle.year(pf.clm[cal,"netrad"],MM[cal],HR[cal]);
cal = mean(xcycle[xcycle>100],rm.na=TRUE)

# needs to be fixed. Very high values
# bad         <- (pf.clm[,"jdstart.gmt"]>=1850)&(pf.clm[,"jdstart.gmt"]<=2100);         
bad  <- (pf.clm[,"jdstart.gmt"] >= 1821) & (pf.clm[,"jdstart.gmt"] < 1841)&
  (!is.na(pf.clm[,"netrad"])) & (!is.infinite(pf.clm[,"netrad"])& (pf.clm[,"netrad"]>100));
x  <- mean(pf.clm[bad,"netrad"],rm.na=TRUE);
dummy0[bad] <- (dummy0[bad]*cal)/x

# ................................................................................
# To be used as reference
# ................................................................................
cal          <- (pf.clm[,"jdstart.gmt"]>=2100)&(pf.clm[,"jdstart.gmt"]<=2200)&
  (!is.nan(pf.clm[,"netrad"]))
xcycle <- daycycle.year(pf.clm[cal,"netrad"],MM[cal],HR[cal]);
cal = min(xcycle[xcycle<0],rm.na=TRUE)
# ................................................................................

# ................................................................................
# needs to be fixed. Low values
# ................................................................................
# time.index  <- seq(1845,2000,1)
# bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)]) & 
#   (!is.na(dummy0)) & (!is.infinite(dummy0) & (dummy0<=-40));
# dummy0[bad] <- NA;           
# 
# time.index  <- seq(1845,2000,1)
# for (g in seq(along=time.index))  {
#   bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (1+time.index[g]))& 
#     (!is.na(pf.clm[,"netrad"])) & (!is.infinite(pf.clm[,"netrad"])& (TOA==0));
#   if (length(bad[bad==TRUE])>=2)  {
#     x  <- min(pf.clm[bad,"netrad"],rm.na=TRUE); 
#     dummy1  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (1+time.index[g])) #& (!is.na(pf.clm[,"netrad"]))
#     dummy0[dummy1] <-  (dummy0[dummy1] -x + cal)
#   }
# }

# ................................................................................
# To be used as reference
cal          <- (pf.clm[,"jdstart.gmt"]>=4400)&(pf.clm[,"jdstart.gmt"]<=4500)&
  (!is.nan(pf.clm[,"netrad"]))
xcycle <- daycycle.year(pf.clm[cal,"netrad"],MM[cal],HR[cal]);
cal = mean(xcycle[xcycle<0],rm.na=TRUE)

# needs to be fixed. Low values
time.index  <- seq(4580,4655,1)
bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)]) & (dummy0<= -120);
dummy0[bad] <- NA

w <- fill.interpol(dummy0);    
bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)])
dummy0[bad]    <- w[bad]

time.index  <- seq(4655,4750,1)
bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)]) & (dummy0<= -180);
dummy0[bad] <- NA

w <- fill.interpol(dummy0);    
bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)])
dummy0[bad]    <- w[bad]

# for (g in seq(along=time.index))  {
#   bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (1+time.index[g]))& 
#     (!is.na(pf.clm[,"netrad"])) & (!is.infinite(pf.clm[,"netrad"]))  &  (pf.clm[,"netrad"]<0);
#   if (length(bad[bad==TRUE])>=2)  {
#     x  <- min(pf.clm[bad,"netrad"],rm.na=TRUE); 
#     dummy1  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (1+time.index[g])) & (!is.na(pf.clm[,"netrad"])) &
#       (pf.clm[,"netrad"]==x)
#     dummy0[dummy1] <-  NA
#   }
# }

time.index  <- seq(4580,4750,1) 
if ((min(pf.clm[,"jdstart.gmt"],rm.na=TRUE) >= time.index[1]) & (max(pf.clm[,"jdstart.gmt"],rm.na=TRUE) <= time.index[length(time.index)])) {
  for (g in seq(along=time.index))  {
    bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (1+time.index[g]))& 
      (!is.na(pf.clm[,"netrad"])) & (!is.infinite(pf.clm[,"netrad"]))  &  (pf.clm[,"netrad"]<=0);
    if (length(bad[bad==TRUE])>=2)  {
      x  <- mean(pf.clm[bad,"netrad"],rm.na=TRUE); 
      if (x<=cal){
        dummy1  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (1+time.index[g])) &
          (!is.na(pf.clm[,"netrad"]) &  (pf.clm[,"netrad"]<=0))
        dummy0[dummy1] <-  pf.clm[dummy1,"netrad"] -x + cal
      }
    }
  }
} 

bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)]) & (dummy0>10) & (TOA==0);
dummy0[bad] = NA

w <- fill.interpol(dummy0);    
bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)])
dummy0[bad]    <- w[bad]
# ................................................................................


# ................................................................................
# To be used as reference
# ................................................................................
# cal          <- (pf.clm[,"jdstart.gmt"]>=6840)&(pf.clm[,"jdstart.gmt"]<=6850)&
#   (!is.nan(pf.clm[,"netrad_cal"]))
# xcycle <- daycycle.year(pf.clm[cal,"netrad_cal"],MM[cal],HR[cal]);
# cal = mean(xcycle[xcycle<0],rm.na=TRUE)
cal          <- (pf.clm[,"jdstart.gmt"]>=6400)&(pf.clm[,"jdstart.gmt"]<=6500)&
  (!is.nan(pf.clm[,"netrad"]))
xcycle <- daycycle.year(pf.clm[cal,"netrad"],MM[cal],HR[cal]);
cal = mean(xcycle[xcycle<0],rm.na=TRUE)

# ................................................................................
# ................................................................................
# needs to be fixed. Low values 
# we need to remove drops in Rn observed at start of day of night as they are unreal (compared to netrad_cal)         
# ................................................................................
# ................................................................................
time.index  <- seq(6820,7455,1)
# y <- c(diff(pf.clm[,"netrad"]),NA)
bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)]) & 
  (!is.na(pf.clm[,"netrad"])) & (!is.infinite(pf.clm[,"netrad"]) & (pf.clm[,"netrad"]<=-150));
dummy0[bad] <- NA

w <- fill.interpol(dummy0);    
bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)])
dummy0[bad]    <- w[bad]

# needs to be fixed. Low values 
for (g in seq(along=time.index))  {
  bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (1+time.index[g]))& 
    (!is.na(pf.clm[,"netrad"])) & (!is.infinite(pf.clm[,"netrad"]))  &  (pf.clm[,"netrad"]<0);
  if (length(bad[bad==TRUE])>=2)  {
    x  <- mean(pf.clm[bad,"netrad"],rm.na=TRUE); 
    if ((x<=cal)&(!is.na(cal))){
      dummy1  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (1+time.index[g])) & (!is.na(pf.clm[,"netrad"]))
      dummy0[dummy1] <-  pf.clm[dummy1,"netrad"] -x + cal
    }
  }
}

bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)]) & (dummy0>10) & (TOA==0);
dummy0[bad] = NA

w <- fill.interpol(dummy0);    
bad  <- (pf.clm[,"jdstart.gmt"] >= time.index[1]) & (pf.clm[,"jdstart.gmt"] <= time.index[length(time.index)])
dummy0[bad]    <- w[bad]

# ...........................................................................................
pf.clm[,"netrad"] <- dummy0 
# ...........................................................................................


# #==========================================================================================#
# # 22-25 November 2008
# #Installed two new domeless Kipp & Zonen NetRads at tower top:main (SN: 082847)and Cal (SN:072788) .
# # NetRadiometer Serial no:082847 Sensitivity 14 uV/Wm-2
# # Check the monthly maximum of the first 4 month installation vs TOA
# dummy        <- (pf.clm[,"jdstart.gmt"]>=3258)&(pf.clm[,"jdstart.gmt"]<=3346)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){   
#   plot(pf.clm[dummy,1],pf.clm[dummy,"netrad"])
#   
#   out <- light.max.month(pf.clm[dummy,"netrad"],TOA[dummy],YR[dummy],MM[dummy]) 
#   cal <- (out[,"TOAselect"]/out[,"DATselect"]);   
#   cal.mean <- mean(cal, rm.nan=TRUE);           cal.std <- sd(cal)
#   
# } else { 
#   cal.mean <- 1.4;                               cal.std <- 0
# }
# # Relation between TOA and Rn is close to:
# print(paste("Relation between TOA and Rn is close to: ", substring(cal,3,4)))
# 
# #dummy        <- (pf.clm[,"jdstart.gmt"]>=5800)&(pf.clm[,"jdstart.gmt"]<=7050)     # 2008 to 2015
# #plot(pf.clm[dummy,1],pf.clm[dummy,"netrad"],type ="l")
# #points(pf.clm[dummy,1],pf.clm[dummy,"par1up"],type="l",col="red")
# dummy        <- (pf.clm[,"jdstart.gmt"]>=754)&(pf.clm[,"jdstart.gmt"]<=770)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=1036)&(pf.clm[,"jdstart.gmt"]<=1056)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=1056)&(pf.clm[,"jdstart.gmt"]<=1064)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=1064)&(pf.clm[,"jdstart.gmt"]<=1309)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=1309)&(pf.clm[,"jdstart.gmt"]<=1350)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=1370)&(pf.clm[,"jdstart.gmt"]<=1575)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=1821)&(pf.clm[,"jdstart.gmt"]<=1850)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=1850)&(pf.clm[,"jdstart.gmt"]<=1875)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=1992)&(pf.clm[,"jdstart.gmt"]<=2050)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=3350)&(pf.clm[,"jdstart.gmt"]<=3400)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
# dummy        <- (pf.clm[,"jdstart.gmt"]>=4600)&(pf.clm[,"jdstart.gmt"]<=4800)     # 2008 to 2015
# if (length(dummy[dummy==TRUE])>2){
#   out <- light.max.apply(pf.clm[dummy,"netrad"],TOA[dummy],cal.mean,cal.std) 
#   pf.clm[dummy,"netrad"] <- out
# }
#==========================================================================================#


#==========================================================================================#
#                 Clean up some extreme values profile CO2 and H2O                         #
#==========================================================================================#
keep2 <- pf.co2[,"co2.ppm"]
# bad <- (pf.co2[,"jdstart.gmt"]>=700)&(pf.co2[,"jdstart.gmt"]<=1000.)       # 2002 to 2008
# plot(pf.co2[bad,1],keep2[bad],ylim=range(100:800),type="l")

# bad <-  (pf.co2[,"flcal"]>200)
# pf.co2[bad,"co2.ppm"]  <- NA;       pf.co2[bad,"h2o.ppt"]  <- NA

if (flagH2O==0){
  # plot(pf.co2[,1],pf.co2[,"h2o.ppt"], ylim=range(0:50))
  dummy <- c(0,diff(pf.co2[,"h2o.ppt"]));                    # plot(dummy,ylim=range(-20:20))
  bad   <- ((dummy>=15) | (dummy<=-15) | (dummy==0))
  # points(pf.co2[,1],pf.co2[,"h2o.ppt"], ylim=range(10:50),col="red")
  pf.co2[bad,"h2o.ppt"]  <- NA
  bad   <- ((pf.co2[,"h2o.ppt"]   <= 10)      | (pf.co2[,"h2o.ppt"]   >= 50))
  # points(pf.co2[bad,1],pf.co2[bad,"h2o.ppt"],col="magenta")  #,xlim=range(4300:4500)
  pf.co2[bad,"h2o.ppt"] <- NA
  
  # plot(pf.co2[,1],pf.co2[,"co2.ppm"], ylim=range(100:900))
  dummy <- c(0,diff(pf.co2[,"co2.ppm"]));            # plot(dummy,ylim=range(-60:60))
  bad   <- ((dummy>=30) | (dummy<=-30) | (dummy==0))
  bad   <- (dummy==0)
  pf.co2[bad,"co2.ppm"]  <- NA
  # points(pf.co2[,1],pf.co2[,"co2.ppm"],col="red",ylim=range(100:800))
  bad   <- ((pf.co2[,"co2.ppm"]   <= 300)     | (pf.co2[,"co2.ppm"]   >= 800))
  # points(pf.co2[bad,1],pf.co2[bad,"co2.ppm"],col="red",type="l") 
  pf.co2[bad,"co2.ppm"] <- NA
}
#==========================================================================================#


#==========================================================================================#
#                 Clean by date profile CO2 and H2O                                        #
#==========================================================================================#
plot(pf.co2[,"jdstart.gmt"],pf.co2[,"h2o.ppt"],col="blue",pch=18,ylim=range(0:50))
bad <- 
  ((pf.co2[,"jdstart.gmt"] >=1)    & (pf.co2[,"jdstart.gmt"]<=709))|
  ((pf.co2[,"jdstart.gmt"] >=815)  & (pf.co2[,"jdstart.gmt"]<=817))|
  ((pf.co2[,"jdstart.gmt"] >=900)  & (pf.co2[,"jdstart.gmt"]<=903))|
  ((pf.co2[,"jdstart.gmt"] >=1061) & (pf.co2[,"jdstart.gmt"]<=1062.3))|
  ((pf.co2[,"jdstart.gmt"] >=1248.5) & (pf.co2[,"jdstart.gmt"]<=1249.5))|
  ((pf.co2[,"jdstart.gmt"] >=1268) & (pf.co2[,"jdstart.gmt"]<=1274.5))|
  ((pf.co2[,"jdstart.gmt"] >=1816) & (pf.co2[,"jdstart.gmt"]<=1821))|      # 2005
  ((pf.co2[,"jdstart.gmt"] >=1830) & (pf.co2[,"jdstart.gmt"]<=1840))|
  ((pf.co2[,"jdstart.gmt"] >=3344) & (pf.co2[,"jdstart.gmt"]<=3347))| # 2010
  ((pf.co2[,"jdstart.gmt"] >=3427) & (pf.co2[,"jdstart.gmt"]<=3429.5))| 
  ((pf.co2[,"jdstart.gmt"] >=3970) & (pf.co2[,"jdstart.gmt"]<=3985))| 
  ((pf.co2[,"jdstart.gmt"] >=4156.5) & (pf.co2[,"jdstart.gmt"]<=4177))|     # 2011
  ((pf.co2[,"jdstart.gmt"] >=4273.5) & (pf.co2[,"jdstart.gmt"]<=4278))|
  ((pf.co2[,"jdstart.gmt"] >=4342) & (pf.co2[,"jdstart.gmt"]<=4355))|
  ((pf.co2[,"jdstart.gmt"] >=4600) & (pf.co2[,"jdstart.gmt"]<=4603))|       # 2012
  ((pf.co2[,"jdstart.gmt"] >=4704.0) & (pf.co2[,"jdstart.gmt"]<=4710.8))|
  ((pf.co2[,"jdstart.gmt"] >=4738.)  & (pf.co2[,"jdstart.gmt"]<=5000.))|     # 2013 all out
  ((pf.co2[,"jdstart.gmt"] >=5537)   & (pf.co2[,"jdstart.gmt"]<=5541))|   # 2015
  ((pf.co2[,"jdstart.gmt"] >=5564)   & (pf.co2[,"jdstart.gmt"]<=5569))|
  # ((pf.co2[,"jdstart.gmt"] >=5677.5) & (pf.co2[,"jdstart.gmt"]<=5803.4))|
  ((pf.co2[,"jdstart.gmt"] >=5840) & (pf.co2[,"jdstart.gmt"]<=5994))|        # low CO2
  ((pf.co2[,"jdstart.gmt"] >=5653) & (pf.co2[,"jdstart.gmt"]<=5845))|        # 2015 no flow
  ((pf.co2[,"jdstart.gmt"] >=5860) & (pf.co2[,"jdstart.gmt"]<=5993))|       # low 2015
  ((pf.co2[,"jdstart.gmt"] >=5845) & (pf.co2[,"jdstart.gmt"]<=5892))|        # 2016
  ((pf.co2[,"jdstart.gmt"] >=6011) & (pf.co2[,"jdstart.gmt"]<=6018))|
  ((pf.co2[,"jdstart.gmt"] >=6173) & (pf.co2[,"jdstart.gmt"]<=6203))|
  ((pf.co2[,"jdstart.gmt"] >=6838) & (pf.co2[,"jdstart.gmt"]<=6848))|       # 2017
  ((pf.co2[,"jdstart.gmt"] >=7419) & (pf.co2[,"jdstart.gmt"]<=7425))|       # 2020
  ((pf.co2[,"jdstart.gmt"] >=7570) & (pf.co2[,"jdstart.gmt"]<=7574))
points(pf.co2[,"jdstart.gmt"],pf.co2[,"h2o.ppt"],col="red",pch=18,ylim=range(0:50))
pf.co2[bad,"h2o.ppt"]  <- NA
#points(pf.co2[,1],pf.co2[,"h2o.ppt"],col="red",ylim=range(0:50))

## for calibrating h2o.....................................2003..................#
if (flagH2O==0){
  # plot(pf.co2[,1],pf.co2[,"co2.ppm"])
  dummy <- c(0,diff(pf.co2[,"co2.ppm"]))
  bad   <- ((dummy <= -500) | (dummy ==0) | (dummy >= 500))
  pf.co2[bad,"co2.ppm"]  <- NA
  
  # bad <- (pf.clm[,"jdstart.gmt"]>=700)&(pf.clm[,"jdstart.gmt"]<=1000.)       # 2002 to 2008
  # points(pf.clm[bad,1],pf.co2[bad,"co2.ppm"],col="green",ylim=range(-1:1),type="l")
  
  # ((pf.co2[,"jdstart.gmt"] > 1558) & (pf.co2[,"jdstart.gmt"] <= 1576.02))   # abnormaly high
  
  # bad<-((pf.co2[,"jdstart.gmt"] > 700) & (pf.co2[,"jdstart.gmt"] <= 800))
  # plot(pf.co2[bad,1],keep2[bad],ylim=range(300:800),type="l")
  # bad<-((ed1.flx[,"jdstart.gmt"] > 700) & (ed1.flx[,1] <= 800))
  # points(pf.clm[bad,1],350+TOA[bad]*.1,col="orange",type="l") 
  
  bad <- 
    # ((pf.co2[,"jdstart.gmt"] > 1)      & (pf.co2[,"jdstart.gmt"] <= 709))|          # 2001
    ((pf.co2[,"jdstart.gmt"] > 1113.8) & (pf.co2[,"jdstart.gmt"] <= 1114.9))|
    ((pf.co2[,"jdstart.gmt"] > 1268.9) & (pf.co2[,"jdstart.gmt"] <= 1274.8))|
    ((pf.co2[,"jdstart.gmt"] > 1355)   & (pf.co2[,"jdstart.gmt"] <= 1360))|
    ((pf.co2[,"jdstart.gmt"] > 1564.5) & (pf.co2[,"jdstart.gmt"] <= 1567.5))|
    ((pf.co2[,"jdstart.gmt"] > 1575)   & (pf.co2[,"jdstart.gmt"] <= 1576.7))|
    ((pf.co2[,"jdstart.gmt"] > 1803)   & (pf.co2[,"jdstart.gmt"] <= 1811))|
    ((pf.co2[,"jdstart.gmt"] > 1816)   & (pf.co2[,"jdstart.gmt"] <= 1821))|
    ((pf.co2[,"jdstart.gmt"] > 1925.2) & (pf.co2[,"jdstart.gmt"] <= 1939))|
    ((pf.co2[,"jdstart.gmt"] > 2146)   & (pf.co2[,"jdstart.gmt"] <= 2150))|
    # ((pf.co2[,"jdstart.gmt"] > 3140) & (pf.co2[,"jdstart.gmt"] <= 3143))|
    ((pf.co2[,"jdstart.gmt"] > 3259.5) & (pf.co2[,"jdstart.gmt"] <= 3261.2))|
    # ((pf.co2[,"jdstart.gmt"] > 3262.5) & (pf.co2[,"jdstart.gmt"] <= 3280))|    # can be commented, exagerated amplitude 
    ((pf.co2[,"jdstart.gmt"] > 3276) & (pf.co2[,"jdstart.gmt"] <= 3284))|
    ((pf.co2[,"jdstart.gmt"] > 3344) & (pf.co2[,"jdstart.gmt"] <= 3347))|
    ((pf.co2[,"jdstart.gmt"] > 3427) & (pf.co2[,"jdstart.gmt"] <= 3430))|
    ((pf.co2[,"jdstart.gmt"] > 3490) & (pf.co2[,"jdstart.gmt"] <= 3492))|
    ((pf.co2[,"jdstart.gmt"] > 3610) & (pf.co2[,"jdstart.gmt"] <= 3626))|
    # ((pf.co2[,"jdstart.gmt"] >=3932) & (pf.co2[,"jdstart.gmt"]<=3939.5))|
    ((pf.co2[,"jdstart.gmt"] > 3960) & (pf.co2[,"jdstart.gmt"] <= 3986))|      # could be recovered
    ((pf.co2[,"jdstart.gmt"] > 4077) & (pf.co2[,"jdstart.gmt"] <= 4078))|
    ((pf.co2[,"jdstart.gmt"] > 4143) & (pf.co2[,"jdstart.gmt"] <= 4145))|
    ((pf.co2[,"jdstart.gmt"] >= 4156)  & (pf.co2[,"jdstart.gmt"] <= 4177))|     # most already removed
    ((pf.co2[,"jdstart.gmt"] > 4273.5) & (pf.co2[,"jdstart.gmt"] <= 4278))|
    ((pf.co2[,"jdstart.gmt"] > 4282)   & (pf.co2[,"jdstart.gmt"] <= 4288))|
    # ((pf.co2[,"jdstart.gmt"] > 4289.5) & (pf.co2[,"jdstart.gmt"] <= 4292))|
    ((pf.co2[,"jdstart.gmt"] > 4296)   & (pf.co2[,"jdstart.gmt"] <= 4299))|
    # ((pf.co2[,"jdstart.gmt"] > 4319.5) & (pf.co2[,"jdstart.gmt"] <= 4323))|
    ((pf.co2[,"jdstart.gmt"] > 4361)   & (pf.co2[,"jdstart.gmt"] <= 4387))|  # could be recover
    
    # ((pf.co2[,"jdstart.gmt"] > 4370) & (pf.co2[,"jdstart.gmt"] <= 4387.6))|
    
    ((pf.co2[,"jdstart.gmt"] > 4411) & (pf.co2[,"jdstart.gmt"] <= 4416))| 
    # ((pf.co2[,"jdstart.gmt"] > 4472) & (pf.co2[,"jdstart.gmt"] <= 4474))|
    ((pf.co2[,"jdstart.gmt"] > 4630) & (pf.co2[,"jdstart.gmt"] <= 4668))|
    
    ((pf.co2[,"jdstart.gmt"] > 4630) & (pf.co2[,"jdstart.gmt"] <= 4900))|  #better clean all
    
    ((pf.co2[,"jdstart.gmt"] > 4704) & (pf.co2[,"jdstart.gmt"] <= 4864))|  #long stretch without measurement
    ((pf.co2[,"jdstart.gmt"] > 4870) & (pf.co2[,"jdstart.gmt"] <= 4879))|  #long stretch without measurement
    ((pf.co2[,"jdstart.gmt"] > 4892) & (pf.co2[,"jdstart.gmt"] <= 5000))|  #long strech without measurement
    
    ((pf.co2[,"jdstart.gmt"] >= 5502) & (pf.co2[,"jdstart.gmt"] <= 5572))|
    ((pf.co2[,"jdstart.gmt"] >= 5570) & (pf.co2[,"jdstart.gmt"] <= 5650))| 
    ((pf.co2[,"jdstart.gmt"] >= 5650) & (pf.co2[,"jdstart.gmt"] <= 5663))|
    ((pf.co2[,"jdstart.gmt"] >= 5676) & (pf.co2[,"jdstart.gmt"] <= 5890))|
    ((pf.co2[,"jdstart.gmt"] >= 5592) & (pf.co2[,"jdstart.gmt"] <= 5880))|  ### THIS CAN BE REMOVED IF CAL FIXED
    
    ((pf.co2[,"jdstart.gmt"] >= 5676) & (pf.co2[,"jdstart.gmt"] <= 5890))|
    ((pf.co2[,"jdstart.gmt"] >= 5912) & (pf.co2[,"jdstart.gmt"] <= 5916))|
    ((pf.co2[,"jdstart.gmt"] >= 6013) & (pf.co2[,"jdstart.gmt"] <= 6017))|
    ((pf.co2[,"jdstart.gmt"] >= 6100) & (pf.co2[,"jdstart.gmt"] <= 6104))|
    ((pf.co2[,"jdstart.gmt"] >= 6121) & (pf.co2[,"jdstart.gmt"] <= 6160))|
    ((pf.co2[,"jdstart.gmt"] >= 6160) & (pf.co2[,"jdstart.gmt"] <= 6165))|
    ((pf.co2[,"jdstart.gmt"] >= 6165) & (pf.co2[,"jdstart.gmt"] <= 6234))|
    ((pf.co2[,"jdstart.gmt"] >= 6305) & (pf.co2[,"jdstart.gmt"] <= 6308))|
    ((pf.co2[,"jdstart.gmt"] >= 6375) & (pf.co2[,"jdstart.gmt"] <= 6378))|
    ((pf.co2[,"jdstart.gmt"] >= 6559) & (pf.co2[,"jdstart.gmt"] <= 6578))|
    ((pf.co2[,"jdstart.gmt"] >= 6694) & (pf.co2[,"jdstart.gmt"] <= 6699))|
    ((pf.co2[,"jdstart.gmt"] >= 6750) & (pf.co2[,"jdstart.gmt"] <= 6781))|
    ((pf.co2[,"jdstart.gmt"] >= 6802) & (pf.co2[,"jdstart.gmt"] <= 6824))|
    ((pf.co2[,"jdstart.gmt"] >= 6837.5) & (pf.co2[,"jdstart.gmt"] <= 6850))|
    ((pf.co2[,"jdstart.gmt"] >= 6850) & (pf.co2[,"jdstart.gmt"] <= 6888.7))|
    ((pf.co2[,"jdstart.gmt"] >= 6940) & (pf.co2[,"jdstart.gmt"] <= 6956))| 
    ((pf.co2[,"jdstart.gmt"] >= 6969.5) & (pf.co2[,"jdstart.gmt"] <= 6972))|
    ((pf.co2[,"jdstart.gmt"] >= 6871) & (pf.co2[,"jdstart.gmt"] <= 6885))|
    ((pf.co2[,"jdstart.gmt"] >= 6936) & (pf.co2[,"jdstart.gmt"] <= 6944))|
    ((pf.co2[,"jdstart.gmt"] >= 7290) & (pf.co2[,"jdstart.gmt"] <= 7294))|
    ((pf.co2[,"jdstart.gmt"] >= 7569) & (pf.co2[,"jdstart.gmt"] <= 7574))
  pf.co2[bad,"co2.ppm"]  <- NA
  
  # # EB and EA swapped 2011/12/18 voltages inverted
  # bad <- ((pf.co2[,"jdstart.gmt"] > 4364) & (pf.co2[,"jdstart.gmt"] <= 4366))
  # coef2 <- (pf.co2[bad,"coef2"]);  coef3 <- (pf.co2[bad,"coef3"]); coef1 <- pf.co2[bad,"coef1"];  
  # 
  # dummy <- -5+pf.co2[bad,"co2.v"];  
  # pf.co2[bad,"co2.ppm"] <- (dummy*dummy*coef1[1])+(dummy*coef2[1])+coef3[1]
  pf.co2[bad,"co2.ppm"] <-NA
  
  # points(pf.co2[,1],pf.co2[,"co2.ppm"],col="red")
  
  bad <- ((pf.co2[,"jdstart.gmt"] > 4750) & (pf.co2[,"jdstart.gmt"] <= 4978) & (pf.co2[,"h2o.ppt"]<10))
  pf.co2[bad,"h2o.ppt"]  <- NA
}
#==========================================================================================#


#==========================================================================================#
# Atmospheric pressure                                                                     #
#==========================================================================================#
bad   <- ((gd.clm[,"pamb"]  <= 500)  | (gd.clm[,"pamb"] >= 800) |
            (gd.clm[,"pamb"] ==0))
gd.clm[bad,"pamb"]          <-  NA
# bad   <- ((gd.clm[,1]       >= 3675) & (gd.clm[,1]      <= 3720))
# gd.clm[bad,"pamb"]          <-  NA

# good time for an average number ..........................................
bad   <- ((gd.clm[,1]        >= 6200) & (gd.clm[,1]     <= 6350))   #2016 Natal Pamb sensor - lower mean
cal <- mean(gd.clm[bad,"pamb"], na.rm=TRUE)

# low value average compared to the correct one ..........................................
bad   <- ((gd.clm[,1]        >= 3670) & (gd.clm[,1]     <= 4200)) & (gd.clm[,"pamb"]>640)
gd.clm[bad,"pamb"] <- NA

bad   <- ((gd.clm[,1]        >= 3670) & (gd.clm[,1]     <= 4150))   #mean value abnormally low
dummy <- mean(gd.clm[bad,"pamb"], na.rm=TRUE)
gd.clm[bad,"pamb"] <- gd.clm[bad,"pamb"]+cal-dummy

bad   <- ((gd.clm[,1]        >= 4150) & (gd.clm[,1]     <= 5000))
dummy <- mean(gd.clm[bad,"pamb"], na.rm=TRUE)
gd.clm[bad,"pamb"] <- gd.clm[bad,"pamb"]+cal-dummy

# ........................................................................................
bad   <- ((gd.clm[,1]        >= 6229) & (gd.clm[,1]     <= 6429))
pamb.mean <- mean(gd.clm[bad,"pamb"], na.rm=TRUE)
bad   <- ((gd.clm[,1]        >= 3710.604) & (gd.clm[,1] <= 4270.583))
dummy <- mean(gd.clm[bad,"pamb"], na.rm=TRUE)
gd.clm[bad,"pamb"] <- gd.clm[bad,"pamb"]*pamb.mean/dummy
# low value average compared to the correct one ..........................................
bad   <- ((gd.clm[,1]        >= 5990) & (gd.clm[,1]     <= 6151))   #2016 Natal Pamb sensor - lower mean
dummy <- mean(gd.clm[bad,"pamb"], na.rm=TRUE)
bad   <- ((gd.clm[,1]        >= 5990) & (gd.clm[,1]     <= 6151))   #2016 Natal Pamb sensor - lower mean
gd.clm[bad,"pamb"] <- gd.clm[bad,"pamb"]+cal-dummy

bad   <- ((gd.clm[,"pamb"]  <= 722)  | (gd.clm[,"pamb"] >= 740) |
            (gd.clm[,"pamb"] ==0))
gd.clm[bad,"pamb"]          <- NA
#==========================================================================================#


#==========================================================================================#
# Climate variables with extremely out-of-range numbers                                    #
#==========================================================================================#
bad <- (pf.clm[,"par1up"]     <= -10) | (pf.clm[,"par1up"]     >= 3000)
pf.clm[bad,"par1up"]          <-  NA
bad <- (pf.clm[,"par2up"]     <= -10) | (pf.clm[,"par2up"]     >= 200)
pf.clm[bad,"par2up"]          <-  NA
bad <- (pf.clm[,"par1dn"]     <= -10) | (pf.clm[,"par1dn"]     >= 1000)
pf.clm[bad,"par1dn"]          <-  NA
bad <- (pf.clm[,"par_cal"]    <= -10) | (pf.clm[,"par_cal"]    >= 3000)
pf.clm[bad,"par_cal"]         <-  NA
bad <- (pf.clm[,"netrad"]     <= -300) | (pf.clm[,"netrad"]    >= 1500)
pf.clm[bad,"netrad"]          <- NA
bad <- (pf.clm[,"netrad_cal"]  <= -300) | (pf.clm[,"netrad_cal"]  >= 1500)
pf.clm[bad,"netrad_cal"]      <- NA
bad <- (pf.sun[,"difrad.umol"] <= -50)   | (pf.sun[,"difrad.umol"] >= 1000)
pf.sun[bad,"difrad.umol"]     <- NA
bad <- (pf.sun[,"totrad.umol"] <= -50)   | (pf.sun[,"totrad.umol"] >= 1500)
pf.sun[bad,"totrad.umol"]     <- NA

bad <- (pf.co2[,"h2o.ppt"] <= 1)
pf.co2[bad,"h2o.ppt"]      <- NA
bad <- ((pf.clm[,"rain"] < 0)|(pf.clm[,"rain"] > 70))
pf.clm[bad,"rain"]         <- NA
#==========================================================================================#


#==========================================================================================#
#                Air Temperature                                                           #
#==========================================================================================#
bad <- is.infinite(pf.clm[,"tair1.c"]);    pf.clm[bad,"tair1.c"] <- NA
bad <- is.infinite(pf.clm[,"tair2"]);      pf.clm[bad,"tair2"] <- NA
bad <- is.infinite(pf.clm[,"tair3"]);      pf.clm[bad,"tair3"] <- NA
bad <- is.infinite(pf.clm[,"tair4"]);      pf.clm[bad,"tair4"] <- NA
bad <- is.infinite(pf.clm[,"tair5"]);      pf.clm[bad,"tair5"] <- NA
bad <- is.infinite(pf.clm[,"tair6"]);      pf.clm[bad,"tair6"] <- NA
bad <- is.infinite(pf.clm[,"tair7"]);      pf.clm[bad,"tair7"] <- NA
bad <- is.infinite(pf.clm[,"tair8"]);      pf.clm[bad,"tair8"] <- NA

x <- spike.detection(pf.clm[,"tair1.c"],7);   pf.clm[,"tair1.c"] <- x;
x <- spike.detection(pf.clm[,"tair3"],7);     pf.clm[,"tair3"] <- x;
x <- spike.detection(pf.clm[,"tair2"],7);     pf.clm[,"tair2"] <- x;
x <- spike.detection(pf.clm[,"tair4"],7);     pf.clm[,"tair4"] <- x;
x <- spike.detection(pf.clm[,"tair5"],7);     pf.clm[,"tair5"] <- x;
x <- spike.detection(pf.clm[,"tair6"],7);     pf.clm[,"tair6"] <- x;
x <- spike.detection(pf.clm[,"tair7"],7);     pf.clm[,"tair7"] <- x;
x <- spike.detection(pf.clm[,"tair8"],7);     pf.clm[,"tair8"] <- x;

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
bad <-  (pf.clm[,1]       >= 493  & pf.clm[,1]         <= 500) |
  (pf.clm[,1]             >= 576  & pf.clm[,1]         <= 596) |
  (pf.clm[,1]             >= 3973 & pf.clm[,1]         <= 3985) |
  (pf.clm[,1]             >= 4528 & pf.clm[,1]         <= 4560) |
  (pf.clm[,1]             >= 4851 & pf.clm[,1]         <= 4861) |
  (pf.clm[,1]             >= 6145 & pf.clm[,1]         <= 6160) |
  (pf.clm[,1]             >= 6035 & pf.clm[,1]         <= 6037) |
  (pf.clm[,1]             >= 6507 & pf.clm[,1]         <= 6509) 
pf.clm[bad,"tair2"]       <- NA
bad <- (pf.clm[,1]        >= 576  & pf.clm[,1]        <= 596) |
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
#==========================================================================================#


#==========================================================================================#
#                Wind Speed check when repaired 2016                                       #
#==========================================================================================#
bad <- (pf.clm[,"ws1.m.s"]  <= -5) | (pf.clm[,"ws1.m.s"]  >=  200)|
  (pf.clm[,"jdstart.gmt"]  >= 874  & pf.clm[,"jdstart.gmt"] <= 876.2) |
  (pf.clm[,"jdstart.gmt"]  >= 1025.6 & pf.clm[,"jdstart.gmt"] <= 1027) |
  (pf.clm[,"jdstart.gmt"]  >= 1183.5 & pf.clm[,"jdstart.gmt"] <= 1204.5) |
  (pf.clm[,"jdstart.gmt"]  >= 3772   & (pf.clm[,"jdstart.gmt"] <= 4550)) |
  (pf.clm[,"jdstart.gmt"]  >= 4455.708  & pf.clm[,"jdstart.gmt"] <= 4584.500) | #maybe recoverable
  (pf.clm[,"jdstart.gmt"]  >= 4585.708  & pf.clm[,"jdstart.gmt"] <= 4599.521) |
  (pf.clm[,"jdstart.gmt"]  >= 4704  & pf.clm[,"jdstart.gmt"] <= 4843.375) |
  (pf.clm[,"jdstart.gmt"]  >= 4830  & pf.clm[,"jdstart.gmt"] <= 4940) |
  (pf.clm[,"jdstart.gmt"]  >= 4916.458  & pf.clm[,"jdstart.gmt"] <= 5565.396) |
  (pf.clm[,"jdstart.gmt"]  >= 5987.604  & pf.clm[,"jdstart.gmt"] <= 6863.771) |
  (pf.clm[,"jdstart.gmt"]  >= 6893  & pf.clm[,"jdstart.gmt"] <= 6906)
pf.clm[bad,"ws1.m.s"]      <- NA
pf.clm[bad,"sws1"]         <- NA

bad <- ((pf.clm[,"ws2"]     <= -5) | (pf.clm[,"ws2"]  >=  10))|
  ((pf.clm[,"jdstart.gmt"]>= 1075)  & (pf.clm[,"jdstart.gmt"] <= 1084))| 
  ((pf.clm[,"jdstart.gmt"]>= 1184)  & (pf.clm[,"jdstart.gmt"] <= 1205))| 
  ((pf.clm[,"jdstart.gmt"]>= 4338)  & (pf.clm[,"jdstart.gmt"] <= 4350)) |
  ((pf.clm[,"jdstart.gmt"]>= 4830)  & (pf.clm[,"jdstart.gmt"] <= 4980)) |
  ((pf.clm[,"jdstart.gmt"]>= 5987.604)  & (pf.clm[,"jdstart.gmt"] <= 6863.771)) |
  ((pf.clm[,"jdstart.gmt"]>= 6860)  & (pf.clm[,"jdstart.gmt"] <= 6880)) |
  ((pf.clm[,"jdstart.gmt"]>= 6860)  & (pf.clm[,"jdstart.gmt"] <= 7379)) 
pf.clm[bad,"ws2"]          <-  NA
pf.clm[bad,"sws2"]         <-  NA

bad <- ((pf.clm[,"ws3"]     <= -5) | (pf.clm[,"ws3"]  >=  20))|
  ((pf.clm[,"jdstart.gmt"]>= 1184)  & (pf.clm[,"jdstart.gmt"] <= 1205))|
  ((pf.clm[,"jdstart.gmt"] >= 1320 )  & (pf.clm[,"jdstart.gmt"] < 1374)) |
  ((pf.clm[,"jdstart.gmt"] >= 3183.521 )  & (pf.clm[,"jdstart.gmt"] <= 3495)) |
  ((pf.clm[,"jdstart.gmt"] >= 3560 )  & (pf.clm[,"jdstart.gmt"] <= 3821.854)) |
  ((pf.clm[,"jdstart.gmt"] >= 3846    )  & (pf.clm[,"jdstart.gmt"] <= 3850.646)) |
  ((pf.clm[,"jdstart.gmt"] >= 3906 )  & (pf.clm[,"jdstart.gmt"] <= 4354.417)) |
  ((pf.clm[,"jdstart.gmt"] >= 4350 )  & (pf.clm[,"jdstart.gmt"] <= 4370)) |
  ((pf.clm[,"jdstart.gmt"] >= 4350 )  & (pf.clm[,"jdstart.gmt"] <= 4455.708)) |
  ((pf.clm[,"jdstart.gmt"] >= 4455.708)  & (pf.clm[,"jdstart.gmt"] <= 4584.500)) | #maybe recoverable
  ((pf.clm[,"jdstart.gmt"] >= 4738 )  & (pf.clm[,"jdstart.gmt"] <= 4770)) |
  ((pf.clm[,"jdstart.gmt"] >= 4800)  & (pf.clm[,"jdstart.gmt"] <= 5000)) | 
  ((pf.clm[,"jdstart.gmt"] >= 5987.604)  & (pf.clm[,"jdstart.gmt"] <= 6863.771)) |
  ((pf.clm[,"jdstart.gmt"] >= 7028)  & (pf.clm[,"jdstart.gmt"] <= 7084.7)) 
pf.clm[bad,"ws3"]          <- NA
pf.clm[bad,"sws3"]         <- NA

bad <- (pf.clm[,"ws4"]      < -5 | (pf.clm[,"ws4"]  >  20))|
  ((pf.clm[,"jdstart.gmt"]  > 1183) & (pf.clm[,"jdstart.gmt"] < 1204.5)) |
  ((pf.clm[,"jdstart.gmt"]  > 1320) & (pf.clm[,"jdstart.gmt"] < 1500)) |
  ((pf.clm[,"jdstart.gmt"]  > 3866.188) & (pf.clm[,"jdstart.gmt"] < 3913.438)) |
  ((pf.clm[,"jdstart.gmt"]  > 4270) & (pf.clm[,"jdstart.gmt"] < 4290)) |
  ((pf.clm[,"jdstart.gmt"]  > 4279.646) & (pf.clm[,"jdstart.gmt"] < 4295.729)) |
  ((pf.clm[,"jdstart.gmt"]  > 4455.708) & (pf.clm[,"jdstart.gmt"] < 4584.500)) | #maybe recoverable
  ((pf.clm[,"jdstart.gmt"]  > 4334.604) & (pf.clm[,"jdstart.gmt"] < 4455.708)) |
  ((pf.clm[,"jdstart.gmt"]  > 4705.000) & (pf.clm[,"jdstart.gmt"] < 5682.979)) |
  ((pf.clm[,"jdstart.gmt"]  > 4830) & (pf.clm[,"jdstart.gmt"] < 4940)) |
  ((pf.clm[,"jdstart.gmt"]  > 5894.833) & (pf.clm[,"jdstart.gmt"] < 6151.083)) | 
  ((pf.clm[,"jdstart.gmt"]  > 6150) & (pf.clm[,"jdstart.gmt"] < 6160)) |
  ((pf.clm[,"jdstart.gmt"]  > 6290) & (pf.clm[,"jdstart.gmt"] < 6293)) |
  ((pf.clm[,"jdstart.gmt"]  > 6327) & (pf.clm[,"jdstart.gmt"] < 6872)) |
  ((pf.clm[,"jdstart.gmt"]  > 6950) & (pf.clm[,"jdstart.gmt"] < 7150)) |
  ((pf.clm[,"jdstart.gmt"]  > 7244) & (pf.clm[,"jdstart.gmt"] < 7254)) |
  ((pf.clm[,"jdstart.gmt"]  > 7326) & (pf.clm[,"jdstart.gmt"] < 7335)) |
  ((pf.clm[,"jdstart.gmt"]  > 7370) & (pf.clm[,"jdstart.gmt"] < 7379)) |
  ((pf.clm[,"jdstart.gmt"]  > 7394) & (pf.clm[,"jdstart.gmt"] < 7320))
pf.clm[bad,"ws4"]          <- NA
pf.clm[bad,"sws4"]         <- NA

bad <-  (pf.clm[,"ws4"]  >  2) &
  ((pf.clm[,"jdstart.gmt"]  > 6260) & (pf.clm[,"jdstart.gmt"] < 6320)) 
pf.clm[bad,"ws4"]          <- NA
pf.clm[bad,"sws4"]         <- NA

bad <- ((pf.clm[,"jdstart.gmt"]>= 3906)  & (pf.clm[,"jdstart.gmt"] <= 4400))
pf.clm[bad,"ws3"]         <- pf.clm[bad,"ws4"] 
pf.clm[bad,"sws3"]        <- pf.clm[bad,"sws4"] 
pf.clm[bad,"ws4"]         <- NA
pf.clm[bad,"sws4"]        <- NA
#==========================================================================================#


#==========================================================================================#
#                       Bad Flows & Pressures                                              #
#==========================================================================================#
bad.fl <- ((pf.co2[,"fsam.sccm"] <= 950) | (pf.co2[,"fsam.sccm"] >= 0 ))
bad.pr <- ((pf.co2[,"pair.t"] <= 480)    | (pf.co2[,"pair.t"] >= 500))
bad.fl[is.na(bad.fl)]      <- FALSE
bad.pr[is.na(bad.pr)]      <- FALSE
#v.raw[bad.fl]             <- NA 
#v.raw[bad.pr]             <- NA 
#==========================================================================================#


#========================================================================================#
#   Correct Zero Offset in Diffuse Radiation Time Series: "dif.adj"                      #
#========================================================================================#
tt        <- pf.sun[,"jdstart.gmt"]
dif.rad   <- pf.sun[,"difrad.umol"]
tot.rad   <- pf.sun[,"totrad.umol"]
hr        <- (tt-floor(tt))*24
nt        <- hr >= 3.5 & hr <= 4.5
n.dif.val <- dif.rad[nt]
n.tt      <- tt     [nt]
if (length(n.dif.val[!is.na(n.dif.val)])>2) {
  dif.off   <- approx(n.tt,n.dif.val,xout=tt,rule=2)$y
  dif.adj   <- dif.rad - dif.off
  bad          <- (dif.adj >= tot.rad) | (dif.adj<=0)
  dif.adj[bad] <- NA
  bad          <- (tot.rad <=0)
  dif.adj[bad] <- 0
  pf.sun[,"difrad.umol"] <- dif.adj
}
#=========================================================================================#


#-----------------------------------------------------------------------------------------#
#   Filter out unrealistic diffuse and total sunshine values                              #
#-----------------------------------------------------------------------------------------#
bad <- pf.sun[,"difrad.umol"] > (50+pf.sun[,"totrad.umol"])
pf.sun[bad,"difrad.umol"] <- NA;                            pf.sun[bad,"totrad.umol"] <- NA
#-----------------------------------------------------------------------------------------#

#=========================================================================================#
# Remove by timing radiation                                                              #
#=========================================================================================#
# dummy        <- (pf.clm[,"jdstart.gmt"]>=5910.1)&(pf.clm[,"jdstart.gmt"]<=5914.1)
# plot(pf.clm[dummy,"netrad"])

bad <- (pf.clm[,"jdstart.gmt"]<=467)|
  (pf.clm[,"jdstart.gmt"]>=576)&(pf.clm[,"jdstart.gmt"]<=596)|
  (pf.clm[,"jdstart.gmt"]>=1870)&(pf.clm[,"jdstart.gmt"]<=1874.)|
  (pf.clm[,"jdstart.gmt"]>=1880.5)&(pf.clm[,"jdstart.gmt"]<=1885)|
  (pf.clm[,"jdstart.gmt"]>=1899)&(pf.clm[,"jdstart.gmt"]<=1902)|
  (pf.clm[,"jdstart.gmt"]>=1907)&(pf.clm[,"jdstart.gmt"]<=1910)|
  (pf.clm[,"jdstart.gmt"]>=1920)&(pf.clm[,"jdstart.gmt"]<=1923)|
  (pf.clm[,"jdstart.gmt"]>=2213)&(pf.clm[,"jdstart.gmt"]<=2217)|
  (pf.clm[,"jdstart.gmt"]>=3133.958)&(pf.clm[,"jdstart.gmt"]<=3253.667)|
  (pf.clm[,"jdstart.gmt"]>=3359.80)&(pf.clm[,"jdstart.gmt"]<=3360.80)|
  (pf.clm[,"jdstart.gmt"]>=3606.562)&(pf.clm[,"jdstart.gmt"]<=3620.104)|
  (pf.clm[,"jdstart.gmt"]>=3702.0)&(pf.clm[,"jdstart.gmt"]<=3704.4)|
  (pf.clm[,"jdstart.gmt"]>=3962.700)&(pf.clm[,"jdstart.gmt"]<=3973.500)|
  (pf.clm[,"jdstart.gmt"]>=4091.700)&(pf.clm[,"jdstart.gmt"]<=4185.600)|
  (pf.clm[,"jdstart.gmt"]>=4315.600)&(pf.clm[,"jdstart.gmt"]<=4344.900)|
  (pf.clm[,"jdstart.gmt"]>=4704.000)&(pf.clm[,"jdstart.gmt"]<=4850.062)|
  (pf.clm[,"jdstart.gmt"]>=4860.833)&(pf.clm[,"jdstart.gmt"]<=4863.125)|
  #    (pf.clm[,"jdstart.gmt"]>=4905.771)&(pf.clm[,"jdstart.gmt"]<=4912.875)|
  (pf.clm[,"jdstart.gmt"]>=5989.708)&(pf.clm[,"jdstart.gmt"]<=5997.417)|
  (pf.clm[,"jdstart.gmt"]>=6055.875)&(pf.clm[,"jdstart.gmt"]<=6060.562)|
  (pf.clm[,"jdstart.gmt"]>=6145.7)&(pf.clm[,"jdstart.gmt"]<=6159.5)|
  (pf.clm[,"jdstart.gmt"]>=6262.9)&(pf.clm[,"jdstart.gmt"]<=6276.4)
pf.clm[bad,"netrad"] <- NA

# bad <- (pf.clm[,"jdstart.gmt"]>=4580)&(pf.clm[,"jdstart.gmt"]<=4710)&(pf.clm[,"netrad"]<=-25)
# pf.clm[bad,"netrad"] <- NA

# (pf.clm[,"jdstart.gmt"]>=1405)&(pf.clm[,"jdstart.gmt"]<=1707.2)|
#  (pf.clm[,"jdstart.gmt"]>=1458)&(pf.clm[,"jdstart.gmt"]<=1463)|
bad <- 
  (pf.clm[,"jdstart.gmt"]>=576)&(pf.clm[,"jdstart.gmt"]<=596)|
  (pf.clm[,"jdstart.gmt"]>=782)&(pf.clm[,"jdstart.gmt"]<=795)|
  (pf.clm[,"jdstart.gmt"]>=1340) &(pf.clm[,"jdstart.gmt"]<=1360)|
  ((pf.clm[,"jdstart.gmt"]>=2050) & (pf.clm[,"jdstart.gmt"]<=2147))|
  (pf.clm[,"jdstart.gmt"]>=2213)&(pf.clm[,"jdstart.gmt"]<=2217)|
  # (pf.clm[,"jdstart.gmt"]>=2250) &(pf.clm[,"jdstart.gmt"]<=3000)|
  (pf.clm[,"jdstart.gmt"]>=3639)&(pf.clm[,"jdstart.gmt"]<=3652)|
  (pf.clm[,"jdstart.gmt"]>=3973.833)&(pf.clm[,"jdstart.gmt"]<=3984.729)|
  (pf.clm[,"jdstart.gmt"]>=4725.333)&(pf.clm[,"jdstart.gmt"]<=5795.667)|
  (pf.clm[,"jdstart.gmt"]>=5880.521)&(pf.clm[,"jdstart.gmt"]<=5989.604)|
  (pf.clm[,"jdstart.gmt"]>=6145.7)&(pf.clm[,"jdstart.gmt"]<=6159.5)|
  (pf.clm[,"jdstart.gmt"]>=6262.9)&(pf.clm[,"jdstart.gmt"]<=6276.4)
pf.clm[bad,"par1up"] <- NA

bad <- 
  (pf.clm[,"jdstart.gmt"]>=576)&(pf.clm[,"jdstart.gmt"]<=596)|
  (pf.clm[,"jdstart.gmt"]>=1994)&(pf.clm[,"jdstart.gmt"]<=2002.4)|
  (pf.clm[,"jdstart.gmt"]>=1962)&(pf.clm[,"jdstart.gmt"]<=1979)|
  (pf.clm[,"jdstart.gmt"]>=2250) &(pf.clm[,"jdstart.gmt"]<=3000)|
  (pf.clm[,"jdstart.gmt"]>=3061.958)&(pf.clm[,"jdstart.gmt"]<=3261.958)|
  (pf.clm[,"jdstart.gmt"]>=3273.104)&(pf.clm[,"jdstart.gmt"]<=3388.625)|
  (pf.clm[,"jdstart.gmt"]>=3632.208)&(pf.clm[,"jdstart.gmt"]<=3639.521)|
  #(pf.clm[,"jdstart.gmt"]>=3721.771)&(pf.clm[,"jdstart.gmt"]<=3747.604)|
  #(pf.clm[,"jdstart.gmt"]>=3973.750)&(pf.clm[,"jdstart.gmt"]<=3984.938)|
  (pf.clm[,"jdstart.gmt"]>=4091.208)&(pf.clm[,"jdstart.gmt"]<=4185.688)|
  (pf.clm[,"jdstart.gmt"]>=4735) &(pf.clm[,"jdstart.gmt"]<=5450.0)|
  (pf.clm[,"jdstart.gmt"]>=4750.438)&(pf.clm[,"jdstart.gmt"]<=5339.583)|
  (pf.clm[,"jdstart.gmt"]>=5630.854)&(pf.clm[,"jdstart.gmt"]<=5651.000)|
  (pf.clm[,"jdstart.gmt"]>=5688.750)&(pf.clm[,"jdstart.gmt"]<=5697.646)|
  (pf.clm[,"jdstart.gmt"]>=5758.000)&(pf.clm[,"jdstart.gmt"]<=5994.438)|
  (pf.clm[,"jdstart.gmt"]>=5770.0)&(pf.clm[,"jdstart.gmt"]<=5994.438)|
  (pf.clm[,"jdstart.gmt"]>=6000.458)&(pf.clm[,"jdstart.gmt"]<=6058.854)|
  (pf.clm[,"jdstart.gmt"]>=6079.771)&(pf.clm[,"jdstart.gmt"]<=6083.333)|
  (pf.clm[,"jdstart.gmt"]>=6110.688)&(pf.clm[,"jdstart.gmt"]<=6115.00)|
  (pf.clm[,"jdstart.gmt"]>=6002.458)&(pf.clm[,"jdstart.gmt"]<=6058.854)|
  (pf.clm[,"jdstart.gmt"]>=6145.7)&(pf.clm[,"jdstart.gmt"]<=6159.5)|
  (pf.clm[,"jdstart.gmt"]>=6272)&(pf.clm[,"jdstart.gmt"]<=6285)|
  (pf.clm[,"jdstart.gmt"]>=6486.5)&(pf.clm[,"jdstart.gmt"]<=6492.5)|
  (pf.clm[,"jdstart.gmt"]>=6557.0)&(pf.clm[,"jdstart.gmt"]<=6599.0)|
  (pf.clm[,"jdstart.gmt"]>=6790.0)&(pf.clm[,"jdstart.gmt"]<=6794.0)|
  (pf.clm[,"jdstart.gmt"]>=6870.0)&(pf.clm[,"jdstart.gmt"]<=6880.0)|
  (pf.clm[,"jdstart.gmt"]>=6995.0)&(pf.clm[,"jdstart.gmt"]<=6998.0)|
  (pf.clm[,"jdstart.gmt"]>=7082.0)&(pf.clm[,"jdstart.gmt"]<=7137.0)|
  (pf.clm[,"jdstart.gmt"]>=7167.0)&(pf.clm[,"jdstart.gmt"]<=7180.0)|
  (pf.clm[,"jdstart.gmt"]>=7186.0)&(pf.clm[,"jdstart.gmt"]<=7196.0)|
  (pf.clm[,"jdstart.gmt"] >= 7238) & (pf.clm[,"jdstart.gmt"] < 7268)|
  (pf.clm[,"jdstart.gmt"]>=7280.0)&(pf.clm[,"jdstart.gmt"]<=7323.0)|
  (pf.clm[,"jdstart.gmt"]>=7366.0)&(pf.clm[,"jdstart.gmt"]<=7375.0)|
  (pf.clm[,"jdstart.gmt"]>=7424.0)&(pf.clm[,"jdstart.gmt"]<=7439.0)|
  (pf.clm[,"jdstart.gmt"]>=7442.0)&(pf.clm[,"jdstart.gmt"]<=7452.0)|
  (pf.clm[,"jdstart.gmt"]>=7545.0)&(pf.clm[,"jdstart.gmt"]<=7560.0)|
  (pf.clm[,"jdstart.gmt"]>=7584.0)&(pf.clm[,"jdstart.gmt"]<=7595.0)|
  (pf.clm[,"jdstart.gmt"]>=7610.0)&(pf.clm[,"jdstart.gmt"]<=7645.0)
pf.clm[bad,"par2up"] <- NA

#(pf.clm[,"jdstart.gmt"]>=576)&(pf.clm[,"jdstart.gmt"]<=596)|
#(pf.clm[,"jdstart.gmt"]>=782)&(pf.clm[,"jdstart.gmt"]<=795)|
#(pf.clm[,"jdstart.gmt"]>=1339) &(pf.clm[,"jdstart.gmt"]<=1360)|
#(pf.clm[,"jdstart.gmt"]>=2038) &(pf.clm[,"jdstart.gmt"]<=2040)|
#(pf.clm[,"jdstart.gmt"]>=2250) &(pf.clm[,"jdstart.gmt"]<=3000)|
#(pf.clm[,"jdstart.gmt"]>=3359) &(pf.clm[,"jdstart.gmt"]<=3383)|
#(pf.clm[,"jdstart.gmt"]>=3973.188)&(pf.clm[,"jdstart.gmt"]<= 3984.729)|
#(pf.clm[,"jdstart.gmt"]>=3993.104)&(pf.clm[,"jdstart.gmt"]<=3997.292)|
bad <- (
  (pf.clm[,"jdstart.gmt"]>=3380) &(pf.clm[,"jdstart.gmt"]<=3393)|
    (pf.clm[,"jdstart.gmt"]>=3655.0)&(pf.clm[,"jdstart.gmt"]<= 3706)|
    (pf.clm[,"jdstart.gmt"]>=4222.958)&(pf.clm[,"jdstart.gmt"]<=4225.896)|
    (pf.clm[,"jdstart.gmt"]>=4308.646)&(pf.clm[,"jdstart.gmt"]<=4314.667)|
    (pf.clm[,"jdstart.gmt"]>=4378.062)&(pf.clm[,"jdstart.gmt"]<=4483.812)|
    (pf.clm[,"jdstart.gmt"]>=4580.0)&(pf.clm[,"jdstart.gmt"]<=4612.0)|
    (pf.clm[,"jdstart.gmt"]>=4611.104)&(pf.clm[,"jdstart.gmt"]<=4920.0)|
    #(pf.clm[,"jdstart.gmt"]>=5100)&(pf.clm[,"jdstart.gmt"]<=5795.958)|
    (pf.clm[,"jdstart.gmt"]>=5855.104)&(pf.clm[,"jdstart.gmt"]<=5857.208)|
    (pf.clm[,"jdstart.gmt"]>=5873.938)&(pf.clm[,"jdstart.gmt"]<=5990.229)|
    (pf.clm[,"jdstart.gmt"]>=6145.7)&(pf.clm[,"jdstart.gmt"]<=6159.5)|
    (pf.clm[,"jdstart.gmt"]>=6262.9)&(pf.clm[,"jdstart.gmt"]<=6276.4)|
    (pf.clm[,"jdstart.gmt"]>=6836.5)&(pf.clm[,"jdstart.gmt"]<=6839))
pf.clm[bad,"par1dn"] <- NA

# PARcal replaces PAR
bad <- (pf.clm[,"jdstart.gmt"]>=5890.958)&(pf.clm[,"jdstart.gmt"]<=5989.479)
pf.clm[bad,"par1up"] <- pf.clm[bad,"par_cal"]
#==========================================================================================#


#==========================================================================================#
#      PAR and net radiation calibration                                                   #
#==========================================================================================#
# calibration every 90 days for net radiation using total radiation time.index
netrad      <- pf.clm[,"netrad"]
netrad[netrad==0.0] <-NA
# match the time vectors
totrad.umol <-rep(NA,length(netrad))
kk <- match(trunc(pf.clm[,1]*1000), trunc(pf.sun[,1]*1000))
totrad.umol <- pf.sun[kk,"totrad.umol"];

#==========================================================================================#
#      Monthly maximum (average of the 3 maximum values)  (monthly coefficient)            #
#      Compare with TOA                                                                    #
#      All year minimum difference (fixed coefficient)                                     #
#      Correct the monthly coefficient                                                     #
# February 6, 2018
#==========================================================================================#
# PAR sensors up for calibration. All together PAR canopy in position as calibration.
# PAR up: 10497
# PAR down: Q100988
# PAR 2 up: 103156
#==========================================================================================#
# Find general relation between net and total radiation
coeffs.fix <- 1
cal  <- ((pf.clm[,"jdstart.gmt"] >= 1394) & (pf.clm[,"jdstart.gmt"] < 1750) &
           (TOA>500) & (!is.na(netrad)) & (!is.na(totrad.umol)) & (totrad.umol>=300) & (netrad>=300))
if (length(cal[cal==TRUE])>=3) {
  x  <- netrad[cal];                      y <- totrad.umol[cal]
  model  <- lm(y ~ x + 0);                # plot(x,y,col="blue");     abline(model)
  coeffs.fix <- coefficients(model);      coeffs.fix
}

# Apply general relation between net and total radiation to the rest of 2002
time.index  <- c(seq(1765,1783,1),seq(1787,1817,1),seq(1819,1836,1),seq(1836,1870,1),seq(1872,2000,1))
coeffs <- 1
for (g in seq(along=seq(1,length(time.index)-1,1)))   {
  cal      <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (time.index[g+1])) &
    (!is.na(netrad)) & (!is.na(totrad.umol)) & (netrad>300) & (totrad.umol>300) & (TOA>500)
  if (length(cal[cal==TRUE])>=3) {
    x  <- netrad[cal];                    y <- totrad.umol[cal]
    model  <- lm(y ~ x + 0);              # plot(x,y,col="blue");     abline(model)
    coeffs <- coefficients(model);        coeffs
    cal.year  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (time.index[g+1])) &
      (!is.na(netrad))
    netrad[cal.year] <- netrad[cal.year] *coeffs/coeffs.fix
  }
}

#===================================================================================#
# somewhat I homogenize the timeseries... so when the fitting is done there are no abrupt changes
par1up <- pf.clm[,"par1up"]*6
cal    <- (pf.clm[,"jdstart.gmt"] >= 3000) & (pf.clm[,"jdstart.gmt"] <= 5500);    par1up[cal]<-par1up[cal]*1.8
par2up <- pf.clm[,"par2up"]*6
cal    <- (pf.clm[,"jdstart.gmt"] > 2100) & (pf.clm[,"jdstart.gmt"] <= 3000);    par2up[cal]<-par2up[cal]*3
cal    <- (pf.clm[,"jdstart.gmt"] > 5500) & (pf.clm[,"jdstart.gmt"] <= 5900);    par2up[cal]<-par2up[cal]*1.5
par1dn <- pf.clm[,"par1dn"]*6
cal    <- (pf.clm[,"jdstart.gmt"] > 5500) & (pf.clm[,"jdstart.gmt"] <= 5500);    par1dn[cal]<-par1dn[cal]*3
cal    <- (pf.clm[,"jdstart.gmt"] > 5500) & (pf.clm[,"jdstart.gmt"] <= 5500);    par1dn[cal]<-par1dn[cal]*3

cal.flag.par1dn <- 
  (pf.clm[,"jdstart.gmt"]>=3246.438)&(pf.clm[,"jdstart.gmt"]<= 3385.646)|
  (pf.clm[,"jdstart.gmt"]>=3611.917)&(pf.clm[,"jdstart.gmt"]<=3658.583)|
  (pf.clm[,"jdstart.gmt"]>=4185.688)&(pf.clm[,"jdstart.gmt"]<=4200.688)|
  (pf.clm[,"jdstart.gmt"]>=4268.688)&(pf.clm[,"jdstart.gmt"]<=4275.812)|
  (pf.clm[,"jdstart.gmt"]>=4550.583)&(pf.clm[,"jdstart.gmt"]<=4564.604)|
  (pf.clm[,"jdstart.gmt"]>=5990.229)&(pf.clm[,"jdstart.gmt"]<=5998.271)|
  (pf.clm[,"jdstart.gmt"]>=6108.750)&(pf.clm[,"jdstart.gmt"]<=6114.646)|
  (pf.clm[,"jdstart.gmt"]>=6279.0)&(pf.clm[,"jdstart.gmt"]<=6284.0)
# par1dn[cal.flag.par1dn] <- NA

#...................................................................................#
# Initialize the coefficients                                                       #
#...................................................................................#
coeffs.par1up <- 1;    coeffs.par1dn <- 1;
coeffs.par2up <- 1;    coeffs.parcal <- 1;

#...................................................................................
#...................................................................................
# Calibration every 90 days for par1up

dummy0      <- par1up
time.index  <- seq(pf.clm[1,"jdstart.gmt"],pf.clm[length(pf.clm[,"jdstart.gmt"]),"jdstart.gmt"]+90,90)
#time.index <- time.index[(time.index<3133)|(time.index>3270)]
time.index <- c(time.index,1350,1885,2100,3133,3270,3300, 3420,3620,3980,4050, 4180,4382,5700,5890,7310,7345,7376,7410,7430,7578,7620);        
#                                         3133:2008 measurement starts 3253:netrad starts  3300) & (pf.clm[,"jdstart.gmt"] < 4050
time.index <- sort(time.index)
# time.index <- time.index[4:length(time.index)]
for (g in seq(along=time.index-1))  {
  cal  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (time.index[g+1])) &
    (TOA>500) & (!is.na(par1up)) & (!is.na(netrad)) & (par1up>=300) & (netrad>=400)
  if (length(cal[cal==TRUE]) >=2)  {
    x  <- par1up[cal];              y <- (2.75*netrad[cal])
    
    model  <- lm(y ~ x + 0);        # plot(x,y,col="blue");         abline(model)
    coeffs <- coefficients(model);  coeffs
    #xcycle <- daycycle.year(x,MM[cal],HR[cal]);
    #ycycle <- daycycle.year(y,MM[cal],HR[cal])
    #xmean  <- mean(xcycle, na.rm=TRUE);                         ymean  <- mean(ycycle, na.rm=TRUE);
    #coeffs  <-ymean/xmean
    #plot(y);                                                    points(pf.clm[cal,"par1up"],col="red")
    if (coeffs!=0) {
      cal.year  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"]<(time.index[g+1]))
      par1up[cal.year] <- coeffs*par1up[cal.year]
      coeffs.par1up    <- coeffs        #keep if next time no cal is available
    }
    # points(pf.clm[cal,"par1up"],col="blue")
  } else  {
    coeffs   <- coeffs.par1up             #keep if next time no cal is available
    cal.year <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < time.index[g+1])
    par1up[cal.year] <- coeffs*par1up[cal.year]
  }
}

# For the period in 2008 that there was not net radiometer
# Q26653	-257.09 μmol s m per millivolt 2008 PAR initial sensor cal
# 3253 time when netrad starts
cal  <- (pf.clm[,"jdstart.gmt"]>=3133.) & (pf.clm[,"jdstart.gmt"]<=3232)
par1up[cal] <- par1up[cal]*0.66
# when compared to the Ameriflux data set and in general, looks like abnormally high as the cal needs to be multiplied by 0.905
cal  <- (pf.clm[,"jdstart.gmt"]>3232) & (pf.clm[,"jdstart.gmt"]<=3238)
par1up[cal] <- par1up[cal]*0.9

# NEEDS WORK........ ACHTUNG!
# For the period in 2008 that there was not net radiometer
# Find general relation between PAR and TOA
# cal    <- (pf.clm[,"jdstart.gmt"]>=3246.1) &(pf.clm[,"jdstart.gmt"]<=3300) &
#  (!is.na(par1up)) & (!is.na(TOA)) & (TOA>=800) & (par1up>=800)
# x      <- par1up[cal];                      y <- TOA[cal]
# model  <- lm(y ~ x + 0);                # plot(x,y,col="blue");     abline(model)
# coeffs.fix <- coefficients(model);      coeffs.fix

# Apply general relation between net and TOA to the rest of 2008
# cal  <- (pf.clm[,"jdstart.gmt"]>=3000) & (pf.clm[,"jdstart.gmt"]<=3246)
# par1up[cal] <- dummy0[cal]
# time.index  <- seq(3000,3246,5)
# coeffs <- 1
# for (g in seq(along=seq(1,length(time.index)-1,1)))   {
#  cal      <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (time.index[g+1])) &
#    (!is.na(par1up)) & (!is.na(TOA)) & (par1up>800) & (TOA>800)
#  if (length(cal[cal==TRUE])>=3) {
#    x  <- par1up[cal];                    y <- TOA[cal]
#    model  <- lm(y ~ x + 0);              # plot(x,y,col="blue");     abline(model)
#    coeffs <- coefficients(model);        coeffs
#    cal.year  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (time.index[g+1])) &
#      (!is.na(par1up))
#    par1up[cal.year] <- par1up[cal.year]*coeffs/coeffs.fix
#  }
#}
cal <- (par1up<= -100)|(par1up>=3000);     par1up[cal] <- NA
cal <- (TOA==0)&(par1up<=0);               par1up[cal] = 0.0
cal <- (TOA==0)&(par1up>=1);               par1up[cal] = 0.0
cal <- (TOA>=500)&(par1up<=0);             par1up[cal] = NA
# ......................................................................................


# ......................................................................................
# fill missing PAR values
# ......................................................................................
radiation <- par1up
x  <- netrad;     y<- par1up;       x[x<=0] <- NA;                      model <- lm(y ~ x + 0);            #plot(x[y>10],y[y>10],col="blue");     abline(model)
coeffs <- coefficients(model);      coeffs
dum <- coeffs*netrad;               
# cal <- (TOA==0)&(netrad<0);          dum[cal] = 0
cal <- (is.na(radiation))&(!is.na(netrad));                             radiation[cal] <- dum[cal];         
# ......................................................................................

# ......................................................................................
# par1dn
# ......................................................................................
plot(pf.clm[,"jdstart.gmt"],pf.clm[,"par1dn"],type="l")
cal<-(pf.clm[,"jdstart.gmt"] >= 994.4) & (pf.clm[,"jdstart.gmt"] < 995.6)|
  (pf.clm[,"jdstart.gmt"] >= 1082.0) & (pf.clm[,"jdstart.gmt"] < 1083.7) |
  (pf.clm[,"jdstart.gmt"] >= 1412.5) & (pf.clm[,"jdstart.gmt"] < 1414.55)|
  (pf.clm[,"jdstart.gmt"] >= 3280) & (pf.clm[,"jdstart.gmt"] < 3340)|
  (pf.clm[,"jdstart.gmt"] >= 3383.0) & (pf.clm[,"jdstart.gmt"] < 3386.8) |
  (pf.clm[,"jdstart.gmt"] >= 3570) & (pf.clm[,"jdstart.gmt"] < 3610)|
  (pf.clm[,"jdstart.gmt"] >= 3639.5) & (pf.clm[,"jdstart.gmt"] < 3805)|
  (pf.clm[,"jdstart.gmt"] >= 3805) & (pf.clm[,"jdstart.gmt"] < 4071) |
  (pf.clm[,"jdstart.gmt"] >= 4185.7) & (pf.clm[,"jdstart.gmt"] < 4200.6) |
  (pf.clm[,"jdstart.gmt"] >= 4269.4) & (pf.clm[,"jdstart.gmt"] < 4275.9) |
  (pf.clm[,"jdstart.gmt"] >= 4551.) & (pf.clm[,"jdstart.gmt"] < 4564.)|
  (pf.clm[,"jdstart.gmt"] >= 5990.8) & (pf.clm[,"jdstart.gmt"] < 5997.7)|
  (pf.clm[,"jdstart.gmt"] >= 6108.8) & (pf.clm[,"jdstart.gmt"] < 6114.0)
(pf.clm[,"jdstart.gmt"] >= 6279.0) & (pf.clm[,"jdstart.gmt"] < 6284.0)|
  (pf.clm[,"jdstart.gmt"] >= 6355) & (pf.clm[,"jdstart.gmt"] < 6356.5)|
  (pf.clm[,"jdstart.gmt"] >= 6560.0) & (pf.clm[,"jdstart.gmt"] < 6563.0)|
  (pf.clm[,"jdstart.gmt"] >= 6613.0) & (pf.clm[,"jdstart.gmt"] < 6628.0)|
  (pf.clm[,"jdstart.gmt"] >= 6791.0) & (pf.clm[,"jdstart.gmt"] < 6793.0)|
  (pf.clm[,"jdstart.gmt"] >= 7083.0) & (pf.clm[,"jdstart.gmt"] < 7094)|
  (pf.clm[,"jdstart.gmt"] >= 7172.0) & (pf.clm[,"jdstart.gmt"] < 7174)
points(pf.clm[cal,"jdstart.gmt"],pf.clm[cal,"par1dn"],type="l",col="seagreen2")


# %% Calibration Sep 19 2002 to Sep 20 2002 994.4 to 995.6 &(K67.TOA>10)
cal  <- (pf.clm[,"jdstart.gmt"] >= 994.4) & (pf.clm[,"jdstart.gmt"] < 995.6) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=20)
if (length(cal[cal==TRUE])>=3) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 1.0) & (pf.clm[,"jdstart.gmt"] < 1000.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

# x  <- par1dn[cal];                  y<- par1up[cal]
# model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
# coeffs <- coefficients(model);      coeffs
# par1dn[cal.year] <- coeffs*par1dn[cal.year]

# %% Calibration Sep 19 2002 to Sep 20 2002 994.4 to 995.6 &(K67.TOA>10)
cal  <- (pf.clm[,"jdstart.gmt"] >= 1082.0) & (pf.clm[,"jdstart.gmt"] < 1083.7) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=20)
if (length(cal[cal==TRUE])>=3) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 1000.0) & (pf.clm[,"jdstart.gmt"] < 1360.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

# %% Calibration Sep 19 2002 to Sep 20 2002 994.4 to 995.6 &(K67.TOA>10)
# Unfortunately no radiation was collected at the time
cal  <- (pf.clm[,"jdstart.gmt"] >= 1412.5) & (pf.clm[,"jdstart.gmt"] < 1414.55) &
  (TOA>500) & (!is.na(par1dn))&(!is.na(par1up)) & (par1up>=100) & (par1dn>=20)
if (length(cal[cal==TRUE])>=3) {
  x  <- par1dn[cal];                  y<- par1up[cal] #3.0*netrad[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 1360.0) & (pf.clm[,"jdstart.gmt"] < 2400.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

# %% Calibration 25-Nov-2008 12:00:00 to 05-Dec-2008 09:36:00 3252.7 3262.5 &(K67.TOA>10)
cal  <- (pf.clm[,"jdstart.gmt"] >= 3280) & (pf.clm[,"jdstart.gmt"] < 3340) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=20)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 3000) & (pf.clm[,"jdstart.gmt"] < 3383.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

# # %% Calibration 08-Dec-2008 12:00:00 to 08-Apr-2009 16:48:00 733750.5 733871.7
# cal  <- (pf.clm[,"jdstart.gmt"] >= 3265.7) & (pf.clm[,"jdstart.gmt"] < 3386.8) &
#   (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=10)
# if (length(cal[cal=="TRUE"])>0) {
#   x  <- par1dn[cal];                  y<- par1up[cal]
#   model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
#   coeffs <- coefficients(model);      coeffs
#   cal.year  <- (pf.clm[,"jdstart.gmt"] >= 3262.5) & (pf.clm[,"jdstart.gmt"] < 3386.8)
#   par1dn[cal.year] <- coeffs*par1dn[cal.year]
# }

cal  <- (pf.clm[,"jdstart.gmt"] >= 3383.0) & (pf.clm[,"jdstart.gmt"] < 3386.8) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 3383.0) & (pf.clm[,"jdstart.gmt"] < 3630.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

# %% Calibration 20-Nov-2009 07:12:00 to 17-Dec-2009 09:36:00 3612.5 3639.5 & (K67.TOA>10)
cal  <- (pf.clm[,"jdstart.gmt"] >= 3630.0) & (pf.clm[,"jdstart.gmt"] < 3638.0) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=10)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 3610.0) & (pf.clm[,"jdstart.gmt"] < 3639.5)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

# # %% Calibration 20-Nov-2009 07:12:00 to 17-Dec-2009 09:36:00 3612.5 3639.5 & (K67.TOA>10)
# cal  <- (pf.clm[,"jdstart.gmt"] >= 3652.7) & (pf.clm[,"jdstart.gmt"] < 3654.8) &
#    (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=100)
#  if (length(cal[cal=="TRUE"])>0) {
#    x  <- par1dn[cal];                  y<- par1up[cal]
#   model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
#   coeffs <- coefficients(model);      coeffs
#   cal.year  <- (pf.clm[,"jdstart.gmt"] >= 3639.5) & (pf.clm[,"jdstart.gmt"] < 3654.8)
#   par1dn[cal.year] <- coeffs*par1dn[cal.year]
# }

## .............................................................................
# 2010 May 2 (3775) PAR was cleaned and maybe replaced 
# up to 2011 July 1 (4200) values seem abnormally high
# we will use the previous relation between par1dn and par1up (no cal) to find the coefficient

#cal  <- (pf.clm[,"jdstart.gmt"] >= 3570) & (pf.clm[,"jdstart.gmt"] < 3610) &
cal  <- (pf.clm[,"jdstart.gmt"] >= 3610) & (pf.clm[,"jdstart.gmt"] < 3639) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  dummy <- coefficients(model);      dummy
}

#cal  <- (pf.clm[,"jdstart.gmt"] >= 3639.5) & (pf.clm[,"jdstart.gmt"] < 3805) &
#  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=10)
#if (length(cal[cal=="TRUE"])>0) {
#  x  <- par1dn[cal];                  y<- par1up[cal]
#  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
#  coeffs <- coefficients(model);      coeffs
#
#  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 3639.5) & (pf.clm[,"jdstart.gmt"] < 3805)
#  par1dn[cal.year] <- coeffs*par1dn[cal.year]/dummy
#}

cal  <- (pf.clm[,"jdstart.gmt"] >= 3805) & (pf.clm[,"jdstart.gmt"] < 4071) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=10)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 3805) & (pf.clm[,"jdstart.gmt"] < 4071)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]/dummy
}
# ..............................................................................

# %% Changed PARdn  21-Feb-2011 08:00:00   4070.5  734555.3

# %%% Calibration 01-Jul-2011 10:48:00 to 16-Jun-2011 12:00:00 4185.7 4200.6 & (K67.TOA>10)
cal  <- (pf.clm[,"jdstart.gmt"] >= 4185.7) & (pf.clm[,"jdstart.gmt"] < 4200.6) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 4071.) & (pf.clm[,"jdstart.gmt"] < 4269.4)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

# %% Calibration 08-Sep-2011 to 15-Sep-2011  4269.4 to 4275.9
cal  <- (pf.clm[,"jdstart.gmt"] >= 4269.4) & (pf.clm[,"jdstart.gmt"] < 4275.9) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 4269.4) & (pf.clm[,"jdstart.gmt"] < 4400.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

# %% Calibration 15-Jun-2012 12:00:00 to 29-Jun-2012 09:00:00  4550.7 to 4564.5
cal  <- (pf.clm[,"jdstart.gmt"] >= 4551.) & (pf.clm[,"jdstart.gmt"] < 4564.) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=20)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 4400.0) & (pf.clm[,"jdstart.gmt"] <= 4700.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

#%% Calibration 25-May-2016 15:00:00 to 01-Jun-2016 12:00:00  5990.8 to 5997.7
cal  <- (pf.clm[,"jdstart.gmt"] >= 5990.8) & (pf.clm[,"jdstart.gmt"] < 5997.7) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 5500.0) & (pf.clm[,"jdstart.gmt"] < 5997.7)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

#%% Calibration 20-Sep-2016 15:00:00 to 26-Sep-2016 09:00:00  6108.8 to 6114.5
cal  <- (pf.clm[,"jdstart.gmt"] >= 6108.8) & (pf.clm[,"jdstart.gmt"] < 6114.0) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 5997.7) & (pf.clm[,"jdstart.gmt"] < 6279.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

# #%% Calibration 09-Mar-2017 12:00:00 to 15-Mar-2017 14:00:00 6278.7 to 6284.8
cal  <- (pf.clm[,"jdstart.gmt"] >= 6279.0) & (pf.clm[,"jdstart.gmt"] < 6284.0) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 6279.0) & (pf.clm[,"jdstart.gmt"] < 6355.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
} 

#%% Calibration 24-May-2017 12:00:00 to 26-May-2017 12:00:00 6354.7 to 6356.7
cal  <- (pf.clm[,"jdstart.gmt"] >= 6355) & (pf.clm[,"jdstart.gmt"] < 6356.5) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 6354.7) & (pf.clm[,"jdstart.gmt"] < 6560.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

#%% Calibration 15-Dec-2017 12:00:00 to 19-Dec-2017 14:00:00 6559.7 to 6563.8
cal  <- (pf.clm[,"jdstart.gmt"] >= 6560.0) & (pf.clm[,"jdstart.gmt"] < 6563.0) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 6560.0) & (pf.clm[,"jdstart.gmt"] < 6613.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

#%% Calibration 06-Feb-2018 10:00:00 to 23-Feb-2018 12:00:00 6612.6 to 6629.7
cal  <- (pf.clm[,"jdstart.gmt"] >= 6613.0) & (pf.clm[,"jdstart.gmt"] < 6628.0) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 6613.0) & (pf.clm[,"jdstart.gmt"] < 6791.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

#%% Calibration 06-Feb-2018 10:00:00 to 23-Feb-2018 12:00:00 6612.6 to 6629.7
cal  <- (pf.clm[,"jdstart.gmt"] >= 6791.0) & (pf.clm[,"jdstart.gmt"] < 6793.0) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 6791.0) & (pf.clm[,"jdstart.gmt"] < 7083.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

#%% Calibration 06-Feb-2018 10:00:00 to 23-Feb-2018 12:00:00 6612.6 to 6629.7
cal  <- (pf.clm[,"jdstart.gmt"] >= 7083.0) & (pf.clm[,"jdstart.gmt"] < 7094) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 7083.0) & (pf.clm[,"jdstart.gmt"] < 7172.0)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

#%% Calibration 06-Feb-2018 10:00:00 to 23-Feb-2018 12:00:00 6612.6 to 6629.7
cal  <- (pf.clm[,"jdstart.gmt"] >= 7172.0) & (pf.clm[,"jdstart.gmt"] < 7174) &
  (TOA>500) & (!is.na(par1dn)) & (!is.na(par1up)) & (par1up>=100) & (par1dn>=40)
if (length(cal[cal=="TRUE"])>0) {
  x  <- par1dn[cal];                  y<- par1up[cal]
  model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 7172.0) & (pf.clm[,"jdstart.gmt"] < 9000)
  par1dn[cal.year] <- coeffs*par1dn[cal.year]
}

cal <- ((TOA==0)&(par1dn<0));          par1dn[cal] = 0.0
cal <- ((TOA==0)&(par1dn>1));          par1dn[cal] = 0.0

#....................................................................................
# par2up
#....................................................................................
## %% Calibration par2up 27-Sep-2016 to '29-Sep-2016 12:00:00' 6115.2 to 6117.7
## we need to fix it as to calibrate previous measurements
# 
# #%% No calibration, however to correct for drift
# cal  <- (pf.clm[,"jdstart.gmt"] >= 1) & (pf.clm[,"jdstart.gmt"] < 1097) &
#   (TOA>500) & (!is.na(par2up)) & (!is.na(par1up)) & (par1up>=100) & (par2up>=100)
# if (length(cal[cal=="TRUE"])>0) {
#   x  <- par2up[cal];                  y<- par1up[cal]
#   model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
#   coeffs <- coefficients(model);      coeffs
#   cal.year <- (pf.clm[,"jdstart.gmt"] >= 1) & (pf.clm[,"jdstart.gmt"] < 1097)
#   par2up[cal.year] <- coeffs.fix*par2up[cal.year]/coeffs
# }
# 
# #%% No calibration, however to correct for drift
# cal  <- (pf.clm[,"jdstart.gmt"] >= 1097) & (pf.clm[,"jdstart.gmt"] < 1460) &
#   (TOA>500) & (!is.na(par2up)) & (!is.na(par1up)) & (par1up>=100) & (par2up>=100)
# if (length(cal[cal=="TRUE"])>0) {
#   x  <- par2up[cal];                  y<- par1up[cal]
#   model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
#   coeffs <- coefficients(model);      coeffs
#   cal.year <- (pf.clm[,"jdstart.gmt"] >= 1097) & (pf.clm[,"jdstart.gmt"] < 1460)
#   par2up[cal.year] <- coeffs.fix*par2up[cal.year]/coeffs
# }
# 
# #%% No calibration, however to correct for drift
# cal  <- (pf.clm[,"jdstart.gmt"] >= 1460) & (pf.clm[,"jdstart.gmt"] < 1800) &
#   (TOA>500) & (!is.na(par2up)) & (!is.na(par1up)) & (par1up>=100) & (par2up>=100)
# if (length(cal[cal=="TRUE"])>0) {
#   x  <- par2up[cal];                  y<- par1up[cal]
#   model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
#   coeffs <- coefficients(model);      coeffs
#   cal.year  <- (pf.clm[,"jdstart.gmt"] >= 1460) & (pf.clm[,"jdstart.gmt"] < 1800)
#   par2up[cal.year] <- coeffs.fix*par2up[cal.year]/coeffs
# }
# 
# #%% No calibration, however to correct for drift
# cal  <- (pf.clm[,"jdstart.gmt"] >= 1800) & (pf.clm[,"jdstart.gmt"] < 2140) &
#   (TOA>500) & (!is.na(par2up)) & (!is.na(par1up)) & (par1up>=100) & (par2up>=100)
# if (length(cal[cal=="TRUE"])>0) {
#   x  <- par2up[cal];                  y<- par1up[cal]
#   model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
#   coeffs <- coefficients(model);      coeffs
#   cal.year  <- (pf.clm[,"jdstart.gmt"] >= 1800) & (pf.clm[,"jdstart.gmt"] < 2140)
#   par2up[cal.year] <- coeffs.fix*par2up[cal.year]/coeffs
# }
# 
# #%% No calibration, however the mean value changes after the date 2140
# #2213 is the end of the 2006 after the tower is knocked down
# cal  <- (pf.clm[,"jdstart.gmt"] >= 2140) & (pf.clm[,"jdstart.gmt"] < 2213) &
#   (TOA>500) & (!is.na(par2up)) & (!is.na(par1up)) & (par1up>=100) & (par2up>=100)
# if (length(cal[cal=="TRUE"])>0) {
#   x  <- par2up[cal];                  y<- par1up[cal]
#   model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
#   coeffs <- coefficients(model);      coeffs
#   cal.year  <- (pf.clm[,"jdstart.gmt"] >= 2230) & (pf.clm[,"jdstart.gmt"] < 3000)
#   par2up[cal.year] <- coeffs.fix*par2up[cal.year]/coeffs
# }
# 
# # calibration
# cal  <- (pf.clm[,"jdstart.gmt"] >= 6612.6) & (pf.clm[,"jdstart.gmt"] < 6629.7) &
#   (TOA>500) & (!is.na(par2up)) & (!is.na(par1up)) & (par1up>=100) & (par2up>=100)
# if (length(cal[cal=="TRUE"])>0) {
#   x  <- par2up[cal];                  y<- par1up[cal]
#   model  <- lm(y ~ x + 0);            # plot(x,y,col="blue");     abline(model)
#   coeffs.fix <- coefficients(model);  coeffs
# #  cal.year  <- (pf.clm[,"jdstart.gmt"] >= 5875.2) & (pf.clm[,"jdstart.gmt"] < 6556.2)
#   cal.year  <- (pf.clm[,"jdstart.gmt"] >= 5000) & (pf.clm[,"jdstart.gmt"] < 8000)
#   par2up[cal.year] <- coeffs.fix*par2up[cal.year]
# }

dummy0      <- par2up
# cal  <- (pf.clm[,"jdstart.gmt"] >= 6612.6) & (pf.clm[,"jdstart.gmt"] < 6629.7)
# par2up[cal] <- NA 

coeffs = 1;
time.index  <- seq(pf.clm[1,"jdstart.gmt"],pf.clm[length(pf.clm[,"jdstart.gmt"]),"jdstart.gmt"]+30,30)
time.index <- c(time.index,745,770,1105,1130,5000,5400,5496,5566,5640,5690,5675,5690,5800,2100,7044,7100,7167,7644);
time.index <- sort(time.index)
for (g in seq(along=time.index-1))  {
  cal  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < (time.index[g+1])) &
    (TOA>500) & (!is.na(par2up)) & (!is.na(radiation)) & (radiation>=500)& (par2up>=100)
  if (length(cal[cal==TRUE]) >=20)  {
    # x  <- par2up[cal];            y<-(0.82*netrad[cal])
    x  <- par2up[cal];              y<-radiation[cal]
    if (time.index[g+1] <2500) { y<-(0.32*radiation[cal])}
    if ((time.index[g] >= 2500) & (time.index[g+1] < 5000)) { y<-(0.33*radiation[cal]) }
    if ((time.index[g] >= 5000) & (time.index[g+1] < 9000)) { y<-(0.34*radiation[cal]) }
    
    model  <- lm(y ~ x + 0);        # plot(x,y,col="blue");     abline(model)
    coeffs <- coefficients(model);  coeffs
    #xcycle <- daycycle.year(x,MM[cal],HR[cal]);
    #ycycle <- daycycle.year(y,MM[cal],HR[cal])
    #xmean  <- mean(xcycle, na.rm=TRUE);                         ymean  <- mean(ycycle, na.rm=TRUE);
    #coeffs  <-ymean/xmean
    #plot(y);                                                    points(pf.clm[cal,"par1up"],col="red")
    if (coeffs!=0) {
      cal.year  <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"]<(time.index[g+1]))
      par2up[cal.year] <- coeffs*par2up[cal.year]
      coeffs.par2up    <- coeffs        #keep if next time no cal is available
    }
    # points(pf.clm[cal,"par1up"],col="blue")
  } else  {
    coeffs   <- coeffs.par2up             #keep if next time no cal is available
    cal.year <- (pf.clm[,"jdstart.gmt"] >= time.index[g]) & (pf.clm[,"jdstart.gmt"] < time.index[g+1])
    par2up[cal.year] <- coeffs*par2up[cal.year]
  }
}
cal <- ((TOA==0)&(par2up<0));          par2up[cal] = 0.0
cal <- ((TOA==0)&(par2up>1));          par2up[cal] = 0.0

#....................................................................................


#....................................................................................
#....................................................................................
par1up[(par1up<= -100)|(par1up>=3000)] <- NA;
par1dn[(par1dn<= -100)|(par1dn>=3000)] <- NA;
par2up[(par2up<= -100)|(par2up>=3000)] <- NA;
# par1up[(night==1)&(!is.na(par2up))] <- 0
# par1dn[(night==1)&(!is.na(par1dn))] <- 0
# par2up[(night==1)&(!is.na(par2up))] <- 0;

bad  <- (pf.clm[,"jdstart.gmt"] >= 2214) & (pf.clm[,"jdstart.gmt"] < 3100);
par1dn[bad] <- NA;      par1up[bad] <- NA;   par2up[bad] <- NA;
bad  <- (pf.clm[,"jdstart.gmt"] >= 5500) & (pf.clm[,"jdstart.gmt"] < 5790);
par1up[bad] <- NA;      par1dn[bad] <- NA;
cal  <- (pf.clm[,"jdstart.gmt"] >= 3300) & (pf.clm[,"jdstart.gmt"]<=4050) 
par1dn[cal] <- par1dn[cal]*5.5

pf.clm[,"par1dn"] <- par1dn;                 pf.clm[,"par2up"] <- par2up
pf.clm[,"par1up"] <- par1up;                 pf.clm[,"netrad"] <- netrad

kk <- match(trunc(pf.clm[,1]*1000), trunc(pf.sun[,1]*1000))
pf.sun[kk,"totrad.umol"] <- totrad.umol
#==========================================================================================#

#=========================================================================================#
# Remove by timing rainfall                                                               #
#=========================================================================================#
# dummy        <- (pf.clm[,"jdstart.gmt"]>=5910.1)&(pf.clm[,"jdstart.gmt"]<=5914.1)
# plot(pf.clm[dummy,"netrad"])

bad <- (pf.clm[,"jdstart.gmt"]<=1)|
  (pf.clm[,"jdstart.gmt"]>=3138)&(pf.clm[,"jdstart.gmt"]<=3302)|
  (pf.clm[,"jdstart.gmt"]>=3312)&(pf.clm[,"jdstart.gmt"]<=3332)|
  (pf.clm[,"jdstart.gmt"]>=3354)&(pf.clm[,"jdstart.gmt"]<=3509)|
  (pf.clm[,"jdstart.gmt"]>=4689)&(pf.clm[,"jdstart.gmt"]<=4896)|
  (pf.clm[,"jdstart.gmt"]>=4978)&(pf.clm[,"jdstart.gmt"]<=5558)|
  (pf.clm[,"jdstart.gmt"]>=5590)&(pf.clm[,"jdstart.gmt"]<=5622)

pf.clm[bad,"rain"] <- NA
#==========================================================================================#


#==========================================================================================#
#Precipitation calibration dates and amounts       #
#==========================================================================================#
#18 December 2003,  100 mL into raingauge for calibration (14:30 LT)
#03 September 2008, covered by bag to exterminate wasps
#07 May 2010, gauge cable was broken (since ~ April 20, 2010, according with anemometer data)
#27 October 2015 15:00 GOamazon precipitation 77.47 mm
#12 November 2015 11:00 GOamazon precipitation 1.4 mm
#16 December 2015 15:45-16:00 GOamazon 1 mm
#15 March 2016 16:15-17:15 GOamazon 31.8 mm
#31 March 2016 15:00-15:15 GOamazon 11.0 mm
#01 June 2016, gauge not working
#27 July 2017, total 1000 ml, start: local time 10:50 UTM 13:50, end: local time 11:01 UTM 14:01 (JD=208)
#31 July 2017, total 2000 ml, start: local time 14:32 UTM 17:32, end: local time 14:55 UTM 17:55 (JD=212)

#18 December 2003,  100 mL into raingauge for calibration (14:30 LT)
dummy <- (YR==2003) & (floor(pf.clm[,"doy"])==352);    x <-  pf.clm[dummy,"rain"]
cal.rain1 <- sum(x,na.rm=TRUE);
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 18 Dec 2003: ", substring(cal.rain1,3,4)))

# #03 September 2008, covered by bag to exterminate wasps
# dummy <- (YR==2008) & (floor(pf.clm[,"doy"])==247);    x <-  pf.clm[dummy,"rain"]
# cal.rain1 <- sum(x,na.rm=TRUE)
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
# pf.clm[dummy,"rain"] <- NA
# print(paste("raingauge cal 03 Sep 2008: ", substring(cal.rain1,3,4)))

#07 May 2010, gauge cable was broken (since ~ April 20, 2010, according with anemometer data)
dummy <- (YR==2010) & (floor(pf.clm[,"doy"])==127);    x <-  pf.clm[dummy,"rain"]
cal.rain1 <- sum(x,na.rm=TRUE)
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 07 May 2010: ", substring(cal.rain1*30,1,7)))

#27 October 2015 15:00 GOamazon precipitation 77.47 mm
dummy <- (YR==2015) & (floor(pf.clm[,"doy"])==300);    x <-  pf.clm[dummy,"rain"]
cal.rain1 <- sum(x,na.rm=TRUE)
#plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 27 Oct 2015: ", substring(cal.rain1*30,1,7)))

#12 November 2015 11:00 GOamazon precipitation 1.4 mm
dummy <- (YR==2015) & (floor(pf.clm[,"doy"])==316);    x <-  pf.clm[dummy,"rain"]
cal.rain1 <- sum(x,na.rm=TRUE)
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 12 Nov 2015: ", substring(cal.rain1*30,1,7)))

#16 December 2015 15:45-16:00 GOamazon 1 mm
dummy <- (YR==2015) & (floor(pf.clm[,"doy"])==350);    x <-  pf.clm[dummy,"rain"]
cal.rain1 <- sum(x,na.rm=TRUE)
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 16 Dec 2015: ", substring(cal.rain1*30,1,7)))

#15 March 2016 16:15-17:15 GOamazon 31.8 mm
dummy <- (YR==2016) & (floor(pf.clm[,"doy"])==74);    x <-  pf.clm[dummy,"rain"]
cal.rain1 <- sum(x,na.rm=TRUE)
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 15 Mar 2016: ", substring(cal.rain1,1,7)))

#31 March 2016 15:00-15:15 GOamazon 11.0 mm
dummy <- (YR==2016) & (floor(pf.clm[,"doy"])==91);    x <-  pf.clm[dummy,"rain"]
cal.rain1 <- sum(x,na.rm=TRUE)
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 31 Mar 2016: ", substring(cal.rain1*30,1,7)))

#01 June 2016, gauge not working
dummy <- (YR==2016) & (floor(pf.clm[,"doy"])>151)& (floor(pf.clm[,"doy"])<183);    x <-  pf.clm[dummy,"rain"]
pf.clm[dummy,"rain"] <- NA

#27 July 2017, total 1000 ml, start: local time 10:50 UTM 13:50, end: local time 11:01 UTM 14:01 (JD=208)
dummy <- (YR==2017) & (floor(pf.clm[,"doy"])==208);    x <-  pf.clm[dummy,"rain"]
cal.rain1 <- sum(x,na.rm=TRUE)
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 27 Jul 2017: ", substring(cal.rain1*30,1,7)))

#31 July 2017, total 2000 ml, start: local time 14:32 UTM 17:32, end: local time 14:55 UTM 17:55 (JD=212)
dummy <- (YR==2017) & (floor(pf.clm[,"doy"])==212);    x<- pf.clm[dummy,"rain"]
cal.rain2 <- sum(x,na.rm=TRUE)
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 31 Jul 2017: ", substring(cal.rain2*30,1,7)))

#23 Oct 2020, total 4000 ml, start: local time 13:30 UTM 14:30, end: local time 10:30 (JD=212)
dummy <- (YR==2020) & (floor(pf.clm[,"doy"])==297);    x<- pf.clm[dummy,"rain"]
cal.rain2 <- sum(x,na.rm=TRUE)
# plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
pf.clm[dummy,"rain"] <- NA
print(paste("raingauge cal 23 Oct 2020 4000 ml: ", substring(cal.rain2*30,1,7)))

dummy <- (pf.clm[,1]>5560) & (pf.clm[,1]<5600);
if (length(dummy[dummy=="TRUE"])>0) {
  plot(pf.clm[dummy,1],pf.clm[dummy,"rain"])
  dummy <- (ed1.flx[,1]>5560) & (ed1.flx[,1]<5600);
  points(ed1.flx[dummy,1],ed1.flx[dummy,"nsighi"],col="blue")
}

bad <- (((pf.clm[,1]>2040) & (pf.clm[,1]<2110)) |
          ((pf.clm[,1]>2210) & (pf.clm[,1]<3336)) |
          ((pf.clm[,1]>3355) & (pf.clm[,1]<3780)) |
          ((pf.clm[,1]>4680) & (pf.clm[,1]<4898)) |
          ((pf.clm[,1]>4978) & (pf.clm[,1]<5560))
)
pf.clm[bad,"rain"] <- NA
# .............................................................................
# Fill
# .............................................................................
w <- fill.interpol(pf.clm[,"netrad"]);    pf.clm[,"netrad"]    <- w
w <- fill.interpol(pf.clm[,"par1up"]);    pf.clm[,"par1up"]    <- w
w <- fill.interpol(pf.clm[,"par1dn"]);    pf.clm[,"par1dn"]    <- w
w <- fill.interpol(pf.clm[,"par2up"]);    pf.clm[,"par2up"]    <- w


print("End profile QAQC")

#save.image("~/tapajos/R.codes/out.files/prof.bind.RData")
