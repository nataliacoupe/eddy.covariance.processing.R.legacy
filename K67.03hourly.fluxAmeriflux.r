#rm(list=ls())
#load("/home/ncoupe/tapajos/R.codes/out.files/prof.bind.RData")
#load("/home/ncoupe/tapajos/R.codes/out.files/eddy.bin.RData")
library(chron)
library(lubridate)
bind.all=TRUE;    #TRUE if you want NEE, GEE and the others

source("/home/ncoupe/tapajos/R.codes/utilities/timeutils.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.calc.storage.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.calc.h2o.profile.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.fill.r")
source("~/tapajos/R.codes/K67fun.fill.interpol.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.year.k67.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.solar.rad.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.fill.daycycle.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.Belterra.compare.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.clean.PARup.cal.r")
       
lat  <- -2.8567;                 lon  <- -54.9589
UTC  <- 3;


#---------------------------------------------------------------------------------------#
#  Variables to include          # MEASUREMENT   # NAME OF ED1.FIN VARIABLE:            #
#  in ed1.yyyy.halfhr:           # SYSTEM:       # (* indicates changes will be made    #
#                                #               #  to alter from original variable)    #
#---------------------------------------------------------------------------------------#
vars.ed    = c("wspd.m.s"       # EDDY          # ws
               ,"wdson.deg"      #               # wdir
               ,"t.c"            #               # t.c  sonic temp
               ,"rh.tdew"        #               # rh.tdew
               ,"tamb.c"         #               # tamb.c
               ,"tw"             #               # fheat, H*
               ,"suw"            #               # fmom, ustar*
               ,"sww"            #               # wsd
               ,"co2.ppm"        #               # co2
               ,"h2o.mmol.m"     #               # h2o.mmol.m
               ,"cw"             #               # fco2
               ,"hw"             #               # fh2o*, LH*
               ,"u"              #               # wind velocity u
               ,"v"              #               # wind velocity v
               ,"w"              #               # wind velocity w
               ,"u_std"          #               # variance of wind in u(vertical) direction
               ,"v_std"          #               # variance of wind in v
               ,"w_std"          #               # variance of wind in w
               ,"nsighi"         # CSAT flag of missing values as test for precipitation
               ,"RH")            # RH from the HMP or the dew point

vars.pfclm = c("tair1.c"         # PROFILE       # Tair1
               ,"tair2"           #               # Tair2, Tasp
               ,"tair3"           #               # Tair3
               ,"tair4"           #               # Tair4
               ,"tair5"           #               # Tair5
               ,"tair6"           #               # Tair6
               ,"tair7"           #               # Tair7
               ,"tair8"           #               # Tair8
               ,"netrad"          #               # NetRad
               ,"snetrad"         #               # sNetRad
               ,"netrad_cal"      #               # NetRadcal
               ,"par1up"          #               # par*
               ,"par1dn"          #               # PAR1dn*
               ,"par2up"          #               # PAR2up*
               ,"spar1up"         #               # sPAR1up*
               ,"spar1dn"         #               # sPAR1dn*
               ,"spar2up"         #               # sPAR2up*
               ,"par_cal"         #               # PARcal*
               ,"ws1.m.s"         #               # WS1
               ,"sws1"            #               # sWS1
               ,"ws2"             #               # WS2
               ,"sws2"            #               # sWS2
               ,"ws3"             #               # WS3
               ,"sws3"            #               # sWS3
               ,"ws4"             #               # WS4
               ,"sws4"            #               # sWS4
               ,"rain")           #               # rainfall

vars.gdclm =   "pamb"            # GROUND        # pamb.pa*

vars.pfsun = c("totrad.umol"     # SUNSHINE           # tot.sun
               ,"difrad.umol" )   #                    # dif.sun
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
#    Put variables in a matrix with consistent 1/2 hourly timestamp                     #
#---------------------------------------------------------------------------------------#
t.range     <- range(ed1.flx[,1]                   # Full time range
                     ,pf.clm[,1]
                     ,pf.sun[,1]
                     ,gd.clm[,1])
jdstart.gmt <-  seq(floor(t.range[1])*48,          # Full time stamp
                    floor(t.range[2])*48)/48 
#---------- Fill up new dataframe ed1.halfhr with included variables -------------------#
ed1.halfhr = NULL
ed1.halfhr = cbind(ed1.halfhr,jdstart.gmt)

# kk = match(trunc(jdstart.gmt*1000+.1), trunc(ed1.flx[,1]*1000+.1))
kk = match(trunc(jdstart.gmt*1000), trunc(ed1.flx[,1]*1000))
for (k in seq(along=vars.ed)){
  ed1.halfhr = cbind(ed1.halfhr,ed1.flx[kk,vars.ed[k]])
  colnames(ed1.halfhr)[k+1]                               = vars.ed[k]    }

ll = match(floor(jdstart.gmt*100), floor(pf.clm[,1]*100))
for (l in seq(along=vars.pfclm)){
  ed1.halfhr = cbind(ed1.halfhr,pf.clm[ll,vars.pfclm[l]])
  colnames(ed1.halfhr)[1+length(vars.ed)+l]               = vars.pfclm[l] }

mm = match(floor(jdstart.gmt*100), floor(gd.clm[,1]*100))
for (m in seq(along=vars.gdclm)){
  ed1.halfhr   = cbind(ed1.halfhr,gd.clm[mm,vars.gdclm[m]])
  colnames(ed1.halfhr)[1+length(vars.ed)
                       +length(vars.pfclm)+m]            = vars.gdclm[m] }

nn = match(floor(jdstart.gmt*100), floor(pf.sun[,1]*100))
for (n in seq(along=vars.pfsun)){
  ed1.halfhr   = cbind(ed1.halfhr,pf.sun[nn,vars.pfsun[n]])
  colnames(ed1.halfhr)[1+length(vars.ed)
                       +length(vars.pfclm)
                       +length(vars.gdclm)+n]            = vars.pfsun[n] }
print("Pass Half-Hourly Formatting")
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
# Calculate Sco2 storage                                                                #
#---------------------------------------------------------------------------------------#
tt         <- pf.co2[,"jdstart.gmt"]
hr         <- (tt-floor(tt))*24
nt         <- ((hr == 0.36) | (hr == 12.36))

plot(pf.co2[,"co2.ppm"], xlim=range(34000:40000), ylim=range(200:800))
points(pf.co2[nt,"co2.ppm"],col="red", xlim=range(34000:40000), ylim=range(200:800))

pf.co2[nt,"co2.ppm"]  = NA
pf.co2[nt,"h2o.ppt"]  = NA
#---------------------------------------------------------------------------------------#

# #---------------------------------------------------------------------------------------#
# # Match the profile co2 time vector as well
# #---------------------------------------------------------------------------------------#
# dummy <- NULL
# dummy <- cbind(dummy,jdstart.gmt)
# vars.pfco2 <-  colnames(pf.co2);            vars.pfco2 = vars.pfco2[2:length(vars.pfco2)]
# 
# kk = match(trunc(jdstart.gmt*1000), trunc(pf.co2[,1]*1000))
# for (k in seq(along=vars.pfco2)){
#   dummy <- cbind(dummy,pf.co2[kk,vars.pfco2[k]])
#   colnames(dummy)[k+1] <- vars.pfco2[k]
#   }
# 
# pf.co2 <- dummy

#----------------------------------------------------------------------------------------#
# nrc 170927 separated the QA from the calc.storage function 
#-------------  Remove unreasonable level concentrations --------------------------------#
pick                   <- (pf.co2[,"co2.ppm"]<=350)
pf.co2[pick,"co2.ppm"] <- NA

#check
pick            <- (pf.co2[,"level"]==8)
if (length(pick[pick==TRUE])){
  plot(pf.co2[pick,1],pf.co2[pick,"co2.ppm"],type="l")   
  points(pf.co2[pick,1],pf.co2[pick,"co2.ppm"],col="seagreen3",type="l")
}

pick            <- ((pf.co2[,1]>1558.5)&(pf.co2[,1]<1574.5))  #level 2
pf.co2[pick,"co2.ppm"] <- pf.co2[pick,"co2.ppm"] - 420 + 384
pick            <- ((pf.co2[,1]>7419.6)&(pf.co2[,1]<7425))  #level 2
pf.co2[pick,"co2.ppm"] <- pf.co2[pick,"co2.ppm"] - 363 + 411
# inverted + negative CO2
pick            <- ((pf.co2[,1]>5890)&(pf.co2[,1]<5993))  #level 2
pf.co2[pick,"co2.ppm"] <- -1*pf.co2[pick,"co2.ppm"] + 429 + 398

pick            <- ((pf.co2[,"level"]<=3)&(pf.co2[,"co2.ppm"]>=500))  #level 1 and 2
pf.co2[pick,"co2.ppm"] <- NA
pick            <- ((pf.co2[,1]>5810)&(pf.co2[,1]<5890)&(pf.co2[,"level"]>=2)&(pf.co2[,"level"]<=4))  #level 2
pf.co2[pick,"co2.ppm"] <- NA
pick            <- ((pf.co2[,1]>3932)&(pf.co2[,1]<3940)&(pf.co2[,"level"]>=5))  #level 2
pf.co2[pick,"co2.ppm"] <- NA
pick            <- ((pf.co2[,1]>3962)&(pf.co2[,1]<3988)&(pf.co2[,"level"]>=5))  #level 2
pf.co2[pick,"co2.ppm"] <- NA
pick            <- ((pf.co2[,1]>3882)&(pf.co2[,1]<3888)&(pf.co2[,"level"]>=5))  #level 2
pf.co2[pick,"co2.ppm"] <- NA
pick            <- ((pf.co2[,1]>4410)&(pf.co2[,1]<4423)&(pf.co2[,"level"]>=5))  #level 2
pf.co2[pick,"co2.ppm"] <- NA

pick            <- ((pf.co2[,"level"]==4)&(pf.co2[,"co2.ppm"]>=600))  #level 6
pf.co2[pick,"co2.ppm"] <- NA

pick            <- ((pf.co2[,"level"]==5)&(pf.co2[,"co2.ppm"]>=600))  #level 5
pf.co2[pick,"co2.ppm"] <- NA
pick            <- ((pf.co2[,1]>4740)&(pf.co2[,1]<4800)&(pf.co2[,"level"]>=5)&(pf.co2[,"level"]<=8))  #level 2
pf.co2[pick,"co2.ppm"] <- NA

pick            <- ((pf.co2[,1]>1832)&(pf.co2[,1]<1838)&(pf.co2[,"level"]>=4))
pf.co2[pick,"co2.ppm"] <- NA

pick            <- ((pf.co2[,1]>5880)&(pf.co2[,1]<5993)&(pf.co2[,"level"]==6)&(pf.co2[,"level"]==5))
pf.co2[pick,"co2.ppm"] <- NA

pick            <- ((pf.co2[,1]>5830)&(pf.co2[,1]<5890)&(pf.co2[,"level"]>=5)&(pf.co2[,"level"]<=7))  #level 2
pf.co2[pick,"co2.ppm"] <- NA

pick            <- ((pf.co2[,"level"]>=6)&(pf.co2[,"level"]<=7)&(pf.co2[,"co2.ppm"]>=700))  #level 6
pf.co2[pick,"co2.ppm"] <- NA
pick            <- ((pf.co2[,1]>6170)&(pf.co2[,1]<6220)&(pf.co2[,"level"]>=7)&(pf.co2[,"level"]<=8))  #level 7
pf.co2[pick,"co2.ppm"] <- NA

pick            <- ((pf.co2[,1]>7405)&(pf.co2[,1]<7500)&(pf.co2[,"level"]==7))                        #level 7 chip seems off
pf.co2[pick,"co2.ppm"] <- NA

# clean the profile h2o
pick            <- ((pf.co2[,"level"]==7)&(pf.co2[,"jdstart.gmt"]>=7374)&(pf.co2[,"jdstart.gmt"]<=7487.55))  #level 7
pf.co2[pick,"h2o.ppt"] <- 26.6293 - 20.7577 + pf.co2[pick,"h2o.ppt"]


# function that calculates the storage and gets hourly concentrations per level
pf.hr           <- calc.storage(pf.co2)
pf.h2o.hr       <- calc.h2o.prof(pf.co2)

print("Pass Hourly Storage Calculations")
#-----------------------------------------------------------------------------------------#


#-----------------------------------------------------------------------------------------#
#                Time vectors
#-----------------------------------------------------------------------------------------#
#gmt.vec   <- year.k67(ed1.halfhr)  # Function gets the time series values for year and day
#JD        <- floor(gmt.vec[,"gmt"])
#ed1.date  <- as.Date(JD,format = "%Y %j",origin=paste(gmt.vec[,"yr"],1))
base_date <- as.POSIXct("2000-01-01 00:00:00", tz = "UTC")
ed1.date <- base_date + as.difftime(jdstart.gmt*24, units = "hours")
JD   <- as.numeric(format(ed1.date, "%j"))        # as.vector(trunc(gmt.vec[,"gmt"]))
Y    <- as.numeric(format(ed1.date, "%Y"))             # as.vector(floor(gmt.vec[,"yr"]))
DD   <- as.numeric(format(ed1.date, "%d"));       MM <- as.numeric(format(ed1.date, "%m"))  
HR   <- as.numeric(format(ed1.date, "%H"));       MI <- as.numeric(format(ed1.date, "%M"));  
HRMI <- HR+(MI/60)
#-----------------------------------------------------------------------------------------#

#-----------------------------------------------------------------------------------------#
# Calculate TOA                                                                           #
#-----------------------------------------------------------------------------------------#
TOA    <- solar.rad(JD,HRMI-UTC,lat,lon)
#dummy <-rep(NA, 7) 
#TOA    <- c(dummy,TOA[1:(length(TOA)-7)])
#plot(TOA[1:1000],type='l')
#points(H[1:1000]*7,col='red',type='l')
dummy0 <- rep(0, length(TOA));                dummy0[TOA==0] <- 1
dummy1 <- c( matrix(c(dummy0[3:length(TOA)],dummy0[1:2]), nrow=1, byrow=TRUE) )
dummy2 <- c(dummy0[1:2],dummy0[1:(length(TOA)-2)])
night_time  <- dummy0*dummy1*dummy2;              night_time[night_time==0] <- NA
#-----------------------------------------------------------------------------------------#

#---------------------------------------------------------------------------------------#
#                Rain gets CSAT off
#---------------------------------------------------------------------------------------#
bad = (ed1.halfhr[,"rain"] > 0.0)
ed1.halfhr[bad,"wdson.deg"] <- NA;   ed1.halfhr[bad,"wspd.m.s"] <- NA
ed1.halfhr[bad,"hw"]        <- NA;   ed1.halfhr[bad,"tw"]       <- NA
ed1.halfhr[bad,"cw"]        <- NA;   ed1.halfhr[bad,"t.c"]      <- NA
#---------------------------------------------------------------------------------------#

bad = ((ed1.halfhr[,"wdson.deg"] > 360.0)|(ed1.halfhr[,"wdson.deg"] < 0.0))
ed1.halfhr[bad,"wdson.deg"] <- NA

#---------------------------------------------------------------------------------------#
# Basic unit conversions for some variables                                             #
#---------------------------------------------------------------------------------------#
ppm2umol     <- 1/(22.41e-03) * 273.15/(273.15+26)                  # Po/(RTo) * To/T = mols/m3
ppm2umol.avg <- 38.2

fmom         <- ed1.halfhr[,"suw"]
wsd          <- ed1.halfhr[,"sww"] ^ (1/2)
#mmol/mol * mol/1000mmol * 18.016g H2O/mol * mol/0.02895 kg (dry) air = g/kg
h2o.mix      <- ed1.halfhr[,"h2o.mmol.m"] * 1e-3*18.016/0.02895 # (g h2o/ kg dry air)
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
#tasp fill and clean
#---------------------------------------------------------------------------------------#
tasp           <- ed1.halfhr[,"tair2"]

if (length(ed1.halfhr[!is.na(ed1.halfhr[,"tair1.c"]),"tair1.c"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair1 <- lm(tasp~ed1.halfhr[,"tair1.c"])
  coeffs <- coefficients(reg.tasp.tair1); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"tair1.c"])+coeffs[1]        #fill using tair1
}

if (length(ed1.halfhr[!is.na(ed1.halfhr[,"tair3"]),"tair3"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair3 <- lm(tasp~ed1.halfhr[,"tair3"])
  coeffs <- coefficients(reg.tasp.tair3); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"tair3"])+coeffs[1]         #fill using tair3
}

if (length(ed1.halfhr[!is.na(ed1.halfhr[,"tair4"]),"tair4"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair4 <- lm(tasp~ed1.halfhr[,"tair4"])
  coeffs <- coefficients(reg.tasp.tair4); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"tair4"])+coeffs[1]         #fill using tair4
}

if (length(ed1.halfhr[!is.na(ed1.halfhr[,"tair5"]),"tair5"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair5 <- lm(tasp~ed1.halfhr[,"tair5"])
  coeffs <- coefficients(reg.tasp.tair5); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"tair5"])+coeffs[1]         #fill using tair5
}

if (length(ed1.halfhr[!is.na(ed1.halfhr[,"tair6"]),"tair6"])) {
  fill.ta        <- is.na(tasp)
  reg.tasp.tair6 <- lm(tasp~ed1.halfhr[,"tair6"])
  coeffs <- coefficients(reg.tasp.tair6); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"tair6"])+coeffs[1]         #fill using tair6
}

if (length(ed1.halfhr[!is.na(ed1.halfhr[,"t.c"]),"t.c"])) {
  fill.ta        <- ((is.na(tasp))&(ed1.halfhr[,1]>6200))
  reg.tasp.tcsat <- lm(tasp~ed1.halfhr[,"t.c"])
  coeffs <- coefficients(reg.tasp.tcsat); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"t.c"])+coeffs[1]           #fill using tanemometer
}

if (length(ed1.halfhr[!is.na(ed1.halfhr[,"t.c"]),"t.c"])) {
  fill.ta        <- ((is.na(tasp))&(ed1.halfhr[,1]>5900)&(ed1.halfhr[,1]<6200))
  reg.tasp.tcsat <- lm(tasp~ed1.halfhr[,"t.c"])
  coeffs <- coefficients(reg.tasp.tcsat); coeffs
  tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"t.c"])+coeffs[1]           #fill using tanemometer
}

#fill.ta        <- ((is.na(tasp))&(ed1.halfhr[,1]>5300)&(ed1.halfhr[,1]<5900))
#reg.tasp.tcsat <- lm(tasp~ed1.halfhr[,"t.c"])
#coeffs <- coefficients(reg.tasp.tcsat); coeffs
#tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"t.c"])+coeffs[1]           #fill using anemometer

fill.ta        <- ((is.na(tasp))&(ed1.halfhr[,1]<5300))
reg.tasp.tcsat <- lm(tasp~ed1.halfhr[,"t.c"])
coeffs <- coefficients(reg.tasp.tcsat); coeffs
tasp[fill.ta]  <- (coeffs[2]*ed1.halfhr[fill.ta,"t.c"])+coeffs[1]           #fill using anemometer

tasp[(tasp < 15) | (tasp > 50)]  <- NA
#fill.ta        = is.na(tasp)

tasp.fill      <- fill.daycycle(tasp,MM,HRMI)
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
# Fill
#---------------------------------------------------------------------------------------#
h2o                    <- fill.interpol(ed1.flx[,"h2o.mmol.m"])
ed1.flx[,"h2o.mmol.m"] <- h2o
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
# Atmospheric pressure fill and clean
#---------------------------------------------------------------------------------------#
pamb.pa <- ed1.halfhr[,"pamb"] * 133.32237        # Torr to pascals
fill.pr <- is.na(pamb.pa)
pamb.pa <- fill.daycycle(pamb.pa,MM,HRMI)
#pamb.pa[fill.pr]  = mean(pamb.pa, na.rm=T)
#pamb.pa[fill.pr] = 731*133.32237 
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
# Unit conversion for ppm*m/s to micromols/m2/s                                         #
#    Ideal gas law: n/V = P/RT                                                          #
#---------------------------------------------------------------------------------------#
ppm2umol <- ((pamb.pa - pamb.pa * ed1.halfhr[,"h2o.mmol.m"] * 1e-3)/
               (8.314 * (273.15 + tasp.fill)))
ppm2umol <- fill.daycycle(ppm2umol,MM,HRMI)
#ppm2umol[is.na(ppm2umol)] = median(ppm2umol,na.rm=T)
fco2     <- ed1.halfhr[,"cw"] * ppm2umol;                     
fco2[(fco2>=35)|(fco2<=-35)] <- NA;                   fco2 <- fill.interpol(fco2)
fh2o     <- ed1.halfhr[,"hw"] * ppm2umol
#---------------------------------------------------------------------------------------#


# #----------------- Dry air density ---------------------------------------------------#
rho.air  <- (((pamb.pa - pamb.pa*ed1.halfhr[,"h2o.mmol.m"]*1e-3)/ 
                (8.314 * (273.15 + tasp.fill)))* 
               28.996* 1e-3)
rho.air  <- fill.daycycle(rho.air,MM,HRMI)
#rho.air[is.na(rho.air)] = mean(rho.air, trim=0.05, na.rm=T)
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
#    Calculate ustar   
# ustar =  sqrt(sqrt((ed1.halfhr[,"uw"]*uw) + (vw*vw)))
# tau = rho_a_Avg*u_star^2
#---------------------------------------------------------------------------------------#
dum <- fmom/rho.air
#  print(paste("Throwing out ",
#         sum(is.finite(dum) & dum>=0),
#         " positive (upward) vertical momentum fluxes",
#         sep=""))

dum[is.finite(dum)&dum>=0] <- NA
ustar <- sqrt(-dum) 
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
#    Calculate VPD                                                                      #
#---------------------------------------------------------------------------------------#
A0 = 6.107799961;       A1 = 4.436518521e-1;        A2 = 1.428945805e-2;
A3 = 2.650648471e-4;    A4 = 3.031240396e-6;        A5 = 2.034080948e-8;
A6 = 6.136820929e-11;   
R  = 0.28704                                  #R specific gas constant = 0.287 kJ kg-1 K-1
e_sat <- 0.1*(A0+tasp.fill*(A1+tasp.fill*(A2+tasp.fill*(A3+tasp.fill*(A4+tasp.fill*(A5+tasp.fill*A6))))))
#   Calculate water vapor pressure using IRGASON measurements
e_air <- (h2o.mix*((pamb.pa/1000)/100)/(h2o.mix+622))*10^2 #vapor pressure (mb) then x10^6
RH    <- e_air/e_sat;
VPD   <- e_sat*(1-RH);                         #vapour pressure deficit;
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
#    Calculate Latent Heat                                                              #
#---------------------------------------------------------------------------------------#
lambda       <- (2501 - (2.3601* tasp.fill)) * 10^3 
ppm2W        <- ppm2umol * 1e-3 * 18.016 * 1e-3 * lambda
ppm2W[(ppm2W <= 1400)]  <- NA
LHdry        <- ed1.halfhr[,"hw"] * ppm2W
LHdry[(LHdry <= -300)|(LHdry >= 1000)]    <- NA
#---------------------------------------------------------------------------------------#

#=========================================================================================#
# Calculate Sensible Heat                                                                 #
#                                                                                         #
# Using the 1st term of the Webb correct for Sensible heat flux                           #
#    (Webb, Pearman, and Leuning 1980)                                                    #
# Units are J/s*m^2 = W/m^2                                                               #
# H = (Cpa*Rho.air + Cpv*Rho.h20) * <W'T'>                                                #
# H = J/kg*K * Kg/m^3 * degC*m/s = J/s*m^2 = W/m^2                                        #
# Both the moist and dry air components are included in this calculation                  #
#    because the T used in the covariance is sonic T.                                     #
#    Sonic T is sensitive to the amount of H2O in the atm.                                #
# Cpa is the specific heat capacity of dry air = 1004.67 J/kg*K                           #
# Cpv is the specific heat capacity of water vapor = 1865.5 J/kg*K                        #
# The Cp does change with temperature and pressure,                                       #
#    but not within the range we experience.                                              #
# Rho.air is the mean dry air density (kg/m^3),                                           #
# Rho.h2o is the mean h2o vapor density (kg/m^3)                                          #
# Rho.h2o (kg/m^3) = mmol/mol * mol/1000mmol * mol/m^3 [water vapor] * g/mol * kg/1000g   #
#=========================================================================================#
## ------------ H2O vapor density air density --------------------------------------------#
rho.h2o <- (ed1.halfhr[,"h2o.mmol.m"] * 1e-3 * 
              ((pamb.pa * ed1.halfhr[,"h2o.mmol.m"] * 1e-3)/
                 (8.314 * (273.15 + tasp.fill))) *
              18.016 * 
              1e-3)
rho.h2o <- fill.daycycle(rho.h2o,MM,HRMI)
#rho.h2o[is.na(rho.h2o)] = mean(rho.h2o, trim=0.05, na.rm=T)
#-----------------------------------------------------------------------------------------#


## -------------- Half-Hourly Sensible Heat Flux------------------------------------------#
H       <- ((1865.5*rho.h2o + 1004.67*rho.air)* 
              ed1.halfhr[,"tw"]) 
H[(H<=-300)|(H>=800)] <- NA
#-----------------------------------------------------------------------------------------#


#-----------------------------------------------------------------------------------------#
# Remove very negative fluxes during day time                                             #
#-----------------------------------------------------------------------------------------#
bad <- (TOA >= 400) & (H <= 0);          H[bad]     <- NA
bad <- (TOA >= 400) & (LHdry <= 0);      LHdry[bad] <- NA
#-----------------------------------------------------------------------------------------#


#.........................................................................................#
# PAR fill                                                                                #
#.........................................................................................#
par.fill  <- ed1.halfhr[,"par1up"]

fill.par  <- ((TOA>500) & (!is.na(par.fill)) & (!is.na(ed1.halfhr[,"totrad.umol"])) &
                (ed1.halfhr[,"totrad.umol"]>=100))
coeffs <- 1.5

x      <- ed1.halfhr[fill.par,"totrad.umol"];                  y<- ed1.halfhr[fill.par,"par1up"]
if ((length(x)>3)&(length(y)>3)){
  model  <- lm(y ~ x + 0);            #plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal    <- (is.na(par.fill)) & (!is.na(ed1.halfhr[,"totrad.umol"])) 
  par.fill[cal] <- coeffs*ed1.halfhr[cal,"totrad.umol"]
}


fill.par  <- ((TOA>500) & (!is.na(par.fill)) & (!is.na(ed1.halfhr[,"netrad"])) &
                (ed1.halfhr[,"netrad"]>=200))
coeffs <- 2.8
x      <- ed1.halfhr[fill.par,"netrad"];              y<- ed1.halfhr[fill.par,"par1up"]
if (length(x)>3){
  model  <- lm(y ~ x + 0);                              #plot(x,y,col="blue");     abline(model)
  coeffs <- coefficients(model);      coeffs
  cal    <- ((is.na(par.fill)) & (!is.na(ed1.halfhr[,"netrad"])) &
               (ed1.halfhr[,"netrad"]>=10)) 
}
par.fill[cal] <- coeffs*ed1.halfhr[cal,"netrad"]


par.fill[(night_time==1) & (!is.na(par.fill))] <- 0

dummy <- fill.interpol( par.fill)
par.fill[is.nan(par.fill)] <- dummy[is.nan(par.fill)]

par.fill[(night_time==1) & (!is.na(par.fill))] <- 0

x <- fill.daycycle( ed1.halfhr[,"par1up"],MM,HRMI);            
par.fill[is.na(par.fill)] <- x[is.na(par.fill)]
par.fill[(TOA==0) & (par.fill<0)] <- 0;         
#.......................................................................................#

#---------------------------------------------------------------------------------------#
# Remove filled pressure                                                                #
#---------------------------------------------------------------------------------------#
pamb.pa[fill.pr] <- NA
#---------------------------------------------------------------------------------------#

#---------------------------------------------------------------------------------------#
#  Energy balance                                                                       #
#---------------------------------------------------------------------------------------#
bad <- (abs(ed1.halfhr[,"netrad"]-LHdry-H)>=400)
ed1.halfhr[bad,"netrad" ] <- NA;              LHdry[bad] <- NA;             H[bad] <- NA;
fh2o[bad] <- NA;
#---------------------------------------------------------------------------------------#

#---------------------------------------------------------------------------------------#
# Time vector POSIXct                                                                   #
#---------------------------------------------------------------------------------------#
base_date <- as.POSIXct("2000-01-01 00:00:00", tz = "UTC")
time_vector <- base_date + as.difftime(jdstart.gmt*24, units = "hours")
#---------------------------------------------------------------------------------------#

#---------------------------------------------------------------------------------------#
# Establish timestamps for half-hourly and hourly dataset                               #
#---------------------------------------------------------------------------------------#
# Hour
#---------------------------------------------------------------------------------------#
#hh1       <- trunc(ed1.halfhr[,1]*24 + 0.1) 
#hh.full   <- sort(unique(hh1))                            # Beginning of the hour index
#      (one per hour)
#GMT.test  <- hh.full/24                                   # GMT for each full hour#      (one per hour)
#hr        <- (ed1.halfhr[,1]-trunc(ed1.halfhr[,1]))*24    # Decimal hour of the day 
#ed.hr     <- round(2*(hr-.001)/2)                         # Top of the hour of the day 
#ed.hr     <- as.numeric(tapply(ed.hr,hh1,mean, na.rm=T))  # (one per hour)
#---------------------------------------------------------------------------------------#

#---------------------------------------------------------------------------------------#
# 30 minutes
#---------------------------------------------------------------------------------------#
start_time <- min(time_vector)
end_time   <- max(time_vector)
# Generate full 30-minute sequence from start to end
full_time_vector <- seq(from = time_vector[1], to = time_vector[length(time_vector)], by = "30 min")
full_time_vector <- sort(unique(full_time_vector))

JD <- as.numeric(format(full_time_vector, "%j"))        # as.vector(trunc(gmt.vec[,"gmt"]))
YYYY <- as.numeric(format(full_time_vector, "%Y"))             # as.vector(floor(gmt.vec[,"yr"]))
DD   <- as.numeric(format(full_time_vector, "%d"));       MM <- as.numeric(format(full_time_vector, "%m"))  
HR   <- as.numeric(format(full_time_vector, "%H"));       MI <- as.numeric(format(full_time_vector, "%M"));  
HRMI <-HR+(MI/60)
SS   <- as.numeric(format(full_time_vector, "%S"));

# Chenge to local time
time.vec.start <- full_time_vector - as.difftime(4, units = "hours")
time.vec.end   <- full_time_vector - as.difftime(4, units = "hours") + minutes(30)

YYYYstart <-year(time.vec.start);   MMstart <-month(time.vec.start);   DDstart <-day(time.vec.start)
HRstart <-hour(time.vec.start);     MIstart <-minute(time.vec.start)

YYYYend <-year(time.vec.end);   MMend <-month(time.vec.end);   DDend <-day(time.vec.end)
HRend <-hour(time.vec.end);     MIend <-minute(time.vec.end)

jdstart.gmt.new <- as.numeric(difftime(full_time_vector, base_date, units = "hours")) / 24

TOA    <- solar.rad(JD,HRMI-UTC,lat,lon)
# Apply function (e.g., mean) to each hour
#hourly_values <- tapply(values, hour_group, mean)
# hh1       <- trunc(ed1.halfhr[,1]*24*2)
# hh.full   <- unique(hh1/2)                                 # Beginning of the hour index
# GMT.test  <- hh.full/24                                    # GMT for each full hour
# hr        <- (ed1.halfhr[,1]-trunc(ed1.halfhr[,1]))*24     # Decimal hour of the day
# ed.hr     <- signif(2*(hr-.001)/2,1)                       # Top of the hour of the day
# ed.hr     <- as.numeric(tapply(ed.hr,hh1,mean, na.rm=T))   # (one per hour)
## remember to change fun model fill nee nn to 60
#---------------------------------------------------------------------------------------#
#dummy  <- as.Date(GMT.test,format = "%Y %j",origin=paste(2000,1))
#MMtime <- as.numeric(format(dummy,"%m"));          MMtime <- round(MMtime)
#DDtime <- as.numeric(format(dummy,"%d"));          DDtime <- round(DDtime)
#YYYYtime <- as.numeric(format(dummy,"%Y"));        YYYYtime <- round(YYYYtime)
#JDtime <- as.numeric(format(dummy,"%j"));   JDtime <- round(JDtime)

#HRtime <- floor(hr);      MItime <- floor((hr - HRtime)*60);  SS = MItime*0;
#---------------------------------------------------------------------------------------#

## Last round of QA as per Ameriflux 
outlier <- (RH >=105);                      RH[outlier] = 105
outlier <- (ed1.halfhr[,"rh.tdew"] >100);   ed1.halfhr[outlier,"rh.tdew"] = 100
outlier <- (ed1.halfhr[,"par1dn" ]<=-100);  ed1.halfhr[outlier,"par1dn" ] <- NaN

#source("/home/ncoupe/tapajos/R.codes/K67fun.Belterra.compare.r")
rain.clean <- rain_clean(ed1.halfhr[,"rain"],time_vector)
plot(time_vector,ed1.halfhr[,"rain" ]); points(time_vector,rain.clean,type="p",col="red")
#source("/home/ncoupe/tapajos/R.codes/K67fun.clean.PARup.cal.r")
par1dn.clean <- PAR_clean(ed1.halfhr[,"par1dn"], time_vector, 0.05)
#plot(time_vector[2000:4000],ed1.halfhr[2000:4000,"par1dn" ]); points(time_vector[2000:4000],par1dn.clean[2000:4000],col="red")
plot(time_vector,ed1.halfhr[,"par1dn" ]); points(time_vector,par1dn.clean,col="red")

#---------------------------------------------------------------------------------------#
#  Hourly flux database for this month                                                  #
#---------------------------------------------------------------------------------------#
TIMESTAMP_START <- (YYYYstart*100000000)+(MMstart*1000000)+(DDstart*10000)+(HRstart*100)+(MIstart)
TIMESTAMP_END   <- (YYYYend*100000000)+(MMend*1000000)+(DDend*10000)+(HRend*100)+(MIend)

hh1       <- (jdstart.gmt.new*24)
hh1.full  <- (jdstart.gmt*24)

ed1.hr = cbind(
  hours         = hh1.full
  , jdstart.gmt = jdstart.gmt.new # GMT.test
  , TIMESTAMP_START = TIMESTAMP_START
  , TIMESTAMP_END = TIMESTAMP_END
  , pamb.pa       = tapply(pamb.pa                   ,hh1, mean,  na.rm=T)
  , WS_1_2_1      = tapply(ed1.halfhr[,"wspd.m.s"]   ,hh1, mean,  na.rm=T)
  , WD_1_2_1      = tapply(ed1.halfhr[,"wdson.deg"]  ,hh1, median,na.rm=T)
  , TA_1_2_3      = tapply(ed1.halfhr[,"tamb.c"]     ,hh1, median,na.rm=T)
  , RH_1_2_3      = tapply(ed1.halfhr[,"rh.tdew"]    ,hh1, median,na.rm=T)     
  , T_SONIC       = tapply(ed1.halfhr[,"t.c"]        ,hh1, mean,  na.rm=T)
  #, tasp         = tapply(ed1.halfhr[,"tair2"]      ,hh1, mean,  na.rm=T)
  , tasp          = tapply(tasp                      ,hh1, mean,  na.rm=T)   # TA
  #, FH           = tapply(ed1.halfhr[,"tw"]         ,hh1, mean,  na.rm=T)
  , TAU           = tapply(ed1.halfhr[,"suw"]        ,hh1, mean,  na.rm=T)
  , CO2_1_2_1     = tapply(ed1.halfhr[,"co2.ppm"]    ,hh1, mean,  na.rm=T)
  , fco2          = tapply(fco2                      ,hh1, mean,  na.rm=T)     # FC
  , h2o.mmol.m    = tapply(ed1.halfhr[,"h2o.mmol.m"] ,hh1, mean,  na.rm=T)     # H2O
  , FH2O          = tapply(fh2o                    ,hh1, mean,  na.rm=T)
  , H2O_MIXING_RATIO = tapply(h2o.mix              ,hh1, mean,  na.rm=T)
  , PA            = tapply(pamb.pa/1000            ,hh1, mean,  na.rm=T)
  , H             = tapply(H                       ,hh1, mean,  na.rm=T)
  , LE            = tapply(LHdry                   ,hh1, mean,  na.rm=T)
  , ustar         = tapply(ustar                   ,hh1, mean,  na.rm=T)
  , ppm2umol      = tapply(ppm2umol                ,hh1, mean,  na.rm=T)
  , NETRAD        = tapply(ed1.halfhr[,"netrad" ]  ,hh1, mean,  na.rm=T)
  #  , NETRAD_SIGMA  = tapply(ed1.halfhr[,"snetrad"]    ,hh1, mean,  na.rm=T) 
  #  , NETRAD_CAL    = tapply(ed1.halfhr[,"netrad_cal"] ,hh1, mean,  na.rm=T)
  , par1up        = tapply(ed1.halfhr[,"par1up" ]  ,hh1, mean,  na.rm=T)   # PAR
  #  , PAR_SIGMA     = tapply(ed1.halfhr[,"spar1up"]    ,hh1, mean,  na.rm=T) 
  , par2up         = tapply(ed1.halfhr[,"par2up" ] ,hh1, mean,  na.rm=T)     # PAR_1
  #  , PAR_1_SIGMA   = tapply(ed1.halfhr[,"spar2up"]    ,hh1, mean,  na.rm=T) 
  #  , par1dn       = tapply(ed1.halfhr[,"par1dn" ]   ,hh1, mean,  na.rm=T)      # PAR_OUT
  , par1dn       = tapply(par1dn.clean             ,hh1, mean,  na.rm=T)      # PAR_OUT
  #  , PAR_OUT_SIGMA = tapply(ed1.halfhr[,"spar1dn"]    ,hh1, mean,  na.rm=T) 
  #  , PAR_CAL       = tapply(ed1.halfhr[,"par_cal"]    ,hh1, mean,  na.rm=T) 
  , TA_1_1_1      = tapply(ed1.halfhr[,"tair1.c"]  ,hh1, mean,  na.rm=T) 
  , TA_1_2_2      = tapply(ed1.halfhr[,"tair2"]    ,hh1, mean,  na.rm=T) 
  , TA_1_3_1      = tapply(ed1.halfhr[,"tair3"]    ,hh1, mean,  na.rm=T) 
  , TA_1_4_1      = tapply(ed1.halfhr[,"tair4"]    ,hh1, mean,  na.rm=T) 
  , TA_1_5_1      = tapply(ed1.halfhr[,"tair5"]    ,hh1, mean,  na.rm=T) 
  , TA_1_6_1      = tapply(ed1.halfhr[,"tair6"]    ,hh1, mean,  na.rm=T) 
  , TA_1_7_1      = tapply(ed1.halfhr[,"tair7"]    ,hh1, mean,  na.rm=T) 
  , TA_1_8_1      = tapply(ed1.halfhr[,"tair8"]    ,hh1, mean,  na.rm=T) 
  , WS_1_1_1      = tapply(ed1.halfhr[,"ws1.m.s"]  ,hh1, mean,  na.rm=T)
  #  , WS_1_SIGMA = tapply(ed1.halfhr[,"sws1"]       ,hh1, mean,  na.rm=T)
  , WS_1_3_1      = tapply(ed1.halfhr[,"ws2"]      ,hh1, mean,  na.rm=T)
  #  , WS_2_SIGMA = tapply(ed1.halfhr[,"sws2"]       ,hh1, mean,  na.rm=T)
  , WS_1_4_1      = tapply(ed1.halfhr[,"ws3"]      ,hh1, mean,  na.rm=T)
  #  , WS_3_SIGMA = tapply(ed1.halfhr[,"sws3"]       ,hh1, mean,  na.rm=T)
  , WS_1_5_1      = tapply(ed1.halfhr[,"ws4"]      ,hh1, mean,  na.rm=T)
  #  , WS_4_SIGMA = tapply(ed1.halfhr[,"sws4"]       ,hh1, mean,  na.rm=T)
  , P           = tapply(rain.clean                ,hh1, sum,  na.rm=F)
  , SW_DIR      = tapply(ed1.halfhr[,"totrad.umol"],hh1, mean,  na.rm=T)
  , SW_DIF      = tapply(ed1.halfhr[,"difrad.umol"],hh1, mean,  na.rm=T)
  #, e_sat      = tapply(e_sat                     ,hh1, mean,  na.rm=T)
  , RH_1_2_1    = tapply(RH*100                    ,hh1, mean,  na.rm=T)
  , VPD_1_2_1   = tapply(VPD*10                    ,hh1, mean,  na.rm=T)
  , par.fill    = tapply(par.fill                  ,hh1, mean,  na.rm=T))
#  , U           = tapply(ed1.halfhr[,"u"]          ,hh1, mean,  na.rm=T)
#  , V           = tapply(ed1.halfhr[,"v"]          ,hh1, mean,  na.rm=T)
#  , W           = tapply(ed1.halfhr[,"w"]          ,hh1, mean,  na.rm=T)
#  , U_SIGMA     = tapply(ed1.halfhr[,"u_std"]      ,hh1, mean,  na.rm=T)
#  , V_SIGMA     = tapply(ed1.halfhr[,"v_std"]      ,hh1, mean,  na.rm=T)
#  , W_SIGMA     = tapply(ed1.halfhr[,"w_std"]      ,hh1, mean,  na.rm=T))

print("Pass Hourly Average Fluxes")  
#---------------------------------------------------------------------------------------#


# #---------------------------------------------------------------------------------------#
# #   Filter out unrealistic diffuse and total sunshine values                            #
# #---------------------------------------------------------------------------------------#
# bad <- (ed1.hr[,"dif.sun"] > ed1.hr[,"tot.sun"])
# ed1.hr[bad,"tot.sun"] <- NA
# ed1.hr[bad,"dif.sun"] <- NA
# #---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
#  Combine with storage to get hourly NEE values     
#  Added the vector definitions as ed1.flx and pf.hr were different sizes
#---------------------------------------------------------------------------------------#
# index      <- match(as.double(ed1.hr[,"hours"]),pf.hr[,"hours"])
index      <- match(trunc(ed1.hr[,"jdstart.gmt"]*1000),trunc(pf.hr[,"jdstart.gmt"]*1000))
CO2col.wt  <- rep(NA,nrow(ed1.hr));          
storage.wt <- CO2col.wt
co2.pf.1   <- CO2col.wt;      co2.pf.2 <- CO2col.wt;     co2.pf.3 <- CO2col.wt
co2.pf.4   <- CO2col.wt;      co2.pf.5 <- CO2col.wt;     co2.pf.6 <- CO2col.wt
co2.pf.7   <- CO2col.wt;      co2.pf.8 <- CO2col.wt;

CO2col.wt  <- pf.hr[index,"CO2col.wt"]
storage.wt <- pf.hr[index,"Fstor.wt"] *as.double(ed1.hr[,"ppm2umol"])
co2.pf.1 <- pf.hr[index,"co2.1"];     co2.pf.2 <- pf.hr[index,"co2.2"]
co2.pf.3 <- pf.hr[index,"co2.3"];     co2.pf.4 <- pf.hr[index,"co2.4"]
co2.pf.5 <- pf.hr[index,"co2.5"];     co2.pf.6 <- pf.hr[index,"co2.6"]
co2.pf.7 <- pf.hr[index,"co2.7"];     co2.pf.8 <- pf.hr[index,"co2.8"]

CO2col.wt[(CO2col.wt>=20)|(CO2col.wt<=-25)] <- NA;       CO2col.wt <- spike.detection(CO2col.wt,9); 
storage.wt[(storage.wt>=20)|(storage.wt<=-30)] <- NA;    storage.wt <- spike.detection(storage.wt,9); 

CO2col.wt  <- fill.interpol(CO2col.wt); 
storage.wt <- fill.interpol(storage.wt); 
co2.pf.1 <- fill.interpol(co2.pf.1);  co2.pf.2 <- fill.interpol(co2.pf.2); 
co2.pf.3 <- fill.interpol(co2.pf.3);  co2.pf.4 <- fill.interpol(co2.pf.4); 
co2.pf.5 <- fill.interpol(co2.pf.5);  co2.pf.6 <- fill.interpol(co2.pf.6); 
co2.pf.7 <- fill.interpol(co2.pf.7);  co2.pf.8 <- fill.interpol(co2.pf.8); 

# index     <- match(as.double(ed1.hr[,"hours"]),pf.h2o.hr[,"hours"])
index     <- match(trunc(ed1.hr[,"jdstart.gmt"]*1000),trunc(pf.h2o.hr[,"jdstart.gmt"]*1000))
H2Ocol.wt <- rep(NA,nrow(ed1.hr));  
H2Ostorage.wt <- H2Ocol.wt
h2o.pf.1  <- H2Ocol.wt;      h2o.pf.2 <- H2Ocol.wt;     h2o.pf.3   <- H2Ocol.wt
h2o.pf.4  <- H2Ocol.wt;      h2o.pf.5 <- H2Ocol.wt;     h2o.pf.6   <- H2Ocol.wt
h2o.pf.7  <- H2Ocol.wt;      h2o.pf.8 <- H2Ocol.wt;

H2Ocol.wt     <- pf.h2o.hr[index,"H2Ocol.wt"]
H2Ostorage.wt <- pf.h2o.hr[index,"H2Ostor.wt"]
h2o.pf.1      <- pf.h2o.hr[index,"h2o.1"];    h2o.pf.2 <- pf.h2o.hr[index,"h2o.2"]
h2o.pf.3      <- pf.h2o.hr[index,"h2o.3"];    h2o.pf.4 <- pf.h2o.hr[index,"h2o.4"]
h2o.pf.5      <- pf.h2o.hr[index,"h2o.5"];    h2o.pf.6 <- pf.h2o.hr[index,"h2o.6"]
h2o.pf.7      <- pf.h2o.hr[index,"h2o.7"];    h2o.pf.8 <- pf.h2o.hr[index,"h2o.8"]

H2Ocol.wt     <- fill.interpol(H2Ocol.wt); 
H2Ostorage.wt <- fill.interpol(H2Ostorage.wt); 
h2o.pf.1 <- fill.interpol(h2o.pf.1);  h2o.pf.2 <- fill.interpol(h2o.pf.2); 
h2o.pf.3 <- fill.interpol(h2o.pf.3);  h2o.pf.4 <- fill.interpol(h2o.pf.4); 
h2o.pf.5 <- fill.interpol(h2o.pf.5);  h2o.pf.6 <- fill.interpol(h2o.pf.6); 
h2o.pf.7 <- fill.interpol(h2o.pf.7);  h2o.pf.8 <- fill.interpol(h2o.pf.8); 

co2.pf.1 <- spike.detection(co2.pf.1,5);      co2.pf.2 <- spike.detection(co2.pf.2,5)
co2.pf.3 <- spike.detection(co2.pf.3,5);      co2.pf.4 <- spike.detection(co2.pf.4,5)
co2.pf.5 <- spike.detection(co2.pf.5,5);      co2.pf.6 <- spike.detection(co2.pf.6,5)
co2.pf.7 <- spike.detection(co2.pf.7,5);      co2.pf.8 <- spike.detection(co2.pf.8,5)
h2o.pf.1 <- spike.detection(h2o.pf.1,5);      h2o.pf.2 <- spike.detection(h2o.pf.2,5)
h2o.pf.3 <- spike.detection(h2o.pf.3,5);      h2o.pf.4 <- spike.detection(h2o.pf.4,5)
h2o.pf.5 <- spike.detection(h2o.pf.5,5);      h2o.pf.6 <- spike.detection(h2o.pf.6,5)
h2o.pf.7 <- spike.detection(h2o.pf.7,5);      h2o.pf.8 <- spike.detection(h2o.pf.8,5)

# CO2col.wt <- spike.detection(CO2col.wt,5);    storage.wt    <- spike.detection(storage.wt,9)
H2Ocol.wt <- spike.detection(H2Ocol.wt,5);    H2Ostorage.wt <- spike.detection(H2Ostorage.wt,9)

#---------------------------------------------------------------------------------------#
x          <- bad.neighbor(storage.wt);                    storage.wt <- x;
storage.wt <- fill.interpol(storage.wt);

#gmt.vec   <- year.k67(ed1.hr);
#JD        <- floor(gmt.vec[,"gmt"])
#gmt.date  <- as.Date(gmt.vec[,"gmt"],format = "%Y %j",origin=paste(gmt.vec[,"yr"],1))
#MM        <- as.integer(format(gmt.date,"%m"));
#HRMI      <- as.vector((ed1.hr[,2]-floor(ed1.hr[,2]))*24); HRMI <- (round(HRMI*2))/2;   #check when half hour

storage.fill <- fill.daycycle(storage.wt,MM,HRMI)
nee          <- storage.fill + ed1.hr[,"fco2"]
nee[(nee<=-40)|(nee>=40)] <- NA;                           nee <- fill.interpol(nee)
#---------------------------------------------------------------------------------------#

#---------------------------------------------------------------------------------------#
#  Final hourly eddy flux table. Incl all cells numeric                                 #
#---------------------------------------------------------------------------------------#
dummy          <- cbind(storage.wt,
                        co2.pf.1, co2.pf.2, co2.pf.3, co2.pf.4,
                        co2.pf.5, co2.pf.6, co2.pf.7, co2.pf.8,
                        H2Ostorage.wt,
                        h2o.pf.1, h2o.pf.2, h2o.pf.3, h2o.pf.4,
                        h2o.pf.5, h2o.pf.6, h2o.pf.7, h2o.pf.8)
colnames(dummy) <- c("storage.wt", 
                     "CO2_1_1_1","CO2_1_2_2","CO2_1_3_1","CO2_1_4_1",
                     "CO2_1_5_1","CO2_1_6_1","CO2_1_7_1","CO2_1_8_1",
                     "SLE",
                     "H2O_1_1_1","H2O_1_2_2","H2O_1_3_1","H2O_1_4_1",
                     "H2O_1_5_1","H2O_1_6_1","H2O_1_7_1","H2O_1_8_1")

ed1.hr                <- cbind(ed1.hr, dummy)
ed1.hr[is.na(ed1.hr)] = -9999.
#---------------------------------------------------------------------------------------#


#---------------------------------------------------------------------------------------#
#     Save as ASCII table                                                               #
#---------------------------------------------------------------------------------------#
if (bind.all==FALSE) {
  
  out.dir     <- "/home/ncoupe/tapajos/R.codes/out.files/"
  out.file    <- "km67.raw2017.txt"
  write.table(ed1.hr,paste(out.dir,out.file,sep=""),sep=",",row.names=F)
  
} else {
  
  out.dir    <- "/home/ncoupe/tapajos/R.codes/out.files/"
  out.file   <- paste0("BR-Sa1_H_",TIMESTAMP_START[1],'_',TIMESTAMP_END[length(TIMESTAMP_START)],".csv")
  
  nn <- rep(NA,nrow(ed1.hr))
  
  # date variables year, julian day and hour
  gmt.vec <- year.k67(ed1.hr)  #function gets the time series values for year ad day
  #csat <- tapply(ed1.halfhr[,"nsighi"],hh1, mean, na.rm=T)
  #---------------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------------#
  # Calculate GEP, NEE, Re, and other C-flux                                              #
  #---------------------------------------------------------------------------------------#
  R         <- rep(NA,length(hh1.full));     GEE       <- rep(NA,length(hh1.full))
  nee.fill  <- rep(NA,length(hh1.full))
  R.light   <- rep(NA,length(hh1.full));     nee.light <- rep(NA,length(hh1.full))
  nee.light <- rep(NA,length(hh1.full));     gee.light <- rep(NA,length(hh1.full))
  
  # par.fill <- as.vector(tapply(par.fill, hh1, mean,  na.rm=T))
  # TOA       <- as.vector(tapply(TOA, hh1, mean,  na.rm=T))
  
  # .....2013 no PAR available............................................................#
  if (length(par.fill[!is.nan(par.fill)])<3) {
    # par.fill             <- (TOA*0.79)-5.5
    x <- fill.daycycle(par.fill,MM,HRMI);            par.fill[is.na(par.fill)] <- x[is.na(par.fill)]
    par.fill[par.fill<0] <- 0
  }
  par.fill <- tapply(par.fill,hh1, median,na.rm=T)
  # ......................................................................................#
  
  # ......................................................................................#
  ustarthresh <- 0.22;             parthresh <- 7
  #lat  <- -2.8567;                 lon  <- -54.9589
  #UTC  <-  3
  nn   <-  60                      # nn: 30 number of hours for Reco.  Needs to be changed, if 30min nn=60
  #nn   <-  30
  nighttime.treshold <- 40
  
  source("/home/ncoupe/tapajos/R.codes/K67fun.model.fill.nee.original.r")
  
  #.............................................................................#
  bad <- ((ed1.hr[,2]<=700))|                          # 2001 before December
    ((ed1.hr[,2]>=893)&(ed1.hr[,2]<=900))|            
    ((ed1.hr[,2]>=1339)&(ed1.hr[,2]<=1358))|            
    ((ed1.hr[,2]>=2039)&(ed1.hr[,2]<=2059))|            
    ((ed1.hr[,2]>=2214)&(ed1.hr[,2]<=3133))|           # 2005-2008
    
    # ((ed1.hr[,2]>=4750)&(ed1.hr[,2]<=5480))|         # 2013-2015
    ((ed1.hr[,2]>=4750)&(ed1.hr[,2]<=5500))|           # 2013-2015 and a starts Jan 20 as the ENSO was strange
    # 
    ((ed1.hr[,2]>=5504)&(ed1.hr[,2]<=5537))|    
    ((ed1.hr[,2]>=5546)&(ed1.hr[,2]<=5561))|            
    ((ed1.hr[,2]>=5592)&(ed1.hr[,2]<=5621))|            
    ((ed1.hr[,2]>=5663)&(ed1.hr[,2]<=5677))|            
    ((ed1.hr[,2]>=5882)&(ed1.hr[,2]<=5891))|
    ((ed1.hr[,2]>=6123)&(ed1.hr[,2]<=6133))|
    ((ed1.hr[,2]>=6930)&(ed1.hr[,2]<=6962))|
    ((ed1.hr[,2]>=6973)&(ed1.hr[,2]<=6986))|
    ((ed1.hr[,2]>=7306)&(ed1.hr[,2]<=7314))|
    (ed1.hr[,2]>=7750)
  
  par.fill[bad]  <-NA;          nee.fill[bad]   <-NA;
  nee.light[bad] <-NA;          stg.filled[bad] <-NA;
  R.eco[bad]     <-NA;          R.light[bad]    <-NA;
  gee.light[bad] <-NA;          gee[bad]        <-NA;
  
  #.............................................................................#
  ed1.final <-  cbind(ed1.hr[,1:62]
                      ,"NEE"  = nee.raw
                      #                   ,"nee.fill"   = nee.fill
                      ,"RECO" = R.eco
                      ,"GPP"  = -gee)
  #                   ,"par.fill"   = par.fill
  #                   ,"TOA"  = TOA)
  #  ,"nee.fill.light"  = nee.light
  #  ,"r.light"         = R.light
  #  ,"gee.fill.light"  = gee.light
  #  ,"stg.filled"      = stg.filled)
  
  #  ed1.final[,"yr"] <- gmt.vec[,"yr"]
  #  ed1.final[,"JD"] <- gmt.vec[,"gmt"]
  
  # rename the column
  #  colnames(ed1.final)[colnames(ed1.final) == "tasp"] ="TA"
  colnames(ed1.final)[colnames(ed1.final) == "ustar"]="USTAR"
  colnames(ed1.final)[colnames(ed1.final) == "h2o.mmol.m"] ="H2O_1_2_1"
  colnames(ed1.final)[colnames(ed1.final) == "par1up"] ="PPFD_IN"
  colnames(ed1.final)[colnames(ed1.final) == "par2up"] ="PPFD_BC_IN"
  colnames(ed1.final)[colnames(ed1.final) == "par1dn"] ="PPFD_OUT"
  colnames(ed1.final)[colnames(ed1.final) == "fco2"] ="FC"
  colnames(ed1.final)[colnames(ed1.final) == "storage.wt"] ="SC"
  #delete the column
  ed1.final <- ed1.final[,colnames(ed1.final)!="FH"]
  ed1.final <- ed1.final[,colnames(ed1.final)!="tasp"]
  #  ed1.final <- ed1.final[,colnames(ed1.final)!="NETRAD_SIGMA"]
  #  ed1.final <- ed1.final[,colnames(ed1.final)!="NETRAD_CAL"]
  ed1.final <- ed1.final[,colnames(ed1.final)!="pamb.pa"]
  ed1.final <- ed1.final[,colnames(ed1.final)!="ppm2umol"]
  ed1.final <- ed1.final[,colnames(ed1.final)!="par.fill"]
  ed1.final <- ed1.final[,colnames(ed1.final)!="hours"]
  ed1.final <- ed1.final[,colnames(ed1.final)!="jdstart.gmt"]
  ed1.final <- ed1.final[,colnames(ed1.final)!="TOA"]
  
  ed1.tmp    <- ed1.final
#  ed1.tmp[,"hours"] <- full_time_vector
  ed1.tmp[is.na(ed1.tmp)] <- -9999.
  
  write.table(ed1.tmp,paste(out.dir,out.file,sep=""),sep=",",row.names=F,quote=FALSE)
}
#.............................................................................#


#.............................................................................#
print("Saved hourly ASCII table")
#save(ed1.final,file="/home/ncoupe/tapajos/R.codes/out.files/eddy.hr.RData")
#save.image("/home/ncoupe/tapajos/R.codes/out.files/eddy.hr.RData")
rm ("ed1.tmp")

#pick <- ((ed1.halfhr[,1]>3412.75)&(ed1.halfhr[,1]<3420.75))
#plot (ed1.halfhr[pick,1],LHdry[pick])

#plot(ed1.halfhr[pick,1],ed1.halfhr[pick,"h2o.mmol.m"])