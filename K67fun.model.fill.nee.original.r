#rm(list=ls())
#load("/home/ncoupe/tapajos/R.codes/out.files/eddy.hr.RData")
# model fill nee
# uses the running mean as Ameriflux output (Matt and Marcos) and Lucy's light response curve
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#           Set up                                                                         #
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#make.monthly  <- TRUE
#make.public   <- TRUE
plotting      <- TRUE 

#------------- Load functions -------------------------------------------------------------#
srcdir  = "/home/ncoupe/tapajos/R.codes/utilities/"       # Script directory
#------------------------------------------------------------------------------------------#
library(chron)
source(paste(srcdir,"timeutils.r"     ,sep="/"))
source("/home/ncoupe/tapajos/R.codes/K67fun.ggfit.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.approx.lba.r")
#------------------------------------------------------------------------------------------#


#-------------------------- Convert W/m^2 to umol/m^2/s -----------------------------------#
#fit.par.in   <- ed1.hr[,"par"]         # par.in   * 4.6
fit.par.out  <- ed1.hr[,"par1dn"];      fit.par.out  <- unname(fit.par.out);      # s67$par.out  * 4.6
fit.par.beam <- ed1.hr[,"par2up"];      fit.par.beam <- unname(fit.par.beam);     # s67$par.beam * 4.6

fit.par.diff <- ed1.hr[,"par.fill"];    # s67$par.diff * 4.6
fit.par.in   <- ed1.hr[,"par.fill"];
ustar        <- ed1.hr[,"ustar"];       ustar        <- unname(ustar);
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
# Useful time vectors 
#------------------------------------------------------------------------------------------#
#base_date <- as.POSIXct("2000-01-01 00:00:00", tz = "UTC")
#ed1.date <- base_date + as.difftime(jdstart.gmt*24, units = "hours")
#JD   <- as.numeric(format(ed1.date, "%j"))        # as.vector(trunc(gmt.vec[,"gmt"]))
#Y    <- as.numeric(format(ed1.date, "%Y"))             # as.vector(floor(gmt.vec[,"yr"]))
#DD   <- as.numeric(format(ed1.date, "%d"));       MM <- as.numeric(format(ed1.date, "%m"))  
#HR   <- as.numeric(format(ed1.date, "%H"));       MI <- as.numeric(format(ed1.date, "%M"));  
#HRMI <- HR+(MI/60)
#month.num <- MM;      day_time.num <- DD
#day_time.vec <- Y*1000 + JD
#gmt.vec   <- year.k67(ed1.hr)     # Function gets the time series values for year and day_time
#JD        <- floor(gmt.vec[,"gmt"])
#Y         <- floor(gmt.vec[,"yr"])
#ed1.date  <- as.Date(JD,format = "%Y %j",origin=paste(gmt.vec[,"yr"],1))
#month.num <- as.numeric(format(ed1.date,"%m"));    month.num <- round(month.num)
#day_time.num   <- as.numeric(format(ed1.date,"%d"));    day_time.num   <- round(day_time.num)
#HR        <- (ed1.hr[,"jdstart.gmt"] - floor(ed1.hr[,"jdstart.gmt"]))*24
#HRMI      <- round(HR,digit = 2);                  HRMI <- unname(HRMI)
#HR        <- floor(HRMI);                          HR   <- unname(HR)
#MI        <- rep(NA,length(HR));                   
#MI[(HRMI-HR)==.5] <- 30;                           MI[(HRMI-HR)==0] <- 0;
dateloc   <- chron(dates=paste( MM, DD, YYYY,sep="/"),times=paste( HR, MI, MI*0,sep=":"))
day_time.vec <- YYYY*1000 + JD

tasp.fill <- fill.daycycle(ed1.hr[,"tasp"],MM,HR); tasp.fill <- unname(tasp.fill)
#TOA        <- solar.rad(JD,HRMI-utm,lat,lon)

day_time    <- rep(NA, length(TOA));                     day_time[TOA>0]    <- 1
# for night_time-time remove the 2 hours before and after sunrise and sunset
dummy0 <- rep(0, length(TOA));                      dummy0[TOA==0] <- 1
dummy1 <- c( matrix(c(dummy0[3:length(TOA)],dummy0[1:2]), nrow=1, byrow=TRUE) )
dummy2 <- c(dummy0[1:2],dummy0[1:(length(TOA)-2)])
night_time  <- dummy0*dummy1*dummy2;                    night_time[night_time==0] <- NA
# remove the 2 ho
#months    = (s67$year-2001)*12 + s67$month        # ranked month   ##month.num
#syear     = numyears(s67$when + 16)               # used for seasons. replace to get every 3 months
#dry       = s67$month*100+s67$day_time > 715 & s67$month*100+s67$day_time <= 1215



# # Define l.g.fit as daytime, based on composite year
# l.par.mean <- (par.mean >= parthresh)
# l.g.fit <- rep(NA,nrow(ed1.hr))
# for(ii in 1:nrow(ed1.hr) ) {
#   # true if daytime
#   l.g.fit[ii] <- l.par.mean[dd[ii],c.hr.2[ii]]
# }
l.g.fit <- (TOA>parthresh)

# # Define l.r.fit as nighttime, based on composite year
# l.par.mean <- (par.mean<parthresh)
# l.r.fit    <- rep(NA,nrow(ed1.hr))
# for(ii in 1:nrow(ed1.hr) ) {
#   # true if nighttime
#   l.r.fit[ii] <- (l.par.mean[dd[ii],c.hr.2[ii]])
# }
l.r.fit <- (TOA==0)
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#..........................................................................................#
# Storage is filled: "If there is a 5+ day_time gap in the storage measurement, identify it as l.storage.gap.  
# NEE in these periods will be calculated as FCO2 + mean stg for the hour (determined 
# from previous yrs)
#..........................................................................................#
stg.filled <- storage.fill

# Adjust filled storage to have zero mean in 5-day_time intervals
adj.stg <-tapply(stg.filled,round(ed1.hr[,"jdstart.gmt"]/5)*5,mean)
ddt     <- round(ed1.hr[,"jdstart.gmt"]/5) * 5
stg.filled.adj <- stg.filled - adj.stg[as.character(ddt)]
stg.fill.noadj <- stg.filled
stg.filled     <- stg.filled.adj
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#     Convert CO2 fluxes from ppm to umol
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
lustar    <- ed1.hr[,"ustar"] > ustarthresh  & is.finite(ed1.hr[,"ustar"]) 
ppm2umol  <- ((ed1.hr[,"pamb.pa"] - ed1.hr[,"pamb.pa"] * ed1.hr[,"h2o.mmol.m"] * 1e-3)/
                (8.314 * (273.15 + tasp.fill)))

fco2.umol <- ed1.hr[,"fco2"];                  fco2.umol <- unname(fco2.umol); # s67$fco2       # * ppm2umol
#fco2.umol[!is.finite(fco2.umol)] <- NA
#..........................................................................................#


#..........................................................................................#
#     nee: use raw fco2 + filled canopy storage                                            #
#..........................................................................................#
respiration.all.ed <- l.r.fit 

nee.all.ed  <- fco2.umol + stg.filled

nee.raw           <- fco2.umol + stg.filled;     nee.raw <- unname(nee.raw);
nee.raw[(nee.raw<=-50)|(nee.raw>=45)] <- NA     #nee.raw[(nee.raw<=-40)|(nee.raw>=33)] <- NA
nee.turb          <- nee.raw
nee.turb[!lustar] <- NA

nee.select            <- nee.raw
nee.select[(!lustar)|(! respiration.all.ed)] <- NA  # put NA for low u* or light
mean(nee.select,na.rm = TRUE)
sd(nee.select,na.rm = TRUE)
# l.rfliers             <- ((nee.select>=20) | (nee.select <= (-3)) & (!is.na(nee.select)))
l.rfliers             <- ((nee.select>=21.2) | (nee.select <= (-5.2)) & (!is.na(nee.select)))
## check previously unremoved fliers (>3 stdev from the mean)
nee.select[l.rfliers] <- NA
# nee.turb[nee.turb >= nighttime.treshold]  <- NA
#..........................................................................................#

#..........................................................................................#   
#..........................................................................................#   
seasons <- seq(min(years)*100,(max(years)+1)*100,by = 25)
season_value  <- gmt.vec[,1]*100 + floor((JD*100/365))
#..........................................................................................#   
#..........................................................................................#   

#==========================================================================================#
#                   R: use nighttime nee                                                   #
#==========================================================================================#
R       <- nee.select
R.light <- R
R.raw   <- R
R.index <- is.finite(R)

#---------------------------------------------------------------------------------------#
#    Create flags for R                                                                 #
#---------------------------------------------------------------------------------------#
flag.R             <- rep(NA,length(R))
flag.R[ R.index]   <- 0
flag.R[!R.index]   <- 1
#---------------------------------------------------------------------------------------#
#         Create index "ngood" describing how many good hourly values of R              #
#           have been measured before the current hour                                  #
#---------------------------------------------------------------------------------------#
ngood          <- rep(NA,length(R))
ngood[R.index] <- 1:length(ngood[R.index])-1
ngood[1]       <- 0

# for running average, number of good hours
print(paste("Calculating R running average over",nn,"good nighttime hours..."))
for (j in 2:length(R)) {
  if (is.na(ngood[j])) {
    ngood[j] <- ngood[j-1]
  }
}

#-----------------------------------------------------------------------------------#
#     Ensure averaging doesn't happen over blank period                             #
#-----------------------------------------------------------------------------------#
ngood[dateloc>chron("12/01/01")] <- ngood[dateloc>chron("12/01/01")] + 5000
# ngood[dateloc>chron("01/01/02")] <- ngood[dateloc>chron("01/01/02")] + 5000

#-----------------------------------------------------------------------------------#
#     Create the running average 
#-----------------------------------------------------------------------------------#
flux.times = ((dateloc >= chron("12/01/01") & dateloc <  chron("01/19/06"))       #originally 01/01/02
              |(dateloc >= chron("07/29/08") & dateloc <  chron("11/02/12"))     #chron("08/13/13"))
              |(dateloc >= chron("01/01/15") & dateloc <  chron("09/10/18"))     #broken solenoid
              |(dateloc >= chron("02/01/19") & dateloc <  chron("4/1/21")))

R.sparse     <- R[is.finite(R)]          # cut down on computing time by 
ngood.sparse <- ngood[is.finite(R)]      # leaving NA's out of calculation

R.runavg <- rep(NA,length(R))
a1.mean  <- rep(NA,length(R))
a1.sd    <- rep(NA,length(R))
for (j in which(flux.times)){
  index    <- ( ngood.sparse >= (ngood[j] - nn/2) 
                & ngood.sparse <  (ngood[j] + nn/2))
  R.runavg[j] <- mean(R.sparse[index],na.rm=T)
  a1.mean [j] <- mean(R.sparse[index],na.rm=T)
  a1.sd   [j] <- sd(  R.sparse[index],na.rm=T)
}
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#      Gap Fill R with Running Average
#------------------------------------------------------------------------------------------#
R.eco           <- nee.select
R.eco[(TOA>0)|(fit.par.out>0)]     <- NA
R.eco[is.na(R.eco)] <- R.runavg[is.na(R.eco)]
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#    GEE                                                                                   #
#------------------------------------------------------------------------------------------#   
gee.dummy        <- nee.all.ed - R.eco
nee.all.ed.night_time <- nee.all.ed
gee.dummy[(!lustar) | (!l.g.fit)]        <- NA		# no low u* periods and no nights
nee.all.ed.night_time[(!lustar) | (!l.g.fit)] <- NA		# no low u* periods and no nights

# don't use outlandish values to fit
mean(gee.dummy,na.rm = TRUE)
sd(gee.dummy,na.rm = TRUE)
# wild <- ((gee.dummy >= 20) | (gee.dummy <= (-46)))		# 3 stdev   before 20 and -46
wild <- ((gee.dummy >= 22) | (gee.dummy <= (-50)))		  # should be 9 and -42
gee.dummy[wild] <- NA 

mean(nee.all.ed.night_time,na.rm = TRUE)
sd(nee.all.ed.night_time,na.rm = TRUE)
# wild            <- ((nee.all.ed.night_time <= (-37)) | (nee.all.ed.night_time>=18))	#3 stdev
wild            <- ((nee.all.ed.night_time <= (-40)) | (nee.all.ed.night_time>=21))	  #should be 16.5 and -34
nee.all.ed.night_time[wild] <- NA
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#                 Create Flags for gee                                                     #
#------------------------------------------------------------------------------------------#
flag.gee <- rep(NA,length(gee.dummy))
flag.gee[(is.finite(gee.dummy))|(TOA==0)|(fit.par.out==0)] <- 0
flag.gee[(is.na(gee.dummy))&(day_time==1)] <- 1
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#            vector of seasons to have gee modeled                                         #
#------------------------------------------------------------------------------------------#
#season_value      = syear
#season_value[dry] = syear[dry] + 0.5

#Temporary fix to allow end of 2005 and 2011 to be processed
#season_value[season_value==2012&s67$year==2011] = 2011.5       
#season_value[season_value==2006&s67$year==2005] = 2005.5      
#R[is.na(R) & season_value==2011.5] = mean(R[season_value==2011.5],na.rm=T)

#seasons = c(2002:0.5:2017.5)
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#------------- Loop over seasons to fit in gee with light curve ---------------------------#
#------------------------------------------------------------------------------------------#
print("Fitting GEE Light Response Curves")
if (! file.exists("figures"           )) dir.create("figures")
if (! file.exists("figures/par_curves")) dir.create("figures/par_curves")

a2.mean  <- rep(NA,length(gee.dummy))
a3.mean  <- rep(NA,length(gee.dummy))
a2.sd    <- rep(NA,length(gee.dummy))
a3.sd    <- rep(NA,length(gee.dummy)) 
gee.fill <- rep(NA,length(gee.dummy))

for (j in 1:length(seasons)){
  #index = day_time & season_value==seasons[j] & is.finite(nee-R)
  flag.good <- 0  # flag for when things don't work 
  if ((seasons[j]<201400)|(seasons[j]>201475)) {
    index <- ((TOA>10) & (fit.par.in>100) & (season_value>seasons[j]) & (season_value<seasons[j]+25) & (is.finite(gee.dummy)) &
                (!is.na(gee.dummy)) & (!is.na(fit.par.in)) &(-gee.dummy>-3))
    gee.d <- (-gee.dummy[index])
    if (length(gee.d)>7){
      flag.good <- 1
      par.d     <- fit.par.in[index ]
      
      #     wgts  <- 1/((par.d*0.002+3))
      wgts  <- rep(1,length(par.d))
      #     fit   <- nls(gee.d~(a1+(a2*par.d)/(a3+par.d))
      #            ,weights = wgts
      #            ,start   = list(a1 = 0.5,a2 = -40, a3 = 500))
      plot(par.d,gee.d)
      fit.gee <- nls(gee.d~(0+(a2*par.d)/(a3+par.d))
                     ,weights = wgts
                     ,start   = list(a2 = 30, a3 = 400))
      aa      <- summary(fit.gee)$parameters 
      
      print(seasons[j])
      
      #   print(paste("intercept = ",aa[1]))
      #---------------------------------------------------------------------------------------#
      #------------------- Generate plot within loop for this season_value -------------------#
      #---------------------------------------------------------------------------------------#
      if (plotting){
        png(paste("figures/par_curves/",seasons[j],".par.curve.png",sep=""),
            width = 1000,height = 700, pointsize = 14)
        plot(par.d,gee.d 
             ,main = seasons[j]
             ,ylim = c(-50, 10)
             ,xlim = c(  0,2000) )
        abline(h=0,lwd=2)
        abline(v=0)
        points(par.d[!is.na(gee.d)],predict(fit.gee),col="red",pch=20,cex=0.5)
        dev.off()
      }
      #---------------------------------------------------------------------------------------#
      #------------------------ Fill in Missing Daytime gee ----------------------------------#
      #---------------------------------------------------------------------------------------#
      fill.index = ((season_value>seasons[j]) & (season_value<seasons[j]+25)) 
      # gee.fill[fill.index] <- ((aa["a2",1]*par.fill[fill.index])
      #                          /(aa["a3",1]+par.fill[fill.index]))
      gee.fill[fill.index] <- ((aa["a2",1]*par.fill[fill.index])
                               /(aa["a3",1]+par.fill[fill.index]))
      
      if (flag.good==0) {gee.fill[fill.index] <- NA}
      fill.index <- ((TOA==0) & (season_value==seasons[j])) #& (is.na(gee))
      gee.fill[fill.index] <- 0 
      
      a2.mean [season_value==seasons[j]] <- aa["a2",1]
      a3.mean [season_value==seasons[j]] <- aa["a3",1]
      a2.sd   [season_value==seasons[j]] <- aa["a2",2]
      a3.sd   [season_value==seasons[j]] <- aa["a3",2]
      
      #   a2.mean[!day_time & season_value==seasons[j]] = 0 
      #   a3.mean[!day_time & season_value==seasons[j]] = 0
      #   a2.sd  [!day_time & season_value==seasons[j]] = 0 
      #   a3.sd  [!day_time & season_value==seasons[j]] = 0
      #---------------------------------------------------------------------------------------#
      index <- ((season_value>seasons[j]) & (season_value<seasons[j]+25))
      plot(ed1.hr[index,2],nee.turb[index],type="l",col="red")
      points(ed1.hr[index,2],par.fill[index]/10,type="l",col="blue")
      points(ed1.hr[index,2],ed1.hr[index,"fco2"],type="l",col="cyan")
      points(ed1.hr[index,2],ed1.hr[index,"storage.wt"],type="l",col="black")
      points(ed1.hr[index,2],nee.turb[index],type="l",col="red")
      
    }
  }  #if to skip 2012 - 2014
}
# ------------------------------------------------------------------------------------------#

# ------------------------------------------------------------------------------------------# added June 2020
# don't use outlandish values to fit
wild <- ((gee.dummy >= 10) | (gee.dummy <= (-50)))		# 3 stdev   before 20 and -46
gee.dummy[wild] <- NA

# ------------------------------------------------------------------------------------------#
gee             <- gee.dummy
gee[(gee>5)&(TOA==0)]  <- NA
gee[is.na(gee)] <- (-gee.fill[is.na(gee)])
dummy           <- fill.interpol( gee);            dummy <- fill.interpol( dummy)
gee[is.na(gee)] <- dummy[is.na(gee)]
gee[(gee>5)&(TOA==0)]  <- NA
# gee             <- fill.daycycle(gee,MM,HRMI)
gee[!flux.times] <- NA

nee.fill  <- nee.turb
dummy     <- gee + R.eco;                          nee.fill[is.na(nee.turb)] <- dummy[is.na(nee.turb)]
nee.fill  <- fill.daycycle(nee.fill,MM,HRMI)
# season_value[s67$when >= chron("12/16/11")] = 2012
# season_value[s67$when >= chron("12/16/05") & s67$year==2005] = 2006
#==========================================================================================#


#==========================================================================================#
#       Create Flags for nee                                                               #
#==========================================================================================#
flag.nee                       <- rep(NA,length(nee))
flag.nee[is.finite(nee.turb)]  <- 0
flag.nee[flag.R  ==1 & !day_time ]  <- 1
flag.nee[flag.gee==1]          <- 2
#==========================================================================================#


#..........................................................................................#   
#..........................................................................................#   
#   Respiration by light interception as previous 2001-2006 was calculated Hutyra et al.
#..........................................................................................#   
#..........................................................................................#   
#   daybreak   <- sort(daybreak)
#   numbreaks  <- length(daybreak)
#   breaks.gee <- daybreak
#   gee.light  <- rep(NA,nrow(nee)) defined in L269
#   lba.bkpt   <- NULL
#   l.g.fit daytime flag now day_time;    l.r.fitnightime flag, now night_time
#   days.all.ed<-ed1.nee[,"JDstart(GMT)"] or GMT.test or jdstart.gmt
# = lba.bkpt:  nls coefs for each breakpoint interval except the last--light curve information
#filter by u*
lustar      <- ((ed1.hr[,"ustar"] < ustarthresh)  & (is.finite(ed1.hr[,"ustar"]))) 
#daybreak is the same variable as season
#daybreak   <- gmt.vec[,1]*1000 + (gmt.vec[,2]);      daybreak <- sort(unique(daybreak))
daybreak    <- YYYY*1000 + floor(JD);          daybreak <- sort(unique(daybreak))
numbreaks   <- length(daybreak)
#days.all.ed <- gmt.vec[,1]*1000 + floor(JD);          #GMT.test
days.all.ed <- YYYY*1000 + floor(JD);          #GMT.test
#gee.dummy  <- nee.turb - R
#nee.night_time  <- nee.turb
#gee.dummy[TOA==0] <- NA         # gee.dummy[is.na(night_time)]   <- NA		# no low u* periods and no nights
#nee.night_time[TOA>0]  <- NA	        # no low u* periods and no days(?)
gee.light                              <- nee.turb-R
gee.light[(gee.light>=5)&(TOA==0)]     <- NA
#gee.light[(is.na(gee.light))&(TOA==0)]<- 0
gee.light[(fit.par.out==0)]            <- 0
gee.light[(gee.light>=3)&(TOA>=0)]     <- NA
gee.light[gee.light==0]                <- NA

nee.night_time <- nee.raw

nee.night_time[(TOA==0)|(fit.par.out==0)] <- NA
# don't use outlandish values to fit
# wild <- ((gee.light > 20) | (gee.light <=(-46)))		# 3 stdev
wild <- ((gee.light > 10) | (gee.light <=(-50)))		  # 3 stdev
gee.light[wild] <- NA
# wild            <- ((nee.night_time<(-37)) | (nee.night_time>18))	#3 stdev
wild <- ((nee.night_time<(-50)) | (nee.night_time>35))	#3 stdev
nee.night_time[wild] <- NA

lba.bkpt    <- NULL
gee.tmp     <- rep(NA,length(gee))
R.light.tmp <- rep(NA,length(gee))

for(i in seq(4, numbreaks-3, by = 1)) {
  good <- ((days.all.ed >= daybreak[i]-2) & (days.all.ed <  daybreak[i]+2) &     # pick chunk of data
             (!is.na(gee.light)) & (day_time==1) & (!is.na(day_time)) & (!is.na(par.fill)))
  # if ((!is.null(length(gee.dummy[good]))) & ((length(gee.dummy[good]))>0)) {  #nrc added 07/17/09
  if ((length(gee.light[good])) >= 10) {  #nrc added 07/17/09
    good <- (days.all.ed >= daybreak[i]-2) & (days.all.ed <  daybreak[i]+2)
    print("i");         print(i)
    gee.light.good   <- gee.light[good];
    par.fill.good    <- par.fill[good];
    day_time.good         <- day_time[good];
    tasp.fill.good   <- tasp.fill[good];
    nee.all.ed.night_time <- nee.night_time[good];
    gum  <- ggfit(gee.light.good, par.fill.good, day_time.good, tasp.fill.good )
    
    gum2 <- ggfit(nee.all.ed.night_time, par.fill.good, day_time.good, tasp.fill.good )
    
    gee.tmp[good]     <- as.vector(gum[[1]])
    R.light.tmp[good] <- as.vector(gum2[[3]])
    lba.bkpt          <- rbind(lba.bkpt,c(daybreak[i],daybreak[i+1],as.vector(gum2[[2]])) )
  }
}

#.....................................................................................
#check if there are still missing GEE values, particularly the last value is stuborn
#for the time being, let's filled by using the day_time after or the day_time before 
#let's filled by using the day_time after at the same time
#.....................................................................................
if (length(gee.tmp[!is.nan(gee.tmp)])>0){
  pick <- is.na(gee.tmp); 
  if (sum(is.na(gee.tmp))>0){
    for(n in 1:7) {
      pick      <- is.na(gee.tmp)
      dum       <- (length(gee.tmp))-(n*24)
      dum1      <- c((rep(NA, (n*24))),gee.tmp[1:dum])
      gee.tmp[pick] <- dum1[pick]
      pick      <- is.na(gee.tmp)
      dum1      <- c(gee.tmp[(n*24):dum],(rep(NA, (n*24)))) 
      gee.tmp[pick] <- dum1[pick]
    }
  }
}

if (length(R.light.tmp[!is.nan(R.light.tmp)])>0){
  pick <- is.na(R.light.tmp); 
  if (sum(is.na(R.light.tmp))>0){
    for(n in 1:7) {
      pick      <- is.na(R.light.tmp)
      dum       <- (length(R.light.tmp))-(n*24)
      dum1      <- c((rep(NA, (n*24))),R.light.tmp[1:dum])
      R.light.tmp[pick] <- dum1[pick]
      pick      <- is.na(R.light.tmp)
      dum1      <- c(R.light.tmp[(n*24):dum],(rep(NA, (n*24)))) 
      R.light.tmp[pick] <- dum1[pick]
    }
  }
}
#........................................................................# added 2020
# don't use outlandish values to fit
wild <- ((gee.tmp >= 10) | (gee.tmp <= (-50)))		# 3 stdev   before 20 and -46
gee.tmp[wild] <- NA

gee.light[is.na(gee.light)] <- gee.tmp[is.na(gee.light)]
gee.light[(TOA==0)|(fit.par.out==0)] <- 0
gee.light[!flux.times] <- NA

R.light[is.na(R.light)] <- R.light.tmp[is.na(R.light)]
R.light[!flux.times] <- NA
#........................................................................#
# Tiding up by removing non-significant values
#........................................................................#
#if(sum(is.na(gee))>0)stop("NAs left in gee")
if (!is.null(lba.bkpt)){
  dimnames(lba.bkpt) <- list(NULL,c("JDstart","JDend","a1-r","a2-par0coef","a3-halfsat","a1.p-val", 
                                    "a2.p-val", "a3.p-val"))
  
  #eliminate the non-significant values
  for(i in 1:nrow(lba.bkpt)){
    bad <- (lba.bkpt[i,c("a1.p-val","a2.p-val", "a3.p-val")]>.05)
    lba.bkpt[i,c("a1.p-val","a2.p-val", "a3.p-val")][bad]  <- NA
  }
}
#........................................................................#
# Fill NEE 
#........................................................................#
nee.synthetic <- R+gee.light
nee.light     <- nee.turb

# # fill in times with low u*/wind from bad direction with synthetic nee
# nee.light[!lustar]      <- nee.synthetic[!lustar]
# # fill in remaining NA nee with synthetic nee
# l.missingNEE            <- is.na(nee.light)
# nee.light[l.missingNEE] <- nee.synthetic[l.missingNEE]
# # Also, fill in outlandish nee values with synthetic (only a few)
# wild                    <- ((abs(nee.light)>35)&(!is.na(nee.synthetic))&(is.finite(nee.synthetic))) #~3 stdev
# nee.light[wild]         <- nee.synthetic[wild]
# l.missingNEE[wild]      <- TRUE
nee.light[is.na(nee.turb)] <- nee.synthetic[is.na(nee.turb)]
nee.light  <- fill.daycycle(nee.light,MM,HRMI)

#........................................................................#

#test....................................................................#
# index = (season>seasons[j]) & (season<seasons[j]+25)
#index = (season>201800) & (season<201810)
#plot(nee.turb[index],type="l",col="red")
#points(par1dn[index]/10,type="l",col="blue")
##points(ed1.hr[index,"fco2"],type="l",col="cyan")
##points(ed1.hr[index,"storage.wt"],type="l",col="black")
##points(nee.turb[index],type="l",col="red")
#points(gee[index],type="l",col="magenta")
#points(R[index],type="l",col="dark green")
#points(gee.light[index],type="l",col="blue")
#........................................................................#


#........................................................................#
#lba.r.bkpt<-rbind(lba.r.bkpt,c(daybreak[i],daybreak[i+1],mean(R[good],trim=.05) ) )
lba.r.bkpt <- cbind(day_time.vec,day_time.vec+1,R.runavg)
tt.bkpt    <- (lba.bkpt[,1]+lba.bkpt[,2])/2
#113<-is.finite(lba.bkpt[, "a1-r"])	                # nrc commented	07/19/09
#114<-is.finite(lba.r.bkpt[, "Rmean"])              # nrc commented  07/19/09
good.bkpt   <- is.finite(lba.bkpt[, "a1-r"]) 	      # nrc and change 113=good.bkpt
#good.r.bkpt <- is.finite(lba.r.bkpt[, "Rmean"])	  # nrc and change 114=good.r.bkpt 
good.r.bkpt <- is.finite(R.runavg)

points(R.runavg[index],type="l",col="magenta")

if (length(good.bkpt[!is.nan(good.bkpt)])>0){
  uu3 <- lowess(tt.bkpt[good.bkpt], lba.bkpt[good.bkpt, "a1-r"], f = 90/diff(range(tt.bkpt))) 
  uu4 <- lowess((lba.r.bkpt[good.r.bkpt,1]+lba.r.bkpt[good.r.bkpt,2])/2, lba.r.bkpt[good.r.bkpt, 3], 
                f = 90/diff(range(tt.bkpt))) 
}           
##use Savitsky-Golay here to preserve sums ?
#dum<-APPROX(fill.ta.bkpt[ll3],lba.bkpt[ll3,"a1-r"],xout=5+seq(ed1.nee[1,"JD"],ed1.nee[nrow(ed1.nee),"JD"],10)) 
#commented nrc
dummy <- seq(5,length(daybreak),by = 10)	             # added nrc 07/18/09
xout  <- (daybreak[dummy])             	               # moify nrc 06/18/18
dum   <- approx.lba(tt.bkpt[good.bkpt],lba.bkpt[good.bkpt,"a1-r"],xout)	     # added nrc 07/18/09 
print("pass dum approx")

savgol.tdr <- (dum$y[!is.na(dum$y)])
R.lt       <- cbind(dum$x[!is.na(dum$y)],savgol.tdr)
#R.light    <- approx.lba(uu3$x,uu3$y,xout=day_time.vec)$y
print("finish R.light") 

points(R.light[index],type="l",col="orange")
#points(R.light[index],type="l",col="cyan")
#........................................................................#