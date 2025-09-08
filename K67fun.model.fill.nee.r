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
fit.par.diff <- par.fill                # s67$par.diff * 4.6
fit.par.in   <- par.fill
ustar        <- ed1.hr[,"ustar"];       ustar        <- unname(ustar);
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
# Useful time vectors 
#------------------------------------------------------------------------------------------#
gmt.vec   <- year.k67(ed1.hr)     # Function gets the time series values for year and day
JD        <- floor(gmt.vec[,"gmt"])
Y         <- floor(gmt.vec[,"yr"])
ed1.date  <- as.Date(JD,format = "%Y %j",origin=paste(gmt.vec[,"yr"],1))
month.num <- as.numeric(format(ed1.date,"%m"));    month.num <- round(month.num)
day.num   <- as.numeric(format(ed1.date,"%d"));    day.num   <- round(day.num)
HR        <- (ed1.hr[,"jdstart.gmt"] - floor(ed1.hr[,"jdstart.gmt"]))*24
HRMI      <- round(HR,digit = 2);                  HRMI <- unname(HRMI)
HR        <- floor(HRMI);                          HR   <- unname(HR)
MI        <- rep(NA,length(HR));                   
MI[(HRMI-HR)==.5] <- 30;                           MI[(HRMI-HR)==0] <- 0;
dateloc   <- chron(dates=paste( month.num, day.num, Y,sep="/"),times=paste( HR, MI, 0,sep=":"))
day.vec   <- gmt.vec[,1]*1000 + JD

tasp.fill <- fill.daycycle(ed1.hr[,"tasp"],month.num,HR); tasp.fill <- unname(tasp.fill)
So        <- solar.rad(JD,HRMI-utm,lat,lon)

day    <- rep(NA, length(So));                     day[So>0]    <- 1
# for night-time remove the 2 hours before and after sunrise and sunset
dummy0 <- rep(0, length(So));                      dummy0[So==0] <- 1
dummy1 <- c( matrix(c(dummy0[3:length(So)],dummy0[1:2]), nrow=1, byrow=TRUE) )
dummy2 <- c(dummy0[1:2],dummy0[1:(length(So)-2)])
night  <- dummy0*dummy1*dummy2;                    night[night==0] <- NA
# remove the 2 ho
#months    = (s67$year-2001)*12 + s67$month        # ranked month   ##month.num
#syear     = numyears(s67$when + 16)               # used for seasons. replace to get every 3 months
#dry       = s67$month*100+s67$day > 715 & s67$month*100+s67$day <= 1215



# # Define l.g.fit as daytime, based on composite year
# l.par.mean <- (par.mean >= parthresh)
# l.g.fit <- rep(NA,nrow(ed1.hr))
# for(ii in 1:nrow(ed1.hr) ) {
#   # true if daytime
#   l.g.fit[ii] <- l.par.mean[dd[ii],c.hr.2[ii]]
# }
l.g.fit <- (So>parthresh)

# # Define l.r.fit as nighttime, based on composite year
# l.par.mean <- (par.mean<parthresh)
# l.r.fit    <- rep(NA,nrow(ed1.hr))
# for(ii in 1:nrow(ed1.hr) ) {
#   # true if nighttime
#   l.r.fit[ii] <- (l.par.mean[dd[ii],c.hr.2[ii]])
# }
l.r.fit <- (So==0)
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#..........................................................................................#
# Storage is filled: "If there is a 5+ day gap in the storage measurement, identify it as l.storage.gap.  
# NEE in these periods will be calculated as FCO2 + mean stg for the hour (determined 
# from previous yrs)
#..........................................................................................#
stg.filled <- storage.fill

# Adjust filled storage to have zero mean in 5-day intervals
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

nee.all.ed  <- ed1.hr[, "fco2"] + stg.filled

nee.raw           <- stg.filled+fco2.umol;     nee.raw <- unname(nee.raw);
nee.raw[(nee.raw<=-50)|(nee.raw>=50)] <- NA
nee.turb          <- nee.raw
nee.turb[!lustar] <- NA

nee.select            <- nee.raw
nee.select[(!lustar)|(! respiration.all.ed)] <- NA  # put NA for low u* or light
l.rfliers             <- ((nee.select>=20) | (nee.select <= (-3)) & (!is.na(nee.select)))
# l.rfliers             <- (((nee.select <= (-3)) & (!is.na(nee.select)))
## check previously unremoved fliers (>3 stdev from the mean)
nee.select[l.rfliers] <- NA
# nee.turb[nee.turb >= nighttime.treshold]  <- NA
#..........................................................................................#

#..........................................................................................#   
#..........................................................................................#   
seasons <- seq(min(years)*100,(max(years)+1)*100,by = 25)
season  <- gmt.vec[,1]*100 + floor((JD*100/365))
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
ngood[dateloc>chron("01/01/02")] <- ngood[dateloc>chron("01/01/02")] + 5000

#-----------------------------------------------------------------------------------#
#     Create the running average 
#-----------------------------------------------------------------------------------#
flux.times = ((dateloc >= chron("01/01/02") & dateloc <  chron("01/19/06"))
               |(dateloc >= chron("07/29/08") & dateloc <  chron("08/13/13"))  
               |(dateloc >= chron("01/01/15") & dateloc <  chron("01/01/20")))
# 08/13/13   12/21/12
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
#      Gap Fill R with Running Average
#------------------------------------------------------------------------------------------#
R           <- nee.select
R[(So>0)|(fit.par.out>0)]     <- NA
R[is.na(R)] <- R.runavg[is.na(R)]
#==========================================================================================#
   
   
#------------------------------------------------------------------------------------------#
#    GEE                                                                                   #
#------------------------------------------------------------------------------------------#   
gee.dummy        <- nee.all.ed - R
nee.all.ed.night <- nee.all.ed
gee.dummy[(!lustar) | (!l.g.fit)]        <- NA		# no low u* periods and no nights
nee.all.ed.night[(!lustar) | (!l.g.fit)] <- NA		# no low u* periods and no nights

# don't use outlandish values to fit
wild            <- ((gee.dummy > 20) | (gee.dummy <= (-46)))		# 3 stdev
gee.dummy[wild] <- NA
wild            <- ((nee.all.ed.night <= (-37)) | (nee.all.ed.night>=18))	#3 stdev
nee.all.ed.night[wild] <- NA
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#                 Create Flags for gee                                                     #
#------------------------------------------------------------------------------------------#
flag.gee <- rep(NA,length(gee.dummy))
flag.gee[(is.finite(gee.dummy)) | (So==0) | (fit.par.out==0)] <- 0
flag.gee[(is.na(gee.dummy)) & (day==1)] <- 1
#------------------------------------------------------------------------------------------#
#            vector of seasons to have gee modeled                                         #
#------------------------------------------------------------------------------------------#
#season      = syear
#season[dry] = syear[dry] + 0.5

#Temporary fix to allow end of 2005 and 2011 to be processed
#season[season==2012&s67$year==2011] = 2011.5       
#season[season==2006&s67$year==2005] = 2005.5      
#R[is.na(R) & season==2011.5] = mean(R[season==2011.5],na.rm=T)

#seasons = c(2002:0.5:2017.5)
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#------------- Loop over seasons to fit in gee with light curve ---------------------------#
#------------------------------------------------------------------------------------------#
print("Fitting GEE Light Response Curves")
if (! file.exists("figures"           )) dir.create("figures")
if (! file.exists("figures/par_curves")) dir.create("figures/par_curves")

a2.mean <- rep(NA,length(gee.dummy))
a3.mean <- rep(NA,length(gee.dummy))
a2.sd   <- rep(NA,length(gee.dummy))
a3.sd   <- rep(NA,length(gee.dummy))
gee.fill <- rep(NA,length(gee.dummy))

for (j in 1:length(seasons)){
   #index = day & season==seasons[j] & is.finite(nee-R)
  flag.good <- 0  # flag for when things don't work
   if ((seasons[j]<201275)|(seasons[j]>201475)) {
    index = ((So>10) & (season>seasons[j]) & (season<seasons[j]+25) & (is.finite(gee.dummy)) &
              (!is.na(gee.dummy)) & (!is.na(fit.par.in)) & (fit.par.in>100))
    gee.d = -gee.dummy[index]
    if (length(gee.d)>5){
      flag.good <-1
      par.d = fit.par.in[index ]
 
#     wgts  = 1/((par.d*0.002+3))
      wgts  = rep(1,length(par.d))
#     fit   = nls(gee.d~(a1+(a2*par.d)/(a3+par.d))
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
    #------------------- Generate plot within loop for this season -------------------------#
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
      fill.index = ((season>seasons[j]) & (season<seasons[j]+25)) 
#     gee[fill.index] = (aa[1]
#                    + (aa[2]*fit.par.in[fill.index])
#                    /(aa[3]+fit.par.in[fill.index]))
      gee.fill[fill.index]         <- ((aa["a2",1]*par.fill[fill.index])
                    /(aa["a3",1]+par.fill[fill.index]))
    
      if (flag.good==0) {gee.fill[fill.index] <- NA}
      fill.index <- (So==0) & (season==seasons[j]) #& (is.na(gee))
      gee.fill[fill.index] <- 0 

      a2.mean [season==seasons[j]] <- aa["a2",1]
      a3.mean [season==seasons[j]] <- aa["a3",1]
      a2.sd   [season==seasons[j]] <- aa["a2",2]
      a3.sd   [season==seasons[j]] <- aa["a3",2]

 #   a2.mean[!day & season==seasons[j]] = 0 
 #   a3.mean[!day & season==seasons[j]] = 0
 #   a2.sd  [!day & season==seasons[j]] = 0 
 #   a3.sd  [!day & season==seasons[j]] = 0
   #---------------------------------------------------------------------------------------#
      index = (season>seasons[j]) & (season<seasons[j]+25)
      plot(nee.turb[index],type="l",col="red")
      points(par1dn[index]/10,type="l",col="blue")
      points(ed1.hr[index,"fco2"],type="l",col="cyan")
      points(ed1.hr[index,"storage.wt"],type="l",col="black")
      points(nee.turb[index],type="l",col="red")
    
    }
  }  #if to skip 2012 - 2014
}

#------------------------------------------------------------------------------------------#
gee             <- gee.dummy
gee[is.na(gee)] <- -gee.fill[is.na(gee)]
dummy <- fill.interpol( gee);                       dummy <- fill.interpol( dummy)
gee[is.na(gee)] <- dummy[is.na(gee)]
nee.fill <- gee + R
# season[s67$when >= chron("12/16/11")] = 2012
# season[s67$when >= chron("12/16/05") & s67$year==2005] = 2006
#==========================================================================================#


#==========================================================================================#
#       Create Flags for nee                                                               #
#==========================================================================================#
flag.nee                       <- rep(NA,length(nee))
flag.nee[is.finite(nee.turb)]  <- 0
flag.nee[flag.R  ==1 & !day ]  <- 1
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
#   l.g.fit daytime flag now day;    l.r.fitnightime flag, now night
#   days.all.ed<-ed1.nee[,"JDstart(GMT)"] or GMT.test or jdstart.gmt
# = lba.bkpt:  nls coefs for each breakpoint interval except the last--light curve information
#filter by u*
lustar      <- (ed1.hr[,"ustar"] < ustarthresh)  & (is.finite(ed1.hr[,"ustar"])) 
#daybreak is the same variable as season
#daybreak   <- gmt.vec[,1]*1000 + (gmt.vec[,2]);      daybreak <- sort(unique(daybreak))
daybreak    <- gmt.vec[,1]*1000 + floor(JD);          daybreak <- sort(unique(daybreak))
numbreaks   <- length(daybreak)
days.all.ed <- gmt.vec[,1]*1000 + floor(JD);          #GMT.test
#gee.dummy  <- nee.turb - R
#nee.night  <- nee.turb
#gee.dummy[So==0] <- NA         # gee.dummy[is.na(night)]   <- NA		# no low u* periods and no nights
#nee.night[So>0]  <- NA	        # no low u* periods and no days(?)
gee.light                             <- nee.turb - R
gee.light[(gee.light>10)&(So==0)]     <- NA
#gee.light[(is.na(gee.light))&(So==0)] <- 0
gee.light[(fit.par.out==0)]           <- 0
gee.light[(gee.light>5)&(So>0)]       <- NA
gee.light[gee.light==0]               <- NA

nee.night         <- nee.raw

nee.night[(So==0)|(fit.par.out ==0)]  <- NA
# don't use outlandish values to fit
wild            <- (gee.light > 20) | (gee.light <(-46))		# 3 stdev
gee.light[wild] <- NA
wild            <- (nee.night<(-37)) | (nee.night>18)	#3 stdev
nee.night[wild] <- NA

lba.bkpt    <- NULL
gee.tmp     <- rep(NA,length(gee))
R.light.tmp <- rep(NA,length(gee))

for(i in seq(4, numbreaks-3, by = 1)) {
  good <- (days.all.ed >= daybreak[i]-2) & (days.all.ed <  daybreak[i]+2) &     # pick chunk of data
    (!is.na(gee.light)) & (day==1) & (!is.na(day)) & (!is.na(par.fill))
    # if ((!is.null(length(gee.dummy[good]))) & ((length(gee.dummy[good]))>0)) {  #nrc added 07/17/09
  if ((length(gee.light[good])) >= 5) {  #nrc added 07/17/09
    good <- (days.all.ed >= daybreak[i]-2) & (days.all.ed <  daybreak[i]+2)
    print("i");         print(i)
    gee.light.good   <- gee.light[good];
    par.fill.good    <- par.fill[good];
    day.good         <- day[good];		
    tasp.fill.good   <- tasp.fill[good];
    nee.all.ed.night <- nee.night[good];
    gum  <- ggfit(gee.light.good, par.fill.good, day.good, tasp.fill.good )

    gum2 <- ggfit(nee.all.ed.night, par.fill.good, day.good, tasp.fill.good )

    gee.tmp[good]     <- as.vector(gum[[1]])
    R.light.tmp[good] <- as.vector(gum2[[3]])
    lba.bkpt          <- rbind(lba.bkpt,c(daybreak[i],daybreak[i+1],as.vector(gum2[[2]])) )
    }
}

#.....................................................................................
#check if there are still missing GEE values, particularly the last value is stuborn
#for the time being, let's filled by using the day after or the day before 
#let's filled by using the day after at the same time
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
#........................................................................#

gee.light[is.na(gee.light)] <- gee.tmp[is.na(gee.light)]
gee.light[(So==0)|(fit.par.out==0)] <- 0

R.light[is.na(R.light)] <- R.light.tmp[is.na(R.light)]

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

# fill in times with low u*/wind from bad direction with synthetic nee
nee.light[!lustar]      <- nee.synthetic[!lustar]
# fill in remaining NA nee with synthetic nee
l.missingNEE             <- is.na(nee.light)
nee.light[l.missingNEE]  <- nee.synthetic[l.missingNEE]
# Also, fill in outlandish nee values with synthetic (only a few)
wild               <- (abs(nee.light)>35)&(!is.na(nee.synthetic))&(is.finite(nee.synthetic)) #~3 stdev
nee.light[wild]    <- nee.synthetic[wild]
l.missingNEE[wild] <- TRUE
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
lba.r.bkpt <- cbind(day.vec,day.vec+1,R.runavg)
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
#R.light    <- approx.lba(uu3$x,uu3$y,xout=day.vec)$y
print("finish R.light") 

points(R.light[index],type="l",col="orange")
#points(R.light[index],type="l",col="cyan")
#........................................................................#