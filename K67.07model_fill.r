
#==========================================================================================#
#           Set up                                                                         #
#==========================================================================================#
#------------------------------------------------------------------------------------------#
plotting      = TRUE 
make.monthly  = TRUE
make.public   = TRUE
#------------- Load functions -------------------------------------------------------------#
srcdir  = "/home/ncoupe/tapajos/R.codes/utilities/"       # Script directory
#------------------------------------------------------------------------------------------#
library(chron)
source(paste(srcdir,"timeutils.r"     ,sep="/"))
#==========================================================================================#

##-------------------------- Convert W/m^2 to umol/m^2/s -----------------------------------#
#fit.par.in   = s67$par.in   * 4.6
#fit.par.out  = s67$par.out  * 4.6
#fit.par.beam = s67$par.beam * 4.6
#fit.par.diff = s67$par.diff * 4.6
##------------------------------------------------------------------------------------------#

#==========================================================================================#
# Useful time vectors 
#==========================================================================================#
day       = s67$daytime
night     = s67$nighttime
months    = (s67$year-2001)*12 + s67$month      # ranked month
syear     = numyears(s67$when + 16)
dry       = s67$month*100+s67$day > 715 & s67$month*100+s67$day <= 1215
#==========================================================================================#


#==========================================================================================#

#==========================================================================================#
#     Convert CO2 fluxes from ppm to umol
#==========================================================================================#
ppm2umol = ((s67$atm.prss - s67$atm.prss * s67$atm.shv)/
            (8.314 * (s67$atm.tmp)))
fco2.umol     = s67$fco2       # * ppm2umol
storco2.umol  = s67$storco2    # * ppm2umol
storco2.umol[s67$gfflg.storco2==2] = NA
fco2.umol[!is.finite(fco2.umol)] = NA
#==========================================================================================#





#==========================================================================================#
#     NEE: use raw fco2 + filled canopy storage                                            #
#==========================================================================================#
NEE                                       = fco2.umol+storco2.umol
NEE.raw                                   = NEE
NEE[s67$ustar < 0.22 & s67$year < 2007]   = NA
NEE[s67$ustar < 0.22 & s67$year > 2007]   = NA
NEE.turb                                  = NEE
#==========================================================================================#






#==========================================================================================#
#                   R: use nighttime NEE                                                   #
#==========================================================================================#
R                  = NEE
R[s67$daytime]     = NA
R.raw              = R
R.index            = is.finite(R)

   #---------------------------------------------------------------------------------------#
   #    Create flags for R                                                                 #
   #---------------------------------------------------------------------------------------#
   flag.R             = rep(NA,length(R))
   flag.R[ R.index]   = 0
   flag.R[!R.index]   = 1
   #---------------------------------------------------------------------------------------#
   #         Create index "ngood" describing how many good hourly values of R              #
   #           have been measured before the current hour                                  #
   #---------------------------------------------------------------------------------------#
   ngood          = rep(NA,length(R))
   ngood[R.index] = 1:length(ngood[R.index]) - 1
   ngood[1]       = 0

   for (j in 2:length(R)){
      if (is.na(ngood[j])){
         ngood[j] = ngood[j-1]}}
   #---------------------------------------------------------------------------------------#
   #         ensure averaging doesn't happen over blank period                             #
   #---------------------------------------------------------------------------------------#
   ngood[s67$when>chron("01/01/08")] = ngood[s67$when>chron("01/01/08")] + 5000

   #---------------------------------------------------------------------------------------#
   #               Create the running average 
   #---------------------------------------------------------------------------------------#
   nn = 50
   print(paste("   Calculating R running average over",nn,"good nighttime hours..."))

   flux.times = ((s67$when >= chron("01/01/02") & s67$when <  chron("01/19/06"))
                |(s67$when >= chron("07/29/08") & s67$when <  chron("01/01/12")))
   
   R.sparse     = R    [is.finite(R)]      # cut down on computing time by 
   ngood.sparse = ngood[is.finite(R)]      #   leaving NA's out of calculation

   R.runavg = rep(NA,length(R))
   a1.mean  = rep(NA,length(R))
   a1.sd    = rep(NA,length(R))
   for (j in which(flux.times)){
      index       = ( ngood.sparse >= (ngood[j] - nn/2) 
                    & ngood.sparse <  (ngood[j] + nn/2))
      R.runavg[j] = mean(R.sparse[index],na.rm=T)
      a1.mean [j] = mean(R.sparse[index],na.rm=T)
      a1.sd   [j] = sd(  R.sparse[index],na.rm=T)
      }

   #---------------------------------------------------------------------------------------#
   #      Gap Fill R with Running Average
   #---------------------------------------------------------------------------------------#
   R[is.na(R)] = R.runavg[is.na(R)]
#==========================================================================================#



#==========================================================================================#
#           GEE                                                                            #
#==========================================================================================#
GEE = NEE-R
#------------------------------------------------------------------------------------------#
#                 Create Flags for GEE                                                     #
#------------------------------------------------------------------------------------------#
flag.GEE                           = rep(NA,length(GEE))
flag.GEE[is.finite(GEE) | !day]    = 0
flag.GEE[is.na(GEE)     &  day]    = 1
#------------------------------------------------------------------------------------------#
#            vector of seasons to have GEE modeled                                         #
#------------------------------------------------------------------------------------------#
season      = syear
season[dry] = syear[dry] + 0.5

             #Temporary fix to allow end of 2005 and 2011 to be processed
season[season==2012&s67$year==2011] = 2011.5       
season[season==2006&s67$year==2005] = 2005.5      
R[is.na(R) & season==2011.5] = mean(R[season==2011.5],na.rm=T)

seasons = c(2002  ,2002.5 ,2003 ,2003.5
           ,2004  ,2004.5 ,2005 ,2005.5
           , 2006 ,2008.5 ,2009 ,2009.5 
           ,2010  ,2010.5 ,2011 ,2011.5)
#------------------------------------------------------------------------------------------#
#------------- Loop over seasons to fit in GEE with light curve ---------------------------#
#------------------------------------------------------------------------------------------#
print("Fitting GEE Light Response Curves")
if (! file.exists("figures"           )) dir.create("figures")
if (! file.exists("figures/par_curves")) dir.create("figures/par_curves")

a2.mean = rep(NA,length(GEE))
a3.mean = rep(NA,length(GEE))
a2.sd   = rep(NA,length(GEE))
a3.sd   = rep(NA,length(GEE))

for (j in 1:length(seasons)){

   index = day & season==seasons[j] & is.finite(NEE-R)
   gee.d = (NEE-R)   [index ]
   par.d = fit.par.in[index ]
 
   wgts  = 1/((par.d*0.002+3))

#    fit   = nls(gee.d~(a1+(a2*par.d)/(a3+par.d))
#            ,weights = wgts
#            ,start   = list(a1 = 0.5,a2 = -40, a3 = 500))

    fit   = nls(gee.d~(0+(a2*par.d)/(a3+par.d))
            ,weights = wgts
            ,start   = list(a2 = -40, a3 = 500))
   aa    = summary(fit)$parameters 

   print(seasons[j])
#   print(paste("intercept = ",aa[1]))
   #---------------------------------------------------------------------------------------#
   #------------------- Generate plot within loop for this season -------------------------#
   #---------------------------------------------------------------------------------------#
   if (plotting){
      png(paste("figures/par_curves/",seasons[j],".par.curve.png",sep=""),
          width = 1000,height = 700, pointsize = 14)
      plot(par.d,gee.d, 
           ,main = seasons[j]
           ,ylim = c(-50, 10)
           ,xlim = c(  0,2000) )
      abline(h=0,lwd=2)
      abline(v=0)
      points(par.d[!is.na(gee.d)],predict(fit),col="red",pch=20,cex=0.5)
      dev.off()
   }
   #---------------------------------------------------------------------------------------#
   #------------------------ Fill in Missing Daytime GEE ----------------------------------#
   #---------------------------------------------------------------------------------------#
   fill.index = day & season==seasons[j] & is.na(GEE)

# GEE[fill.index] = (aa[1]
#                    + (aa[2]*fit.par.in[fill.index])
#                    /(aa[3]+fit.par.in[fill.index]))
   GEE[fill.index] = (0
                   + (aa["a2",1]*fit.par.in[fill.index])
                    /(aa["a3",1]+fit.par.in[fill.index]))
   fill.index = !day & season==seasons[j] 
   GEE[fill.index] = 0 

   a2.mean [season==seasons[j]] = aa["a2",1]
   a3.mean [season==seasons[j]] = aa["a3",1]
   a2.sd   [season==seasons[j]] = aa["a2",2]
   a3.sd   [season==seasons[j]] = aa["a3",2]

 #   a2.mean[!day & season==seasons[j]] = 0 
 #   a3.mean[!day & season==seasons[j]] = 0
 #   a2.sd  [!day & season==seasons[j]] = 0 
 #   a3.sd  [!day & season==seasons[j]] = 0
   #---------------------------------------------------------------------------------------#
   }

#------------------------------------------------------------------------------------------#
NEE = GEE+R
season[s67$when >= chron("12/16/11")] = 2012
# season[s67$when >= chron("12/16/05") & s67$year==2005] = 2006
#==========================================================================================#


#==========================================================================================#
#       Create Flags for NEE                                                               #
#==========================================================================================#
flag.NEE                       = rep(NA,length(NEE))
flag.NEE[is.finite(NEE.turb)]  = 0
flag.NEE[flag.R  ==1 & !day ]  = 1
flag.NEE[flag.GEE==1]          = 2
#==========================================================================================#


#==========================================================================================#
#    Save variables to the data structure.                                                 #
#==========================================================================================#
s67$nee      = NEE
s67$nee.raw  = NEE.raw
s67$nee.turb = NEE.turb
s67$nep      = -NEE
s67$gpp      = -GEE
s67$reco     = R
#==========================================================================================#



#==========================================================================================#
# Additional Variables
#==========================================================================================#
# fh2o in mmol/m2/s
fh2o.mmol = s67$fh2o # * ppm2umol

et = (fh2o.mmol                # mmol/m2/s
     *3600                     # mmol/m2/hr
     *1e-3                     # mol/mmol
     *18.015*1e-3)             #   kg/m2/hr = mm/hr

# Latent Heat
lambda    = (2501 - (2.3601*(s67$atm.tmp-273.15)))*1e3     # J/kg
LHdry     = et * (1/3600) * lambda                         # J/m2/s = W/m2
#==========================================================================================#




#==========================================================================================#
#   PAR from this site only: fill using only harmonic analysis
#==========================================================================================#
# par.raw = s67$par.in
# miss    = s67$gfflg.par.in!=0
# par.raw[miss] = NA
# 
# harmonic.fit = harmfill(x               = par.raw
#                        ,detrend.method  = "mean"
#                        ,signal.retain   = 0.80
#                        ,conv.threshold  = 0.001
#                        ,minmod          =     5
#                        ,maxmod          =   600
#                        ,maxin           =    50
#                        ,verbose         =     1
#                        ,rmse            =  FALSE)
# 
# hf.guess = harmonic.fit$xfit
# par.raw[miss] = hf.guess[miss]

#==========================================================================================#
#         Reformat Hourly Flux Table
#==========================================================================================#

#--------- Define the interval during which the Licor made reliable measurements-----------#
a.start  = chron("01/01/02")
a.end    = chron("01/18/06")
b.start  = chron("08/08/08")
b.end    = chron("12/31/11")

licor.on = ((s67$when > a.start & s67$when < a.end) 
          | (s67$when > b.start & s67$when < b.end))

#---------------------- Reformat the table ------------------------------------------------#
flux = data.frame(
             when       = s67$when                             # TIMES
            ,month      = s67$month                            #
            ,year       = s67$year                             #
            ,day        = s67$day                              #
            ,hour       = s67$hour                             #
            ,today      = s67$today                            #
            ,tomonth    = s67$tomonth                          #
            ,doy        = s67$doy                              #
            ,cosz       = s67$cosz                             # SUN MODEL
            ,sunhgt     = s67$sunhgt                           #
            ,par.pot    = s67$par.pot     * 4.6                #
            ,nighttime  = s67$nighttime                        #
            ,daytime    = s67$daytime                          #
            ,twilight   = s67$twilight                         #
            ,season                                            #
            ,temp       = s67$atm.tmp - 273.15                 # ATMOSPHERE
            ,prss       = s67$atm.prss                         #
            ,windspd    = s67$atm.vels                         #
            ,winddir    = s67$atm.vdir                         #
            ,tdew       = s67$atm.tdew                         #
            ,pvap       = s67$atm.pvap                         #
            ,vpd        = s67$atm.vpd                          #
            ,tson       = s67$atm.tson                         #
            ,tamb       = s67$atm.tamb                         #
            ,sh         = s67$atm.shv                          #
            ,rh         = s67$atm.rhv                          #
            ,ustar      = s67$ustar                            #
#            ,wsd        = s67$wsd                              #
            ,rain       = s67$rain     * 3600.                 # FLUXES
            ,fh2o       = fh2o.mmol                            # 
            ,fheat      = s67$fheat                            #
            ,et                                                #
            ,H          = s67$fsens                            #
            ,LHdry                                             #
            ,fco2       = s67$fco2                             #
            ,storage    = s67$storco2                          #
            ,co2        = s67$co2                              #
            ,NEE.raw                                           #
            ,NEE.turb                                          #
            ,NEE                                               #
            ,R                                                 #
            ,GEE                                               #
            ,a1.mean
            ,a1.sd
            ,a2.mean
            ,a2.sd
            ,a3.mean
            ,a3.sd
            ,par.in     = s67$par.in      * 4.6                # RADIATION
            ,par.out    = s67$par.out     * 4.6                #
            ,netrad     = s67$rnet                             # 
            ,par.beam   = s67$par.beam    * 4.6                #
            ,par.diff   = s67$par.diff    * 4.6                #
            ,rshort.in  = s67$rshort.in                        #
            ,rshort.out = s67$rshort.out)                      # 
#----------------- Save Filling Flags as a Seperate Table ---------------------------------#
flags =  data.frame(
             when       = s67$when                             # TIMES
            ,month      = s67$month                            #
            ,year       = s67$year                             #
            ,day        = s67$day                              #
            ,today      = s67$today                            #
            ,tomonth    = s67$tomonth                          #
            ,doy        = s67$doy                              #
            ,temp       = s67$gfflg.atm.tmp                    # ATMOSPHERE
            ,prss       = s67$gfflg.atm.prss                   #
            ,windspd    = s67$gfflg.atm.vels                   #
            ,pvap       = s67$gfflg.atm.pvap                   #
            ,tson       = s67$gfflg.atm.tson                   #
            ,tamb       = s67$gfflg.atm.tamb                   #
            ,ustar      = s67$gfflg.ustar                      #
#            ,wsd        = s67$gfflg.wsd                       #
            ,rain       = s67$gfflg.rain                       # FLUXES
            ,fh2o       = s67$gfflg.fh2o                       # 
            ,fheat      = s67$gfflg.fheat                      #
            ,storage    = s67$gfflg.storco2                    #
            ,NEE        = flag.NEE                             #
            ,R          = flag.R                               #
            ,GEE        = flag.GEE                             #
            ,par.in     = s67$gfflg.par.in                     # RADIATION
            ,par.out    = s67$gfflg.par.out                    #
            ,netrad     = s67$gfflg.rnet                       # 
            ,rshort.in  = s67$gfflg.rshort.in)                 #
#------------------------------------------------------------------------------------------#
#   Simplify Flags:      1. Objective Analysis                                             #
#                        2. Harmonic  Analysis                                             #
#                        3. Filled from relationship w/ another measurement                #
#                        4. Misc. (variable-specific)                                      #
#------------------------------------------------------------------------------------------#
flags[flags==-1] = 3
#------------------------------------------------------------------------------------------#

#------------------ Remove Filled Fluxes When Licor Wasn't Working ------------------------#
flux$ustar  [!licor.on]  = NA 
flux$fh2o   [!licor.on]  = NA
flux$H      [!licor.on]  = NA
flux$LHdry  [!licor.on]  = NA
flux$et     [!licor.on]  = NA
flux$fheat  [!licor.on]  = NA
flux$fco2   [!licor.on]  = NA
flux$storage[!licor.on]  = NA
#==========================================================================================#
print("Made Hourly Table")





#==========================================================================================#
#          Create a Monthly data frame 
#==========================================================================================#
if(make.monthly){
monthly = data.frame(
      year         = tapply(flux$year            ,months        ,mean ,na.rm=T)
     ,month        = tapply(flux$month           ,months        ,mean ,na.rm=T)
     ,tomonth      = tapply(flux$tomonth         ,months        ,mean ,na.rm=T)
     ,temp         = tapply(flux$temp            ,months        ,mean ,na.rm=T)
     ,temp.day     = tapply(flux$temp [day]      ,months[day]   ,mean ,na.rm=T)
     ,temp.night   = tapply(flux$temp [night]    ,months[night] ,mean ,na.rm=T)
     ,prss         = tapply(flux$prss            ,months        ,mean ,na.rm=T)
     ,sh           = tapply(flux$sh              ,months        ,mean ,na.rm=T)
     ,rh           = tapply(flux$rh              ,months        ,mean ,na.rm=T)
     ,vpd          = tapply(flux$vpd             ,months        ,mean ,na.rm=T)
     ,ustar        = tapply(flux$ustar           ,months        ,mean ,na.rm=T)
#    ,wsd          = tapply(flux$wsd             ,months        ,mean ,na.rm=T)
     ,rain         = tapply(flux$rain            ,months        ,sum  ,na.rm=T)
     ,fh2o         = tapply(flux$fh2o            ,months        ,mean ,na.rm=T)
     ,et           = tapply(flux$et              ,months        ,sum  ,na.rm=T)
     ,fheat        = tapply(flux$fheat           ,months        ,mean ,na.rm=T)
     ,H            = tapply(flux$H               ,months        ,mean ,na.rm=T)
     ,fco2         = tapply(flux$fco2            ,months        ,mean ,na.rm=T)
     ,tson         = tapply(flux$tson            ,months        ,mean ,na.rm=T)
     ,par.day      = tapply(flux$par.in  [day]   ,months[day]   ,mean ,na.rm=T)
     ,par.pot.day  = tapply(flux$par.pot [day]   ,months[day]   ,mean ,na.rm=T)
     ,par.beam.day = tapply(flux$par.beam[day]   ,months[day]   ,mean ,na.rm=T)
     ,par.diff.day = tapply(flux$par.diff[day]   ,months[day]   ,mean ,na.rm=T)   
     ,NEE.turb     = apply(
                     tapply(flux$NEE.turb,list(months,flux$hour),mean ,na.rm=T)
                     ,1,mean,na.rm=T)
     ,NEE          = tapply(flux$NEE             ,months        ,mean ,na.rm=T)
     ,R            = tapply(flux$R       [night] ,months[night] ,mean ,na.rm=T)
     ,GEE          = tapply(flux$GEE     [day]   ,months[day]   ,mean ,na.rm=T)
     ,GEE.turb     = apply(
                     tapply(flux$NEE.turb[day]-flux$R[day],
                           list(months[day],flux$hour[day]),mean ,na.rm=T)
                     ,1,mean,na.rm=T)
     ,Pc.raw       = tapply(-(flux$NEE.turb[flux$par.in>725&flux$par.in<875]
                             -flux$R[flux$par.in>725&flux$par.in<875])
                           ,months[flux$par.in>725&flux$par.in<875]
                           ,mean ,na.rm=T))

monthly$GEE[monthly$tomonth > chron("12/01/05")
           &monthly$tomonth < chron("08/01/08")] = NA
monthly$Pc [monthly$tomonth > chron("12/01/05")
           &monthly$tomonth < chron("08/01/08")] = NA
monthly$et [monthly$tomonth > chron("12/01/05")
           &monthly$tomonth < chron("08/01/08")] = NA

print("Made Monthly Table")

} else {
monthly = NULL
   print("Skip Monthly")
}
#==========================================================================================#






#==========================================================================================#
#    Make table for public use                                                             #
#==========================================================================================#
if(make.public){

   public = data.frame(
          GMT           = as.character(sprintf("%.5f",as.numeric(flux$when)))
         ,year          = flux$year
         ,month         = as.character(sprintf("%02.0f"  ,flux$month   ))
         ,day           = as.character(sprintf("%02.0f"  ,flux$day     ))
         ,hour          = as.character(sprintf("%02.0f"  ,flux$hour    ))
         ,DOY           = as.character(sprintf("%009.5f" ,flux$doy     ))
         ,sunhgt        = as.character(sprintf("%06.3f"  ,flux$sunhgt  ))
         ,daytime       = as.numeric(flux$daytime  )
         ,nighttime     = as.numeric(flux$nighttime)
         ,twilight      = as.numeric(flux$twilight )
         ,season        = as.character(sprintf("%6.1f"   ,flux$season  ))
         ,temp          = as.character(sprintf("%.3f"    ,flux$temp    ))
         ,prss          = as.character(sprintf("%010.3f" ,flux$prss    ))
         ,windspd       = as.character(sprintf("%06.3f"   ,flux$windspd))
         ,winddir       = as.character(sprintf("%.3f"    ,flux$winddir ))
         ,SH            = as.character(sprintf("%.5f"    ,flux$sh      ))
         ,RH            = as.character(sprintf("%.3f"    ,flux$rh      ))
         ,VPD           = as.character(sprintf("%0008.3f",flux$vpd     ))
         ,PAR           = as.character(sprintf("%08.3f"  ,flux$par.in  ))
         ,NetRad        = as.character(sprintf("%07.3f"  ,flux$netrad  ))
         ,ustar         = as.character(sprintf("%.3f"    ,flux$ustar   ))
         ,rain          = as.character(sprintf("%.3f"    ,flux$rain    ))
         ,fh2o          = as.character(sprintf("%.3f"    ,flux$fh2o    ))
         ,fheat         = as.character(sprintf("%.3f"    ,flux$fheat   ))
         ,ET            = as.character(sprintf("%.6f"    ,flux$et      ))
         ,H             = as.character(sprintf("%.3f"    ,flux$H       ))
         ,LE            = as.character(sprintf("%.3f"    ,flux$LHdry   ))
         ,fco2          = as.character(sprintf("%.3f"    ,flux$fco2    ))
         ,storage       = as.character(sprintf("%.3f"    ,flux$storage ))
         ,NEE.raw       = as.character(sprintf("%.3f"    ,flux$NEE.raw ))
         ,NEE.turb      = as.character(sprintf("%.3f"    ,flux$NEE.turb))
         ,NEE.fill      = as.character(sprintf("%.3f"    ,flux$NEE     ))
         ,R             = as.character(sprintf("%.3f"    ,flux$R       ))
         ,GEE           = as.character(sprintf("%.3f"    ,flux$GEE     ))
         ,flag.temp     = flags$temp
         ,flag.prss     = flags$prss
         ,flag.windspd  = flags$windspd
         ,flag.winddir  = flags$windspd
         ,flag.SH       = flags$pvap
         ,flag.PAR      = flags$par.in
         ,flag.NetRad   = flags$netrad
         ,flag.ustar    = flags$ustar
         ,flag.rain     = flags$rain
         ,flag.fh2o     = flags$fh2o
         ,flag.fheat    = flags$fheat
         ,flag.storage  = flags$storage
         ,flag.NEE.fill = flag.NEE
         ,flag.R       
         ,flag.GEE)
   
   public$rain      = NA
   public$flag.rain = NA
   public$flag.PAR [public$flag.PAR==4] =  1 
   public$flag.SH [public$flag.SH==-2] =  0 
   public = public[public$year>=2002,]   
   # public = public [flux$year  > 2001 & flux$when < chron("01/18/06"),]
   # public = public [flux$year == 2011,]
   
   write.table(format(public,drop0trailing=F), "km67.eddyflux.v2.txt"
              ,sep=" ",row.names=F,quote=F)
   print("Saved Hourly ASCII Table")
   
} else {
   print("Skip Public")
}

#==========================================================================================#


save(list=c("flux","flags","monthly"), file = "flux_filled.RData")
print("Saved R Workspace (MNH)")
#==========================================================================================#


#==========================================================================================#
# save(s67, file = "filled_s67_2001-2011.RData")
# print("Saved R Workspace (MLO)")
#==========================================================================================#






