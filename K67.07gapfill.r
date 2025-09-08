# This script is for BOTH periods processed together.
#----- Leave this as the first command, this will reset your R session. -------------------#
rm(list=ls())
graphics.off()
#------------------------------------------------------------------------------------------#

#==========================================================================================#

#----- Define some paths. -----------------------------------------------------------------#
here    = getwd()                                   # Current path 
srcdir  = "/home/ncoupe/tapajos/R.codes/utilities"  # Script directory
outroot = paste(here,"figures",sep="/")             # Output directory
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
# File information.  Here we save several levels of QA/QC/GF, so we can check the time #
# series in their various stages (the stages are sequential, so each level includes the    #
# previous levels).                                                                        #
# * raw     -- Raw data.  The original dataset, shifted so the time stamp is at the end of #
#              the hour and standardised units, but otherwise no QA/QC/GF applied.         #
# * clean   -- Clean data.  We remove known bad periods (hardcoded...), outliers, correct  #
#              drift and bias, and gap fill some variables with redundant measurements     #
# * objana  -- Partially gap filled data.  We use objective analysis from neighbour AWS.   #
# * harmana -- Partially gap filled data.  We use harmonic analysis for some variables     #
# * metfill -- Parametric gap filling for variables that couldn't be filled with harmonic  #
#              analysis.  All variables but NEE, GPP, and respiration are completely gap   #
#              filled.                                                                     #
# * filled  -- Gap filling of NEE, GPP, and respiration (done in a separate script).       #
#------------------------------------------------------------------------------------------#
#reload.raw     = TRUE   ;  raw.rdata      = "raw_s67b_2001-2011.RData"
#reload.clean   = TRUE   ;  clean.rdata    = "clean_s67b_2001-2011.RData"
#reload.objana  = FALSE  ;  objana.rdata   = "objana_s67b_2001-2011.RData"
#reload.harmana = FALSE  ;  harmana.rdata  = "harmana_s67b_2001-2011.RData"
#reload.metfill = FALSE  ;  metfill.rdata  = "metfill_s67b_2001-2011.RData"
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#     ASCII file with hourly data for climatology.                                         #
#------------------------------------------------------------------------------------------#
makeascii = FALSE                # Make a output file
txtfile   = "santarem_km67.txt" # ED output file prefix
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#     Define the site-specific information for reading the dataset.                        #
#------------------------------------------------------------------------------------------#
#eddyfile.a  = "km67.eddyflux.2001.2001.txt"             # Met data  (2001, bad fluxes)
#eddyfile.b  = "km67.raw.txt"                            # Eddy flux (1st period, with flux)
#eddyfile.c  = "km67.eddyflux.2006.2008.txt"             # Met data  (down period, no flux)
#eddyfile.d  = "km67.eddyflux.2008.2011.txt"             # Eddy flux (2nd period, with flux)
#radfile     = "km67.radint.2002-2005.txt"               # Radiation file
#raindayfile = "bte_rain_inmet.txt"                      # Daily precipitation file
#other.rdata = "raw_othersites-2001-2011.RData"          # R object with neighbour sites
year.ini       = 2008                                      # First year to use
year.end       = 2016                                      # Last year to use
whena.ust   = c("01/01/2002","11/01/2008")              # First day to test u* filter.  
#    For multiple periods, list 
#    all starting days.
whenz.ust   = c("12/31/2005","01/01/2012")              # Last day to test u* filter.  
#    For multiple periods, list 
#    all ending days.
frac.cosz   = 0.66666666666666666666666                 # Fraction of winter time noon 
#    cosine of the zenith angle.  
#    This is used to define the 
#    threshold of sunny data to 
#    correct the drift
dtdat       = 3600.                                     # Time interval in seconds
lon         = -54.959                                   # Longitude (degrees east)
lat         = -2.857                                    # Latitude  (degrees north)
alt         = 198.                                      # Altitude  (m above sea level)
ref.prss    = 97500.                                    # Reference pressure, for potential
#    radiation.  Use a value that
#    is typical for the site, 
#    usually a value in the low end
#    (but not outliers, typical low
#    pressure values).  Values in
#    Pa, please.
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#     Gap filling options.  The list of variables will be defined in a few lines below.    #
#------------------------------------------------------------------------------------------#
use.similar    = TRUE         # Should I use similar/duplicated measurements to fill in missing
#   data?
detrend.method = "mean"       # Which method to use to detrend series (case insensitive)
# "loess":  local fitting technique; this is good for most
#           cases but the first and last point must be 
#           defined. 
# "linear": simple linear detrending (requires package 
#           RSEIS).  This is the only option in case you 
#           have gaps at the beginning or end of the time 
#           series. 
signal.retain  = 0.80         # Total signal for which the harmonic analysis should aim
conv.threshold = 0.001        # Tolerance for iterations at any given power
minmod         =     5        # Minimum number of modes to consider
maxmod         =   600        # Maximum number of modes to consider
maxin          =    50        # Maximum number of inner iteractions
harmverb       = 1            # How verbose the harmonic filling should be
# 0 - silent
# 1 - outer loop only
# 2 - outer and inner loops
year.ini.harm     = c(2002,2009) # List periods to be filled before the full time is filled:
year.end.harm     = c(2005,2011) #   - year.ini.harm, beginning of each period
#   - year.end.harm, end of each period
err.jackknife  = FALSE         # Estimate the error using jackknife?
del.jackknife  = 1./3.        # Fraction of data to be deleted for each jackknife 
#     realisation.
max.jackknife  = 10           # Maximum number of iterations for jackknife error 
#     estimation.
#------------------------------------------------------------------------------------------#





#------------------------------------------------------------------------------------------#
#     NEE gap filling options.                                                             #
#------------------------------------------------------------------------------------------#
par.in.min     = 9.           # Minimum PAR to be used for the daytime NEE fitting.
#     Note: PAR should be in W/m2
#------------------------------------------------------------------------------------------#





#------------------------------------------------------------------------------------------#
#     Constant value of CO2 to be used by the site.                                        #
#------------------------------------------------------------------------------------------#
co2.def = 378.
#------------------------------------------------------------------------------------------#




#------------------------------------------------------------------------------------------#
#     Plot options.                                                                        #
#------------------------------------------------------------------------------------------#
plotregression = TRUE           # Plot the regressions for method 1 and NEE. 
plotgapfill    = FALSE          # Plot the gap filled time series.
outform        = "png"          # Formats for output file (case insensitive):
#   - "X11" - for printing on screen
#   - "eps" - for postscript printing
#   - "png" - for PNG printing
byeold         = TRUE           # Remove old files of the given format?
depth          = 96             # PNG resolution, in pixels per inch
paper          = "letter"       # Paper size, to define the plot shape
ptsz           = 14             # Font size.
plotgrid       = TRUE           # Should I plot the grid in the background?
legwhere       = "topleft"      # Where should I place the legend?
inset          = 0.01           # inset distance between legend and edge of plot region.
legbg          = "white"        # Legend background colour.
maxgap         =  60            # Maximum number of plots
#    (if more gaps exist, they will be combined)
gapinc         = 1.1            # Relaxation factor for collapsing gaps
#------------------------------------------------------------------------------------------#




#------------------------------------------------------------------------------------------#
#     Number of sub-periods for the time series that will be filled by the harmonic        #
# analysis.  The number is always going to added by one last loop in which the entire      #
# series is filled.                                                                        #
#------------------------------------------------------------------------------------------#
nharm = length(year.ini.harm) + 1
#------------------------------------------------------------------------------------------#



#------------------------------------------------------------------------------------------#
#    Plot the gaps.  The variables on the list are defined as:                             #
#                                                                                          #
# vari        -- The variable name                                                         #
# desc        -- Variable description (for plotting)                                       #
# unit        -- Variable units (for plotting)                                             #
# harm        -- Use harmonic analysis for filling (TRUE/FALSE)                            #
# out.hour    -- Remove outliers based on mean diel                                        #
# out.all     -- Remove outliers based on the full time series                             #
# drift       -- Remove drift correction?  (TRUE/FALSE)                                    #
# sw.typevar  -- In case drift is TRUE, should use a radiation type of drift correction?   #
#                If TRUE, we normalise the time series by a potential maximum, and correct #
#                the drift based on the top 5%.                                            #
# whena.drift -- First day of a drift block.  In case multiple drifting times exist, list  #
#                them as a vector.                                                         #
# whenz.drift -- Last day of a drift block.  In case multiple drifting times exist, list   #
#                them as a vector.                                                         #
# form        -- In case harm = FALSE, the linear model to be used.                        #
#                If form=NA and harm=FALSE, then the gaps will not be filled unless you    #
#                hardcode a calculation.                                                   #
#------------------------------------------------------------------------------------------#
vargap   = list()
vargap[[ 1]] = list( vari        = "atm.tmp"   
                     , desc        = "Air temperature"
                     , unit        = "[K]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = TRUE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[ 2]] = list( vari        = "atm.tamb"
                     , desc        = "Chilled mirror temperature"
                     , unit        = "[K]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = atm.tamb ~ atm.tmp
) #end list
vargap[[ 3]] = list( vari        = "atm.tson"
                     , desc        = "Sonic temperature"
                     , unit        = "[K]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = atm.tson ~ atm.tmp
) #end list
vargap[[ 4]] = list( vari        = "atm.pvap"
                     , desc        = "Vapour pressure"
                     , unit        = "[Pa]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = TRUE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[ 5]] = list( vari        = "atm.prss"   
                     , desc        = "Atmospheric pressure"
                     , unit        = "[Pa]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = TRUE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = TRUE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001","06/01/2008")
                     , whenz.drift = c("01/01/2008","01/01/2012")
                     , form        = NA
) #end list
vargap[[ 6]] = list( vari        = "atm.uspd"
                     , desc        = "Zonal wind"
                     , unit        = "[m/s]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = FALSE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[ 7]] = list( vari        = "atm.vspd"
                     , desc        = "Meridional wind"
                     , unit        = "[m/s]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = FALSE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[ 8]] = list( vari        = "atm.vels"
                     , desc        = "Wind speed"
                     , unit        = "[m/s]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = TRUE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[ 9]] = list( vari        = "rshort.in"
                     , desc        = "Incoming shortwave radiation"
                     , unit        = "[W/m2]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = TRUE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , form        = NA
                     , drift       = TRUE
                     , quadratic   = TRUE
                     , sw.typevar  = TRUE
                     , potential   = "rshort.pot"
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
) #end list
vargap[[10]] = list( vari        = "rnet"
                     , desc        = "Net radiation"
                     , unit        = "[W/m2]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = TRUE
                     , quadratic   = TRUE
                     , sw.typevar  = TRUE
                     , potential   = "rshort.pot"
                     , whena.drift = c("01/01/2002","11/01/2008")
                     , whenz.drift = c("02/01/2006","01/01/2012")
                     , form        = rnet ~ rshort.in
) #end list
vargap[[11]] = list( vari        = "rshort.out"
                     , desc        = "Outgoing shortwave radiation"
                     , unit        = "[W/m2]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = TRUE
                     , quadratic   = TRUE
                     , sw.typevar  = TRUE
                     , potential   = "rshort.pot"
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = rshort.out ~ rshort.in
) #end list
vargap[[12]] = list( vari        = "rlong.in"
                     , desc        = "Incoming longwave radiation"
                     , unit        = "[W/m2]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = TRUE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[13]] = list( vari        = "rlong.out"
                     , desc        = "Outgoing longwave radiation"
                     , unit        = "[W/m2]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[14]] = list( vari        = "rain"
                     , desc        = "Precipitation rate"
                     , unit        = "[kg/m2/s]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = TRUE
                     , out.hour    = FALSE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[15]] = list( vari        = "ustar"
                     , desc        = "Friction velocity"
                     , unit        = "[m/s]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[16]] = list( vari        = "fco2"
                     , desc        = "CO2 flux"
                     , unit        = "[umol/m2/s]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[17]] = list( vari        = "fheat"
                     , desc        = "Sensible heat flux"
                     , unit        = "[K m/s]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[18]] = list( vari        = "fh2o"
                     , desc        = "Waer flux"
                     , unit        = "[mmol/m2/s]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[19]] = list( vari        = "storco2"
                     , desc        = "CO2 Canopy storage"
                     , unit        = "[umol/m2/s]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[20]] = list( vari        = "co2"
                     , desc        = "CO2 concentration"
                     , unit        = "[umol/mol]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[21]] = list( vari        = "par.in"
                     , desc        = "Incoming PAR"
                     , unit        = "[W/m2]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = TRUE
                     , quadratic   = TRUE
                     , sw.typevar  = TRUE
                     , potential   = "par.pot"
                     , whena.drift = c("04/01/2001","06/01/2006","08/01/2008")
                     , whenz.drift = c("02/01/2006","01/01/2008","01/01/2012")
                     , form        = NA
) #end list
vargap[[22]] = list( vari        = "par.out"
                     , desc        = "Outgoing PAR"
                     , unit        = "[W/m2]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = TRUE
                     , quadratic   = TRUE
                     , sw.typevar  = TRUE
                     , potential   = "par.pot"
                     , whena.drift = c("04/01/2001","06/01/2006")
                     , whenz.drift = c("02/01/2006","01/01/2008")
                     , form        = par.out ~ rshort.in
) #end list
vargap[[23]] = list( vari        = "sun.rshort.tot"
                     , desc        = "Sun: Total SW"
                     , unit        = "[W/m2]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = TRUE
                     , potential   = "rshort.pot"
                     , whena.drift = c("08/01/2008")
                     , whenz.drift = c("01/01/2012")
                     , form        = NA
) #end list
vargap[[24]] = list( vari        = "sun.rshort.diff"
                     , desc        = "Sun: Diffuse SW"
                     , unit        = "[W/m2]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = TRUE
                     , potential   = "rshort.pot"
                     , whena.drift = c("08/01/2008")
                     , whenz.drift = c("01/01/2012")
                     , form        = NA
) #end list
vargap[[25]] = list( vari        = "nee"
                     , desc        = "Net ecosystem exchange"
                     , unit        = "[umol/m2/s]"
                     , harm        = FALSE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = FALSE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
vargap[[26]] = list( vari        = "wsd"
                     , desc        = "Vertical Wind SD"
                     , unit        = "[m/s]"
                     , harm        = TRUE
                     , harm.tback  = TRUE
                     , oban        = FALSE
                     , out.hour    = TRUE
                     , out.all     = FALSE
                     , drift       = FALSE
                     , quadratic   = FALSE
                     , sw.typevar  = FALSE
                     , potential   = NULL
                     , whena.drift = c("04/01/2001")
                     , whenz.drift = c("02/01/2006")
                     , form        = NA
) #end list
#------------------------------------------------------------------------------------------#




#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#            CHANGES BEYOND THIS POINT ARE FOR ADJUSTING THE INPUT FILE ONLY.              #
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#
#------------------------------------------------------------------------------------------#




#------------------------------------------------------------------------------------------#
#    Load packages and functions.                                                          #
#------------------------------------------------------------------------------------------#
source(file.path("/n/home11/mhayek/flux_software/gap_fill/","load.everything.r"))
#------------------------------------------------------------------------------------------#




#----- Create output directory in case it doesn't exist. ----------------------------------#
if (! file.exists(outroot)) dir.create(outroot)
#------------------------------------------------------------------------------------------#



#----- Define plot window size ------------------------------------------------------------#
size = plotsize(proje=FALSE,paper=paper)
#------------------------------------------------------------------------------------------#



#----- Determine how many formats we must output. -----------------------------------------#
outform = tolower(outform)
nout    = length(outform)
#------------------------------------------------------------------------------------------#


#----- Find the number of variables to be filled with gap filling techniques. -------------#
nvargap = length(vargap)
#------------------------------------------------------------------------------------------#



#------------------------------------------------------------------------------------------#
#     List of variables related to shortwave radiation.  These variables must be set to    #
# zero during nighttime.                                                                   #
#------------------------------------------------------------------------------------------#
radvars = c("rshort.in","rshort.out","par.in","par.out","sun.rshort.diff","sun.rshort.tot")
#------------------------------------------------------------------------------------------#


#------------------------------------------------------------------------------------------#
#    Limits for the combined dataset.                                                      #
#------------------------------------------------------------------------------------------#
whena = chron(dates=paste( 1, 1,year.ini,sep="/"),times=paste( 0, 0, 0,sep=":"))
whenz = chron(dates=paste(12,31,year.end,sep="/"),times=paste(23, 0, 0,sep=":"))
#------------------------------------------------------------------------------------------#



#----- Define the R Data file name with raw and gap filled data. --------------------------#
session.raw     = paste(here,raw.rdata    ,sep="/")
session.clean   = paste(here,clean.rdata  ,sep="/")
session.objana  = paste(here,objana.rdata ,sep="/")
session.harmana = paste(here,harmana.rdata,sep="/")
session.metfill = paste(here,metfill.rdata,sep="/")
#------------------------------------------------------------------------------------------#



#------------------------------------------------------------------------------------------#
#    Load data from nearby towers, so we can run an objective analysis for some of the     #
# variables.                                                                               #
#------------------------------------------------------------------------------------------#
fitz.rfile = paste(here,other.rdata,sep="/")
if (! file.exists(fitz.rfile)){
  stop(paste(" + File ",other.rdata," wasn't found!",sep=""))
}else{
  print(" - Loading the data from nearby sites...")
  load(file=fitz.rfile)
  nother = length(full.aws)
}#end if
#---------------------------------------------------------------------------------------#



#------------------------------------------------------------------------------------------#
#    Check whether we should read the data or reload from the background.                  #
#------------------------------------------------------------------------------------------#
if (reload.raw && file.exists(session.raw)){
  #---------------------------------------------------------------------------------------#
  #     Load the data, then copy to raw.                                                  #
  #---------------------------------------------------------------------------------------#
  print(paste(" + Loading raw data from file ",basename(session.raw),"...",sep=""))
  load(session.raw)
  raw       = s67
  ntimes    = length(raw$when)
  #---------------------------------------------------------------------------------------#
}else{
  #---------------------------------------------------------------------------------------#
  #     Read in the eddy flux data from the preliminary period with unreliable fluxes.    #
  #---------------------------------------------------------------------------------------#
  print(" + Reading in data from the preliminary period (2001)...")
  eddy.a = read.table(file=eddyfile.a,sep=",",nrows=6000,header=TRUE,na.strings="NA"
                      ,comment.char="",colClasses=rep("numeric",times=51))
  #----- Add one hour to the data so it will be averages at the end of the hour. ---------#
  eddy.a$elapsed.hours = ( 1.0 + 24*floor(eddy.a$JDstart.GMT) 
                           + round( 24*(eddy.a$JDstart.GMT %% 1.0)))
  zero                 = chron(dates="12/31/1999",times="0:0:0")
  eddy.a$when          = chron(eddy.a$elapsed.hours/24 + as.numeric(zero))
  sel                  = eddy.a$when >= whena & eddy.a$when <= whenz
  eddy.a               = eddy.a[sel,]
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Read in the eddy flux data from the first period with fluxes.                     #
  #---------------------------------------------------------------------------------------#
  print(" + Reading in data from the flux measurement periods (2002-2006 & 2008-2011)...")
  eddy.b = read.table(file=eddyfile.b,sep=",",nrows=90000,header=TRUE,na.strings="NA"
                      ,comment.char="",colClasses=rep("numeric",times=36))
  #----- Add one hour to the data so it will be averages at the end of the hour. ---------#
  eddy.b$elapsed.hours = ( 1.0 + 24*floor(eddy.b$JDstart.GMT) 
                           + round( 24*(eddy.b$JDstart.GMT %% 1.0)))
  zero                 = chron(dates="12/31/1999",times="0:0:0")
  eddy.b$when          = chron(eddy.b$elapsed.hours/24 + as.numeric(zero))
  sel                  = eddy.b$when >= whena & eddy.b$when <= whenz
  eddy.b               = eddy.b[sel,]
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Read in the eddy flux data for the down period (no fluxes).                       #
  #---------------------------------------------------------------------------------------#
  print(" + Reading in data from the no flux period (2006-2008)...")
  eddy.c = read.table(file=eddyfile.c,sep=",",nrows=9000,header=TRUE,na.strings="NA"
                      ,comment.char="",colClasses=rep("numeric",times=51))
  #----- Add one hour to the data so it will be averages at the end of the hour. ---------#
  eddy.c$elapsed.hours = ( 1.0 + 24*floor(eddy.c$JDstart.GMT) 
                           + round( 24*(eddy.c$JDstart.GMT %% 1.0)))
  zero                 = chron(dates="12/31/1999",times="0:0:0")
  eddy.c$when          = chron(eddy.c$elapsed.hours/24 + as.numeric(zero))
  sel                  = eddy.c$when >= whena & eddy.c$when <= whenz
  eddy.c               = eddy.c[sel,]
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Read in the eddy flux data for the down period (no fluxes).                       #
  #---------------------------------------------------------------------------------------#
  #    print(" + Reading in data from the second flux period (2008-2011)...")
  #    eddy.d = read.table(file=eddyfile.d,sep=",",nrows=30000,header=TRUE
  #                       ,na.strings=c("NA","-999.99")
  #                       ,comment.char="",colClasses=rep("numeric",times=53))
  #    #----- Add one hour to the data so it will be averages at the end of the hour. ---------#
  #    eddy.d$elapsed.hours = ( 1.0 + 24*floor(eddy.d$JDstart.GMT) 
  #                           + round( 24*(eddy.d$JDstart.GMT %% 1.0)))
  #    zero                 = chron(dates="12/31/1999",times="0:0:0")
  #    eddy.d$when          = chron(eddy.d$elapsed.hours/24 + as.numeric(zero))
  #    sel                  = eddy.d$when >= whena & eddy.d$when <= whenz
  #    eddy.d               = eddy.d[sel,]
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Read in the radiation data.                                                       #
  #---------------------------------------------------------------------------------------#
  print(" + Reading the radiation flux data...")
  rad30 = read.table(file=radfile,sep=",",nrows=56000,header=TRUE
                     ,na.strings=c("NA","-9999"),comment.char=""
                     ,colClasses=rep("numeric",times=10))
  zero       = chron(paste(12,31,rad30$yy-1,sep="/"))
  rad30$when = chron(zero+rad30$djd.GMT)
  #----- Shift hours by 1 hour so it will be the end of the hour.  Fill in the gaps. -----#
  nrad  = length(rad30$yy)
  idx   = paste(rad30$yy,substring(1000 + floor(rad30$djd.GMT),2,4)
                ,substring(100  + floor( rad30$hh.GMT),2,3) )
  rad   = list( year       = as.vector(tapply(X=rad30$yy,INDEX=idx,FUN=min,na.rm=TRUE))
                , doy        = as.vector(floor  (tapply(X=rad30$djd.GMT,INDEX=idx,FUN=mean
                                                        ,na.rm=TRUE)))
                , hour       = as.vector(ceiling(tapply(X=rad30$hh.GMT,INDEX=idx,FUN=mean
                                                        ,na.rm=TRUE)))
                , rshort.in  = as.vector(tapply(X=rad30$Sdown,INDEX=idx,FUN=mean
                                                ,na.rm=TRUE))
                , rshort.out = as.vector(tapply(X=rad30$Sup  ,INDEX=idx,FUN=mean
                                                ,na.rm=TRUE))
                , par.in     = as.vector(tapply(X=rad30$PARdn,INDEX=idx,FUN=mean
                                                ,na.rm=TRUE))
                , par.out    = as.vector(tapply(X=rad30$PARup,INDEX=idx,FUN=mean
                                                ,na.rm=TRUE))
                , rlong.in   = as.vector(tapply(X=rad30$Ldown,INDEX=idx,FUN=mean
                                                ,na.rm=TRUE))
                , rlong.out  = as.vector(tapply(X=rad30$Lup  ,INDEX=idx,FUN=mean
                                                ,na.rm=TRUE))
                , rnet       = as.vector(tapply(X=rad30$Qstr ,INDEX=idx,FUN=mean
                                                ,na.rm=TRUE))
  )#end list
  rad        = as.data.frame(rad)
  when0      = chron(dates=paste(12,31,rad$year-1,sep="/")
                     ,times=paste( 0, 0,         0,sep=":"))
  rad$when   = chron(when0 + rad$doy +rad$hour/24)
  rad$year   = numyears (rad$when)
  rad$month  = nummonths(rad$when)
  rad$day    = numdays  (rad$when)
  rad$hour   = hours    (rad$when)
  sel        = rad$when >= whena & rad$when <= whenz
  rad        = rad[sel,]
  zero              = chron(dates="12/31/1999",times="0:0:0")
  rad$elapsed.hours = round((as.numeric(rad$when) - as.numeric(zero)) * 24)
  #---------------------------------------------------------------------------------------#
  
  
  
  
  #----- Initialise the data frame that will contain data from both towers. --------------#
  print(" + Start the new data frame")
  when = NULL
  for (yr in year.ini:year.end){
    for (mon in 1:12){
      dmax     = daymax(mon,yr)
      when.now = chron(dates = rep(paste(  mon, 1:dmax, yr,sep="/") ,each  = 24  )
                       ,times = rep(paste( 0:23,      0,  0,sep=":") ,times = dmax) )
      when     = c(when,when.now)
    }#end for
  }#end for
  s67       = data.frame(when=chron(when))
  s67       = alltimes(datin=s67,lon=lon,lat=lat,ed21=TRUE,zeronight=FALSE,meanval=TRUE
                       ,imetavg=1,nmean=120,na.rm=TRUE)
  zero              = chron(dates="12/31/1999",times="0:0:0")
  s67$elapsed.hours = round((as.numeric(s67$when) -as.numeric(zero)) * 24)
  #---------------------------------------------------------------------------------------#
  
  
  #----- Find auxiliary variables that will help to make the combined dataset. -----------#
  ntimes      = length(s67$when)
  empty       = rep(NA,times=ntimes)
  eddy.a.when = match(eddy.a$elapsed.hours,s67$elapsed.hours)
  eddy.b.when = match(eddy.b$elapsed.hours,s67$elapsed.hours)
  eddy.c.when = match(eddy.c$elapsed.hours,s67$elapsed.hours)
  #    eddy.d.when = match(eddy.d$elapsed.hours,s67$elapsed.hours)
  rad.when    = match(rad$elapsed.hours   ,s67$elapsed.hours)
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Copy the remaining information to the structure.                                  #
  #---------------------------------------------------------------------------------------#
  print(" + Copy variables to the common structure...")
  #----- Initialise the data with empty values. ------------------------------------------#
  s67$atm.tmp         = empty
  s67$atm.prss        = empty
  s67$atm.vels        = empty
  s67$atm.vdir        = empty
  s67$atm.tdew        = empty
  s67$atm.pvap        = empty
  s67$atm.shv         = empty
  s67$atm.rhv         = empty
  s67$rain            = empty
  s67$ustar           = empty
  s67$wsd             = empty
  s67$fco2            = empty
  s67$storco2         = empty
  s67$fheat           = empty
  s67$fh2o            = empty
  s67$co2             = empty
  s67$par.in          = empty
  s67$par.out         = empty
  s67$atm.tson        = empty
  s67$atm.tamb        = empty
  s67$rshort.in       = empty
  s67$rshort.out      = empty
  s67$rlong.in        = empty
  s67$rlong.out       = empty
  s67$rnet            = empty
  s67$sun.rshort.diff = empty
  s67$sun.rshort.tot  = empty
  #----- Data from the eddy flux tower (first period). -----------------------------------#
  ewa                       = eddy.a.when
  s67$atm.tamb       [ewa]  = eddy.a$Tamb + t00
  s67$atm.prss       [ewa]  = eddy.a$Pamb.Pa * Torr.2.Pa
  s67$atm.vels       [ewa]  = eddy.a$ws
  s67$atm.vdir       [ewa]  = eddy.a$wdir
  s67$atm.tdew       [ewa]  = eddy.a$Tdew + t00
  #   s67$co2            [ewa]  = eddy.a$co2
  s67$rain           [ewa]  = eddy.a$rain / 1800.
  s67$ustar          [ewa]  = eddy.a$ustar
  s67$fheat          [ewa]  = eddy.a$fheat
  s67$fh2o           [ewa]  = eddy.a$fh2o
  s67$par.in         [ewa]  = eddy.a$par    * Ein.2.Watts * 1.0e-6
  s67$par.out        [ewa]  = eddy.a$PAR1dn * Ein.2.Watts * 1.0e-6
  s67$rnet           [ewa]  = eddy.a$NetRad * 100.
  s67$atm.tson       [ewa]  = eddy.a$Tson + t00
  w1                        = 0.6596
  w2                        = 0.3404 
  s67$atm.tmp        [ewa]  = (eddy.a$Tair1 * w1 + eddy.a$Tair2 * w2) / (w1 + w2) + t00
  #----- Data from the eddy flux tower (first period). -----------------------------------#
  ewb                       = eddy.b.when
  s67$atm.tamb       [ewb]  = eddy.b$Tamb + t00
  s67$atm.prss       [ewb]  = eddy.b$Pamb.Pa
  s67$atm.vels       [ewb]  = eddy.b$ws
  s67$atm.vdir       [ewb]  = eddy.b$wdir
  s67$atm.tdew       [ewb]  = eddy.b$Tdew + t00
  s67$atm.shv        [ewb]  = eddy.b$h2o.mix * 0.001
  s67$co2            [ewb]  = eddy.b$co2
  s67$rain           [ewb]  = eddy.b$rain / 3600.
  s67$ustar          [ewb]  = eddy.b$ustar
  s67$wsd            [ewb]  = eddy.b$wsd
  s67$fco2           [ewb]  = eddy.b$fco2
  s67$storco2        [ewb]  = eddy.b$storage.wt
  s67$fheat          [ewb]  = eddy.b$fheat
  s67$fh2o           [ewb]  = eddy.b$fh2o
  s67$par.in         [ewb]  = eddy.b$par    * Ein.2.Watts * 1.0e-6
  s67$par.out        [ewb]  = eddy.b$PAR1dn * Ein.2.Watts * 1.0e-6
  s67$rnet           [ewb]  = eddy.b$NetRad
  s67$atm.tson       [ewb]  = eddy.b$Tson + t00
  s67$atm.tmp        [ewb]  = eddy.b$Tasp + t00
  s67$sun.rshort.tot [ewb]  = eddy.b$tot.sun
  s67$sun.rshort.diff[ewb]  = eddy.b$dif.sun
  #----- Data from the eddy flux tower (second period). ----------------------------------#
  ewc                       = eddy.c.when
  s67$atm.prss       [ewc]  = eddy.c$Pamb.Pa * Torr.2.Pa
  s67$atm.vels       [ewc]  = eddy.c$ws
  s67$atm.vdir       [ewc]  = eddy.c$wdir
  #   s67$co2            [ewc]  = eddy.c$co2
  s67$rain           [ewc]  = eddy.c$rain / 1800.
  s67$ustar          [ewc]  = eddy.c$ustar
  s67$fco2           [ewc]  = eddy.c$fco2
  s67$storco2        [ewc]  = eddy.c$storage.wt
  s67$fheat          [ewc]  = eddy.c$fheat
  s67$fh2o           [ewc]  = eddy.c$fh2o
  s67$par.in         [ewc]  = eddy.c$par    * Ein.2.Watts * 1.0e-6
  s67$par.out        [ewc]  = eddy.c$PAR1dn * Ein.2.Watts * 1.0e-6
  s67$rnet           [ewc]  = eddy.c$NetRad
  s67$atm.tson       [ewc]  = eddy.c$Tson  + t00
  s67$atm.tmp        [ewc]  = eddy.c$Tair2 + t00
  s67$atm.shv        [ewc]  = eddy.c$h2o.mix * 0.001
  #----- Data from the eddy flux tower (second period). ----------------------------------#
  #    ewd                       = eddy.d.when
  #    s67$atm.prss       [ewd]  = eddy.d$Pamb.Pa
  #    s67$atm.vels       [ewd]  = eddy.d$ws
  #    s67$atm.vdir       [ewd]  = eddy.d$wdir
  #    s67$co2            [ewd]  = eddy.d$co2
  #    s67$rain           [ewd]  = eddy.d$rain / 3600.
  #    s67$ustar          [ewd]  = eddy.d$ustar
  #    s67$fco2           [ewd]  = eddy.d$fco2
  #    s67$storco2        [ewd]  = eddy.d$storage.wt
  #    s67$fheat          [ewd]  = eddy.d$fheat
  #    s67$fh2o           [ewd]  = eddy.d$fh2o
  #    s67$par.in         [ewd]  = eddy.d$par    * Ein.2.Watts * 1.0e-6
  #    s67$par.out        [ewd]  = eddy.d$PAR1dn * Ein.2.Watts * 1.0e-6
  #    s67$rnet           [ewd]  = eddy.d$NetRad
  #    s67$atm.tson       [ewd]  = eddy.d$Tson + t00
  #    s67$atm.tmp        [ewd]  = eddy.d$Tasp + t00
  #    s67$atm.shv        [ewd]  = eddy.d$h2o.mix * 0.001
  #    s67$sun.rshort.tot [ewd]  = eddy.d$tot.sun
  #    s67$sun.rshort.diff[ewd]  = eddy.d$dif.sun
  #----- Data from the radiation dataset. ------------------------------------------------#
  rfw = rad.when
  s67$rshort.in      [rfw]  = rad$rshort.in
  s67$rshort.out     [rfw]  = rad$rshort.out
  s67$rlong.in       [rfw]  = rad$rlong.in
  s67$rlong.out      [rfw]  = rad$rlong.out
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #      Find the vapour pressure for the first period based on dew point temperature,    #
  # and find the vapour pressure based on specific humidity for the second period.  We    #
  # will use vapour pressure from this point on, until we obtain full time series.        #
  #---------------------------------------------------------------------------------------#
  print(" + Fill in humidity...")
  #----- The previous tower data had valid dewpoint temperature. -------------------------#
  tdok                      = is.finite(s67$atm.tdew)
  s67$atm.pvap      [tdok ] = eslif(s67$atm.tdew[tdok])
  #----- The current tower data have only specific humidity. -----------------------------#
  shpok                     = (is.finite(s67$atm.shv) 
                               & is.finite(s67$atm.prss) 
                               &     is.na(s67$atm.tdew))
  s67$atm.pvap      [shpok] = ( s67$atm.prss[shpok] * s67$atm.shv[shpok]
                                / ( ep + (1. - ep) * s67$atm.shv[shpok])   )
  s67$atm.tdew      [shpok] = tslif( pres     = s67$atm.prss[shpok]
                                     , hum      = s67$atm.pvap[shpok]
                                     , type.hum = "pvap"              )
  #----- Fill in relative humidity for all points we can do it. --------------------------#
  etok                      = is.finite(s67$atm.pvap) & is.finite(s67$atm.tmp)
  s67$atm.rhv       [etok ] = s67$atm.pvap[etok] / eslif(s67$atm.tmp[etok])
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Find derived properties.  From this point on, we will never refer again to dew    #
  # point temperature, just to partial pressure of water vapour and relative humidity.    #
  # Specific humidity will be used only in the end, when the time series is already gap   #
  # filled.                                                                               #
  #---------------------------------------------------------------------------------------#
  s67$atm.rhv  = s67$atm.pvap / eslif(s67$atm.tmp)
  s67$atm.uspd = - s67$atm.vels * sin(s67$atm.vdir * pio180)
  s67$atm.vspd = - s67$atm.vels * cos(s67$atm.vdir * pio180)
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #    Find the lowest pressure amongst all measurements, and use it as the reference     #
  # pressure, to be on the conservative side.  Then we create a 1-minute time series and  #
  # find the cosine of the zenith angle, then find the maximum possible radiation for     #
  # every minute, then make the hourly average to find the potential maximum.             #
  #---------------------------------------------------------------------------------------#
  print(paste(" + Find the 1-minute maximum radiation...",sep=""))
  onemin           = list()
  i.01m            = seq(from=1,to=ntimes*60,by=1)-60
  index            = ceiling((i.01m-0.5)/60)
  onemin$when      = whena + i.01m / day.min
  n.01m            = length(onemin$when)
  onemin           = alltimes(datin=onemin,lon=lon,lat=lat
                              ,ed21=TRUE,zeronight=FALSE,meanval=FALSE,imetavg=1
                              ,nmean=1,na.rm=TRUE)
  onemin$rshort.in = rep(s67$rshort.in,each=60)
  sunny            = rshort.bdown( rad.in   = onemin$rshort.in
                                   , atm.prss = ref.prss + 0. * onemin$cosz
                                   , cosz     = onemin$cosz
                                   , rad.type = "rshort")
  s67$rshort.pot   = tapply(X=sunny$rshort.max,INDEX=index,FUN=mean,na.rm=TRUE)
  s67$par.pot      = tapply(X=sunny$par.max   ,INDEX=index,FUN=mean,na.rm=TRUE)
  rm(onemin,sunny,i.01m,index,n.01m)
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #      Initialise NEE with NA.  The non-gap-filled time series will be filled later.    #
  #---------------------------------------------------------------------------------------#
  s67$nee = empty
  #---------------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------------#
  #     Save the compounded dataset so we don't load them again.                          #
  #---------------------------------------------------------------------------------------#
  print(paste(" + Saving tower data to file ",basename(session.raw),"...",sep=""))
  save(s67,file=session.raw)
  #---------------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------------#
  #    Copy s67 to raw.  From this point on, the raw data will not be called s67, but     #
  # raw because we always use s67 as the structure name that is saved to the RData.       #
  #---------------------------------------------------------------------------------------#
  raw = s67
  #---------------------------------------------------------------------------------------#
  
}#end if
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#






#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#     Check whether to run the data QA/QC or load previously computed clean time series.   #
#------------------------------------------------------------------------------------------#
if (reload.clean && file.exists(session.clean)){
  #----- Reload the gap-filling. ---------------------------------------------------------#
  print(paste(" + Loading clean data from file ",basename(session.clean),"...",sep=""))
  load(session.clean)
  clean   = s67
  ntimes  = length(clean$when)
}else{
  
  
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Clean the raw time series.  In this section we perform the following tasks.       #
  # 1. Eliminate obviously bad data                                                       #
  # 2. Eliminate outliers                                                                 #
  # 3. Correct drift and poor calibration (run outlier elimination again if needed).      #
  # 4. Gap fill using redundant variables (i.e., using variables that are highly          #
  #    autocorrelated and from measurements from the same site... Most gap filling will   #
  #    happen in the next block.                                                          #
  #---------------------------------------------------------------------------------------#
  
  
  #----- Initialise the data frame that will contain the gap-filled dataset. -------------#
  s67     = raw
  ntimes  = length(s67$when)
  #---------------------------------------------------------------------------------------#
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #     Loop over all the variables that will be gap-s67, and assign an initial gap-      #
  # filling flag and error.  The flags will be always as follow:                          #
  #                                                                                       #
  #  0 -- Same value as in clean                                                          #
  # -1 -- Gap filled using redundant variables.                                           #
  #  1 -- Gap filled using objective analysis.                                            #
  #  2 -- Gap filled using harmonic analysis.                                             #
  #  3 -- Gap filled using parametric analysis.                                           #
  #  4 -- Gap filled using alternative, variable-specific method.                         #
  #  5 -- NEE gap filled using linear, multi-variable model.                              #
  #  6 -- NEE gap filled by nighttime respiration interpolation                           #
  #  7 -- NEE gap filled by harmonic analysis.                                            #
  # NA -- Variable that could not be gap filled.                                          #
  #                                                                                       #
  #    The error will be 0 for observed variable, otherwise it will contain an estimate   #
  # of the error associated with gap filling.  Some of the errors may be skipped so they  #
  # will remain NA.                                                                       #
  #---------------------------------------------------------------------------------------#
  for (vv in 1:nvargap){
    #------------------------------------------------------------------------------------#
    #     Copy the settings for this variable to scratch variables.                      #
    #------------------------------------------------------------------------------------#
    this.gap        = vargap[[vv]]
    this.vnam       = this.gap$vari
    this.desc       = this.gap$desc
    this.unit       = this.gap$unit
    this.harm       = this.gap$harm
    this.harm.tback = this.gap$harm.tback
    this.oban       = this.gap$oban
    this.out.hour   = this.gap$out.hour
    this.form       = this.gap$form
    #------------------------------------------------------------------------------------#
    
    
    
    #----- Make a new variable containing both the gap filling flag and the error. ------#
    gfflg = paste("gfflg",this.vnam,sep=".")
    gferr = paste("gferr",this.vnam,sep=".")
    #------------------------------------------------------------------------------------#
    
    
    
    #------------------------------------------------------------------------------------#
    #     Initialise the gap filling flag and estimate by setting all points as NA.      #
    #------------------------------------------------------------------------------------#
    s67[[gfflg]] = rep(NA,times=ntimes)
    s67[[gferr]] = rep(NA,times=ntimes)
    #------------------------------------------------------------------------------------#
  }#end for
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Initialise the list that will contain the drift and bias corrections, and the     #
  # simple gap filling using redundant data.                                              #
  #---------------------------------------------------------------------------------------#
  fixlist = list()
  #---------------------------------------------------------------------------------------#
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #     Discard drifting values.                                                          #
  #---------------------------------------------------------------------------------------#
  print(" + Discard obviously bad periods...")
  #------------------------------------------------------------------------------------#
  #   1. Humidity had some quite bad periods in 2001 and 2011.  Remove all humidity-   #
  #      related information for this period.                                          #
  #------------------------------------------------------------------------------------#
  sel = s67$when >= chron("01/01/2001") & s67$when <= chron("01/01/2002")
  s67$atm.tdew [sel] = NA
  s67$atm.pvap [sel] = NA
  s67$atm.shv  [sel] = NA
  s67$atm.rhv  [sel] = NA
  sel = s67$when >= chron("08/01/2011")
  s67$atm.tdew [sel] = NA
  s67$atm.pvap [sel] = NA
  s67$atm.shv  [sel] = NA
  s67$atm.rhv  [sel] = NA
  #------------------------------------------------------------------------------------#
  
  
  
  #------------------------------------------------------------------------------------#
  #   2. Pressure seems to be drifting after October 2004, until the tower stopped in  #
  #      2006.  Discard the time series altogether.  After the tower was reassembled,  #
  #      pressure had a weird period in April 2007, and became flat after mid Janaury  #
  #      2010.                                                                         #
  #------------------------------------------------------------------------------------#
  sel = s67$when >= chron("10/01/2004") & s67$when <= chron("02/01/2006")
  s67$atm.prss [sel] = NA
  sel = s67$when >= chron("04/02/2007") & s67$when <= chron("04/22/2007")
  s67$atm.prss [sel] = NA
  sel = s67$when >= chron("01/16/2010")
  s67$atm.prss [sel] = NA
  #------------------------------------------------------------------------------------#
  
  
  
  #------------------------------------------------------------------------------------#
  #   3. Incoming longwave radiation is strange during several periods.                #
  #------------------------------------------------------------------------------------#
  sel = s67$when >= chron("03/18/2003") & s67$when <= chron("04/10/2003")
  s67$rlong.in [sel] = NA
  sel = s67$when >= chron("03/16/2004") & s67$when <= chron("05/01/2004")
  s67$rlong.in [sel] = NA
  sel = s67$when >= chron("02/09/2005") & s67$when <= chron("05/01/2005")
  s67$rlong.in [sel] = NA
  sel = s67$when >= chron("06/14/2005") & s67$when <= chron("06/25/2005")
  s67$rlong.in [sel] = NA
  sel = s67$when >= chron("08/01/2005")
  s67$rlong.in [sel] = NA
  #------------------------------------------------------------------------------------#
  
  
  #------------------------------------------------------------------------------------#
  #   4. Outgoing longwave radiation is strange during several periods.                #
  #------------------------------------------------------------------------------------#
  sel = s67$when >= chron("03/16/2004") & s67$when <= chron("05/01/2004")
  s67$rlong.out [sel] = NA
  sel = s67$when >= chron("02/09/2005") & s67$when <= chron("05/01/2005")
  s67$rlong.out [sel] = NA
  #------------------------------------------------------------------------------------#
  
  
  #------------------------------------------------------------------------------------#
  #    5. Rainfall is very suspicious for most of the period.  Use the objective       #
  #       analysis instead.                                                            #
  #------------------------------------------------------------------------------------#
  sel = s67$when >= chron("01/01/2001") & s67$when <= chron("01/01/2011")
  s67$rain[sel] = NA
  #------------------------------------------------------------------------------------#
  
  
  #------------------------------------------------------------------------------------#
  #    6. PAR has some obviously bad periods:                                          #
  #       a. Between late July and mid August 2001, values are just unreasonable (no   #
  #          diurnal cycle, with nighttime values being about 300umol/m2/s).           #
  #       b. Between late 2007 and mid 2008 is all zero.                               #
  #       c. Weird period in December 2009.                                            #
  #       d. All period after mid 2008 for outgoing PAR only.                          #
  #------------------------------------------------------------------------------------#
  sel              = s67$when >= chron("07/29/2001") & s67$when <= chron("08/18/2001")
  s67$par.in [sel] = NA
  s67$par.out[sel] = NA
  sel              = s67$when >= chron("06/01/2007") & s67$when <= chron("08/08/2008")
  s67$par.in [sel] = NA
  s67$par.out[sel] = NA
  sel              = s67$when >= chron("12/17/2009") & s67$when <= chron("12/30/2009")
  s67$par.in [sel] = NA
  sel              = s67$when >= chron("08/08/2008")
  s67$par.out[sel] = NA
  #------------------------------------------------------------------------------------#
  
  
  #------------------------------------------------------------------------------------#
  #    7. Chilled mirror temperature didn't work well early in 2001.                   #
  #------------------------------------------------------------------------------------#
  sel               = s67$when  <= chron("07/01/2001")
  s67$atm.tamb[sel] = NA
  #------------------------------------------------------------------------------------#
  
  
  #------------------------------------------------------------------------------------#
  #    8. Net radiation had issues during some periods.                                #
  #------------------------------------------------------------------------------------#
  sel           = s67$when  >= chron("07/29/2001") & s67$when  <=chron("08/18/2001")
  s67$rnet[sel] = NA
  sel           = s67$when  >= chron("02/01/2006") & s67$when  <= chron("11/25/2008")
  s67$rnet[sel] = NA
  sel           = s67$when  >= chron("11/05/2010") & s67$when  <= chron("11/16/2010")
  s67$rnet[sel] = NA
  sel           = s67$when  >= chron("10/24/2011") & s67$when  <= chron("12/02/2011")
  s67$rnet[sel] = NA
  #------------------------------------------------------------------------------------#
  
  
  #------------------------------------------------------------------------------------#
  #    9. Winds were off earlier in 2001.                                              #
  #------------------------------------------------------------------------------------#
  sel               = s67$when  <= chron("09/29/2001")
  s67$atm.vels[sel] = NA
  s67$atm.vdir[sel] = NA
  #------------------------------------------------------------------------------------#
  
  
  #------------------------------------------------------------------------------------#
  #   10. Sonic temperature is off after April 2009.                                   #
  #------------------------------------------------------------------------------------#
  sel               = s67$when  >= chron("04/01/2009")
  s67$atm.tson[sel] = NA
  #------------------------------------------------------------------------------------#
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #   Make nighttime radiation temporarily NA so the skewed normal fitting works.  They   #
  # will be replaced by zeroes after the outlier test.                                    #
  #---------------------------------------------------------------------------------------#
  s67$rshort.in      [s67$nighttime] = NA
  s67$rshort.out     [s67$nighttime] = NA
  s67$par.in         [s67$nighttime] = NA
  s67$par.out        [s67$nighttime] = NA
  s67$sun.rshort.tot [s67$nighttime] = NA
  s67$sun.rshort.diff[s67$nighttime] = NA
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #      Run two filters to reject bad data and make them NA.  Not all variables should   #
  # be checked this way, and we must skip variables whose distribution is too far from    #
  # Gaussian at diurnal cycle or at the daily scale.                                      #
  #---------------------------------------------------------------------------------------#
  print(paste(" + Remove outliers by hour and by day..."))
  for (vv in 1:nvargap){
    #------------------------------------------------------------------------------------#
    #     Copy the settings for this variable to scratch variables.                      #
    #------------------------------------------------------------------------------------#
    this.gap         = vargap[[vv]]
    this.vnam        = this.gap$vari
    this.desc        = this.gap$desc
    this.unit        = this.gap$unit
    this.harm        = this.gap$harm
    this.harm.tback  = this.gap$harm.tback
    this.oban        = this.gap$oban
    this.out.hour    = this.gap$out.hour
    this.out.all     = this.gap$out.all
    this.drift       = this.gap$drift
    this.sw.typevar  = this.gap$sw.typevar
    this.potential   = this.gap$potential
    this.whena.drift = this.gap$whena.drift
    this.whenz.drift = this.gap$whenz.drift
    this.form        = this.gap$form
    #------------------------------------------------------------------------------------#
    
    
    
    #------------------------------------------------------------------------------------#
    #     Remove outliers.                                                               #
    #------------------------------------------------------------------------------------#
    print(paste("   - Variable:",this.vnam,"..."))
    thisvar = s67[[this.vnam]]
    s67[[this.vnam]] = del.outliers( x        = thisvar
                                     , when     = s67$when
                                     , out.hour = this.out.hour
                                     , out.all  = this.out.all
    )#end del.outliers
    #------------------------------------------------------------------------------------#
  }#end for
  #----- Add back the shortwave radiation. -----------------------------------------------#
  s67$sun.rshort.tot [s67$nighttime] = 0.
  s67$sun.rshort.diff[s67$nighttime] = 0.
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #      Delete the wind components in case the wind speed was bad.                       #
  #---------------------------------------------------------------------------------------#
  del               = is.na(s67$atm.vels) & is.finite(s67$atm.vdir)
  s67$atm.uspd[del] = NA
  s67$atm.vspd[del] = NA
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #     Longwave radiation is biased in Km 67.  From a previous analysis it looks like it #
  # is just shifted so we find the median of the bias between the measured night time     #
  # net radiation and the difference between incoming and outgoing longwave radiation.    #
  # The value is very similar to the bias between the Km 67 and and Km 77 or Km 83.       #
  #---------------------------------------------------------------------------------------#
  raw.rldn.mean    = median(s67$rlong.in,na.rm = TRUE)
  oth.rldn.mean    = median(c(full.aws$s77$rlong.in,full.aws$s83$rlong.in)
                            ,na.rm=TRUE)
  
  bias.rnet.night  = median( s67$rlong.in [raw$nighttime] 
                             - s67$rlong.out[raw$nighttime]
                             - s67$rnet     [raw$nighttime]
                             , na.rm = TRUE
  )
  s67$rlong.in     = s67$rlong.in - bias.rnet.night
  fixlist$rlong.in = list(removed.bias = - bias.rnet.night)
  #=======================================================================================#
  #=======================================================================================#
  #=======================================================================================#
  #=======================================================================================#
  #    Some sensors drift away from their calibration, so we check whether to fix the     #
  # drift or not.                                                                         #
  #---------------------------------------------------------------------------------------#
  print(paste("  + Removing drift..."))
  for (vv in 1:nvargap){
    #------------------------------------------------------------------------------------#
    #     Copy the settings for this variable to scratch variables.                      #
    #------------------------------------------------------------------------------------#
    this.gap         = vargap[[vv]]
    this.vnam        = this.gap$vari
    this.desc        = this.gap$desc
    this.unit        = this.gap$unit
    this.harm        = this.gap$harm
    this.harm.tback  = this.gap$harm.tback
    this.oban        = this.gap$oban
    this.out.hour    = this.gap$out.hour
    this.out.all     = this.gap$out.all
    this.drift       = this.gap$drift
    this.quadratic   = this.gap$quadratic
    this.sw.typevar  = this.gap$sw.typevar
    this.potential   = this.gap$potential
    this.whena       = chron(this.gap$whena.drift)
    this.whenz       = chron(this.gap$whenz.drift)
    this.form        = this.gap$form
    #------------------------------------------------------------------------------------#
    
    
    
    #------------------------------------------------------------------------------------#
    #     Check whether to correct the drift ot not.                                     #
    #------------------------------------------------------------------------------------#
    if (this.drift){
      print(paste("   - Variable:",this.vnam,"..."))
      
      #----- Initialise a list that will keep information about the drift correction. --#
      fixlist[[this.vnam]] = list()
      #---------------------------------------------------------------------------------#
      
      
      
      #----- Number of independent sub-periods to correct drift. -----------------------#
      nsubp       = length(this.whena)
      this.period = paste("(",numyears(this.whena),"-"
                          ,numyears(this.whenz),")",sep="")
      #---------------------------------------------------------------------------------#
      
      
      #------ Find out which days are complete. ----------------------------------------#
      num.when           = as.numeric(s67$when)
      drift.correction   = rep(1.0,times=ntimes)
      int.tomonth        = as.numeric(s67$tomonth)
      unique.int.tomonth = unique(int.tomonth)
      unique.tomonth     = chron(unique.int.tomonth)
      #---------------------------------------------------------------------------------#
      
      
      #---------------------------------------------------------------------------------#
      #     Loop over all sub-periods.                                                  #
      #---------------------------------------------------------------------------------#
      for (n in 1:nsubp){
        #----- Find some useful strings. ----------------------------------------------#
        csub = sprintf("%2.2i",n)
        print(paste("     * Period: ",this.period[n],"...",sep=""))
        #------------------------------------------------------------------------------#
        
        
        
        #------------------------------------------------------------------------------#
        #     Check whether this is a radiation type of variable.  If it is, then we   #
        # use only the top 5% relative maximum, otherwise we use all data.             #
        #------------------------------------------------------------------------------#
        if (this.sw.typevar){
          #----- Find the period and which observations to consider. -----------------#
          cosz.thresh   = max(cosz.min, frac.cosz * cos((abs(pi*lat/180)+abs(capri))))
          sel.period    = s67$when >= this.whena[n] & s67$when <= this.whenz[n] 
          sel.fit       = sel.period & s67$cosz > cosz.thresh
          #---------------------------------------------------------------------------#
          
          
          #----- Remove data outside the range. --------------------------------------#
          out           = ! sel.fit
          this.var      = s67[[this.vnam     ]]
          this.pot      = s67[[this.potential]]
          this.use[out] = NA
          this.pot[out] = NA 
          #---------------------------------------------------------------------------#
          
          
          #----- Find the fraction of the total. -------------------------------------#
          this.frac     = this.var / this.pot
          #---------------------------------------------------------------------------#
          
          
          #---------------------------------------------------------------------------#
          #     Find the 95% quantile of the variable for each month, but keep only   #
          # the months that have enough information.                                  #
          #---------------------------------------------------------------------------#
          this.frac.month      = tapply( X     = this.frac
                                         , INDEX = int.tomonth
                                         , FUN   = quantile
                                         , prob  = 0.95
                                         , na.rm = TRUE
          )#tapply
          ok.month             = tapply( X     = is.finite(this.var)
                                         , INDEX = int.tomonth
                                         , FUN   = sum
                                         , na.rm = TRUE
          )#tapply
          tot.month            = tapply( X     = is.finite(this.pot)
                                         , INDEX = int.tomonth
                                         , FUN   = sum
                                         , na.rm = TRUE
          )#tapply
          frac.ok              = ok.month / tot.month
          del                  = frac.ok < 0.50
          del[!is.finite(del)] = TRUE
          this.frac.month[del] = NA
          #---------------------------------------------------------------------------#
          
          
          
          #---------------------------------------------------------------------------#
          #     Find the threshold for each month, and remove the lower 95% of the    #
          # data plus data for months with few measurements.                          #
          #---------------------------------------------------------------------------#
          idx.month    = match(int.tomonth,unique.int.tomonth)
          frac.thresh  = this.frac.month[idx.month]
          #---------------------------------------------------------------------------#
          
          
          
          #---------------------------------------------------------------------------#
          #     Remove the bottom 95% of the data.                                    #
          #---------------------------------------------------------------------------#
          this.ts         = this.frac
          del             = this.frac < frac.thresh
          del[is.na(del)] = TRUE
          this.ts[del]    = NA
          #---------------------------------------------------------------------------#
        }else{
          #---------------------------------------------------------------------------#
          #     Use the entire time series, just scaling by the 95% quantile so the   #
          # method is normalised (uneccesary, just to compare different variables).   #
          #---------------------------------------------------------------------------#
          sel.period    = s67$when >= this.whena[n] & s67$when <= this.whenz[n]
          out           = ! sel.period
          this.use      = s67[[this.vnam]]
          this.use[out] = NA
          this.pot      = quantile(this.use,prob=0.95,na.rm=TRUE)
          this.ts       = this.use / this.pot
          #---------------------------------------------------------------------------#
        }#end if
        #------------------------------------------------------------------------------#
        
        
        
        #------------------------------------------------------------------------------#
        #     Make the data frame.                                                     #
        #------------------------------------------------------------------------------#
        data.in = data.frame(when=as.numeric(s67$when),this.ts=this.ts)
        #----- Find the total number of valid entries. --------------------------------#
        use                 = is.finite(this.ts)
        nuse                = length(use)
        #------------------------------------------------------------------------------#
        
        
        
        #------------------------------------------------------------------------------#
        #     Fit a curve.  First we try a parabolic curve, then we check the          #
        # p-values.  If the quadratic term is significant, keep it, otherwise,         #
        # simplify to a straight line.  If even the straight line is non-significant,  #
        # then we assume that no drift correction is needed.  Regardless the curve,    #
        # we use a robust linear fit, because it is less sensitive to outliers.        #
        #------------------------------------------------------------------------------#
        if (this.quadratic){
          fit.in    = rlm( this.ts ~ 1 + when + I(when^2),data=data.in)
          summ.in   = summary(object=fit.in)
          pvalue.in = 2.0 * pt(-abs(summ.in$coefficients[,3]),df=summ.in$df[2])
          polyfit   = 1 + as.integer(pvalue.in[3] <= pval.max)
        }else{
          polyfit   = 1
        }#end if
        #----- The variable shan't be fitted to a quadratic, try linear. --------------#
        if (polyfit == 1){
          fit.in       = rlm( this.ts ~ 1 + when,data=data.in)
          summ.in      = summary(object=fit.in)
          pvalue.in    = 2*pt(-abs(summ.in$coefficients[,3]),df=summ.in$df[2])
          polyfit      = 0 + as.integer(pvalue.in[2] <= pval.max)
          #----- Linear fit wasn't significant, use a flat line (no drift). ----------#
          if (polyfit == 0){
            fit.in    = rlm( this.ts ~ 1,data=data.in)
            summ.in   = summary(object=fit.in)
            pvalue.in = 2*pt(-abs(summ.in$coefficients[,3]),df=summ.in$df[2])
          }#end if 
        }#end if
        print(paste("       > Adjusted polynomial of order ",polyfit,"...",sep=""))
        #------------------------------------------------------------------------------#
        
        
        
        #----- Find the adjusted R2. --------------------------------------------------#
        ss.err                    = sum(summ.in$residuals^2)
        df.err                    = summ.in$df[2]
        mean.y                    = mean(this.ts,na.rm=TRUE)
        ss.tot                    = sum((this.ts-mean.y)^2,na.rm=TRUE)
        df.tot                    = sum(is.finite(this.ts)) - 1
        r2.in                     = 1 - ss.err * df.tot / (ss.tot * df.err)
        this.pred                 = predict(object=fit.in,newdata = data.in)
        fixlist[[this.vnam]][[n]] = list( whena     = this.whena[n]
                                          , whenz     = this.whenz[n]
                                          , fit.in    = fit.in
                                          , summ.in   = summ.in
                                          , pvalue.in = pvalue.in
                                          , r2.in     = r2.in
        )#end list
        #------------------------------------------------------------------------------#
        
        
        
        
        #------------------------------------------------------------------------------#
        #     Plot the regression line                                                 #
        #------------------------------------------------------------------------------#
        print(paste("     * Plot fitted curve...",sep=""))
        if (plotregression){
          
          #----- Make a directory for the output. ------------------------------------#
          outdrift = paste(outroot,"drift",sep="/")
          if (! file.exists(outdrift)) dir.create(outdrift)
          #---------------------------------------------------------------------------#
          
          
          #----- Select only the time we will plot. ----------------------------------#
          when.now     = s67$when[use]
          hour.now     = s67$hour[use]
          this.ts.now  = this.ts [use]
          #---------------------------------------------------------------------------#
          
          
          
          #----- Set limits. ---------------------------------------------------------#
          xlimit = range(as.numeric(when.now),na.rm=TRUE)
          ylimit = range(this.ts.now,na.rm=TRUE)
          ylimit[2] = ylimit[1] + 1.2 * diff(ylimit)
          #---------------------------------------------------------------------------#
          
          
          
          #----- Find a nice scale for time. -----------------------------------------#
          whenplot     = pretty.time(chron(xlimit),n=8)
          #---------------------------------------------------------------------------#
          
          
          #---------------------------------------------------------------------------#
          #     Set up title,  and axes labels, colour of the data points, and the    #
          # prefix of the file name.                                                  #
          #---------------------------------------------------------------------------#
          if (this.sw.typevar){
            zen.label = sprintf("%2.2i",round(acos(cosz.thresh)*180./pi))
            zen.title = sprintf("%.1f" ,acos(cosz.thresh)*180./pi)
            letitre   = paste  ("Relative ",this.desc," \n"
                                ,"Maximum zenith angle = ",zen.title,sep="")
            lex       = "Time"
            ley       = paste  ("Relative ",this.desc,sep="")
            #----- Colour-code the scatter-plot with the hour of the maximum. -------#
            which.hour = sort(unique(hour.now))
            leg.hour   = sprintf("%2.2i",which.hour)
            rbow.hour  = muitas(n=length(which.hour))
            col.now    = rbow.hour[match(hour.now,which.hour)]
            #------------------------------------------------------------------------#
            
            
            #------------------------------------------------------------------------#
            #    File prefix.                                                        #
            #------------------------------------------------------------------------#
            this.prefix = paste(this.vnam,"-period_",csub,"-zen_",zen.label,sep="")
            #------------------------------------------------------------------------#
          }else{
            letitre   = paste  ("Relative ",this.desc,sep="")
            lex       = "Time"
            ley       = paste  ("Relative ",this.desc,sep="")
            
            #----- Use one colour only. ---------------------------------------------# 
            col.now   = "steelblue"
            #------------------------------------------------------------------------#
            
            
            #------------------------------------------------------------------------#
            #    File prefix.                                                        #
            #------------------------------------------------------------------------#
            this.prefix = paste(this.vnam,"-period_",csub,sep="")
            #------------------------------------------------------------------------#
          }#end if
          #---------------------------------------------------------------------------#
          
          
          
          
          #---------------------------------------------------------------------------#
          #     Retrieve R2 and p-values.                                             #
          #---------------------------------------------------------------------------#
          if (polyfit == 2){
            aa     = sprintf( "%.3f",fit.in$coefficients[1])
            bb     = sprintf("%9.2e",fit.in$coefficients[2])
            cc     = sprintf("%9.2e",fit.in$coefficients[3])
            paa    = sprintf("%9.2e",pvalue.in[1]          )
            pbb    = sprintf("%9.2e",pvalue.in[2]          )
            pcc    = sprintf("%9.2e",pvalue.in[3]          )
            rrfit  = sprintf(" %.3f",r2.in                 )
            xyfit  = substitute( expr = y == aa + bb * x + cc * x^2
                                 , env  = list(aa = aa, bb = bb, cc = cc))
            r2text = substitute( expr = R ^ 2 == r2   , env = list(r2=rrfit)      )
            px     = substitute( p(1,x,x^2) == p(paa,pbb,pcc)
                                 , env  = list( paa=paa,pbb=pbb,pcc=pcc))
          }else if(polyfit == 1){
            aa     = sprintf( "%.3f",fit.in$coefficients[1])
            bb     = sprintf("%9.2e",fit.in$coefficients[2])
            paa    = sprintf("%9.2e",pvalue.in[1]          )
            pbb    = sprintf("%9.2e",pvalue.in[2]          )
            rrfit  = sprintf(" %.3f",r2.in                 )
            xyfit  = substitute( expr = y == aa + bb * x
                                 , env  = list(aa = aa, bb = bb))
            r2text = substitute( expr = R ^ 2 == r2   , env = list(r2=rrfit)      )
            px     = substitute( p(1,x) == p(paa,pbb)
                                 , env  = list( paa=paa,pbb=pbb))
          }else{
            aa     = sprintf( "%.3f",fit.in$coefficients[1])
            paa    = sprintf("%9.2e",pvalue.in[1]          )
            rrfit  = sprintf(" %.3f",r2.in                 )
            xyfit  = substitute( expr = y == aa
                                 , env  = list(aa = aa))
            r2text = substitute( expr = R ^ 2 == r2   , env = list(r2=rrfit)      )
            px     = substitute( p(1) == p(paa)
                                 , env  = list( paa=paa))
          }#end if
          #---------------------------------------------------------------------------#
          
          #---------------------------------------------------------------------------#
          for (o in 1:nout){
            #----- File name and format. --------------------------------------------#
            fichier = paste(outdrift,"/",this.prefix,".",outform[o],sep="")
            if(outform[o] == "x11"){
              X11(width=size$width,height=size$height,pointsize=ptsz)
            }else if(outform[o] == "png"){
              png(filename=fichier,width=size$width*depth,height=size$height*depth
                  ,pointsize=ptsz,res=depth)
            }else if(outform[o] == "eps"){
              postscript(file=fichier,width=size$width,height=size$height
                         ,pointsize=ptsz,paper=paper)
            }#end if
            #------------------------------------------------------------------------#
            
            
            #----- Open plot window. ------------------------------------------------#
            plot(x=when.now,y=this.ts.now,type="n",main=letitre,xlab=lex,ylab=ley
                 ,xlim=xlimit,ylim=ylimit,xaxt="n")
            #----- Plot time axis. --------------------------------------------------#
            axis(side=1,at=whenplot$levels,labels=whenplot$labels,padj=whenplot$padj)
            #------------------------------------------------------------------------#
            #     Make a grid that matches the time, and add beginning and end of    #
            # gap.                                                                   #
            #------------------------------------------------------------------------#
            if (plotgrid){ 
              abline(v=whenplot$levels,h=axTicks(side=2),col="gray76",lty="dotted")
            }#end if
            #----- Plot the model prediction. ---------------------------------------#
            lines(x=s67$when,y=this.pred,col="gray28",lty="solid",lwd=2)
            #----- Plot the points, colours according to times. ---------------------#
            points(x=when.now,y=this.ts.now,pch=16,cex=1.1,col=col.now)
            #----- Plot the legend. -------------------------------------------------#
            if (this.sw.typevar){
              legend(x="topright",inset=0.01,legend=leg.hour,ncol=2
                     ,title="Time [UTC]",pch=16,pt.cex=1.2,col=rbow.hour,bg="white")
            }#end if
            #------------------------------------------------------------------------#
            
            
            #------------------------------------------------------------------------#
            #      Find some good position to plot the fit.                          #
            #------------------------------------------------------------------------#
            xt = xlimit[1] + 0.01*diff(xlimit); yt = ylimit[1] + 0.12*diff(ylimit)
            text(xt,yt,xyfit,adj=c(0,0.5))
            xt = xlimit[1] + 0.01*diff(xlimit); yt = ylimit[1] + 0.06*diff(ylimit)
            text(xt,yt,r2text,adj=c(0,0.5))
            xt = xlimit[1] + 0.01*diff(xlimit); yt = ylimit[1] + 0.00*diff(ylimit)
            text(xt,yt,px,adj=c(0,0.5))
            #------------------------------------------------------------------------#
            
            
            #------------------------------------------------------------------------#
            #      Close the device.                                                 #
            #------------------------------------------------------------------------#
            if (outform[o] == "x11"){
              locator (n=1)
              graphics.off()
            }else{
              graphics.off()
            }#end if
            #------------------------------------------------------------------------#
          }#end for
          #---------------------------------------------------------------------------#
        }#end if
        #------------------------------------------------------------------------------#
        
        
        #------------------------------------------------------------------------------#
        #     Find ratio between the actual variable and the "no drift" variable.      #
        #------------------------------------------------------------------------------#
        print(paste("     * Find the drift correction term...",sep=""))
        new.data                     = data.frame(when=as.numeric(s67$when))
        ref.0                        = match(min(s67$when[sel.period]),s67$when)
        data.0                       = data.frame(when=as.numeric(s67$when[ref.0]))
        month.mult                   = ( predict(object=fit.in,newdata=data.0  )
                                         / predict(object=fit.in,newdata=new.data) )
        drift.correction[sel.period] = month.mult[sel.period]
        #------------------------------------------------------------------------------#
      }#end for
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #     Plot the drift correction time series                                       #
      #---------------------------------------------------------------------------------#
      print(paste("     * Plot the drift correction term...",sep=""))
      if (plotregression){
        
        #----- Make a directory for the output. ---------------------------------------#
        outdrift = paste(outroot,"drift",sep="/")
        if (! file.exists(outdrift)) dir.create(outdrift)
        #------------------------------------------------------------------------------#
        
        
        
        
        #----- Set limits. ------------------------------------------------------------#
        xlimit = range(as.numeric(s67$when),na.rm=TRUE)
        ylimit = range(drift.correction,na.rm=TRUE)
        ylimit[2] = ylimit[1] + 1.2 * diff(ylimit)
        #------------------------------------------------------------------------------#
        
        
        
        #----- Find a nice scale for time. --------------------------------------------#
        whenplot     = pretty.time(chron(xlimit),n=8)
        #------------------------------------------------------------------------------#
        
        
        #------------------------------------------------------------------------------#
        #      Set up title and axes labels, and the file prefix according to the      #
        # type of variable.                                                            #
        #------------------------------------------------------------------------------#
        if (this.sw.typevar){
          zen.label = sprintf("%2.2i",round(acos(cosz.thresh)*180./pi))
          zen.title = sprintf("%.1f" ,acos(cosz.thresh)*180./pi)
          letitre  = paste( "Drift correction for ",this.desc," \n"
                            , "Maximum zenith angle = ",zen.title,sep="")
          lex      = "Time"
          ley      = "Drift multiplication term [---]"
          prefix   = paste(this.vnam,"-drift_correction-zen_",zen.label,"."
                           ,outform[o],sep="")
        }else{
          letitre  = paste( "Drift correction for ",this.desc,sep="")
          lex      = "Time"
          ley      = "Drift multiplication term [---]"
          prefix   = paste(this.vnam,"-drift_correction",sep="")
        }#end if
        #------------------------------------------------------------------------------#
        
        #------------------------------------------------------------------------------#
        for (o in 1:nout){
          #----- File name and format. -----------------------------------------------#
          fichier = paste(outdrift,"/",prefix,".",outform[o],sep="")
          if(outform[o] == "x11"){
            X11(width=size$width,height=size$height,pointsize=ptsz)
          }else if(outform[o] == "png"){
            png(filename=fichier,width=size$width*depth,height=size$height*depth
                ,pointsize=ptsz,res=depth)
          }else if(outform[o] == "eps"){
            postscript(file=fichier,width=size$width,height=size$height
                       ,pointsize=ptsz,paper=paper)
          }#end if
          #---------------------------------------------------------------------------#
          
          
          #----- Open plot window. ---------------------------------------------------#
          plot(x=s67$when,y=drift.correction,type="n",main=letitre,xlab=lex,ylab=ley
               ,xlim=xlimit,ylim=ylimit,xaxt="n")
          #----- Plot time axis. -----------------------------------------------------#
          axis(side=1,at=whenplot$levels,labels=whenplot$labels,padj=whenplot$padj)
          #---------------------------------------------------------------------------#
          #     Make a grid that matches the time, and add beginning and end of gap.  #
          #---------------------------------------------------------------------------#
          if (plotgrid){ 
            abline(v=whenplot$levels,h=axTicks(side=2),col="gray76",lty="dotted")
          }#end if
          lines(x=s67$when,y=drift.correction,col="forestgreen",lty="solid",lwd=2)
          #---------------------------------------------------------------------------#
          
          
          #---------------------------------------------------------------------------#
          #      Close the device.                                                    #
          #---------------------------------------------------------------------------#
          if (outform[o] == "x11"){
            locator (n=1)
            graphics.off()
          }else{
            graphics.off()
          }#end if
          #---------------------------------------------------------------------------#
        }#end for
        
      }#end if
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #     Apply the drift correction to the variable.                                 #
      #---------------------------------------------------------------------------------#
      fixlist[[this.vnam]]$drift.correction = drift.correction
      s67[[this.vnam]]                      = s67[[this.vnam]] * drift.correction
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #     Now that the time series was drift-corrected, we check whether the periods  #
      # must be inter-calibrated.  Again, we decide which statistic to use depending    #
      # on whether it is a radiation type of variable or not.                           #
      #---------------------------------------------------------------------------------#
      print(paste("     * Finding the calibration correction term...",sep=""))
      scale.correction     = rep(1.0,times=ntimes)
      #----- Reference period. ---------------------------------------------------------#
      print(paste("       > Reference period...",sep=""))
      sel.reference        = ( s67$when >= chron(this.whena[1]) 
                               & s67$when <= chron(this.whenz[1]) )
      if (this.sw.typevar){
        #----- Radiation variable.  Pick up the top 5% of the variables. --------------#
        out                   = (! sel.reference ) | s67$cosz <= cosz.thresh
        this.reference        = s67[[this.vnam]] / s67[[this.potential]]
        this.reference[out]   = NA
        top.05.reference      = quantile(this.reference,prob=0.95,na.rm=TRUE)
        top.05                = this.reference >= top.05.reference
        top.05[is.na(top.05)] = FALSE
        mean.reference        = mean(this.reference[top.05],na.rm=TRUE)
        #------------------------------------------------------------------------------#
      }else{
        #----- Other variables.  Take the mean as the reference. ----------------------#
        out                   = (! sel.reference )
        this.reference        = s67[[this.vnam]]
        this.reference[out]   = NA
        mean.reference        = mean(this.reference,na.rm=TRUE)
      }#end if
      #---------------------------------------------------------------------------------#
      
      
      #---------------------------------------------------------------------------------#
      #      Loop over periods.                                                         #
      #---------------------------------------------------------------------------------#
      for (n in 1:nsubp){
        print(paste("       > Period:",this.period[n],"...",sep=""))
        sel.blocknow = ( s67$when >= chron(this.whena[n]) 
                         & s67$when <= chron(this.whenz[n]) )
        
        #------------------------------------------------------------------------------#
        #    Find the equivalent statistic for this period.                            #
        #------------------------------------------------------------------------------#
        if (this.sw.typevar){
          #----- Radiation variable.  Pick up the top 5% of the variables. -----------#
          out                   = (! sel.blocknow ) | s67$cosz <= cosz.thresh
          this.blocknow         = s67[[this.vnam]] / s67[[this.potential]]
          this.blocknow[out]    = NA
          top.05.blocknow       = quantile(this.blocknow,prob=0.95,na.rm=TRUE)
          top.05                = this.blocknow >= top.05.blocknow
          top.05[is.na(top.05)] = FALSE
          mean.blocknow         = mean(this.blocknow[top.05],na.rm=TRUE)
        }else{
          #----- Other variables.  Take the mean as the reference. -------------------#
          out                   = (! sel.blocknow )
          this.blocknow         = s67[[this.vnam]]
          this.blocknow[out]    = NA
          mean.blocknow         = mean(this.blocknow,na.rm=TRUE)
        }#end if
        #------------------------------------------------------------------------------#
        scale.correction[sel.blocknow] = mean.reference / mean.blocknow
      }#end for
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #     Make a calibration factor.                                                  #
      #---------------------------------------------------------------------------------#
      fixlist[[this.vnam]]$scale.correction = scale.correction
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #     Correct the time series.                                                    #
      #---------------------------------------------------------------------------------#
      s67[[this.vnam]] = s67[[this.vnam]] * scale.correction
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #      Delete outliers.  As usual, check whether it is a shortwave radiation type #
      # of variables.                                                                   #
      #---------------------------------------------------------------------------------#
      print(paste("     * Delete new outliers...",sep=""))
      if (this.sw.typevar){
        tmp                           = s67[[this.vnam]]
        tmp[! s67$daytime]            = NA
        tmp                           = del.outliers( x        = tmp
                                                      , when     = s67$when
                                                      , out.hour = TRUE
                                                      , out.all  = FALSE
        )#del.outliers
        s67[[this.vnam]][s67$daytime] = tmp[s67$daytime]
      }else{
        s67[[this.vnam]]              = del.outliers( x        = s67[[this.vnam]]
                                                      , when     = s67$when
                                                      , out.hour = TRUE
                                                      , out.all  = FALSE
        )#del.outliers
      }#end if
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      print(paste("     * Plot box plots of the periods...",sep=""))
      if (plotregression){
        #------------------------------------------------------------------------------#
        #       Run a t test to compare the periods.                                   #
        #------------------------------------------------------------------------------#
        h.null  = substitute( expr = H[0] == x
                              , env  = list(x = "Means is the same as first period"))
        period.this = list()
        pval.text  = list()
        msd.text   = list()
        for (n in 1:nsubp){
          if (this.sw.typevar){
            sel             = ( s67$when >= chron(this.whena[n]) 
                                & s67$when <= chron(this.whenz[n]) 
                                & s67$cosz >= cosz.thresh )
          }else{
            sel             = ( s67$when >= chron(this.whena[n]) 
                                & s67$when <= chron(this.whenz[n]) )
          }#end if
          period.this[[n]] = s67[[this.vnam]][sel]
          same             = t.test( x = period.this[[n]]
                                     , y = period.this[[1]])
          psame            = same$p.value
          mean.this        = mean(period.this[[n]],na.rm=TRUE) 
          sdev.this        = sd  (period.this[[n]],na.rm=TRUE)
          pval.text[[n]]   = substitute( expr = p[H[0]] == pp
                                         , env  = list( pp = sprintf("%9.2e",psame)))
          msd.text[[n]]    = substitute( expr = mu(sigma) == rbar(rsig)
                                         , env  = list( rbar = sprintf("%.1f",mean.this)
                                                        , rsig = sprintf("%.1f",sdev.this)
                                         )#end list
          )#end substitute
        }#end for
        ylimit    = range(period.this,na.rm=TRUE)
        ylimit[2] = ylimit[2] + 0.2 * (ylimit[2] - ylimit[1])
        
        #------------------------------------------------------------------------------#
        #    Plot a box-plot with the comparison.                                      #
        #------------------------------------------------------------------------------#
        for (o in 1:nout){
          #----- File name and format. -----------------------------------------------#
          if (this.sw.typevar){
            fichier = paste(outdrift,"/box_",this.vnam,"-zen_",zen.label
                            ,".",outform[o],sep="")
          }else{
            fichier = paste(outdrift,"/box_",this.vnam,".",outform[o],sep="")
          }#end if
          if(outform[o] == "x11"){
            X11(width=size$width,height=size$height,pointsize=ptsz)
          }else if(outform[o] == "png"){
            png(filename=fichier,width=size$width*depth,height=size$height*depth
                ,pointsize=ptsz,res=depth)
          }else if(outform[o] == "eps"){
            postscript(file=fichier,width=size$width,height=size$height
                       ,pointsize=ptsz,paper=paper)
          }#end if
          #---------------------------------------------------------------------------#
          
          
          #---------------------------------------------------------------------------#
          #     Set title and axes labels.                                            #
          #---------------------------------------------------------------------------#
          if (this.sw.typevar){
            letitre = paste("Box plot of ",this.desc,"\n"
                            ,paste("Maximum zenith angle = ",zen.title,zep="")
                            ,sep="")
          }else{
            letitre = paste("Box plot of ",this.desc,sep="")
          }#end if
          lexlab  = "Periods"
          leylab  = paste(this.desc,this.unit,sep=" ")
          #---------------------------------------------------------------------------#
          
          
          #----- Plot window and a grid. ---------------------------------------------#
          boxplot(x=period.this,names=this.period,col="gray39"
                  ,main=letitre,xlab=lexlab,ylab=leylab,notch=TRUE,ylim=ylimit)
          #---------------------------------------------------------------------------#
          
          
          #---------------------------------------------------------------------------#
          #      Find some good position to plot the fit.                             #
          #---------------------------------------------------------------------------#
          xt = (nsubp/2.0); yt = ylimit[1] + 1.00 * diff(ylimit)
          text(xt,yt,h.null,adj=c(0.5,0.5))
          
          for (n in 1:nsubp){
            xt = n; yt = ylimit[1] + 0.93 * diff(ylimit)
            text(xt,yt,pval.text[[n]],adj=c(0.5,0.5))
            xt = n; yt = ylimit[1] + 0.88 * diff(ylimit)
            text(xt,yt,msd.text[[n]],adj=c(0.5,0.5))
          }#end for
          #---------------------------------------------------------------------------#
          
          
          #---------------------------------------------------------------------------#
          #      Close the device.                                                    #
          #---------------------------------------------------------------------------#
          if (outform[o] == "x11"){
            locator (n=1)
            graphics.off()
          }else{
            graphics.off()
          }#end if
          #---------------------------------------------------------------------------#
        }#end for
        #------------------------------------------------------------------------------#
      }#end if
      #---------------------------------------------------------------------------------#
    }#end if
    #------------------------------------------------------------------------------------#
  }#end for
  #---------------------------------------------------------------------------------------#
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #      The radiation data from Km 67 looks reasonable for most of the time, but it has  #
  # issues.  Here we will remove data points and/or periods that we don't believe.        #
  #---------------------------------------------------------------------------------------#
  print(" + Remove suspicious incoming shortwave radiation...")
  s67 = del.bad.rshort(dat=s67)
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #     Gap-filling with redundant variables.  This is the preferred method because it    #
  # uses other data available from the same site.                                         #
  #---------------------------------------------------------------------------------------#
  if (use.similar){
    
    print( " + Preliminary gap-filling using redundant variables from the site...")
    #------------------------------------------------------------------------------------#
    #     Now that PAR was drift-corrected, we find the expected rshort given the        #
    # incoming PAR, and fill in the data with this information.  We also use the ratio   #
    # between the observed shortwave radiation and the obtained by the model to correct  #
    # PAR.                                                                               #
    #------------------------------------------------------------------------------------#
    print ("   - Using PAR to estimate incoming shortwave...")
    
    #----- Make data frame with variables we judge relevant. -------------------------#
    rsbdown = rshort.bdown( rad.in   = s67$par.in
                            , atm.prss = ref.prss + 0. * s67$cosz
                            , cosz     = s67$cosz
                            , rad.type = "par")
    
    #----- Find the predicted rshort, and the save the model. ------------------------#
    rshort.in.wn85       = rsbdown$rshort.full
    #---------------------------------------------------------------------------------#
    
    
    
    #---------------------------------------------------------------------------------#
    #     Make the data frames.                                                       #
    #---------------------------------------------------------------------------------#
    both      = is.finite(rshort.in.wn85) & is.finite(s67$rshort.in) & s67$daytime
    nboth     = sum(both,na.rm=TRUE)
    colfit    = cloudy(n=nboth)
    data.in   = data.frame( rshort.in.wn85 = rshort.in.wn85 [both]
                            , cosz           = s67$cosz       [both]
                            , rshort.in.drf  = s67$rshort.in  [both]
    ) # end data.frame
    idx = order(data.in$rshort.in.wn85,na.last=TRUE,decreasing=FALSE)
    data.pred = data.frame( rshort.in.wn85 = data.in$rshort.in.wn85 [idx]
                            , cosz           = data.in$cosz           [idx]
    ) # end data.frame
    #---------------------------------------------------------------------------------#
    
    
    
    #---------------------------------------------------------------------------------#
    #     Fit a line using time crossing zero.                                        #
    #---------------------------------------------------------------------------------#
    fit.in    = rlm(rshort.in.drf ~ rshort.in.wn85 * cosz,data=data.in)
    summ.in   = summary(object=fit.in)
    pvalue.in = 2. * pt(-abs(summ.in$coefficients[,3]),df=summ.in$df[2])
    #---------------------------------------------------------------------------------#
    
    
    
    #----- Find the adjusted R2. -----------------------------------------------------#
    ss.err                  = sum(summ.in$residuals^2)
    df.err                  = summ.in$df[2]
    mean.y                  = mean(data.in$rshort.in.drf,na.rm=TRUE)
    ss.tot                  = sum((data.in$rshort.in.drf-mean.y)^2,na.rm=TRUE)
    df.tot                  = sum(is.finite(data.in$rshort.in.drf)) - 1
    r2.in                   = 1.0 - ss.err * df.tot / (ss.tot * df.err)
    data.pred$rshort.in.drf = predict(object=fit.in,newdata = data.pred)
    fixlist$rshort.in       = list()
    fixlist$rshort.in$model = list( fit       = fit.in
                                    , summ      = summ.in
                                    , pvalue.in = pvalue.in
                                    , r2.in     = r2.in
    )#end list
    #---------------------------------------------------------------------------------#
    
    
    
    
    #---------------------------------------------------------------------------------#
    #     Retrieve R2 and p-value of slope.                                           #
    #---------------------------------------------------------------------------------#
    aa     = fit.in$coefficients[1]
    bb     = fit.in$coefficients[2]
    cc     = fit.in$coefficients[3]
    dd     = fit.in$coefficients[4]
    pa     = pvalue.in          [1]
    pb     = pvalue.in          [2]
    pc     = pvalue.in          [3]
    pd     = pvalue.in          [4]
    xyfit  = substitute( expr = y == aa + bb * x + cc * z + dd * x * z
                         , env  = list( aa = sprintf("%9.2e",aa)
                                        , bb = sprintf("%9.2e",bb)
                                        , cc = sprintf("%9.2e",cc)
                                        , dd = sprintf("%9.2e",dd) ) )
    r2text = substitute( expr = R ^ 2 == r2
                         , env  = list(r2=sprintf("%.3f",r2.in)) )
    ppval  = substitute( p(0,x,z,xz) == p(pa,pb,pc,pd)
                         , env  = list( pa = sprintf("%9.2e",pa)
                                        , pb = sprintf("%9.2e",pb)
                                        , pc = sprintf("%9.2e",pc)
                                        , pd = sprintf("%9.2e",pd) ) )
    #---------------------------------------------------------------------------------#
    
    
    #---------------------------------------------------------------------------------#
    #       Plot the model fitting.                                                   #
    #---------------------------------------------------------------------------------#
    if (plotregression){
      
      
      zen.label = sprintf("%2.2i",round(acos(cosz.thresh)*180./pi))
      zen.title = sprintf("%.1f" ,acos(cosz.thresh)*180./pi)
      
      
      #----- Set limits. ------------------------------------------------------------#
      xlimit = range(data.in$rshort.in.wn85,na.rm=TRUE)
      ylimit = range(data.in$rshort.in.drf,na.rm=TRUE)
      ylimit[2] = ylimit[1] + 1.2 * diff(ylimit)
      #------------------------------------------------------------------------------#
      
      
      for (o in 1:nout){
        #----- File name and format. -----------------------------------------------#
        fichier = paste(outroot,"/rshort-lm-zen_",zen.label,".",outform[o],sep="")
        if(outform[o] == "x11"){
          X11(width=size$width,height=size$height,pointsize=ptsz)
        }else if(outform[o] == "png"){
          png(filename=fichier,width=size$width*depth,height=size$height*depth
              ,pointsize=ptsz,res=depth)
        }else if(outform[o] == "eps"){
          postscript(file=fichier,width=size$width,height=size$height
                     ,pointsize=ptsz,paper=paper)
        }#end if
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #     Set title and axes labels.                                            #
        #---------------------------------------------------------------------------#
        letitre = paste("Incoming shortwave radiation [W/m2]"
                        ,"Time goes from blue to gray"
                        ,paste("Maximum zenith angle = ",zen.title,zep="")
                        ,sep="\n")
        lexlab  = "Drift-corrected, PAR based estimate using Weiss-Norman (1985)"
        leylab  = "Observed data from David R. Fitzjarrald's instrument"
        #---------------------------------------------------------------------------#
        
        
        #----- Plot window and a grid. ---------------------------------------------#
        plot  (x=data.in$rshort.in.wn85,y=data.in$rshort.in.drf,type="n"
               ,main=letitre,xlab=lexlab,ylab=leylab,xlim=xlimit,ylim=ylimit)
        grid  (col="gray63",lty="solid")
        #---------------------------------------------------------------------------#
        
        
        
        #---------------------------------------------------------------------------#
        #      Plot points, the 1:1 line, and the linear fit.                       #
        #---------------------------------------------------------------------------#
        points(x=data.in$rshort.in.wn85,y=data.in$rshort.in.drf,type="p",col=colfit
               ,pch=16)
        abline(a=0,b=1,col="goldenrod",lwd=2,lty="dashed")
        lines (x=data.pred$rshort.in.wn85,y=data.pred$rshort.in.drf
               ,col="red3",lty="solid",lwd=2)
        #----- Legend for the lines. -----------------------------------------------#
        legend("topleft",inset=0.01,legend=c("1:1 line","Predicted values")
               ,bg="white",col=c("goldenrod","red3"),lwd=2,lty=c("dashed","solid"))
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #      Find some good position to plot the fit.                             #
        #---------------------------------------------------------------------------#
        xt = xlimit[1] + 1.02 * diff(xlimit); yt = ylimit[1] + 1.00 * diff(ylimit)
        text(xt,yt,xyfit,adj=c(1,0.5))
        xt = xlimit[1] + 1.02 * diff(xlimit); yt = ylimit[1] + 0.95 * diff(ylimit)
        text(xt,yt,r2text,adj=c(1,0.5))
        xt = xlimit[1] + 1.02 * diff(xlimit); yt = ylimit[1] + 0.90 * diff(ylimit)
        text(xt,yt,ppval,adj=c(1,0.5))
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #      Close the device.                                                    #
        #---------------------------------------------------------------------------#
        if (outform[o] == "x11"){
          locator (n=1)
          graphics.off()
        }else{
          graphics.off()
        }#end if
        #---------------------------------------------------------------------------#
      }#end for
      #------------------------------------------------------------------------------#
      
      
      #------------------------------------------------------------------------------#
      #   Now we plot the time series with and without drift.                        #
      #------------------------------------------------------------------------------#
      
      #----- Set limits. ------------------------------------------------------------#
      xlimit = range(s67$when,na.rm=TRUE)
      ylimit = range(c(raw$par.in,s67$par.in),na.rm=TRUE)
      ylimit[2] = ylimit[1] + 1.2 * diff(ylimit)
      whenplot  = pretty.time(s67$when,n=10)
      #------------------------------------------------------------------------------#
      
      
      for (o in 1:nout){
        #----- File name and format. -----------------------------------------------#
        fichier = paste(outroot,"/par_detrend-zen_",zen.label,".",outform[o],sep="")
        if(outform[o] == "x11"){
          X11(width=size$width,height=size$height,pointsize=ptsz)
        }else if(outform[o] == "png"){
          png(filename=fichier,width=size$width*depth,height=size$height*depth
              ,pointsize=ptsz,res=depth)
        }else if(outform[o] == "eps"){
          postscript(file=fichier,width=size$width,height=size$height
                     ,pointsize=ptsz,paper=paper)
        }#end if
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #     Set title and axes labels.                                            #
        #---------------------------------------------------------------------------#
        letitre = paste("Time series of incoming PAR"
                        ,paste("Maximum zenith angle = ",zen.title,zep="")
                        ,sep="\n")
        lexlab  = "Time (UTC)"
        leylab  = "PAR [W/m2]"
        #---------------------------------------------------------------------------#
        
        
        #----- Plot window and a grid. ---------------------------------------------#
        plot  (x=s67$when,y=s67$par.in,type="n"
               ,main=letitre,xlab=lexlab,ylab=leylab,xlim=xlimit,ylim=ylimit
               ,xaxt="n")
        #----- Plot time axis. -----------------------------------------------------#
        axis(side=1,at=whenplot$levels,labels=whenplot$labels,padj=whenplot$padj)
        #---------------------------------------------------------------------------#
        #     Make a grid that matches the time, and add beginning and end of gap.  #
        #---------------------------------------------------------------------------#
        if (plotgrid){ 
          abline(v=whenplot$levels,h=axTicks(side=2),col="gray76",lty="dotted")
        }#end if
        #---------------------------------------------------------------------------#
        
        
        
        #---------------------------------------------------------------------------#
        #      Plot points, the 1:1 line, and the linear fit.                       #
        #---------------------------------------------------------------------------#
        lines(x=s67$when,y=s67$par.in,type="l",col="deepskyblue")
        lines(x=s67$when,y=raw$par.in,type="l",col="midnightblue")
        #----- Legend for the lines. -----------------------------------------------#
        legend("topleft",inset=0.01,legend=c("Original","Detrended"),bg="white"
               ,col=c("midnightblue","deepskyblue"),lwd=2)
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #      Close the device.                                                    #
        #---------------------------------------------------------------------------#
        if (outform[o] == "x11"){
          locator (n=1)
          graphics.off()
        }else{
          graphics.off()
        }#end if
        #---------------------------------------------------------------------------#
      }#end for
      #------------------------------------------------------------------------------#
    }#end if
    #---------------------------------------------------------------------------------#
    
    #------ Predict shortwave radiation from PAR. ------------------------------------#
    
    data.pred   = data.frame( rshort.in.wn85 = rshort.in.wn85
                              , cosz           = s67$cosz
    ) # end data.frame
    data.pred$rshort.in.drf    = predict(object = fit.in, newdata=data.pred)
    miss                       = ( s67$daytime
                                   & data.pred$rshort.in.drf >= 0.
                                   & data.pred$rshort.in.drf <= s67$rshort.pot
                                   & is.na(s67$rshort.in)
                                   & is.finite(s67$par.in))
    miss[is.na(miss)]          = FALSE
    
    s67$rshort.in      [miss]    = data.pred$rshort.in.drf[miss]
    s67$gfflg.rshort.in[miss]    = -1
    s67$gferr.rshort.in[miss]    = summ.in$sigma
    fixlist$rshort.in            = list()
    #---------------------------------------------------------------------------------#
    
    
    
    #---------------------------------------------------------------------------------#
    #      Delete outliers.                                                           #
    #---------------------------------------------------------------------------------#
    s67$rshort.in[s67$nighttime] = NA
    s67$rshort.in                = del.outliers( x        = s67$rshort.in
                                                 , when     = s67$when
                                                 , out.hour = TRUE
                                                 , out.all  = FALSE
    )#end del.outliers
    s67$rshort.in[s67$nighttime] = 0.
    fixlist$rshort.in$gap.filled = miss & is.finite(s67$rshort.in)
    #---------------------------------------------------------------------------------#
    #------------------------------------------------------------------------------------#
    
    
    
    
    
    #------------------------------------------------------------------------------------#
    #     Find a line that relates Aspirated temperature to ambient temperature.         #
    #------------------------------------------------------------------------------------#
    print ("   - Finding a linear model relating ambient and aspired temperature...")
    
    
    
    #---------------------------------------------------------------------------------#
    #     Make the data frames.                                                       #
    #---------------------------------------------------------------------------------#
    both      = is.finite(s67$atm.tmp) & is.finite(s67$atm.tamb)
    nboth     = sum(both,na.rm=TRUE)
    data.in   = data.frame( atm.tmp  = s67$atm.tmp [both]
                            , atm.tamb = s67$atm.tamb[both]
    ) # end data.frame
    data.pred = data.frame( atm.tamb = s67$atm.tamb)
    data.plot = data.frame( atm.tamb = seq( from = min(s67$atm.tamb[both])
                                            , to   = max(s67$atm.tamb[both])
                                            , length.out = 1000 )
    ) # end data.frame
    #---------------------------------------------------------------------------------#
    
    
    
    #---------------------------------------------------------------------------------#
    #     Fit a line using time crossing zero.                                        #
    #---------------------------------------------------------------------------------#
    fit.in    = rlm(atm.tmp ~ atm.tamb,data=data.in)
    summ.in   = summary(object=fit.in)
    pvalue.in = 2. * pt(-abs(summ.in$coefficients[,3]),df=summ.in$df[2])
    #---------------------------------------------------------------------------------#
    
    
    
    #----- Find the adjusted R2. -----------------------------------------------------#
    ss.err                  = sum(summ.in$residuals^2)
    df.err                  = summ.in$df[2]
    mean.y                  = mean(data.in$atm.tmp,na.rm=TRUE)
    ss.tot                  = sum((data.in$atm.tmp-mean.y)^2,na.rm=TRUE)
    df.tot                  = nuse-1
    r2.in                   = 1.0 - ss.err * df.tot / (ss.tot * df.err)
    data.plot$atm.tmp       = predict(object=fit.in,newdata = data.plot)
    data.pred$atm.tmp       = predict(object=fit.in,newdata = data.pred)
    fixlist$atm.tmp         = list()
    fixlist$atm.tmp$model   = list( fit       = fit.in
                                    , summ      = summ.in
                                    , pvalue.in = pvalue.in
                                    , r2.in     = r2.in
    )#end list
    #---------------------------------------------------------------------------------#
    
    
    
    
    #---------------------------------------------------------------------------------#
    #     Retrieve R2 and p-value of slope.                                           #
    #---------------------------------------------------------------------------------#
    aa     = sprintf("%.3f" ,fit.in$coefficients[1])
    bb     = sprintf("%.3f" ,fit.in$coefficients[2])
    r2     = sprintf("%.3f" ,summ.in$adj.r.squared )
    pa     = sprintf("%9.2e",pvalue.in[1])
    pb     = sprintf("%9.2e",pvalue.in[2])
    xyfit  = substitute( expr = y == aa + bb * x   , env  = list( aa = aa, bb = bb) )
    r2text = substitute( expr = R ^ 2 == r2        , env  = list( r2 = r2.in      ) )
    ppval  = substitute( expr = p(1,x) == p(pa,pb) , env  = list( pa = pa, pb = pb) )
    #---------------------------------------------------------------------------------#
    
    
    #---------------------------------------------------------------------------------#
    #       Plot the model fitting.                                                   #
    #---------------------------------------------------------------------------------#
    if (plotregression){
      
      #----- Set limits. ------------------------------------------------------------#
      xlimit = range(data.in$atm.tamb-t00,na.rm=TRUE)
      ylimit = range(data.in$atm.tmp-t00,na.rm=TRUE)
      ylimit[2] = ylimit[1] + 1.2 * diff(ylimit)
      #------------------------------------------------------------------------------#
      
      for (o in 1:nout){
        #----- File name and format. -----------------------------------------------#
        fichier = paste(outroot,"/tamb2tmp-lm.",outform[o],sep="")
        if(outform[o] == "x11"){
          X11(width=size$width,height=size$height,pointsize=ptsz)
        }else if(outform[o] == "png"){
          png(filename=fichier,width=size$width*depth,height=size$height*depth
              ,pointsize=ptsz,res=depth)
        }else if(outform[o] == "eps"){
          postscript(file=fichier,width=size$width,height=size$height
                     ,pointsize=ptsz,paper=paper)
        }#end if
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #     Set title and axes labels.                                            #
        #---------------------------------------------------------------------------#
        letitre = paste("Air temperature model")
        lexlab  = "Ambient temperature [degC]"
        leylab  = "Aspirated temperature [degC]"
        #---------------------------------------------------------------------------#
        
        
        #----- Plot window and a grid. ---------------------------------------------#
        plot  (x=data.in$atm.tamb-t00,y=data.in$atm.tmp-t00,type="n"
               ,main=letitre,xlab=lexlab,ylab=leylab)
        grid  (col="gray63",lty="solid")
        #---------------------------------------------------------------------------#
        
        
        
        #---------------------------------------------------------------------------#
        #      Plot points, the 1:1 line, and the linear fit.                       #
        #---------------------------------------------------------------------------#
        points(x=data.in$atm.tamb-t00,y=data.in$atm.tmp-t00,type="p",col="sienna"
               ,pch=16)
        abline(a=0,b=1,col="goldenrod",lwd=2,lty="dashed")
        lines (x=data.plot$atm.tamb-t00,y=data.plot$atm.tmp-t00
               ,col="red3",lty="solid",lwd=2)
        #----- Legend for the lines. -----------------------------------------------#
        legend("topleft",inset=0.01,legend=c("1:1 line","Linear fit"),bg="white"
               ,col=c("goldenrod","red3"),lwd=2,lty=c("dashed","solid"))
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #      Find some good position to plot the fit.                             #
        #---------------------------------------------------------------------------#
        xt = xlimit[1] + 0.99 * diff(xlimit); yt = ylimit[1] + 0.10 * diff(ylimit)
        text(xt,yt,xyfit,adj=c(1,0.5))
        xt = xlimit[1] + 0.99 * diff(xlimit); yt = ylimit[1] + 0.05 * diff(ylimit)
        text(xt,yt,r2text,adj=c(1,0.5))
        xt = xlimit[1] + 0.99 * diff(xlimit); yt = ylimit[1] + 0.00 * diff(ylimit)
        text(xt,yt,ppval,adj=c(1,0.5))
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #      Close the device.                                                    #
        #---------------------------------------------------------------------------#
        if (outform[o] == "x11"){
          locator (n=1)
          graphics.off()
        }else{
          graphics.off()
        }#end if
      }#end for
    }#end if
    #---------------------------------------------------------------------------------#
    
    
    
    #------ Apply the linear fit to fill some data, then check for new outliers. -----#
    miss                       = is.na  (s67$atm.tmp) & is.finite(s67$atm.tamb)
    s67$atm.tmp      [miss]    = data.pred$atm.tmp[miss]
    s67$gfflg.atm.tmp[miss]    = -1
    s67$gferr.atm.tmp[miss]    = summ.in$sigma
    s67$atm.tmp                = del.outliers( x        = s67$atm.tmp
                                               , when     = s67$when
                                               , out.hour = TRUE
                                               , out.all  = FALSE
    )#end del.outliers
    fixlist$atm.tmp$gap.filled = miss & is.finite(s67$atm.tmp)
    #---------------------------------------------------------------------------------#
    #------------------------------------------------------------------------------------#
    
    
    
    
    #------------------------------------------------------------------------------------#
    #     During the night, net radiation is just the difference between incoming and    #
    # outgoing radiation, and it is a far better estimator than any other model around.  #
    #                                                                                    #
    #------------------------------------------------------------------------------------#
    cat("   - Using net radiation to estimate incoming longwave at night...","\n")
    #---------------------------------------------------------------------------------#
    #     Make the data frames.                                                       #
    #---------------------------------------------------------------------------------#
    both      = ( is.finite(s67$rnet)    & is.finite(s67$rlong.in)
                  & is.finite(s67$atm.tmp) & s67$nighttime           )
    nboth     = sum(both,na.rm=TRUE)
    colfit    = cloudy(n=nboth)
    data.in   = data.frame( rlong.in  = s67$rlong.in [both]
                            , rnet      = s67$rnet     [both]
                            , bbeq      = stefan * ( s67$atm.tmp[both] )^4
    ) # end data.frame
    idx = order(data.in$rlong.in,na.last=TRUE,decreasing=FALSE)
    data.pred = data.frame( rnet      = data.in$rnet [idx]
                            , bbeq      = data.in$bbeq [idx]
    ) # end data.frame
    #---------------------------------------------------------------------------------#
    
    
    
    #---------------------------------------------------------------------------------#
    #     Fit a line using time crossing zero.                                        #
    #---------------------------------------------------------------------------------#
    fit.in    = rlm(rlong.in ~ rnet + bbeq,data=data.in)
    summ.in   = summary(object=fit.in)
    pvalue.in = 2. * pt(-abs(summ.in$coefficients[,3]),df=summ.in$df[2])
    #---------------------------------------------------------------------------------#
    
    
    
    #----- Find the adjusted R2. -----------------------------------------------------#
    ss.err                  = sum(summ.in$residuals^2)
    df.err                  = summ.in$df[2]
    mean.y                  = mean(data.in$rlong.in,na.rm=TRUE)
    ss.tot                  = sum((data.in$rlong.in-mean.y)^2,na.rm=TRUE)
    df.tot                  = sum(is.finite(data.in$rlong.in)) - 1
    r2.in                   = 1.0 - ss.err * df.tot / (ss.tot * df.err)
    data.pred$rlong.in      = predict(object=fit.in,newdata = data.pred)
    fixlist$rlong.in        = list()
    fixlist$rlong.in$model  = list( fit       = fit.in
                                    , summ      = summ.in
                                    , pvalue.in = pvalue.in
                                    , r2.in     = r2.in
    )#end list
    #---------------------------------------------------------------------------------#
    
    
    
    
    #---------------------------------------------------------------------------------#
    #     Retrieve R2 and p-value of slope.                                           #
    #---------------------------------------------------------------------------------#
    aa     = fit.in$coefficients[1]
    bb     = fit.in$coefficients[2]
    cc     = fit.in$coefficients[3]
    pa     = pvalue.in          [1]
    pb     = pvalue.in          [2]
    pc     = pvalue.in          [3]
    xyfit  = substitute( expr = y == aa + bb * x + cc * z
                         , env  = list( aa = sprintf("%9.2e",aa)
                                        , bb = sprintf("%9.2e",bb)
                                        , cc = sprintf("%9.2e",cc) ) )
    r2text = substitute( expr = R ^ 2 == r2
                         , env  = list(r2=sprintf("%.3f",r2.in)) )
    ppval  = substitute( p(0,x,z) == p(pa,pb,pc)
                         , env  = list( pa = sprintf("%9.2e",pa)
                                        , pb = sprintf("%9.2e",pb)
                                        , pc = sprintf("%9.2e",pc) ) )
    #---------------------------------------------------------------------------------#
    
    
    #---------------------------------------------------------------------------------#
    #       Plot the model fitting.                                                   #
    #---------------------------------------------------------------------------------#
    if (plotregression){
      
      
      #----- Set limits. ------------------------------------------------------------#
      xlimit = range(data.in$rnet    ,na.rm=TRUE)
      ylimit = range(data.in$rlong.in,na.rm=TRUE)
      ylimit[2] = ylimit[1] + 1.2 * diff(ylimit)
      #------------------------------------------------------------------------------#
      
      
      for (o in 1:nout){
        #----- File name and format. -----------------------------------------------#
        fichier = paste(outroot,"/rlong-lm.",outform[o],sep="")
        if(outform[o] == "x11"){
          X11(width=size$width,height=size$height,pointsize=ptsz)
        }else if(outform[o] == "png"){
          png(filename=fichier,width=size$width*depth,height=size$height*depth
              ,pointsize=ptsz,res=depth)
        }else if(outform[o] == "eps"){
          postscript(file=fichier,width=size$width,height=size$height
                     ,pointsize=ptsz,paper=paper)
        }else if(outform[o] == "pdf"){
          pdf(file=fichier,onefile=FALSE,width=size$width,height=size$height
              ,pointsize=ptsz,paper=paper)
        }#end if
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #     Set title and axes labels.                                            #
        #---------------------------------------------------------------------------#
        letitre = paste("Night time Incoming longwave radiation [W/m2]"
                        ,"Time goes from blue to gray"
                        ,sep="\n")
        lexlab  = "Nighttime net radiation"
        leylab  = "Observed data from David R. Fitzjarrald's instrument"
        #---------------------------------------------------------------------------#
        
        
        #----- Plot window and a grid. ---------------------------------------------#
        plot  (x=data.in$rnet,y=data.in$rlong.in.drf,type="n"
               ,main=letitre,xlab=lexlab,ylab=leylab,xlim=xlimit,ylim=ylimit)
        grid  (col="gray63",lty="solid")
        #---------------------------------------------------------------------------#
        
        
        
        #---------------------------------------------------------------------------#
        #      Plot points, the 1:1 line, and the linear fit.                       #
        #---------------------------------------------------------------------------#
        points(x=data.in$rnet,y=data.in$rlong.in,type="p",col=colfit,pch=16)
        abline(a=0,b=1,col="goldenrod",lwd=2,lty="dashed")
        points(x=data.pred$rnet,y=data.pred$rlong.in,col="red3",pch=16,cex=0.7)
        #----- Legend for the lines. -----------------------------------------------#
        legend("topleft",inset=0.01,legend=c("1:1 line","Predicted values")
               ,bg="white",col=c("goldenrod","red3"),lwd=2,lty=c("dashed","solid"))
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #      Find some good position to plot the fit.                             #
        #---------------------------------------------------------------------------#
        xt = xlimit[1] + 1.02 * diff(xlimit); yt = ylimit[1] + 1.00 * diff(ylimit)
        text(xt,yt,xyfit,adj=c(1,0.5))
        xt = xlimit[1] + 1.02 * diff(xlimit); yt = ylimit[1] + 0.95 * diff(ylimit)
        text(xt,yt,r2text,adj=c(1,0.5))
        xt = xlimit[1] + 1.02 * diff(xlimit); yt = ylimit[1] + 0.90 * diff(ylimit)
        text(xt,yt,ppval,adj=c(1,0.5))
        #---------------------------------------------------------------------------#
        
        
        #---------------------------------------------------------------------------#
        #      Close the device.                                                    #
        #---------------------------------------------------------------------------#
        if (outform[o] == "x11"){
          locator (n=1)
          graphics.off()
        }else{
          graphics.off()
        }#end if
        #---------------------------------------------------------------------------#
      }#end for
      #------------------------------------------------------------------------------#
    }#end if
    #---------------------------------------------------------------------------------#
    
    
    
    #------ Predict shortwave radiation from PAR. ------------------------------------#
    data.pred                 = data.frame( rnet = s67$rnet
                                            , bbeq = stefan * s67$atm.tmp^4
    ) # end data.frame
    data.pred$rlong.in        = predict(object = fit.in, newdata=data.pred)
    miss                      = ( s67$nighttime
                                  & is.na(s67$rlong.in)
                                  & is.finite(data.pred$rlong.in))
    miss[is.na(miss)]         = FALSE
    s67$rlong.in       [miss] = data.pred$rlong.in[miss]
    s67$gfflg.rlong.in [miss] = -1
    s67$gferr.rlong.in [miss] = summ.in$sigma
    fixlist$rlong.in          = list()
    #---------------------------------------------------------------------------------#
    #------------------------------------------------------------------------------------#
  }#end if
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #     Remove the flags for variables that have gone missing.                            #
  #---------------------------------------------------------------------------------------#
  print(paste("  + Removing flags for variables that have gone missing..."))
  for (vv in 1:nvargap){
    #------------------------------------------------------------------------------------#
    #     Copy the settings for this variable to scratch variables.                      #
    #------------------------------------------------------------------------------------#
    this.gap        = vargap[[vv]]
    this.vnam       = this.gap$vari
    this.desc       = this.gap$desc
    this.unit       = this.gap$unit
    this.harm       = this.gap$harm
    this.harm.tback = this.gap$harm.tback
    this.oban       = this.gap$oban
    this.out.hour   = this.gap$out.hour
    this.form       = this.gap$form
    #------------------------------------------------------------------------------------#
    
    
    
    #----- Make a new variable containing both the gap filling flag and the error. ------#
    gfflg = paste("gfflg",this.vnam,sep=".")
    gferr = paste("gferr",this.vnam,sep=".")
    #------------------------------------------------------------------------------------#
    
    
    
    #------------------------------------------------------------------------------------#
    #     Initialise the gap filling flag and estimate by setting all points as NA.      #
    #------------------------------------------------------------------------------------#
    fine         = is.finite(s67[[this.vnam]]) & is.na(s67[[gfflg]])
    s67[[gfflg]][fine] = 0
    s67[[gferr]][fine] = 0
    #------------------------------------------------------------------------------------#
  }#end for
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Save the compounded dataset so we don't load them again.                          #
  #---------------------------------------------------------------------------------------#
  print(paste(" + Saving cleaned data to file ",basename(session.clean),"...",sep=""))
  save(s67,fixlist,file=session.clean)
  #---------------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------------#
  #    Copy s67 to clean.  From this point on, the cleaned data will not be called s67,   #
  # but clean because we always use s67 as the structure name that is saved to the RData  #
  # regardless of the level.                                                              #
  #---------------------------------------------------------------------------------------#
  clean = s67
  #---------------------------------------------------------------------------------------#
  
}#end if
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#






#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#     Check whether to run gap-filling with objective analysis or load previously computed #
# time series.                                                                             #
#------------------------------------------------------------------------------------------#
if (reload.objana && file.exists(session.objana)){
  #----- Reload the gap-filling. ---------------------------------------------------------#
  print(paste(" + Loading objective analysis data from file "
              ,basename(session.objana),"...",sep=""))
  load(session.objana)
  objana  = s67
  ntimes  = length(objana$when)
}else{
  #---------------------------------------------------------------------------------------#
  #     Find the gap-filled time series using objective analysis.                         #
  #---------------------------------------------------------------------------------------#
  
  #----- Initialise the data frame that will contain the gap-filled dataset. -------------#
  s67     = clean
  ntimes  = length(s67$when)
  #---------------------------------------------------------------------------------------#
  
  
  #----- Initialise the list that will contain the linear models used here. --------------#
  filllist = list()
  #---------------------------------------------------------------------------------------#
  
  
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #     METHOD 1.  We fill in the gaps using the objective analysis.                      #
  #                                                                                       #
  #     The objective analysis is done on the anomaly so we reduce the biases due to      #
  # altitude.  Alternatively, we could use variables that depend less on height such as   #
  # potential temperature and mean sea level pressure, but that would reduce the number   #
  # of valid points for the objective because these are combined variables and would be   #
  # undefined when one of the measurements were missing.                                  #
  #     The one exception to this is precipitation rate.  Rainfall is way too far from    #
  # a normal distribution, so we must use a combined statistics: we find the number of    #
  # sites that had rainfall, and assume that that was the probability of rainfall at that #
  # hour.  Then we run an objective analysis of the logarithm of the rainfall rate, and   #
  # use a random variable to decide whether to fill in with the objective analysis or set #
  # the rainfall to zero.                                                                 #
  #---------------------------------------------------------------------------------------#
  print( " + Find the gap-filled time series using objective analysis...")
  #----- Save the entire time series that comes from the objective analysis. -------------#
  objana.100 = list()
  #---------------------------------------------------------------------------------------#
  #    Now we loop over all variables, and check whether to fill in the data using a      #
  # Barnes' objective analysis.                                                           #
  #---------------------------------------------------------------------------------------#
  for (vv in 1:nvargap){
    #----- Copy the structure values to some scratch variables. -------------------------#
    this.gap        = vargap[[vv]]
    this.vnam       = this.gap$vari
    this.desc       = this.gap$desc
    this.unit       = this.gap$unit
    this.harm       = this.gap$harm
    this.harm.tback = this.gap$harm.tback
    this.oban       = this.gap$oban
    this.form       = this.gap$form
    #------------------------------------------------------------------------------------#
    
    
    
    
    #----- Make the names of the gap-filling flag and error. ----------------------------#
    this.gfflg = paste("gfflg",this.vnam,sep=".")
    this.gferr = paste("gferr",this.vnam,sep=".")
    #------------------------------------------------------------------------------------#
    
    
    
    #------------------------------------------------------------------------------------#
    #     Fill in with objective analysis if this variable is to be s67.              #
    #------------------------------------------------------------------------------------#
    if (this.oban){
      print(paste("  - Filling ",this.desc," with objective analysis...",sep=""))
      
      #---------------------------------------------------------------------------------#
      #     Set the hour and minute as an index so we find the mean diurnal cycle and   #
      # its standard deviation.                                                         #
      #---------------------------------------------------------------------------------#
      hhmm = paste(substring(100+s67$hour,2,3),substring(100+s67$minu,2,3),sep="")
      #---------------------------------------------------------------------------------#
      
      
      
      #----- Save data to a scratch variable. ------------------------------------------#
      this.data  = s67[[this.vnam]]
      ok.data    = is.finite(this.data)
      ndata      = length(this.data)
      #---------------------------------------------------------------------------------#
      
      
      #---------------------------------------------------------------------------------#
      #    Find the mean diurnal cycle and standard deviation of this variables in case #
      # it is not rainfall.                                                             #
      #---------------------------------------------------------------------------------#
      if (this.vnam == "rain"){
        #------------------------------------------------------------------------------#
        #     Rain.  We don't normalise the data but we must find the number of        #
        # finite observations by the hour of the day.                                  #
        #------------------------------------------------------------------------------#
        this.ndcycle = tapply(X=is.finite(this.data),INDEX=hhmm,FUN=sum ,na.rm=TRUE)
        #------------------------------------------------------------------------------#
        
        
        
        #----- Match the full time series with the average hour. ----------------------#
        this.idx    = match(hhmm,names(this.ndcycle))
        #------------------------------------------------------------------------------#
      }else{
        #------------------------------------------------------------------------------#
        #    Shortwave radiation.  We mustn't use the nighttime.                       #
        #------------------------------------------------------------------------------#
        if (this.vnam %in% radvars){
          this.data[s67$nighttime] = NA
        }#end if
        #------------------------------------------------------------------------------#
        
        
        #------------------------------------------------------------------------------#
        #     Find the mean diurnal cycle and the mean variability and number of valid #
        # points of the diel.                                                          #
        #------------------------------------------------------------------------------#
        this.location.dcycle = tapply(X=this.data,INDEX=hhmm,FUN=sn.location,na.rm=TRUE)
        this.scale.dcycle    = tapply(X=this.data,INDEX=hhmm,FUN=sn.scale   ,na.rm=TRUE)
        this.shape.dcycle    = tapply(X=this.data,INDEX=hhmm,FUN=sn.shape   ,na.rm=TRUE)
        this.ndcycle         = tapply(X=ok.data  ,INDEX=hhmm,FUN=sum        ,na.rm=TRUE)
        #------------------------------------------------------------------------------#
        
        
        
        #----- Match the full time series with the average hour. ----------------------#
        this.idx    = match(hhmm,names(this.ndcycle))
        #------------------------------------------------------------------------------#
        
        
        
        #------------------------------------------------------------------------------#
        #     This.reve will have the points for which the standard deviation is zero, #
        # which will be a singularity and therefore we will not solve using objective  #
        # analysis.  This is likely to happen only for radiation during the night, but #
        # we know it should be always zero.                                            #
        #------------------------------------------------------------------------------#
        this.reve  = ( is.finite(this.scale.dcycle[this.idx]) 
                       & this.scale.dcycle[this.idx] == 0)
        #------------------------------------------------------------------------------#
      }#end if
      #---------------------------------------------------------------------------------#
      
      
      #---------------------------------------------------------------------------------#
      #      Bind together the data from other sites.                                   #
      #---------------------------------------------------------------------------------#
      other.dist  = NULL
      other.iata  = NULL
      other.datn  = NULL
      other.reve  = NULL
      other.lon   = NULL
      other.lat   = NULL
      for (o in 1:nother){
        #----- Copy the variables to a scratch. ---------------------------------------#
        other.now  = full.aws[[o]]
        dist.now   = other.now$dist.km67
        iata.now   = other.now$iata
        data.now   = other.now[[this.vnam]]
        when.now   = other.now$when
        lon.now    = other.now$lon
        lat.now    = other.now$lat
        #------------------------------------------------------------------------------#
        print(paste("    * Loading data from ",iata.now,"...",sep=""))
        
        
        
        #------------------------------------------------------------------------------#
        #    Select the same time period of km 67, in case the other sites have longer #
        # time periods.                                                                #
        #------------------------------------------------------------------------------#
        sel.now    = when.now >= s67$when[1] & when.now <= s67$when[ntimes]
        data.now   = data.now[sel.now]
        #------------------------------------------------------------------------------#
        
        
        #------------------------------------------------------------------------------#
        #    Normalise the variable in case it is not rainfall.                        #
        #------------------------------------------------------------------------------#
        if (this.vnam != "rain"){
          #----- Find the names of the statistics for this variable. -----------------#
          location.name = paste("qlocation",this.vnam,sep=".")
          scale.name    = paste("qscale"   ,this.vnam,sep=".")
          shape.name    = paste("qshape"   ,this.vnam,sep=".")
          #---------------------------------------------------------------------------#
          
          
          #----- Find the mean diurnal cycle and the mean variability of the diel. ---#
          if (location.name %in% names(other.now)){
            location.now = other.now[[location.name]]
            scale.now    = other.now[[scale.name   ]]
            shape.now    = other.now[[shape.name   ]]
            names.now    = sprintf("%4.4i",100*as.numeric(names(location.now)))
          }else{
            location.now = tapply(X=data.now,INDEX=hhmm,FUN=sn.location,na.rm=TRUE)
            scale.now    = tapply(X=data.now,INDEX=hhmm,FUN=sn.scale   ,na.rm=TRUE)
            shape.now    = tapply(X=data.now,INDEX=hhmm,FUN=sn.shape   ,na.rm=TRUE)
          }#end if
          #---------------------------------------------------------------------------#
          
          
          
          #----- Match the full time series with the average hour. -------------------#
          idx.now     = match(hhmm,names.now)
          #---------------------------------------------------------------------------#
          
          
          #---------------------------------------------------------------------------#
          #      Make the normalised variable.  Reve now is used only to determine    #
          # whether the standard deviation is absolutely zero.  This would be a       #
          # singularity so we don't trust the objective analysis for these points.    #
          # This is likely to happen only for shortwave radiation during the night,   #
          # which is safe to assume that is always zero (we will ignore the effect    #
          # of fireflies, but I think it is fine...).                                 #
          #---------------------------------------------------------------------------#
          datn.now           = skew2normal( x        = data.now
                                            , location = location.now
                                            , scale    = scale.now
                                            , shape    = shape.now
                                            , idx      = idx.now     )
          reve.now           = scale.now[idx.now] == 0.
          datn.now[reve.now] = NA
          #---------------------------------------------------------------------------#
        }else{
          #----- Set rain events to 1, no rain events to 0, and missing data to NA. --#
          reve.now = as.integer(data.now > 0.0)
          #---------------------------------------------------------------------------#
          
          
          
          #----- Copy the logarithm of rainfall, removing no-rain events. ------------#
          del             = reve.now == 0.0
          del[is.na(del)] = TRUE
          data.now[del]   = NA
          datn.now        = data.now
          #---------------------------------------------------------------------------#
        }#end if
        #------------------------------------------------------------------------------#
        
        
        
        #------------------------------------------------------------------------------#
        #     Concatenate this vector to the working dataset.                          #
        #------------------------------------------------------------------------------#
        other.dist  =     c(other.dist ,dist.now )
        other.iata  =     c(other.iata ,iata.now )
        other.lon   =     c(other.lon  ,lon.now  )
        other.lat   =     c(other.lat  ,lat.now  )
        other.datn  = cbind(other.datn ,datn.now )
        other.reve  = cbind(other.reve ,reve.now )
        #------------------------------------------------------------------------------#
      }#end for
      #---------------------------------------------------------------------------------#
      
      
      #----- Name the objects so we have a better way to track troublesome sites. ------#
      names   (other.dist ) = other.iata
      dimnames(other.datn ) = list(NULL,other.iata)
      #---------------------------------------------------------------------------------#
      
      
      #------Make a matrix with the coordinates to find the typical site distance . ----#
      other.coord           = cbind(other.lon,other.lat)
      dimnames(other.coord) = list(other.iata,c("lon","lat"))
      #---------------------------------------------------------------------------------#
      
      
      #---------------------------------------------------------------------------------#
      #     Run the objective analysis.                                                 #
      #---------------------------------------------------------------------------------#
      if (this.vnam == "rain"){
        #------------------------------------------------------------------------------#
        #     Rainfall.  We run two objective analysis, one for the binary flag tell-  #
        # ing whether it rained or not, and another for the log of the precipitation   #
        # rate.  The result of the first objective analysis will be the probability    #
        # that it rained at the reference site, and the second objective analysis will #
        # tell the magnitude of the event in case we decide that it rained given the   #
        # probability.  By doing that we will always use the rainfall estimate if all  #
        # sites available reported rain, and we will always assign zero rainfall if    #
        # none of the sites reported rain.  If some of the sites reported rain whilst  #
        # other sites did not, then we will assign rain only with a certain            #
        # probability.  We use the objective analysis to determine the probability so  #
        # the chances will be biased towards the closest measurements: if sites next   #
        # to the reference reported rain whilst sites further away did not, then it    #
        # should be more likely that rain happened at the reference site than if it    #
        # was the other way round.                                                     #
        #------------------------------------------------------------------------------#
        prob.oban = obj.analysis( ref.lola = t(c(lon,lat))
                                  , rem.lola = other.coord
                                  , rem.dat  = other.reve
                                  , verbose  = TRUE )
        rain.oban = obj.analysis( ref.lola = t(c(lon,lat))
                                  , rem.lola = other.coord
                                  , rem.dat  = other.datn
                                  , verbose  = TRUE ) 
        #------------------------------------------------------------------------------#
        #     Fill in the rainfall events.                                             #
        #------------------------------------------------------------------------------#
        objana.100$rain         = rain.oban$first
        #------------------------------------------------------------------------------#
        #     We "toss the dice" for each event, using a random variable with uniform  #
        # distribution between 0+epsilon and 1-epsilon.  We will assume that it didn't #
        # rain when the values of the dice are greater than the probability.  If all   #
        # sites reported rain then the probability is one so the dice will never be    #
        # greater than the probability.  Conversely, if none of the sites reported     #
        # rain, then the probability will always be less than the dice, so it will     #
        # always assume that no rain fell at the site.                                 #
        #------------------------------------------------------------------------------#
        epsil                   = .Machine$double.neg.eps
        dice                    = runif(n=ndata,min=epsil,max=1.-epsil)
        norain                  = ( is.finite(prob.oban$first) 
                                    & dice > prob.oban$first )
        objana.100$rain[norain] = 0.0
      }else{
        #------------------------------------------------------------------------------#
        #     Other variables.  Run the objective analysis.  The result from the       #
        # objective analysis will be the normalised value, so we convert back to       #
        # actual measurements.                                                         #
        #------------------------------------------------------------------------------#
        this.oban               = obj.analysis( ref.lola = t(c(lon,lat))
                                                , rem.lola = other.coord
                                                , rem.dat  = other.datn
                                                , verbose  = TRUE )
        objana.100[[this.vnam]] = normal2skew ( xnorm    = this.oban$first
                                                , location = this.location.dcycle
                                                , scale    = this.scale.dcycle
                                                , shape    = this.shape.dcycle
                                                , idx      = this.idx            )
        nused                   = this.oban$nvalid
        #----- Discard data for when standard deviation is zero. ----------------------#
        objana.100[[this.vnam]][this.reve] = NA
        #------------------------------------------------------------------------------#
      }#end if
      #---------------------------------------------------------------------------------#
      
      
      
      #----- Copy the objective analysis to the missing values. ------------------------#
      miss                       = ( is.na    (s67[[this.vnam]]) 
                                     & is.finite(objana.100[[this.vnam]]) )
      s67[[this.vnam ]][miss] = objana.100[[this.vnam]][miss]
      s67[[this.gfflg]][miss] = 1
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #     Estimate the error.  Because we normalised the data by the hour of the day, #
      # we make separate estimates of the error for each hour.                          #
      #---------------------------------------------------------------------------------#
      avail                      = ( is.finite(s67[[this.vnam]]) 
                                     & is.finite(objana.100[[this.vnam]]) )
      gfill.ndcycle              = tapply( X     = is.finite(objana.100[[this.vnam]])
                                           , INDEX = hhmm
                                           , FUN   = sum
                                           , na.rm = TRUE
      )#tapply
      this.navail                = gfill.ndcycle[this.idx]
      #----- Estimate the error for each hour. -----------------------------------------#
      err.fact                   = ( (objana.100[[this.vnam]] - clean[[this.vnam]])^2 
                                     / (this.navail-3*nused) )
      rmse.cycle                 = sqrt(tapply(X=err.fact,INDEX=hhmm,FUN=sum,na.rm=TRUE))
      rmse                       = rmse.cycle[this.idx]
      #----- Assign the error for the missing values for the given hour of the day. ----#
      s67[[this.gferr]][miss] = rmse[miss]
      #---------------------------------------------------------------------------------#
    }#end if
  }#end for
  #---------------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------------#
  #      The radiation data from Km 67 looks reasonable for most of the time, but it has  #
  # issues.  Here we will remove data points and/or periods that we don't believe.        #
  #---------------------------------------------------------------------------------------#
  print(" + Remove suspicious incoming shortwave radiation...")
  s67                        = del.bad.rshort(dat=s67)
  #----- Update the gap-s67 status in case we delete data. -------------------------------#
  miss                       = is.na(s67$rshort.in)
  s67$gfflg.rshort.in[miss]  = NA
  s67$gferr.rshort.in[miss]  = NA
  miss                       = is.na(s67$rshort.out)
  s67$gfflg.rshort.out[miss] = NA
  s67$gferr.rshort.out[miss] = NA
  #---------------------------------------------------------------------------------------#
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  #----- Find the shortwave radiation breakdown. -----------------------------------------#
  print( " + Filling in additional PAR...")
  rsbreak                = rshort.bdown( rad.in   = s67$rshort.in
                                         , atm.prss = ref.prss + 0. * s67$cosz
                                         , cosz     = s67$cosz
                                         , rad.type = "rshort")
  miss                   = is.na(s67$par.in) & is.finite(rsbreak$par.full)
  s67$par.in      [miss] = rsbreak$par.full[miss]
  s67$gfflg.par.in[miss] = 1
  s67$gferr.par.in[miss] = ( s67$gferr.rshort.in[miss] 
                             * rsbreak$par.full   [miss] / s67$rshort.in[miss] )
  #---------------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------------#
  #     Save the objective analysis dataset so we don't load them again.                  #
  #---------------------------------------------------------------------------------------#
  print(paste(" + Saving objective analysis to file ",basename(session.objana)
              ,"...",sep=""))
  save(s67,objana.100,filllist,file=session.objana)
  #---------------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------------#
  #    Copy s67 to objana.  From this point on, the objective analysis data will not be   #
  # called s67, but objana because we always use s67 as the structure name that is saved  #
  # to the RData regardless of the level.                                                 #
  #---------------------------------------------------------------------------------------#
  objana = s67
  #---------------------------------------------------------------------------------------#
}#end if
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#






#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#     Check whether to run gap-filling with harmonic analysis or load previously computed  #
# time series.                                                                             #
#------------------------------------------------------------------------------------------#
if (reload.harmana && file.exists(session.harmana)){
  #----- Reload the gap-filling. ---------------------------------------------------------#
  print(paste(" + Loading harmonic analysis data from file "
              ,basename(session.harmana),"...",sep=""))
  load(session.harmana)
  harmana  = s67
  ntimes   = length(harmana$when)
}else{
  #---------------------------------------------------------------------------------------#
  #     Find the gap-filled time series using harmonic analysis.                          #
  #---------------------------------------------------------------------------------------#
  
  #----- Initialise the data frame that will contain the gap-filled dataset. -------------#
  s67     = objana
  ntimes  = length(s67$when)
  #---------------------------------------------------------------------------------------#
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #    METHOD 2:  Fill remaining gaps with harmonic analysis (iterative Fourier trans-    #
  #               form).  This method will fill all the remaining gaps using the most     #
  #               significant powers of the Fourier analysis.                             #
  #               This method will produce a continuous and nice looking gap fill when    #
  #               gaps are short, but it tends to dampen the oscillations and make them   #
  #               look overly smoothed.  This happens because we don't use all the powers #
  #               and we don't use all the powers for two important reasons:              #
  #               1.  It takes really long to run with all powers                         #
  #               2.  The weakest powers are more associated with random noise than       #
  #                   actual oscillations, and adding them may actually increase the      #
  #                   errors.  Retaining 75-80% of the signal is usually fine for time    #
  #                   series with strong oscillation patterns.                            #
  #                                                                                       #
  #               Since this method has some shortcomings, we use them only when other    #
  #               methods have been applied and some remaining gaps still exist.          #
  #---------------------------------------------------------------------------------------#
  print( " + Running harmonic analyses for some variables...")
  #---- Fourier is the list with the variables that contains the gap-s67 time series. -#
  fourier = list()
  for (vv in 1:nvargap){
    #----- Copy the structure values to some scratch variables. -------------------------#
    this.gap         = vargap[[vv]]
    this.vnam        = this.gap$vari
    this.desc        = this.gap$desc
    this.unit        = this.gap$unit
    this.harm        = this.gap$harm
    this.harm.tback  = this.gap$harm.tback
    this.oban        = this.gap$oban
    this.form        = this.gap$form
    #------------------------------------------------------------------------------------#
    
    
    
    
    #----- Make the names of the gap-filling flag and error. ----------------------------#
    this.gfflg = paste("gfflg",this.vnam,sep=".")
    this.gferr = paste("gferr",this.vnam,sep=".")
    #------------------------------------------------------------------------------------#
    
    
    #----- Flag the missing values. -----------------------------------------------------#
    miss       = is.na(s67[[this.vnam]])
    nmiss      = sum(miss)
    #------------------------------------------------------------------------------------#
    
    if ( this.harm & nmiss > 0 ){
      print(paste("  - Filling ",this.desc," with harmonic filling...",sep=""))
      
      
      #----- Copy time series to some auxiliary variables. -----------------------------#
      hf.index = seq(from=1,to=ntimes,by=1)
      hf.guess = s67[[this.vnam]]
      hf.error = rep(0,times=ntimes)
      #---------------------------------------------------------------------------------#
      
      
      #---------------------------------------------------------------------------------#
      #      Loop over all sub-periods.                                                 #
      #---------------------------------------------------------------------------------#
      for (h in 1:nharm){
        #----- Select the period of interest. -----------------------------------------#
        if (h == nharm){
          print(paste("    * Entire period",sep=""))
          tsnow = s67[[this.vnam]]
          hfnow = hf.index
        }else{
          print(paste("    * Period ",h,": ",year.ini.harm[h],"-",year.end.harm[h],sep=""))
          sel   = s67$year >= year.ini.harm[h] & s67$year <= year.end.harm[h]
          tsnow = s67[[this.vnam]][sel]
          hfnow = hf.index[sel]
        }#end if
        #------------------------------------------------------------------------------#
        
        
        
        #----- Find the gap-s67 time series (and error if sought). -----------------#
        fourier.fit = harmfill( x              = tsnow
                                , detrend.method = detrend.method
                                , trend.back     = this.harm.tback
                                , signal.retain  = signal.retain
                                , conv.threshold = conv.threshold
                                , minmod         = minmod
                                , maxmod         = maxmod
                                , maxin          = maxin
                                , verbose        = harmverb
                                , rmse           = err.jackknife
                                , del.frac       = del.jackknife
                                , n.jack         = max.jackknife )
        hf.guess[hfnow] = fourier.fit$xfit
        hf.error[hfnow] = fourier.fit$error
        #------------------------------------------------------------------------------#
      }#end for
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #     Replace the remaining NA by the values found by the Fourier analysis.       #
      #---------------------------------------------------------------------------------#
      fourier[[this.vnam]]        = hf.guess
      if (this.harm.tback){
        s67 [[this.vnam ]][miss] = hf.guess[miss]
        s67 [[this.gferr]][miss] = hf.error[miss]
        s67 [[this.gfflg]][miss] = 2
      }else{
        s67 [[this.vnam ]]       = hf.guess
        s67 [[this.gferr]][miss] = hf.error[miss]
        s67 [[this.gfflg]][miss] = 2
      }#end if
      #---------------------------------------------------------------------------------#
    }#end if
    #------------------------------------------------------------------------------------#
  }#end for
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Save the harmonic analysis dataset so we don't load them again.                   #
  #---------------------------------------------------------------------------------------#
  print(paste(" + Saving harmonic analysis to file ",basename(session.harmana)
              ,"...",sep=""))
  save(s67,filllist,file=session.harmana)
  #---------------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------------#
  #    Copy s67 to harmana.  From this point on, the harmonic analysis data will not be   #
  # called s67, but harmana because we always use s67 as the structure name that is saved #
  # to the RData regardless of the level.                                                 #
  #---------------------------------------------------------------------------------------#
  harmana = s67
  #---------------------------------------------------------------------------------------#
}#end if
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#






#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#     Check whether to run gap-filling with other method or load previously computed       #
# time series.                                                                             #
#------------------------------------------------------------------------------------------#
if (reload.metfill && file.exists(session.metfill)){
  #----- Reload the gap-filling. ---------------------------------------------------------#
  print(paste(" + Loading gap-filled data (except NEE) from file "
              ,basename(session.metfill),"...",sep=""))
  load(session.metfill)
  metfill  = s67
  ntimes   = length(metfill$when)
}else{
  #---------------------------------------------------------------------------------------#
  #     Find the gap-filled time series using other methods analysis.                     #
  #---------------------------------------------------------------------------------------#
  
  #----- Initialise the data frame that will contain the gap-filled dataset. -------------#
  s67     = harmana
  ntimes  = length(s67$when)
  #---------------------------------------------------------------------------------------#
  
  
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #    METHOD 3: Fill the remaining variables with some linear model.  Although this is   #
  #              similar to 1, this may use gap-s67 variables which will likely        #
  #              increase the uncertainty (and we must take that into account too when    #
  #              estimating the error).                                                   #
  #---------------------------------------------------------------------------------------#
  print( " + Running a simple parametric model for some variables...")
  for (vv in 1:nvargap){
    #----- Copy the structure values to some scratch variables. -------------------------#
    this.gap         = vargap[[vv]]
    this.vnam        = this.gap$vari
    this.desc        = this.gap$desc
    this.unit        = this.gap$unit
    this.harm        = this.gap$harm
    this.harm.tback  = this.gap$harm.tback 
    this.oban        = this.gap$oban
    this.form        = this.gap$form
    #------------------------------------------------------------------------------------#
    
    
    
    
    #----- Make the names of the gap-filling flag and error. ----------------------------#
    this.gfflg = paste("gfflg",this.vnam,sep=".")
    this.gferr = paste("gferr",this.vnam,sep=".")
    #------------------------------------------------------------------------------------#
    
    
    if (! this.harm && (! is.na(this.form))){
      print(paste("  - Filling ",this.desc," with parametric filling...",sep=""))
      
      #----- Create a method 3 list in case it hasn't been created yet. ----------------#
      if (! "m3" %in% names(filllist)) filllist$m3 = list()
      #---------------------------------------------------------------------------------#
      
      
      
      #----- Apply the model then predict with the s67 time series. --------------------#
      fit.in      = rlm(formula = this.form,data = clean,maxit=100)
      if (! fit.in$converged){
        stop(paste("Parametric fit didn't converge for ",this.desc,"...",sep=""))
      }#end if
      summ.in     = summary(fit.in)
      this.pred   = predict(object=fit.in,newdata=s67)
      coeff       = coefficients(fit.in)
      ncoeff      = length(coeff)
      name.coeff  = names(coeff)
      pvalue.in   = 2. * pt(-abs(summ.in$coefficients[,3]),df=summ.in$df[2])
      #---------------------------------------------------------------------------------#
      
      
      
      #----- Find the adjusted R2. -----------------------------------------------------#
      ss.err                   = sum(summ.in$residuals^2)
      df.err                   = summ.in$df[2]
      mean.y                   = mean(s67[[this.vnam]],na.rm=TRUE)
      ss.tot                   = sum((s67[[this.vnam]]-mean.y)^2,na.rm=TRUE)
      df.tot                   = sum(is.finite(s67[[this.vnam]]))-1
      r2.in                    = 1.0 - ss.err * df.tot / (ss.tot * df.err)
      filllist$m3[[this.vnam]] = list( fit       = fit.in
                                       , summ      = summ.in
                                       , pvalue.in = pvalue.in
                                       , r2.in     = r2.in
      )#end list
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #      Fill in missing data with the model prediction.                            #
      #---------------------------------------------------------------------------------#
      miss                       = is.na(s67[[this.vnam]])
      s67[[this.vnam ]][miss] = this.pred[miss]
      s67[[this.gfflg]][miss] = 3
      #---------------------------------------------------------------------------------#
      
      
      #---------------------------------------------------------------------------------#
      #     Estimate the error.  The error is going to be the RMSE of the model fit and #
      # the mean error associated with previous gap filling of the explaining vari-     #
      # ables.                                                                          #
      #---------------------------------------------------------------------------------#
      #----- Add contribution from the gap filling uncertainty. ------------------------#
      err2       = (summ.in$sigma)^2
      for (cc in 2:ncoeff){
        #---- Propagate the error due to the other variables. -------------------------#
        exp.vnam = paste("gferr",name.coeff[cc],sep=".")
        err2.var = (coeff[cc] * s67[[exp.vnam]])^2
        err2     = err2 + err2.var
      }#end for
      #----- The is the square root of sum of the errors. ------------------------------#
      s67[[this.gferr]][miss] = sqrt(err2[miss])
      #---------------------------------------------------------------------------------#
    }#end if
    #------------------------------------------------------------------------------------#
  }#end for
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #     METHOD 4.  Not a single method... Each of the remaining variables will be s67  #
  #                using some alternative model or known relationships between the        #
  #                models.                                                                #
  #---------------------------------------------------------------------------------------#
  
  #----- Initialise the list that will hold the model fits. ---------------------------#
  filllist$m4 = list()
  #------------------------------------------------------------------------------------#
  
  
  
  #------------------------------------------------------------------------------------#
  #     Find specific humidity using the partial pressure of water vapour and          #
  # pressure.                                                                          #
  #------------------------------------------------------------------------------------#
  print(" - Finding specific and relative humidity...")
  s67$atm.shv = ( ep * s67$atm.pvap
                  / (s67$atm.prss + (1. - ep) * s67$atm.pvap) )
  s67$atm.rhv = s67$atm.pvap / eslif(s67$atm.tmp)
  #------------------------------------------------------------------------------------#
  
  
  
  
  #====================================================================================#
  #====================================================================================#
  #     Load the rainfall from a daily precipitation file (e.g., from a site nearby    #
  # from INMET).  This is a lot less accurate than the objective analysis and should   #
  # be used sparingly.                                                                 #
  #------------------------------------------------------------------------------------#
  print( " + Filling in rainfall with daily estimate of rainfall...")
  #----- Flag days that still contain missing rainfall. ----------------------------#
  miss         = is.na(s67$rain)
  gapdays      = unique(s67$today[miss])
  #---------------------------------------------------------------------------------#
  
  
  
  #----- Load the target daily rainfall. -------------------------------------------#
  target       = read.table(file=raindayfile,nrows=366*4,header=TRUE
                            ,na.strings=c("NA","-9999"),comment.char=""
                            ,colClasses=rep("numeric",times=4))
  target$today = chron(paste(target$month,target$day,target$year,sep="/"))
  #---------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------#
  #     Find the probability of rain and mean rainfall rates.  The probability is   #
  # scaled so the sum of probabilities is 1.  This will preserve the ratios amongst #
  # different hours whilst reducing the number of failed "dice tossing".            #
  #---------------------------------------------------------------------------------#
  nvalid       = aggregate( x     = is.finite(s67$rain)
                            , by    = list(s67$month,s67$hour)
                            , FUN   = sum
                            , na.rm = TRUE)
  nreve        = aggregate( x     = s67$rain > 0
                            , by    = list(s67$month,s67$hour)
                            , FUN   = sum
                            , na.rm = TRUE)
  mon          = unique(nvalid[,1])
  nmon         = length(mon)
  hr           = unique(nvalid[,2])
  nhr          = length(hr)
  prob.rain    = matrix(nreve[,3]/nvalid[,3],ncol=nmon,nrow=nhr,byrow=TRUE)
  tot.prob     = matrix(colSums(prob.rain,na.rm=TRUE)
                        ,ncol=nmon,nrow=nhr,byrow=TRUE)
  prob.rain    = prob.rain/tot.prob
  #---------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------#
  #     Create weights that are relative to the mean precipitation rate.  This will #
  # make most of the rain fall when rainfall is the strongest in case more than one #
  # hour is selected to have rain.                                                  #
  #---------------------------------------------------------------------------------#
  mean.rain    = aggregate(x=s67$rain,by=list(s67$month,s67$hour)
                           ,FUN=mean,na.rm=TRUE)
  weight       = matrix(mean.rain[,3],ncol=nmon,nrow=nhr,byrow=TRUE)
  #---------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------#
  #     Name the table rows and columns to make it easier to read and access.       #
  #---------------------------------------------------------------------------------#
  dimnames(prob.rain) = dimnames(weight) = list(hr,mon)
  #---------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------#
  #     Initialise the gap-s67 rain with zeroes.  We will only fill in missing   #
  # days for which we have additional data.                                         #
  #---------------------------------------------------------------------------------#
  rough.rain          = rep(0,times=ntimes)
  #---------------------------------------------------------------------------------#
  
  
  
  #---------------------------------------------------------------------------------#
  #     Fill in the precipitation with the daily rainfall.  This must be done day   #
  # by day, so we loop over each day that has gaps.                                 #
  #---------------------------------------------------------------------------------#
  for (this.day in gapdays){
    print(paste("   - Day:",chron(this.day),"...",sep=""))
    
    
    #----- Select gap day. --------------------------------------------------------#
    s67.day  = s67$today == this.day
    miss.today  = miss & s67.day
    #------------------------------------------------------------------------------#
    
    
    #----- Find the total rain for today and the target total rainfall. -----------#
    s67.rain = mean(s67$rain[s67.day]*day.sec,na.rm=TRUE)
    if (! is.finite(s67.rain)) s67.rain = 0.0
    if (this.day %in% target$today){
      target.day  = target$today == this.day
      target.rain = target$rain[target.day]
    }else{
      print(paste("   --> Day",paste(this.day),"is not in the input daily rain."
                  ," Using average values instead",sep=" "))
      sel         = ( s67$month == nummonths(this.day)  
                      & s67$day   == numdays  (this.day) )
      target.rain = mean(s67$rain[sel]*day.sec,na.rm=TRUE) 
    }#end if
    #------------------------------------------------------------------------------#
    
    
    #----- Select the probabilities and weights for this day. ---------------------#
    miss.month  = as.character(nummonths(this.day))
    miss.hour   = as.character(hours(s67$when[miss.today]))
    this.prob   = prob.rain[miss.hour,miss.month]
    this.weight = weight   [miss.hour,miss.month]
    nfill       = length(this.weight)
    #------------------------------------------------------------------------------#
    
    
    #------------------------------------------------------------------------------#
    #      Start the rain with zeroes.                                             #
    #------------------------------------------------------------------------------#
    rain.fill   = rep(0,times=nfill)
    #------------------------------------------------------------------------------#
    
    
    #------------------------------------------------------------------------------#
    #      We add rain only if the partial amount of precipitation is less than    #
    # the target rainfall.                                                         #
    #------------------------------------------------------------------------------#
    if (s67.rain < target.rain){
      #----- Find how much rain is "missing". ------------------------------------#
      add.rain = (target.rain - s67.rain) / hr.sec
      #---------------------------------------------------------------------------#
      
      #---------------------------------------------------------------------------#
      #    Toss the dice to pick up the hours that will contain rain.  We must    #
      # toss the dice until at least one of the hours is flagged as rain hour.    #
      #---------------------------------------------------------------------------#
      iterate = TRUE
      while (iterate){
        epsil   = .Machine$double.neg.eps
        dice    = runif(n=nfill,min=epsil,max=1.-epsil)
        iterate = ! any(dice <= this.prob)
      }#end while
      #---------------------------------------------------------------------------#
      
      
      #---------------------------------------------------------------------------#
      #    Spread the rain across the rain hours, scaling the amount by their     #
      # mean rain rates.                                                          #
      #---------------------------------------------------------------------------#
      yes.rain            = dice <= this.prob
      rain.fill[yes.rain] = ( add.rain * this.weight[yes.rain]
                              / sum(this.weight[yes.rain])       )
      #---------------------------------------------------------------------------#
    }#end if
    #------------------------------------------------------------------------------#
    
    #------------------------------------------------------------------------------#
    #      Copy the rainfall to the gap-s67 vector.                             #
    #------------------------------------------------------------------------------#
    rough.rain[miss.today] = rain.fill
    #------------------------------------------------------------------------------#
  }#end for
  #---------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------#
  #     Fill in the gaps with the gap-s67 vector.                                #
  #---------------------------------------------------------------------------------#
  s67$rain[miss]        = rough.rain[miss]
  s67$gfflg.rain [miss] = 4
  #---------------------------------------------------------------------------------#
  #====================================================================================#
  #====================================================================================#
  
  
  
  
  
  
  #====================================================================================#
  #====================================================================================#
  #      Fill in incoming long wave radiation using a very simple parametrisation,     #
  # very loosely based on the general equation from:                                   #
  #                                                                                    #
  # Monteith, J. L., Unsworth, M. H., 2008: Principles of environmental physics,       #
  #     Academic Press, 3rd. edition, London.                                          #
  #------------------------------------------------------------------------------------#
  cat( " + Filling in incoming longwave radiation...","\n")
  mmi.fit   = rlong.in.mmi.optim   ( datum     = s67
                                     , run.optim = FALSE
                                     , keep.day  = TRUE
                                     , keep.ngt  = TRUE
                                     , verbose   = FALSE
  )#end rlong.in.mmi.optim
  mmi.mat   = sapply(X=mmi.fit,FUN=sapply,c,simplify=TRUE)
  mmi.names = rownames(mmi.mat)
  summ.mmi  = data.frame( r.square = unlist(mmi.mat[match("r.square",mmi.names),])
                          , sigma    = unlist(mmi.mat[match("sigma"   ,mmi.names),])
                          , support  = unlist(mmi.mat[match("support" ,mmi.names),])
  )#end summ.mmi
  
  m24.fit   = rlong.in.mmi.optim   ( datum     = s67
                                     , run.optim = TRUE
                                     , keep.day  = TRUE
                                     , keep.ngt  = TRUE
                                     , verbose   = FALSE
  )#end rlong.in.mmi.optim
  m24.mat   = sapply(X=m24.fit,FUN=sapply,c,simplify=TRUE)
  m24.names = rownames(m24.mat)
  summ.m24  = data.frame( r.square = unlist(m24.mat[match("r.square",m24.names),])
                          , sigma    = unlist(m24.mat[match("sigma"   ,m24.names),])
                          , support  = unlist(m24.mat[match("support" ,m24.names),])
  )#end summ.m24
  
  use.fit                     = m24.fit$aml
  filllist$m4$rlong.in$tested = m24.fit
  filllist$m4$rlong.in$used   = use.fit
  fill                       = is.na(s67$rlong.in) & is.finite(use.fit$fitted.values)
  s67$rlong.in        [fill] = use.fit$fitted.values[fill]
  s67$gfflg.rlong.in  [fill] = 4
  s67$gferr.rlong.in  [fill] = use.fit$sigma
  #====================================================================================#
  #====================================================================================#
  
  
  
  
  
  
  #====================================================================================#
  #====================================================================================#
  #     Fill in outgoing longwave radiation using the budget.                          #
  #------------------------------------------------------------------------------------#
  print( " + Filling in outgoing longwave radiation...")
  rlong.fill                   = ( - s67$rnet + s67$rshort.in 
                                   - s67$rshort.out + s67$rlong.in )
  miss                         = is.na(s67$rlong.out)
  s67$rlong.out      [miss] = rlong.fill[miss]
  s67$gfflg.rlong.out[miss] = 4
  #====================================================================================#
  #====================================================================================#
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  
  
  
  #=======================================================================================#
  #=======================================================================================#
  #     Additional variables.   These variables are found only after the gap-filling is   #
  # applied to all "input" variables.                                                     #
  #---------------------------------------------------------------------------------------#
  
  #------------------------------------------------------------------------------------#
  #     Albedo.  We need upwelling and downwelling shortwave radiation.                #
  #------------------------------------------------------------------------------------#
  print( " + Filling in albedo...")
  s67$albedo                   = NA * s67$rshort.in
  s67$albedo[s67$daytime]   = ( s67$rshort.out[s67$daytime] 
                                / s67$rshort.in [s67$daytime] )
  malb                            = mean(s67$albedo,na.rm=TRUE)
  s67$albedo[s67$nighttime] = malb
  #------------------------------------------------------------------------------------#
  
  
  
  #----- Find the shortwave radiation breakdown. --------------------------------------#
  print( " + Breaking shortwave radiation into the components...")
  rsbreak                 = rshort.bdown( rad.in   = s67$rshort.in
                                          , atm.prss = ref.prss + 0. * s67$cosz
                                          , cosz     = s67$cosz
                                          , rad.type = "rshort")
  miss                    = is.na(s67$par.in)     & s67$rshort.in > 0.
  full                    = is.finite(s67$par.in) & s67$rshort.in > 0.
  par.off                 = s67$par.in > s67$rshort.in
  par.off[is.na(par.off)] = FALSE
  miss                    = miss | par.off
  #----- Fill in missing values with the result from the model. -----------------------#
  s67$par.in      [miss] = rsbreak$par.full[miss]
  s67$gfflg.par.in[miss] = 4
  erte                   = ! miss & s67$daytime 
  s67$gferr.par.in[miss] = sqrt(mean((s67$par.in[erte] - rsbreak$par.full[erte])^2))
  #----- We find the break down one more time, using PAR as the reference value. ------#
  rsbreak                 = rshort.bdown( rad.in   = s67$par.in
                                          , atm.prss = ref.prss + 0. * s67$cosz
                                          , cosz     = s67$cosz
                                          , rad.type = "par")
  s67$par.beam = rsbreak$par.beam
  s67$par.diff = rsbreak$par.diff
  
  
  #------------------------------------------------------------------------------------#
  #     We fill in near infrared as the difference between SW and PAR.  For the break  #
  # down between direct and diffuse we should scale between the model and the          #
  # difference so everything adds up, even if the time series doesn't look that great. #
  #------------------------------------------------------------------------------------#
  s67$nir.in        = s67$rshort.in - s67$par.in
  s67$nir.beam      = 0 * s67$rshort.in
  s67$nir.diff      = 0 * s67$rshort.in
  sel               = s67$nir.in > 0 & rsbreak$nir.full > 0
  s67$nir.beam[sel] = rsbreak$nir.beam[sel] * s67$nir.in[sel] / rsbreak$nir.full[sel]
  s67$nir.diff[sel] = rsbreak$nir.diff[sel] * s67$nir.in[sel] / rsbreak$nir.full[sel]
  #------------------------------------------------------------------------------------#
  
  
  
  #----- Remove negative shortwave radiation ------------------------------------------#
  print(" - Removing negative values from shortwave...")
  s67$rshort.in [s67$rshort.in  < 0.0] = 0.0
  s67$rshort.out[s67$rshort.out < 0.0] = 0.0
  s67$par.in    [s67$par.in     < 0.0] = 0.0
  s67$par.beam  [s67$par.beam   < 0.0] = 0.0
  s67$par.diff  [s67$par.diff   < 0.0] = 0.0
  s67$nir.in    [s67$nir.in     < 0.0] = 0.0
  s67$nir.beam  [s67$nir.beam   < 0.0] = 0.0
  s67$nir.diff  [s67$nir.diff   < 0.0] = 0.0
  #------------------------------------------------------------------------------------#
  
  
  
  #------------------------------------------------------------------------------------#
  #     Recalculate the wind components.  The magnitude is better represented by the   #
  # interpolation of magnitude rather than by the wind components, which are used just #
  # to determine the direction (and we don't really care about the direction in ED).   #
  #------------------------------------------------------------------------------------#
  print(" - Finding the wind components...")
  trigo = atan2(s67$atm.vspd,s67$atm.uspd)
  s67$atm.uspd = s67$atm.vels * cos(trigo)
  s67$atm.vspd = s67$atm.vels * sin(trigo)
  s67$atm.vdir = (270. - trigo * 180. / pi) %% 360.
  #------------------------------------------------------------------------------------#
  
  
  
  #------------------------------------------------------------------------------------#
  #     Find air density, then the fluxes (sensible, water, and co2)                   #
  #                                                                                    #
  #------------------------------------------------------------------------------------#
  print(" - Finding air density and fluxes...")
  s67$atm.rhos = idealdenssh(s67$atm.prss,s67$atm.tmp,s67$atm.shv)
  s67$fsens    = s67$atm.rhos * cpdry * s67$fheat
  #       s67$fh2o     = s67$fh2o * mmh2o * 0.001 * day.sec
  #------------------------------------------------------------------------------------#
  
  
  
  #------------------------------------------------------------------------------------#
  #     Find the vapour pressure deficit.                                              #
  #------------------------------------------------------------------------------------#
  print(" - Finding vapour pressure deficit...")
  s67$atm.vpd      = eslif(s67$atm.tmp) - s67$atm.pvap
  sat              = s67$atm.vpd < 0
  s67$atm.vpd[sat] = 0.
  #------------------------------------------------------------------------------------#
  #=======================================================================================#
  #=======================================================================================#
  
  
  
  #---------------------------------------------------------------------------------------#
  #     Save the gap-filled dataset (except NEE) so we don't load them again.             #
  #---------------------------------------------------------------------------------------#
  print(paste(" + Saving gap-filled (except NEE) data to file ",basename(session.metfill)
              ,"...",sep=""))
  save(s67,filllist,file=session.metfill)
  #---------------------------------------------------------------------------------------#
  
  
  #---------------------------------------------------------------------------------------#
  #    Copy s67 to metfill.  From this point on, the data will not be called s67, but     #
  # metfill because we always use s67 as the structure name that is saved to the RData    #
  # regardless of the level.                                                              #
  #---------------------------------------------------------------------------------------#
  metfill = s67
  #---------------------------------------------------------------------------------------#
}#end if
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#






#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#    Zoom in on the gap.                                                                   #
#------------------------------------------------------------------------------------------#
if (plotgapfill){
  print( " + Plotting...")
  for (vv in 1:nvargap){
    #----- Load the variable properties. ------------------------------------------------#
    thisgap   = vargap[[vv]]
    thisvar   = thisgap$vari
    thisdesc  = thisgap$desc
    thisunit  = thisgap$unit
    thisharm  = thisgap$harm
    thisform  = thisgap$form
    #------------------------------------------------------------------------------------#
    
    print(paste("   - Variable:",thisdesc,"...",sep=""))
    
    
    #----- Find every missing value. ----------------------------------------------------#
    miss     = is.na(metfill[,thisvar])
    nmiss    = length(metfill[miss,thisvar])
    
    whenmiss = as.numeric(metfill$when[miss])
    dtbwgap  = c(Inf,round(diff(whenmiss)*day.sec))
    
    #----- If there was no gap or if the time series is empty, skip this variable. ------#
    if (nmiss > 0 & nmiss < ntimes){
      
      
      
      #---------------------------------------------------------------------------------#
      #      Check whether there is a directory or not. In case it doesn't, make one.   #
      #---------------------------------------------------------------------------------#
      outgap = paste(outroot,"gaps",sep="/")
      outdir = paste(outgap,thisvar,sep="/")
      if (! file.exists(outgap)) dir.create(outgap)
      if (! file.exists(outdir)) dir.create(outdir)
      #---------------------------------------------------------------------------------#
      
      
      
      #---------------------------------------------------------------------------------#
      #    Make the list of gaps, by combining continuous blocks of missing data.  In   #
      # case they are too frequent, merge gaps.                                         #
      #---------------------------------------------------------------------------------#
      mergegap = TRUE
      dtgap    = dtdat
      itgap    = 0
      print(paste("   * Collapsing gaps:"))
      while (mergegap){
        itgap    = itgap + 1
        
        gapnum   = cumsum(as.numeric(dtbwgap > dtgap))
        ngaps    = length(unique(gapnum))
        print(paste("     > IT = ",itgap,"  DTGAP = ",sprintf("%.0f",dtgap)
                    ," NGAPS = ",ngaps,"...",sep=""))
        
        mergegap = ngaps > maxgap
        dtgap    = dtgap * gapinc
      }#end while
      #---------------------------------------------------------------------------------#
      
      
      #---------------------------------------------------------------------------------#
      #     Loop over every gap.                                                        #
      #---------------------------------------------------------------------------------#
      print(paste("   * Plotting gaps:"))
      for (g in 1:ngaps){
        cgap  = substring(g+1000,2,4)
        
        print(paste("     > Gap number: ",g,"...",sep=""))
        selmiss  = gapnum == g
        whena    = chron(min(whenmiss[selmiss],na.rm=TRUE))
        whenz    = chron(max(whenmiss[selmiss],na.rm=TRUE))
        whena    = chron(paste(nummonths(whena),numdays(whena),numyears(whena),sep="/")
                         ,paste(hours(whena),minutes(whena),seconds(whena),sep=":"))
        whenz    = chron(paste(nummonths(whenz),numdays(whenz),numyears(whenz),sep="/")
                         ,paste(hours(whenz),minutes(whenz),seconds(whenz),sep=":"))
        
        nw       = length(metfill$when)
        whenplta = chron(max(metfill$when[1],whena-2.))
        whenpltz = chron(min(metfill$when[nw],whenz+2.))
        whenplta = chron(paste(nummonths(whenplta)
                               ,numdays(whenplta)
                               ,numyears(whenplta)
                               ,sep="/")
                         ,paste(hours(whenplta)
                                ,minutes(whenplta)
                                ,seconds(whenplta)
                                ,sep=":"))
        whenpltz = chron(paste(nummonths(whenpltz)
                               ,numdays(whenpltz)
                               ,numyears(whenpltz)
                               ,sep="/")
                         ,paste(hours(whenpltz)
                                ,minutes(whenpltz)
                                ,seconds(whenpltz)
                                ,sep=":"))
        
        
        
        #----- Define a suitable scale for those time series that uses when... --------#
        whenplot = pretty.time(c(whenplta,whenpltz),n=8)
        xlimit   = chron(range(whenplot$levels))
        #------------------------------------------------------------------------------#
        
        #----- Select the period to plot. ---------------------------------------------#
        sel        = metfill$when >= xlimit[1] & metfill$when <= xlimit[2]
        whenvar    = metfill$when[sel]
        cleanvar   = clean [sel,thisvar]
        metfillvar = metfill[sel,thisvar]
        #------------------------------------------------------------------------------#
        
        
        
        #----- Define a suitable scale for the y axis... ------------------------------#
        ylimit = range(c(cleanvar,metfillvar),na.rm=TRUE)
        #------------------------------------------------------------------------------#
        
        
        #------------------------------------------------------------------------------#
        #     Loop over formats.                                                       #
        #------------------------------------------------------------------------------#
        for (o in 1:nout){
          fichier = paste(outdir,"/",thisvar,"-",cgap,".",outform[o],sep="")
          if(outform[o] == "x11"){
            X11(width=size$width,height=size$height,pointsize=ptsz)
          }else if(outform[o] == "png"){
            png(filename=fichier,width=size$width*depth,height=size$height*depth
                ,pointsize=ptsz,res=depth)
          }else if(outform[o] == "eps"){
            postscript(file=fichier,width=size$width,height=size$height
                       ,pointsize=ptsz,paper=paper)
          }#end if
          
          
          letitre = paste("Gap filling, gap period number ",g,sep="")
          lex     = "Time [UTC]"
          ley     = paste(thisdesc,thisunit,sep=" ")
          
          #----- Make the plot window. -----------------------------------------------#
          plot(x=whenvar,y=metfillvar,type="n",xlim=xlimit,ylim=ylimit,main=letitre
               ,xlab=lex,ylab=ley,xaxt="n")
          #----- Plot time axis. -----------------------------------------------------#
          axis(side=1,at=whenplot$levels,labels=whenplot$labels,padj=whenplot$padj)
          #---------------------------------------------------------------------------#
          #     Make a grid that matches the time, and add beginning and end of gap.  #
          #---------------------------------------------------------------------------#
          if (plotgrid){ 
            abline(v=whenplot$levels,h=axTicks(side=2),col="lightgray",lty="solid")
            abline(v=c(whena,whenz),col="chartreuse",lty="dotted",lwd=2)
          }#end if
          #----- Plot the original and the gapfilled time series. --------------------#
          lines(x = whenvar , y = cleanvar  , col="steelblue"  ,lty="solid"  ,lwd=4.0)
          lines(x = whenvar , y = metfillvar, col="darkorange3",lty="dotdash",lwd=1.5)
          #----- Make a legend. ------------------------------------------------------#
          legend(x=legwhere,inset=inset,legend=c("Raw data","Gap filled")
                 ,bg=legbg,col=c("steelblue","darkorange3"),lwd=c(4.0,1.5)
                 ,lty=c("solid","dotdash"))
          #---------------------------------------------------------------------------# 
          #   Close the device, and if this is a X11 session, wait until the user has #
          # clicked on the figure.                                                    #
          #---------------------------------------------------------------------------# 
          if (outform[o] == "x11"){
            locator(n=1)
            graphics.off()
          }else{
            graphics.off()
          }#end if
          #---------------------------------------------------------------------------# 
        }#end for (o in 1:nout)
        #------------------------------------------------------------------------------#
      }#end for (g in 1:gap)
      #---------------------------------------------------------------------------------#
    }#end if (miss > 0)
    #------------------------------------------------------------------------------------#
  }#end for (vv in 1:ngapvar)
  #---------------------------------------------------------------------------------------#
}#end if (plotgapfill)
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#
#==========================================================================================#

