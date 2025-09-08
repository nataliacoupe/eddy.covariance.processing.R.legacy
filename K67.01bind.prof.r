#rm(list=ls())
#------------------------------------------------------------------------------------------#
scratch.dir = "/media/ncoupe/seagate/Data/tapajos/km67data/"
# scratch.dir = "/media/ncoupe/seagate/Data/tapajos/km67.CO2/"
#------------------------------------------------------------------------------------------#
source("/home/ncoupe/tapajos/R.codes/K67fun.read.month.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.matread.r")
source("/home/ncoupe/tapajos/R.codes/K67fun.filter.timestamp.r")
#------------------------------------------------------------------------------------------#
library(chron)
zero = c(month=12,day=31,year=1999)
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#   Create empty tables for ENTIRE time series of eddy and profile 
#------------------------------------------------------------------------------------------#
#ed1.raw    = NULL
#ed1.cal    = NULL
#ed1.zer    = NULL
pf.sun     = NULL
pf.clm     = NULL
gd.clm     = NULL
pf.zer     = NULL
pf.cal     = NULL
pf.co2     = NULL     
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#     Load process data directories one year at a time                                     #
#------------------------------------------------------------------------------------------#
years <- seq(from = 2001, to = 2021,1)
# years      = c(2001,2002,2003,2004,2005,2006,2007,2008,2009,2010,2011,2012,2013,2014,2015,2016,2017,2018,2019,2020)
# years      = c(2012,2013,2014,2015,2016)
# years      = c(2002,2003,2004,2005,2006)
# years      = c(2023)
list.dirs  = NULL
list.times = NULL

for (g in seq(along=years)){
year       = years[g]
#------------------------------------------------------------------------------------------#

#==========================================================================================#
#    Load directories for the full year's data                                             #
#==========================================================================================#
dir0     = paste(scratch.dir,as.character(year),sep="")
system(paste("ls -d ", dir0, "/?????? > dirs.txt",sep="")) 
dirlist  = scan("dirs.txt",what="",quiet=TRUE)
datadirs = substring(dirlist,50,55)     
months   = unique(substring(datadirs,1,4))
#---------------- Empty tables for profile data: 1 year at a time -------------------------#
#pf.year.raw     = NULL
#pf.year.cal     = NULL
#pf.year.zer     = NULL
#==========================================================================================#

for (j in seq(along=months)){
   #=======================================================================================#
   #       Load the data frames from fortran process files                                 #
   #=======================================================================================#
   this.month = months[j]
   ldates     = datadirs[substring(datadirs,1,4)==this.month]
   dir1       = "process"
   slash      = "/"

   #----------------- Read Fortran Output Files -------------------------------------------#
   pfzer  = read.month(ldates, edition="PF", ext=".zer.gz", dir0, dir1, slash)  # Profile files
   pfcal  = read.month(ldates, edition="PF", ext=".cal.gz", dir0, dir1, slash)
   pfco2  = read.month(ldates, edition="PF", ext=".co2.gz", dir0, dir1, slash)
   pfsun  = read.month(ldates, edition="PF", ext=".sun.gz", dir0, dir1, slash) 
   pfclm  = read.month(ldates, edition="PF", ext=".clm.gz", dir0, dir1, slash)
   gdclm  = read.month(ldates, edition="GD", ext=".clm.gz", dir0, dir1, slash)  # Ground files
   #---------------------------------------------------------------------------------------#

   #------------------ Re-label the profiles levels ---------------------------------------#
   if (length(pfco2)>2) {                         #nrc 161120
     dum  = c(NA,diff(pfco2[,"level"],1))
     pick = (pfco2[,"level"] == 9 & dum == 2  )
     pfco2[pick,"level"] = 8
     pick = (pfco2[,"level"] == 8 & dum == 3  )
     pfco2[pick,"level"] = 9
   }
   #---------------------------------------------------------------------------------------#
   
   #---------------------------------------------------------------------------------------#
   #          Make some corrections to the time series                                     #
   #---------------------------------------------------------------------------------------#
   #------------------- Filter out bad timestamps -----------------------------------------#
   pfcal = filter.timestamp(pfcal)
   pfco2 = filter.timestamp(pfco2)
   pfzer = filter.timestamp(pfzer)
   pfsun = filter.timestamp(pfsun)
   pfclm = filter.timestamp(pfclm)
   gdclm = filter.timestamp(gdclm)
   
   #------------------ Re-label the profiles levels ---------------------------------------#
   if (length(pfco2)>2) {                         #nrc 161120
    dum  = c(NA,diff(pfco2[,"level"],1))
    pick = (pfco2[,"level"] == 9 & dum == 2  )
    pfco2[pick,"level"] = 8
    pick = (pfco2[,"level"] == 8 & dum == 3  )
    pfco2[pick,"level"] = 9
   }
   #------------------------------------------------------------------------------------#
   
   #------------------------------------------------------------------------------------#
   #   
   #------------------------------------------------------------------------------------#
   #---------- Bind each month of profile data to form a full time series --------------#
   #------------------------------------------------------------------------------------#
   pf.co2     = rbind(pf.co2,pfco2)
   pf.cal     = rbind(pf.cal,pfcal)
   pf.zer     = rbind(pf.zer,pfzer)
   pf.sun     = rbind(pf.sun,pfsun)
   pf.clm     = rbind(pf.clm,pfclm)
   gd.clm     = rbind(gd.clm,gdclm)
   #------------------------------------------------------------------------------------#
   
   print(paste("end of file ", substring(this.month,3,4),year))

} # end month loop
#---------------------------------------------------------------------------------------#

#---------------------------------------------------------------------------------------#
##      Write out yearly profile dataframes to Global environment                       #
#---------------------------------------------------------------------------------------#
#yyyy = as.character(year)
#assign(paste("pf."  ,yyyy ,".raw"    ,sep=""), pf.co2,     envir=.GlobalEnv)
#assign(paste("pf."  ,yyyy ,".cal"    ,sep=""), pf.cal,     envir=.GlobalEnv)
#assign(paste("pf."  ,yyyy ,".zer"    ,sep=""), pf.zer,     envir=.GlobalEnv)
#---------------------------------------------------------------------------------------#

} # end year loop
#---------------------------------------------------------------------------------------#
# 
#--------------------------------------------------------------------------------------#
save(pf.co2,pf.sun,pf.clm,pf.zer,pf.cal,gd.clm,
      file="/home/ncoupe/tapajos/R.codes/out.files/prof.bind.RData")
#--------------------------------------------------------------------------------------#
