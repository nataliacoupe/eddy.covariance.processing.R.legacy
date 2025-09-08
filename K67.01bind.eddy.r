rm(list=ls())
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
flagEddy = 2
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#   Create empty tables for ENTIRE time series of eddy and profile 
#------------------------------------------------------------------------------------------#
ed1.flx    = NULL
ed1.cal    = NULL
ed1.zer    = NULL
pf.sun     = NULL
pf.clm     = NULL
gd.clm     = NULL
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
   pfclm  = read.month(ldates, edition="PF", ext=".clm.gz" ,  dir0, dir1, slash)
   pfsun  = read.month(ldates, edition="PF", ext=".sun.gz" ,  dir0, dir1, slash)
   gdclm  = read.month(ldates, edition="GD", ext=".clm.gz" ,  dir0, dir1, slash)
   
   if (year<2007) {
     ed1flx = read.month(ldates, edition="EA", ext=".flx.gz" ,  dir0, dir1, slash)
     ed1cal = read.month(ldates, edition="EA", ext=".cal.gz" ,  dir0, dir1, slash)
     ed1zer = read.month(ldates, edition="EA", ext=".zer.gz" ,  dir0, dir1, slash)

   } else {
     
     ed1flx = read.month(ldates, edition="EB", ext=".flx.gz" ,  dir0, dir1, slash) 
     ed1cal = read.month(ldates, edition="EB", ext=".cal.gz" ,  dir0, dir1, slash)
     ed1zer = read.month(ldates, edition="EB", ext=".zer.gz" ,  dir0, dir1, slash)
   }
   #=======================================================================================#
   
   #=======================================================================================#
   #          Make some corrections to the time series                                     #
   #=======================================================================================#
   #------------------- Filter out bad timestamps -----------------------------------------#
   pfclm   = filter.timestamp(pfclm)
   pfsun   = filter.timestamp(pfsun)
   gdclm   = filter.timestamp(gdclm)
   ed1flx  = filter.timestamp(ed1flx)
   ed1cal  = filter.timestamp(ed1cal)
   ed1zer  = filter.timestamp(ed1zer)
   #=======================================================================================#
   
   #=======================================================================================#
   #   
   #=======================================================================================#
   #------- Bind each month of eddy and climate data to form a full time series -----------#
   ed1.flx    = rbind(ed1.flx ,ed1flx)
   ed1.cal    = rbind(ed1.cal ,ed1cal)
   ed1.zer    = rbind(ed1.zer ,ed1zer)
   pf.clm     = rbind(pf.clm  ,pfclm )
   pf.sun     = rbind(pf.sun  ,pfsun )
   gd.clm     = rbind(gd.clm  ,gdclm )
   # =======================================================================================#
   print(paste("end of file ", substring(this.month,3,4),year))
   
 } # end month loop
 #------------------------------------------------------------------------------------------#
 
} # end year loop
# ------------------------------------------------------------------------------------------#
# 
## =========================================================================================#
save(ed1.flx,ed1.cal,ed1.zer,years,flagEddy,
    file="/home/ncoupe/tapajos/R.codes/out.files/eddy.bind.RData")
# =========================================================================================#
