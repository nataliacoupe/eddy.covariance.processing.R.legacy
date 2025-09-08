rm(list=ls())
#------------------------------------------------------------------------------------------#
scratch.dir = "/media/ncoupe/Seagate/Data/tapajos/km67data/"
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
ed1.ss    = NULL
col.ss    = NULL
#------------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------------#
#     Load process data directories one year at a time                                     #
#------------------------------------------------------------------------------------------#
#2008,2009,2010,2011,2012,2013,2014,2015
years      = c(2015,2016)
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

   ed1ss = read.month(ldates, edition="EB", ext=".ss.gz" ,  dir0, dir1, slash) 
   #=======================================================================================#

   #=======================================================================================#
   #          Make some corrections to the time series                                     #
   #=======================================================================================#
   #------------------- Filter out bad timestamps -----------------------------------------#
   ed1ss   = filter.timestamp(ed1ss)
   #=======================================================================================#

   #=======================================================================================#
   #   
   #=======================================================================================#
   #------- Bind each month of eddy and climate data to form a full time series -----------#
   ed1.ss    = rbind(ed1.ss ,ed1ss)
   # if (!is.null(ed1ss)) {
   #   if (nrow(ed1ss)>0){
   #   col.ss = rbind(col.ss, rep(ldates[1],nrow(ed1ss)))
   #   }
   #  }
   
   #=======================================================================================#
   print(paste("end of file ", substring(this.month,3,4),year))
   
} # end month loop
#------------------------------------------------------------------------------------------#

} # end year loop
ed1.sscal=NULL
ed1.sscal=cbind(col.ss, ed1.ss[,"jdstart.gmt"],ed1.ss[,"coef1"],ed1.ss[,"coef2"],ed1.ss[,"coef3"],
                ed1.ss[,"dvco2.v"],ed1.ss[,"dvh2o.v"])
#------------------------------------------------------------------------------------------#
out.dir =     "/home/ncoupe/tapajos/R.codes/out.files/"
out.file    = "km67.ed1ss.txt"
write.table(ed1.sscal,paste(out.dir,out.file,sep=""),sep=",",row.names=F)
                                                                                                                                                                                                                                                                  