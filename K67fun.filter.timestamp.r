filter.timestamp = function(xdat1) {

#==========================================================================================#
#                 Throw out rows with bad timestamps                                       #
#==========================================================================================#

#------------ Profile Calibrations often contain zeros in timestamp -----------------------#
pickcal = xdat1[,1] <= 467    #if only 2002 onwards do 700
xdat1   = xdat1[!pickcal,]

pickcal = is.na(xdat1[,1])      #nrc
xdat1   = xdat1[!pickcal,]

#------------------------------------------------------------------------------------------#

##---------- Captures bad timestamps in ed1 for December 2008 ------------------------------#
#xdat1[1, 1]
#if ((length(xdat1))>1) {     #nrc 161116
#  if (xdat1[1,1] <= 3400) {
#   bad.ts.0   = xdat1[ ,1]>3600
#   xdat1      = xdat1[ !bad.ts.0,]
#  }
#}
#------------------------------------------------------------------------------------------#

return(xdat1)
}
