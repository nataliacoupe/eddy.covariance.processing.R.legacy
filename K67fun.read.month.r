read.month <- function(ldates, edition = "EB", ext = ".flx.gz",
                     dir0, dir1="process", slash="/", dirlist=F) {

#==========================================================================================#
# Function 'read.seq'                                                                      #
# Wrapper function for "matread.r" to read and bind all dates in a given month             #
#==========================================================================================#

#------------------------------------------------------------------------------------------#
# Loop over all dates in the month 
#------------------------------------------------------------------------------------------#
foo       = NULL

for(ldate in ldates) {
   fname = paste(paste(dir0,ldate,dir1,edition,sep=slash),ldate,ext,sep="")

      #-------------- Ensure that the table exists -------------------------------------------#
   if(file.exists(fname)) {
      mat.in <- matread(fname)

      if(!is.null(mat.in) & nrow(mat.in) > 1) {
      
      #------------------------------------------------------------------------------------#
      # Determine where .FLX files were processed and modify the table accordingly         #
      #------------------------------------------------------------------------------------#
      if (ext == ".flx.gz") { 
         #---------------------------------------------------------------------------------#
         # Check where .FLX files have been processed by looking at the header
         #    Watcom (Santarem data):         compiled.where = 0 
         #    reprocessed data:               compiled.where = 1  
         #---------------------------------------------------------------------------------#
         not.a.number <- c("NAN","NaN","*******","*********","********","nan","-nan","-NAN",
                           "-NaN","-9.9999E+02")
         na.strings   <- not.a.number
         #---------------------------------------------------------------------------------#
         header  <- scan(fname,what=character(),sep=" ",n=20,strip.white=T,quiet=T,
                         na.string=c("NAN","NaN","*******","*********","********","nan",
                                     "-nan","-NAN","-NaN","-9.9999E+02"))
         compiled.where <-  0                                              
         eddy           <- 10                  
         if (charmatch( "(gnufor",header,nomatch=-1) > 0)  compiled.where <-  1              
         if (charmatch( "Eddy2:" ,header,nomatch=-1) > 0)  eddy           <- 20   
         if (charmatch( "Eddy1:" ,header,nomatch=-1) > 0)  eddy           <- 20   #nrc added 181112
         
         compile <- compiled.where + eddy              
         
         #---------- Add extra column if data was processed in Santarem -------------------#
         if (compile == 10 | compile == 20) {   
            colnames <- names(mat.in[1,]) 
            mat.in   <- cbind(mat.in, rep(NA,nrow(mat.in)))    
            dimnames(mat.in) <- list(NULL,c(colnames,"n"))  
         } 
         #------------ Add column with compiler flag --------------------------------------#
         colnames <- names(mat.in[1,]) 
         mat.in   <- cbind(mat.in, rep(compile, nrow(mat.in)))    
         dimnames(mat.in) <- list(NULL,c(colnames,"compiler"))   
         #---------------------------------------------------------------------------------#
        
         #----------- list all directories and their times---------------------------------#
         t.start    = as.numeric(mat.in[1             ,1])
         t.end      = as.numeric(mat.in[nrow(mat.in)  ,1])

         t.range    = cbind(t.start,t.end)

         list.dirs  = c(list.dirs ,ldate)
         list.times = rbind(list.times,t.range)
         #---------------------------------------------------------------------------------#
      } # end if(ext==".FLX")

      #------------ bind current date (ldate) the full monthly table ----------------------#
      foo <- rbind(foo, mat.in)
      #------------------------------------------------------------------------------------#
   } # if(!is.null(mat.in) & nrow(mat.in) > 1)
   #---------------------------------------------------------------------------------------#
   } # if(file.exists(fname))
   #---------------------------------------------------------------------------------------#

} # for(ldate in ldates) {
#------------------------------------------------------------------------------------------#

assign("list.dirs" ,list.dirs ,env=.GlobalEnv)
assign("list.times",list.times,env=.GlobalEnv)

return(foo)
}
