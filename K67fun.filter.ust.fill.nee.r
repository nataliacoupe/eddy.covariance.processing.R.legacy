#filter.ust.fill.nee <- function(ed1.final, fvar="nee", ucutoff=0.22, par.cutoff=5, 
#                         return.full=T,trim=0.01 ) { 
source("/home/ncoupe/tapajos/R.codes/utilities/interp.R")
#source(/home/ncoupe/tapajos/R.codes/utilities/)
# function 'filter.fill' to filter out low u* eddy data, and fill with filling
  # algorithm.  
  #  started 18-Apr-02 by srs
  #  required arguments:
  #   ed1.final = eddy data, including columns:  
  #			hours
  #			Start(gmt)
  #			ustar
  #			par
  #			variable named by arg fvar
  #			  e.g.	nee, fco2, fstor
  #  optional args:	
  #   fvar = the variable name that picks the column in ed1.final to filter
  #   ucutoff = u* filter value to use
  #   return.full = whether to return the full ed1.final matrix together with filtered values
  #   trim = arg to pass when doing diel mean, if trimming desired
  #  returns a list with two elements (ts and diel):	
  #      tser (timeseries) is  matrix with columns
  #	FVAR-filled  : vector corresponding to fvar, with missing values filled
  #	FVAR-filtered: corresp. to fvar:  filtered for low u* then filled
  #	lfill.FVAR   : logical, true if value was filled (false if not missing)
  #	lfilt.FVAR   : logical, true if value was filled after filtering
  #		(lfilled is a subset of lfiltered:
  #			lfiltered & !lfilled = just those removed by u* filter)
  #		(note: if interp fails to fill, e.g. at edges, lfill,filt = T
  #	               AND the value can be NA)
  #	if return.full=T, then the above 4 are cbinded to ed1.final
  #	(so the full dataset is returned)
  #   diel is a matrix with columns:	
  #	FVAR-filled  : diel mean vector (hours 0-23) corresponding to fvar
  #			(no filtering, but missings filled)
  #	FVAR-filtered: same, but filtered for low u* then filled
  #
  #========== set up matrix for bivariate filling for low U*========
  # xx<-as.numeric(trunc(ed1.final[,"JDstart(GMT)"]))		# day on X-axis
  xx<-as.numeric(floor(ed1.final[,"jdstart.gmt"]))		# floor crosses origin smoothly
  # (this doesn't really matter, except a little comparing to km83)
  yy<-as.numeric(ed1.final[,"hours"]%%24)		# hour on Y-axis
  zz<-as.numeric(ed1.final[,fvar])			# filter var (e.g. nee) on Z-axis
  lna0 <- is.na(zz)   # missing from original data series
  l23<-yy==23 ; l00<-yy==0			# snag hours 23 and 0
  
  # add repeats corresponding to all hours 0 and all hours 23 (for wrapping edges):
  # nb: could do more wrapping (might improve filling along the edge)
  xxx<-c(xx,xx[l23],xx[l00])			# for date
  yyy<-c(yy,rep(-1,sum(l23)),rep(24,sum(l00)))	# extra hours 23 => -1 and 0 => 24
  zzz<-c(zz,zz[l23],zz[l00])			# pad z (e.g. nee) too
  lna <- is.na(zzz)  # like lna0, but including replicated pseudo-data at edges of day
  # %% note diff:  this filters NA's from THIS series (fvar), before filling.
  #  original script filtered on NA's in zzz from nee, so flux was interpolated
  #  through periods when profile was down, even though flux data was present
  
  #====================================================================================
  # interpolate to fill any missing (not filtered for u*)
  ddx<-range(xx,na.rm=T) # range of dates 
  ddd<- ddx[1]:ddx[2]   
  
  # missing values interpolated (existing values remain):	
  if (!is.null(zzz[!lna])){	#added by nrc 07/30/09
    fvar.int  <- interp(xxx[!lna],yyy[!lna],zzz[!lna],xo=ddd,yo=0:23)  # interpolate
  }
  # fvar.int$z is a (date*hour) matrix
  # (nb: extra 'pseudo-hours' (-1 and 24) are not in the interp results,
  #  -- hour prediction points are yo=0:23 -- so do not need to worry about these)
  # diurnal means (1 mean per hour, after trimming 10% extreme values): 
  fvar.mean <- apply(fvar.int$z,  2, mean,na.rm=T,trim=trim)     
  # diurnal (trimmed) mean 
  
  #======================================================================================
  # interpolate to fill both missing and data filtered out for low u*
  
  # set-up u* filter:	
  ustr<-ed1.final[,"ustar"]
  lstar0 <- ustr < ucutoff   		#   flag for u* less than cutoff
  lstar0[is.na(lstar0)]<-T   		#   flag missing u* values too
  lstar0[lna0]<-T		   	#   flag missing data values (eg nee) too
  
  ustar<-c(ustr,ustr[l23],ustr[l00]) 
  # and similarly for series including replicate hours
  lstar <- (ustar < ucutoff)
  lstar[is.na(lstar)]<-T
  lstar[lna]<-T
  
  fvar.filt.int <- interp(xxx[!lstar],yyy[!lstar],zzz[!lstar],xo=ddd,yo=0:23)
  
  assign ("fvar.filt.int",fvar.filt.int ,where=1)
  
  fvar.filt.mean <- apply(fvar.filt.int$z,  2, mean,na.rm=T,trim=trim)     
  # diurnal (trimmed) mean 
  
  # -------------------------- return the data -------------------------
  nmm<-dimnames(ed1.final)[[2]]
  new.nms <- c( paste(casefold(fvar,upper=T),c("filled", "filtered"),sep="-"),
                paste(c("lfill", "lfilt"),casefold(fvar,upper=T), sep="."))
  # make new var like the one we are filtering, but upper case
  # plus two corresponding logical vectors
  if(sum(nmm==new.nms[3])==0){
    if(sum(nmm==new.nms[1])==0){
      # if first of newnames is not in names, then assume need to be added
      ed1.final<-cbind(ed1.final,matrix(NA,nrow=nrow(ed1.final),ncol=length(new.nms)))
      dimnames(ed1.final)<-list(NULL,c(nmm,new.nms))
    } else { # first two names ARE here already (but not last pair)
      ed1.final<-cbind(ed1.final,matrix(NA,nrow=nrow(ed1.final),ncol=length(new.nms)/2))
      dimnames(ed1.final)<-list(NULL,c(nmm,new.nms[3:4]))
    }
  }
  xx <-fvar.int$x # dates (integer day of year)
  tt <-c(rbind(xx,xx+1/24,xx+2/24,xx+3/24,xx+4/24,xx+5/24,
               xx+6/24,xx+7/24,xx+8/24,xx+9/24,xx+10/24,xx+11/24,
               xx+12/24,xx+13/24,xx+14/24,xx+15/24,xx+16/24,xx+17/24,
               xx+18/24,xx+19/24,xx+20/24,xx+21/24,xx+22/24,xx+23/24))
  #        tt= vectorization of hour * date matrix of meas times (decimal day of year)
  #        (may include a few extra hours on either end to fill-out the day)
  #        (gives timevector that exactly matches each value of fvar.int$z matrices)
  hhr<-24*tt  # hhr= tt (in hours)
  uu<-match(hhr,ed1.final[,1])  # uu is numerical index to ed1.final rows (as long as hhr)
  # note:  time gaps in the middle and extras at the ends will be excluded
  #        (but 1st col of ed1.final is full even when all else is missing,
  #	      so lots of long stretches can still be filled in
  ed1.final[uu[!is.na(uu)],new.nms[1]] <- as.numeric(t(fvar.int$z))[!is.na(uu)]
  #        z is date*hour --> flip 
  #        and take those values (uu) that aren't missing from times of ed1.final
  ed1.final[uu[!is.na(uu)],new.nms[2]] <- as.numeric(t(fvar.filt.int$z))[!is.na(uu)]
  # 	      likewise for the filtered series
  ed1.final[ ,new.nms[3:4] ] <- cbind(lna0, lstar0)
  # 	      ed1.final[ uu[!is.na(uu)],new.nms[3:4] ] <- cbind(lna0, lstar0)
  #  	      should be same b/c uu maps every row of ed1.final
  tser <-  if(return.full) ed1.final else ed1.final[,new.nms]
  diel <- cbind( fvar.mean, fvar.filt.mean)
  dimnames(diel) <- list(0:23, new.nms[1:2])
  list(tser=tser, diel=diel)
}