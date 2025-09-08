# Original script name:  'cal.h2o.cm.ssc'
#   cleaned up from water_tests2.ssc on 3-20-05 by srs for luh
# for 2002,2003, and part of 2004
# updated by luh to run on BOA and complete the rest of 2004
# uses functions:  
#		plt.h2oregs2  		(defined on boa in "lba/srs_scripts/make.plt.funcs.s")
#		filter.bad.cm        (   "              ../remove.bad.CM.s
#			# manually-identified bad points removed -- current to about Sept. 2004
#
# Steps to use for additional data (beyond late 2004):
#  1. update remove.bad.CM.s to filter out bad points
#  2. choose appropriate bin boundaries (set in middle part of this script) for doing
#     the chilled mirror regressions.
#  3. re-run the script 
#..............................................................................
#
#  function definitions
#
#..............................................................................

w.vapf <- function(dewpt, P = 101.3, dryair=F)  {   # also defined in 'lba.setup.s'
   # accepts:  dew-point temperatures (C), total pressure, P (kPa),
   #		dryair = F: with respect to total air or vs dry air
   # returns:  water vap (mole fraction, in mmol/mol) 
	vap.p <- 0.61121 * (1.004) * exp((17.502 * dewpt)/(240.97 + dewpt))
	# eqn 3.4, LI-610 manual (dew-point generator) to give vapor pressure
	Pair <- if(dryair) (P-vap.p) else P
	return((1000 * vap.p)/Pair)	# mole fraction, mmol/mol
}


get.objs <- function(objs, by.row=T, yr.col="year",doy.col="start.doy", origin=c(1,0,2001)) {
		# get and assemble objs (assumed matrix) into one object
	foo <- NULL
	for(dum in objs) foo <- if(by.row) rbind(foo, get(dum)) else cbind(foo, get(dum))
	jd <- julian( 1, foo[,doy.col],foo[,yr.col], origin=origin)
		# get julian day relative to origin for each date
	foo.jd <- cbind(jd, foo)  # put jd as first col
	return(foo.jd)
}

#..............................................................................
# SET-UP 
#..............................................................................

dir0 <- "/usr4/lba/srs_scripts/km67.cur/"  # g: mapped to boa
Lroot <- "/usr4/lba"
# 3-20-05 test on srs PC:
#Lroot <- "c:/documents and settings/srs/lba"
#dir0 <- "c:/documents and settings/srs/lba/srs_scripts/km67.cur/"  

source( paste(dir0,"make.plt.funcs.s",sep=""))
source( paste(dir0,"remove.bad.CM.s",sep=""))
Lfigs <- paste(Lroot, "/proc.figs_WaterCals2/", sep="")

#..............................................................................
# Get Data
#..............................................................................

if(F)  {  # change F to T if need to restore data
data.restore(paste(dir0,"h2ocals.dmp",sep=""))
	# restores: c("ed1.raw", "h2ocals.sonic.02","h2ocals.sonic.03","h2ocals.sonic.04","pamb.67", 
		#"h2ocals.nite.")
	#  data from Lucy
}

#only for 2004
ed1.t <- filter.bad.cm(ed1.t)  # filter out bad CM data (rough)
wv.dew <- w.vapf( ed1.t[,"Tdew"], 97.49814)	#just use the mean measure pressure for now, luh
ed1.t <- cbind(ed1.t, dew.h2o=wv.dew)  # dew.h2o based on measured pressure

#..............................................................................
#  set bin break-points (done manually by inspecting data issues)
#..............................................................................
#
# the idea is that long-term fdrifts in chilled mirror data are first subtracted
#  (e.g. from between mirror cleanings).  The current routine (in plt.h2oregs2) 
# assumes drift is linear, so it works best when bin-boundaries are choosen to 
# make drifts piecewise roughly linear.  
# Here is an example of a segment of trial-and-error
# identification of glitches and drift bin-boundaries:
#..............................................................................

cal.brks04 <- list(	c(41,62),  	# No CHM until day 39 (skip initial day of operation)
						c(62,85),
						c(85,108),
						c(108,128),	# no flows 128-139
						c(140,162),
						c(162,185),
						c(185,213),   # gap starting 213
						c(216,253),   # short gap at 253
						c(254,290),		
						c(290,320),
						c(320,360))

h2ocals2.cm.04 <- NULL
for(i in 1:length(cal.brks04)) {
	results <- plt.h2oregs2( ed1.t, start=cal.brks04[[i]][1], end=cal.brks04[[i]][2], 
		year=2004, Lfigs=Lfigs)
	h2ocals2.cm.04 <- rbind( h2ocals2.cm.04, results)
}
if(h2ocals2.cm.04[11,"r2"]<.6){h2ocals2.cm.04[11,4:9]<-NA}


#..............................................................................
#  Merge with sonic cals and smooth
#..............................................................................

h2ocals.sonic.nite. <- get.objs( objects[,"h2ocals.sonic.0*"] )  # assemble all sonic data
dd.son <- h2ocals.sonic.nite.[,1] + apply( h2ocals.sonic.nite.[,c('start.doy','end.doy')], 1, 
	function(x) diff(x)/2) -365
i.son <- h2ocals.sonic.nite.[,'r2']>0.6 & !is.na(h2ocals.sonic.nite.[,'r2'])

dd.cm <-  h2ocals2.cm[,"jd"]-365 + 
	apply( h2ocals2.cm[,c('start.doy','end.doy')], 1, function(x) diff(x)/2)
	# decimal day centered on each chilled mirror bin, make relative to 1/1/2002 for graph
i.cm <- h2ocals2.cm[,'r2']>0.9  # use only if R2>90%
col.son <- 4
sp <-  1/3

wvson.sm <- loess.smooth(dd.son[i.son], h2ocals.sonic.nite.[i.son,"slope"], span=sp, degree=2, 
	evaluation=975)
wvcm.sm <-  loess.smooth(dd.cm[i.cm], h2ocals2.cm[i.cm,"slope"], span=sp, degree=2, evaluation=975)
	# span = smoothing parameter:  low values = span a short segment of data for 
	#	smoothing (more local fit)
	# degree = degree of poly to fit in fitting region
	# evaluation = number of points to evaluate (975 = approx 1 per day)
wv.mn <- (wvson.sm$y+wvcm.sm$y)/2   # mean of smoothed chilled mirror and sonic curves
wv.diff <- (wvson.sm$y-wvcm.sm$y)/2 # difference

#..............................................................................
# plot graph of cals
#..............................................................................

fname <- paste(Lfigs,"FigH2Ocals.CM.ps",sep="")
postscript(fname, colors=ps.colors.scw,horizontal=T)
par(mfrow=c(1,1))

plot( dd.son, rep(0.7, length(dd.son)), type='n', ylim=c(0.4,1), xlab="DOY 2002",ylab="H2O cal coef",
	main="Sonic and ChMir (CM) water cal slopes")
points( dd.son[i.son], h2ocals.sonic.nite.[i.son,"slope"], pch=17, col=col.son)
error.bar( dd.son[i.son], h2ocals.sonic.nite.[i.son,"slope"], h2ocals.sonic.nite.[i.son,"slope.se"], 
	col=col.son, add=T)
# sonic slopes
lines( wvson.sm$x, wvson.sm$y, col=col.son)
abline( v=c(263, 365+10), lty=2, col=col.son)  # days when sonics replaced
text( c(130, 320,500),c(0.96), c("Sonic #420", "Sonic #532", "Sonic #421"), col=col.son)
arrows( c(50,200,435,580), rep(0.96,4), c(0,255,380,800), rep(0.96,2), col=col.son, size=.1, open=T)
abline( v=c(365,365*2), lty=1)
#abline( v=clean.doy, lty=2)  # clean-mirror days
points( dd.cm[i.cm], h2ocals2.cm[i.cm,"slope"], pch=16, col=1)
error.bar( dd.cm[i.cm], h2ocals2.cm[i.cm,"slope"], h2ocals2.cm[i.cm,"slope.se"], col=1, add=T)
lines( wvcm.sm$x, wvcm.sm$y, col=1)
lines( wvcm.sm$x, wv.mn, col=1, lwd=2)
key( 5,.46, text=list(c("Sonic.nite", "CM.Adjust" ),col=c(col.son,1)),points=list(pch=c(17,16), 
	col=c(col.son,1)))
plot( dd.son, rep(0.7, length(dd.son)), type='n', ylim=c(0.4,1), xlab="DOY 2002",ylab="H2O cal coef",
	main="Sonic and ChMir (CM) water cal slopes")
points( dd.cm[i.cm], h2ocals2.cm[i.cm,"slope"], pch=16, col=1)
error.bar( dd.cm[i.cm], h2ocals2.cm[i.cm,"slope"], h2ocals2.cm[i.cm,"slope.se"], col=1, add=T)
points( dd.cm[i.cm], h2ocals2.cm[i.cm,"slope.raw"], pch=1, col=1)
abline(v=c(365,365*2))
key( 5,.46, text=list(c("CM.raw", "CM.Adjust" ),col=c(1,1)),points=list(pch=c(1,16)))

dev.off()

#..............................................................................
# output cals to text file
#..............................................................................

wvsf.sm <- round(cbind(wvcm.sm$x+365+366, wv.mn),3)  # adding 365+366 makes relative to 2000
dimnames(wvsf.sm) <- list(NULL, c("jd.2000", "wvsf.1"))
#write.table(wvsf.sm , file="/lba/km67data/Lcalh2oA.inp", sep="\t", dimnames.write="colnames")
	# remove comment above to write-out table!
