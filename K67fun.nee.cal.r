# luh, Feb. 18, 2005
# completed March 2005.
# based on Ali Dunn's BOREAS year end processing code
#
###########default threshholds IMPORTANT TO SET AND CHECK

parthresh   <- 10		  # default value #it was 7
ustarthresh <- 0.22 	# default value

###########default threshholds IMPORTANT TO SET AND CHECK

#source("fill.67.t.uaz.s")
# create a filled temperature timeseries.
#tt<-fill.67.t(ed1.hr)
#...........nrc already filled at fill.ta 
#
#make sure that there are no gaps in the time vector in the ed1 or fill.ta objects
#combine the ed1.hr object with the filled temperature timeseries
t.range   <- range(ed1.hr[,"JDstart(GMT)"], fill.ta[,"JDstart(GMT)"], na.rm=T)
t.run.all <- seq(t.range[1]*24, t.range[2]*24)/24
#ensure that the match command will work even if the timestamps are a little off.
i <- match(trunc(t.run.all*1000+.1), trunc(ed1.hr[,"JDstart(GMT)"]*1000+.1))   
#added two clm Sunshine sensor #ed1.nee <- ed1.hr[i,1:40]
#added six clm more for wind sensor information -footprint analysis nrc #ed1.nee <- ed1.hr[i,1:43]
ed1.nee <- ed1.hr[i,1:56]
ed1.nee[,"JDstart(GMT)"]<-t.run.all
i<-match(trunc(t.run.all*1000+.1), trunc(fill.ta[,"JDstart(GMT)"]*1000+.1))  
#create a non-running DOY
yr<-rep(NA, nrow(ed1.nee))
GMT<-rep(NA, nrow(ed1.nee))
#2000:366
#   pick<-ed1.nee[,"JDstart(GMT)"]<732						#2001:365
#   GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366
#   yr[pick]<-2001
#   pick<-ed1.nee[,"JDstart(GMT)"]>=732 & ed1.nee[,"JDstart(GMT)"]<1097	#2002:365
#   GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366-365
#   yr[pick]<-2002
#   pick<-ed1.nee[,"JDstart(GMT)"]>=1097 & ed1.nee[,"JDstart(GMT)"]<1462	#2003:365
#   GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366-365-365
#   yr[pick]<-2003
#   pick<-ed1.nee[,"JDstart(GMT)"]>=1462	& ed1.nee[,"JDstart(GMT)"]<1828	#2004:366
#   GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366-365-365-365
#   yr[pick]<-2004
#   pick<-ed1.nee[,"JDstart(GMT)"]>=1828	& ed1.nee[,"JDstart(GMT)"]<2193	#2005:365
#   GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366-365-365-365-366
#   yr[pick]<-2005
#   pick<-ed1.nee[,"JDstart(GMT)"]>=2193						#2006:365
#   GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366-365-365-365-366-365
#   yr[pick]<-2006
#2007:365
pick<-ed1.nee[,"JDstart(GMT)"]<3289                                  	#2008:366
GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366-365-365-365-366-365-365-365                                                                         
yr[pick]<-2008                                                                                                      
pick<-ed1.nee[,"JDstart(GMT)"]>=3289 & ed1.nee[,"JDstart(GMT)"]<3654 	#2009:365
GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366-365-365-365-366-365-365-365-366
yr[pick]<-2009
pick<-ed1.nee[,"JDstart(GMT)"]>=3654 & ed1.nee[,"JDstart(GMT)"]<4020 	#2010:365
GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366-365-365-365-366-365-365-365-366-365
yr[pick]<-2010
pick<-ed1.nee[,"JDstart(GMT)"]>=4020 & ed1.nee[,"JDstart(GMT)"]<4384 	#2011:365
GMT[pick]<-ed1.nee[pick,"JDstart(GMT)"]-366-365-365-365-366-365-365-365-366-365-365
yr[pick]<-2011

ed1.nee<-cbind(ed1.nee,fill.ta[i,"T.filled"], GMT, yr)
#nrc changed to include Sunshine sensor data	#dimnames(ed1.nee)[[2]]<-c(dimnames(ed1.nee)[[2]][1:40], "T.filled", "GMT", "yr")
#nrc changed to include footprint wind sensor data	#dimnames(ed1.nee)[[2]]<-c(dimnames(ed1.nee)[[2]][1:43], "T.filled", "GMT", "yr")
dimnames(ed1.nee)[[2]]<-c(dimnames(ed1.nee)[[2]][1:56], "T.filled", "GMT", "yr")

#ed1.nee<-ed1.nee.orig[,1:40]
l.missingT<-!is.finite(ed1.nee[,"Tasp"])

###################################################################################
#nrc took out the function APPROX and ggfit nrc add 26/06/09 
#APPROX is now approx.lba and was modified
source("approx.lba.s")
#                                                                                                                       
source("ggfit.lba.s")   
#  
#############END functions needed for this script###################################
#
# Assume you are being given an S object of name ed1.hr
#
## NEW: If there is a 5+ day gap in the storage measurement,
## identify it as l.storage.gap.  NEE in these periods will be
## calculated as FCO2 + mean stg for the hour (determined 
## from previous yrs)
print("storage calculations")
nostorage<-is.na(ed1.nee[,"storage.wt"])
l.nostorage<-rep(NA, length(nostorage))
l.nostorage[nostorage]<-0
l.nostorage[!nostorage]<-1
# 1 indicates storage present, 0 missing

d1<- diff(l.nostorage)
l.bad.to.good<-(2:length(l.nostorage))[d1==1]
l.good.to.bad<-(2:length(l.nostorage))[d1==-1]
nn<-length(l.nostorage)
#lastgood<-F					#nrc add 07/26/09 as no "last case" was available
#length.na<-NULL                         	#nrc add 07/26/09 

###########################################nrc start
# "last case" added by nrc 09/12/03 starts in a good storage ends in a bad one
if(l.nostorage[1] == 1 & l.nostorage[nn] == 0){
  lastgood<-F
  ll<-length(l.good.to.bad)
  length.na<-rep(NA, ll)
  l.bad.to.good<-c(l.bad.to.good,length(d1))
  for(i in 1:ll){
    length.na[i] <- l.bad.to.good[i]-l.good.to.bad[i]
  }
}
###########################################nrc end

# If both start and end are missing (0)
if(l.nostorage[1] == 0 & l.nostorage[nn] == 0){
  lastgood<-F
  ll<-length(l.good.to.bad)
  length.na<-rep(NA, ll)
  l.good.to.bad<-c(1, l.good.to.bad) # Since first reading is NA
  for(i in 1:ll){
    length.na[i] <- l.bad.to.good[i] - l.good.to.bad[i]
  }
  # add in last batch of NAs
  length.na<-c(length.na, nn-(l.good.to.bad[ll+1]-1))
}
#
# If both start and end are good (1) #luh added
if(l.nostorage[1] == 1 & l.nostorage[nn] == 1){
  lastgood<-T
  ll<-length(l.good.to.bad)
  length.na<-rep(NA, ll)
  for(i in 1:ll){
    length.na[i] <- l.bad.to.good[i] - l.good.to.bad[i]
  }
}
#
## CHECK if this case works; didn't have dataset ending in good stg
if(l.nostorage[1] == 0 & l.nostorage[nn] == 1){
  lastgood<-T
  ll<-length(l.bad.to.good)
  ll2<-length(l.good.to.bad)
  length.na <- l.good.to.bad - l.bad.to.good[1:ll-1]
  length.na<-c(length.na, length(l.nostorage)-(l.good.to.bad[ll2]-1))
  l.good.to.bad<-c(1, l.good.to.bad) # Since first reading is NA
}
#
#gaps<-NULL				 #nrc 07/07/09 initialize this just in case there is no big gaps
biggap<-length.na >= 120
ll<-length(biggap)
gaps<-(1:ll)[biggap] 

l.storage.gap<-rep(F, nrow(ed1.nee))
if(!lastgood){	#Haven't checked case for when last stg is good!
  if(length(gaps)>1){            	#nrc added 06/23/2009
    for(i in 1:length(gaps)){
      l.storage.gap[l.good.to.bad[gaps[i]]:(l.good.to.bad[gaps[i]]+length.na[gaps[i]]-1)] <- T
    }
  }
}
if(lastgood){	#luh added.
  if(length(gaps)>1){			#nrc added 06/23/2009
    for(i in 1:length(gaps)){
      print(paste("inside lastgood, gaps",length(gaps)))
      l.storage.gap[l.good.to.bad[gaps[i]]:(l.good.to.bad[gaps[i]]+length.na[gaps[i]]-1)] <- T
    }
  }
}

## Compute average hourly storage to fill in times where there are big gaps
#if(length(gaps)>0){            	#nrc added 06/23/2009  
hr.2<-round((ed1.nee[,"GMT"]-trunc(ed1.nee[,"GMT"]))*24)
stg.mean<- tapply(as.numeric(ed1.nee[,"storage.wt"]),list(trunc(ed1.nee[,"GMT"]),hr.2),
                  mean,na.rm=T)
c.hr.2<-as.character(hr.2) ; dd<-as.character(trunc(ed1.nee[,"GMT"]))
#
#manual fix for the 2 NAs in the stg.filled
#if(is.na(stg.mean[263,19])){stg.mean[263,19]<-mean(stg.mean[260:266,19], na.rm=T)}	#commented nrc 06/23/2009
#if(is.na(stg.mean[263,24])){stg.mean[263,24]<-mean(stg.mean[260:266,24], na.rm=T)}
#
############################################nrc start
#added by nrc 09/12/02 to "manually" fix any NAs at the stg.filled
#let's filled by using the day after and the day before... extended to up 4 days
#stg.mean row:DOY col:1:23
pick<-is.na(stg.mean[(nrow(stg.mean)),])
stg.mean[(nrow(stg.mean)),pick] <- stg.mean[(nrow(stg.mean)-1),pick]		#last day
pick<-is.na(stg.mean[1,])
stg.mean[1,pick] <- stg.mean[2,pick]						#first day
for (n in 1:9){
  for(i in (n+1):((nrow(stg.mean))-n)){
    pick<-is.na(stg.mean[i,])
    stg.mean[i,pick]<- (stg.mean[i-n,pick]+stg.mean[i+n,pick])/2
  }
}
###########################################nrc end
# create filled storage object
stg.filled<-ed1.nee[,"storage.wt"]
l.missing.stg<-!is.finite(stg.filled)
nn<-(1:nrow(ed1.nee))[l.missing.stg]

for(ii in nn){
  stg.filled[ii]<-stg.mean[dd[ii],c.hr.2[ii] ]
}

#adjust filled storage to have zero mean in 5-day intervals
###
adj.stg<-tapply(stg.filled,round(ed1.nee[,"JDstart(GMT)"]/5)*5,mean)
ddt <- round(ed1.nee[, "JDstart(GMT)"]/5) * 5
stg.filled.adj <- stg.filled - adj.stg[as.character(ddt)]
stg.fill.noadj<-stg.filled
stg.filled<-stg.filled.adj
#
# Find NEE from FCO2 + storage----------------------------------------------------------------------
#
###nee.all.ed<-ed1.nee[,"nee.wt"]	## raw nee
###THIS ^^^ is OVERWRITTEN WITH BALANCED STORAGE/FILLED
# Also perform for the big gaps in storage, determined above:

nee.all.ed<-ed1.nee[, "fco2"] + stg.filled

days.all.ed<-ed1.nee[,"JDstart(GMT)"]

#filter by u*
lustar<- ed1.nee[,"ustar"] > ustarthresh  & is.finite(ed1.nee[,"ustar"]) 

##compute day/night, binned by 10 day bins, for use when there are no PAR data
#hr.2 is the local time HR, par mean 
hr.2<-round((ed1.nee[,"GMT"]-trunc(ed1.nee[,"GMT"])) *24)
par.mean<- tapply(as.numeric(ed1.nee[,"par"]),list(trunc(ed1.nee[,"GMT"]),hr.2),mean,na.rm=T)

############################################nrc start
#added by nrc 09/12/02 to "manually" fix any NAs at the stg.filled
#let's filled by using the day after or the day before
#par.mean row:DOY col:1:23
pick<-is.na(par.mean[nrow(par.mean),])
par.mean[(nrow(par.mean)),pick] <- par.mean[(nrow(par.mean))-1,pick]	#last 
pick<-is.na(par.mean[1,])
par.mean[1,pick]<- par.mean[2,pick]					#first
for (n in 1:9){
  for(i in (n+1):((nrow(par.mean))-n)){
    pick<-is.na(par.mean[i,])
    par.mean[i,pick]<- (par.mean[i-n,pick]+par.mean[i+n,pick])/2
  }
}
###########################################nrc end
#assign("par.mean",par.mean,where=1)				#nrc
#
c.hr.2<-as.character(hr.2) ; dd<-as.character(trunc(ed1.nee[,"GMT"]))
# Define l.g.fit as daytime, based on composite year
l.par.mean<- par.mean >= parthresh

l.g.fit<-rep(NA,nrow(ed1.nee))

for(ii in 1:nrow(ed1.nee)) {
  # true if daytime
  l.g.fit[ii]<-l.par.mean[dd[ii],c.hr.2[ii]]
}

# Define l.r.fit as nighttime, based on composite year
l.par.mean<- par.mean < parthresh
l.r.fit<-rep(NA,nrow(ed1.nee))
for(ii in 1:nrow(ed1.nee) ) {
  # true if nighttime
  l.r.fit[ii]<-l.par.mean[dd[ii],c.hr.2[ii]]
}

dum<-source("par.filling.uaz.s")
par.filled<-dum[,"par.filled"]
par.status<-dum[,"par.status"]
NetRad.filled<-dum[,"NetRad.filled"]
NetRad.status<-dum[,"NetRad.status"]
print("pass Net.Rad")
# Define Tair----------------------------------------------------------------------------
#
temp.all.ed<-ed1.nee[,"T.filled"]
############################################nrc start
#added by nrc 09/12/02 to "manually" fix any NAs at the temp.all.ed
#let's filled by using the day after at the same time
pick<-is.na(temp.all.ed)
for(n in 1:7) {
  dum<-(length(temp.all.ed))-(n*24)
  dum1<-c((rep(NA, (n*24))),temp.all.ed[1:dum])
  temp.all.ed[pick]<-dum1[pick]
  dum1<-c(temp.all.ed[(n*24):dum],(rep(NA, (n*24)))) 
  temp.all.ed[pick]<-dum1[pick]
}
############################################nrc end
assign("temp.all.ed",temp.all.ed,where=1)				#nrc

respiration.all.ed<- l.r.fit 

nee.select<-nee.all.ed  ## this will be selected for u*, night values of nee
# this is now using balanced storage
nee.select[!lustar | ! respiration.all.ed] <- NA  # put NA for low u* or light
l.rfliers<- (nee.select>20 | nee.select < (-3)) & !is.na(nee.select)
## check previously unremoved fliers (>3 stdev from the mean)
nee.select[l.rfliers]<-NA
r.filled<-is.na(nee.select)	# Flag for calculated, not measured R

good.obs.all.ed<-rep(0, length=length(nee.select))
good.obs.all.ed[is.finite(nee.select)] <- 1
#good.obs.all.ed[1] <- 1
good<-is.finite(good.obs.all.ed) & good.obs.all.ed==1
good.obs.all.ed<-cumsum(good.obs.all.ed)
breaker<-(good.obs.all.ed/50-floor(good.obs.all.ed/50)) == 0
daybreak<-days.all.ed[breaker&good]
#
## breaks with 100 good respiration obs
daybreak<-c(min(days.all.ed), daybreak, max(days.all.ed)) 
#
# NEW: set manual daybreaks for the seasonal transitions EACH year.
# SUPER DUPPER NEW daybreaks for 2008 and 2009 sesonal transitions  	#nrc add 26/06/09
# Achtung baby! be careful if the brakes are to small it would not be able to get ggfit

#ogs<-c(943,1130,1294,1460,1661,1846,1987,2193)					#nrc commented 26/06/09
ogs<-c(943,1130,1294,1460,1661,1846,1987,2193,3135,3272,3434,3641,
       3848,4001) 									#nrc added 26/06/09 
for(i in ogs){
  daybreak<-sort(c(daybreak, i))
  index<-1:length(daybreak)
  gg<-index[daybreak==i]
  #daybreak<-c(daybreak[1:(gg-2)], i, daybreak[(gg+2):length(daybreak)]) 	#nrc commented 26/06/09
  daybreak<-c(daybreak[1:(gg-1)], i, daybreak[(gg+1):length(daybreak)]) 		#nrc added 26/06/09
}

daybreak<-sort(daybreak)
numbreaks<-length(daybreak)
breaks.resp<-daybreak
#
#---------------------------------------------------------------------------------------
#fill missing R with trimmed mean of good values in the interval

R <- rep(NA,nrow(ed1.nee))
lba.r.bkpt<-NULL

for(i in seq(1, numbreaks-2, by = 1)) {
  if(i/10==trunc(i/10)){print(i)}
  # pick chunk of data
  good <- days.all.ed >= daybreak[i] & days.all.ed <  daybreak[i+1] 
  R[good&(!r.filled)]<-nee.select[good&(!r.filled)]
  R[good&r.filled]<-mean(nee.select[good],na.rm=T,trim=.05)
  #foo<-mean(nee.select[good],na.rm=T,trim=.05)		#nrc keep the previous value in memory 090707
  lba.r.bkpt<-rbind(lba.r.bkpt,c(daybreak[i],daybreak[i+1],mean(R[good],trim=.05) ) )
}
good <- days.all.ed >= daybreak[(numbreaks-1)]  & days.all.ed <= daybreak[numbreaks]
if(sum(!is.na(nee.select[good]))>=2){
  R[good&(!r.filled)]<-nee.select[good&(!r.filled)]
  R[good&r.filled]<-mean(nee.select[good],na.rm=T,trim=.05)
} else {
  refill<-days.all.ed >= daybreak[(numbreaks-2)]  & days.all.ed <  daybreak[numbreaks-1]
  R[good]<-mean(R[refill]) } # if too few good points fill all of the R in the last bin with mean prev
lba.r.bkpt<-rbind(lba.r.bkpt,c(daybreak[(numbreaks-1)] ,daybreak[numbreaks],mean(R[good],trim=.05) ) )

############################################nrc start                                  
#check if there are still missing R values, particularly the last value is stuborn
#for the time being, let's filled by using the day after or the day before 
#let's filled by using the day after at the same time
pick<-is.na(R); if (sum(is.na(R))>0){
  for(n in 1:7) {
    pick<-is.na(R)
    dum<-(length(R))-(n*24)
    dum1<-c((rep(NA, (n*24))),R[1:dum])
    R[pick]<-dum1[pick]
    pick<-is.na(R)
    dum1<-c(R[(n*24):dum],(rep(NA, (n*24)))) 
    R[pick]<-dum1[pick]
  }
}
###########################################nrc end        
dimnames(lba.r.bkpt)<-list(NULL,c("JDstart","JDend","Rmean"))
if(sum(is.na(R))>0)stop("NAs left in R")
print("pass R calc")
#---------------------------------------------------------------------------------------
# now derive GEE
###########################################

#  Leave out; we are already setting nighttime G to 0 
#par.filled[par.filled< parthresh | !l.g.fit ]<-NA
gee.dummy<-nee.all.ed - R
nee.all.ed.night<-nee.all.ed
gee.dummy[!lustar |!l.g.fit]<-NA		# no low u* periods and no nights
nee.all.ed.night[!lustar |!l.g.fit]<-NA		# no low u* periods and no nights

# don't use outlandish values to fit
wild <- gee.dummy > 20 | gee.dummy <(-46)			# 3 stdev
gee.dummy[wild] <-NA
wild <- nee.all.ed.night<(-37) | nee.all.ed.night>18	#3 stdev
nee.all.ed.night[wild] <- NA

good.obs.all.ed<-rep(0, length=length(nee.all.ed))
good.obs.all.ed[is.finite(gee.dummy)] <- 1
good.obs.all.ed[1] <- 1
good<-is.finite(good.obs.all.ed) & good.obs.all.ed==1 ## obsolete, all elements finite
good.obs.all.ed<-cumsum(good.obs.all.ed)
breaker<-(good.obs.all.ed/75-floor(good.obs.all.ed/75)) == 0
daybreak<-days.all.ed[breaker&good] ## obsolete, all elements finite
daybreak<-c(min(days.all.ed), daybreak, max(days.all.ed)) ## breaks with 75 good gee obs

# merge last two bins to make sure they have adequate size.
zz<-length(daybreak)
daybreak<-c(daybreak[1:(zz-2)], daybreak[zz])

# NEW: set manual daybreaks at start of growing season EACH year.

for(i in ogs){
  daybreak<-sort(c(daybreak, i))
  index<-1:length(daybreak)
  gg<-index[daybreak==i]
  #daybreak<-c(daybreak[1:(gg-2)], i, daybreak[(gg+2):length(daybreak)])		#commented nrc 24/06/09
  daybreak<-c(daybreak[1:(gg-1)], i, daybreak[(gg+1):length(daybreak)])   
}

daybreak<-sort(daybreak)
numbreaks<-length(daybreak)
breaks.gee<-daybreak
GEE <- rep(NA,nrow(ed1.nee))
lba.bkpt<-NULL
## = lba.bkpt:  nls coefs for each breakpoint interval except the last--light curve information

for(i in seq(1, numbreaks-1, by = 1)) {
  good <- days.all.ed >= daybreak[i] & days.all.ed <  daybreak[i+1] # pick chunk of data
  # if ((!is.null(length(gee.dummy[good]))) & ((length(gee.dummy[good]))>0)) {  #nrc added 07/17/09
  if ((!is.null(length(gee.dummy[good]))) & ((length(gee.dummy[good]))>2)) {  #nrc added 07/17/09
    print("i")
    print(i)
    x<-gee.dummy[good];		assign("gee.dummy.good",x,where=1)
    x<-par.filled[good];		assign("par.filled.good",x,where=1)
    x<-l.g.fit[good];		assign("l.g.fit.good",x,where=1)
    x<-temp.all.ed[good];	assign("temp.all.ed",x,where=1)
    gum<-ggfit(gee.dummy[good],par.filled[good],l.g.fit[good], temp.all.ed[good] )
    assign("gum",gum,where=1)
    gum2<-ggfit(nee.all.ed.night[good],par.filled[good],l.g.fit[good], temp.all.ed[good] )
    assign("gum2",gum2,where=1)
    GEE[good]<-as.vector(gum[[1]])
    lba.bkpt<-rbind(lba.bkpt,c(daybreak[i],daybreak[i+1],as.vector(gum2[[2]])) )
  }
}

#nrc commented the last bin calculation, it was generating all funny values for GEE
# mostly ~-5umol m-2 s-1 at nighttime 09/12/07
# Now calculate last bin
#good <- days.all.ed >= daybreak[(numbreaks-1)]  & days.all.ed <= daybreak[numbreaks]
#zippo<-if(sum(!is.na(gee.dummy[good])>=2) ){
# if (!is.null(dim(gee.dummy[good]))) { 						#nrc added 26/06/09
#       GEE[good]<-as.vector(ggfit(gee.dummy[good],par.filled[good],
#                             l.g.fit[good],temp.all.ed[good])[[1]]) 
# }
# } else {
#  refill<-days.all.ed >= daybreak[(numbreaks-2)]  & days.all.ed <  daybreak[numbreaks-1]
#  GEE[good]<-mean(GEE[refill]) 
#} # if too few good points fill all of GEE in the last bin with mean prev

############################################nrc start                                  
#check if there are still missing GEE values, particularly the last value is stuborn
#for the time being, let's filled by using the day after or the day before 
#let's filled by using the day after at the same time
pick<-is.na(GEE); if (sum(is.na(GEE))>0){
  for(n in 1:7) {
    pick<-is.na(GEE)
    dum<-(length(GEE))-(n*24)
    dum1<-c((rep(NA, (n*24))),GEE[1:dum])
    GEE[pick]<-dum1[pick]
    pick<-is.na(GEE)
    dum1<-c(GEE[(n*24):dum],(rep(NA, (n*24)))) 
    GEE[pick]<-dum1[pick]
  }
}
###########################################nrc end 

if(sum(is.na(GEE))>0)stop("NAs left in GEE")
dimnames(lba.bkpt)<-list(NULL,c("JDstart","JDend","a1-r","a2-par0coef","a3-halfsat","a1.p-val", 
                                "a2.p-val", "a3.p-val"))
#eliminate the non-significant values
for(i in 1:nrow(lba.bkpt)){
  bad<-lba.bkpt[i,c("a1.p-val","a2.p-val", "a3.p-val")]>.05
  lba.bkpt[i,c("a1.p-val","a2.p-val", "a3.p-val")][bad]<-NA
}
#
# Now compute 
#
#--------------Filled NEE -----------------------------------------------------------------------------------
#
## Now make a synthetic NEE object equal to R + GEE
## It should have no gaps in it! We will use this to 
## fill NEE when necessary.

NEE.synthetic<-R+GEE
NEE<-nee.all.ed

# fill in times with low u*/wind from bad direction with synthetic NEE

NEE[!lustar]<-NEE.synthetic[!lustar]

# fill in remaining NA NEE with synthetic NEE

l.missingNEE<-is.na(NEE)
NEE[l.missingNEE]<-NEE.synthetic[l.missingNEE]

# Also, fill in outlandish NEE values with synthetic (only a few)
wild<-abs(NEE) > 35		#~3 stdev
NEE[wild]<-NEE.synthetic[wild]
l.missingNEE[wild]<-T

# Construct status word for filling
# 0 = !l.ustar		1	u* < 0.30; filled with R+GEE
# 1 = l.missingPAR	2	no PAR; PAR was filled
# 2 = l.missingT	4	no Tair available
# 3 = l.missingNEE	8	No NEE and not !lustar; filled in with R+GEE
# 4 = r.filled		16	R calculated, not measured (either day/calm night)
# 5 = l.storage.gap	32	Storage gap of >= 5 days; filled with mean storage value

S.ustar<-rep(NA, length(lustar))
S.missingPAR<-rep(NA, length(l.missingPAR))
S.missingT<-rep(NA, length(l.missingT))
S.missingNEE<-rep(NA, length(l.missingNEE))
S.r.filled<-rep(NA, length(r.filled))
S.storage.gap <-rep(NA, length(l.storage.gap))

S.ustar[lustar]<-0
S.ustar[!lustar]<-1

S.missingPAR[!l.missingPAR]<-0
S.missingPAR[l.missingPAR]<-2

S.missingT[!l.missingT]<-0
S.missingT[l.missingT]<-4

S.missingNEE[!l.missingNEE]<-0
S.missingNEE[l.missingNEE]<-8

S.r.filled[!r.filled]<-0
S.r.filled[r.filled]<-16

S.storage.gap[!l.storage.gap]<-0
S.storage.gap[l.storage.gap]<-32

Status<-rep(NA, length(S.ustar))
for(i in 1:length(Status)){
  Status[i]<-S.ustar[i] + S.missingPAR[i] + S.missingT[i] + S.missingNEE[i] + S.r.filled[i] + 
    S.storage.gap[i] }

#----------------------------------------------------------------------------------------------------
#for checking

fill.ta.bkpt<-(lba.bkpt[,1]+lba.bkpt[,2])/2
#113<-is.finite(lba.bkpt[, "a1-r"])	      #nrc commented	07/19/09
#114<-is.finite(lba.r.bkpt[, "Rmean"])          #nrc commented  07/19/09
good.bkpt<-is.finite(lba.bkpt[, "a1-r"]) 	      #nrc and change 113=good.bkpt
good.r.bkpt<-is.finite(lba.r.bkpt[, "Rmean"])	#nrc and change 114=good.r.bkpt 
uu3 <- lowess(fill.ta.bkpt[good.bkpt], lba.bkpt[good.bkpt, "a1-r"], f = 90/diff(range(fill.ta.bkpt))) 
uu4 <- lowess((lba.r.bkpt[good.r.bkpt,1]+lba.r.bkpt[good.r.bkpt,2])/2, lba.r.bkpt[good.r.bkpt, "Rmean"], 
              f = 90/diff(range(fill.ta.bkpt))) 
##use Savitsky-Golay here to preserve sums ?
#dum<-APPROX(fill.ta.bkpt[ll3],lba.bkpt[ll3,"a1-r"],xout=5+seq(ed1.nee[1,"JD"],ed1.nee[nrow(ed1.nee),"JD"],10)) 
#commented nrc
xout=5+seq(ed1.nee[1,"JD"],ed1.nee[nrow(ed1.nee),"JD"],10)	#added nrc 07/18/09
xout<-xout[xout<ed1.nee[nrow(ed1.nee),"JD"]]		        #added nrc 07/18/09 
dum<-approx.lba(fill.ta.bkpt[good.bkpt],lba.bkpt[good.bkpt,"a1-r"],xout)	        #added nrc 07/18/09 
print("pass dum approx")

#nrc: what is savgol.tdr??
savgol.tdr<-(dum$y[!is.na(dum$y)])
#R.lt<-cbind(dum$x[!is.na(dum$y)],savgol.tdr(dum$y[!is.na(dum$y)]))
R.lt<-cbind(dum$x[!is.na(dum$y)],savgol.tdr)
R.light<-approx.lba(uu3$x,uu3$y,xout=ed1.nee[,"JD"])$y
print("after R.light") 
#
#combine data ***************************************************************************************
#
ed1.hr<-cbind(ed1.nee, NEE, R, GEE, R.light,stg.filled , par.filled ,par.status, NetRad.filled,
               NetRad.status, hr.2 , Status)
dum<-dimnames(ed1.hr)[[2]]
dimnames(ed1.hr)<-NULL
dimnames(ed1.hr)[[2]]<-dum
#
#knock out the last three days of bad data		#commented nrc 07/19/09
#luh, 6/29/06
#ed1.hr[ed1.hr[,"JD"]>2212.71, c("NEE", "GEE", "R")]<-NA
#
########################nrc commented this # start # and added the filling
##fill in a couples of gaps in pressure
assign("ed1.gnd",ed1.hr,where=1)
month.length<-c(31,28,31,30,31,30,31,31,30,31,30,31)		    #added by nrc 07/19/10
month.length.leap<-c(31,29,31,30,31,30,31,31,30,31,30,31)		#added by nrc 07/19/09
trick=366+365+365+365+366+365+365+365+366+365+365+365       #days from 2002
pick<-ed1.hr[,"Pamb.Pa"]<90000 | ed1.hr[,"Pamb.Pa"]>130000
ed1.hr[pick,"Pamb.Pa"]<-NA
pressure.lookup<-as.matrix(t(tapply(ed1.hr[,"Pamb.Pa"],
                                    list(month=cut(ed1.hr[,"JDstart(GMT)"]-trick,c(0,cumsum(c(0,month.length.leap, month.length, month.length, month.length)))), 
                                         time=floor((ed1.hr[,"JDstart(GMT)"]+5/(24*60))%%1*24)), mean, na.rm=T)))
pressure.lookup<-cbind((seq(0, 23,1))/24, pressure.lookup)

dum<-cumsum(c(0,month.length.leap, month.length, month.length, month.length))
for ( i in 1:12){
  pick<-is.na(ed1.hr[,"Pamb.Pa"]) & floor(ed1.hr[,"GMT"])>dum[i] & 
    floor(ed1.hr[,"GMT"])<=dum[i+1] 
  picky<-match(round(ed1.hr[pick,"JD"]%%1,3), round(pressure.lookup[,1],3))
  ed1.hr[pick,"Pamb.Pa"]<-pressure.lookup[picky,i+1]
}
#*****************************
month.length.leap<-(c(1:366))
pressure.lookup<-as.matrix(t(tapply(ed1.hr[,"Pamb.Pa"],
                                    list(month=cut(ed1.hr[,"GMT"],c(0,month.length.leap)), 
                                         time=floor((ed1.hr[,"JDstart(GMT)"]+5/(24*60))%%1*24)), mean, na.rm=T)))
pressure.lookup<-cbind((seq(0, 23,1))/24, pressure.lookup)

dum<-(c(1:366))
for ( i in 1:366){
  pick<-is.na(ed1.hr[,"Pamb.Pa"]) & floor(ed1.hr[,"GMT"])>dum[i] & 
    floor(ed1.hr[,"GMT"])<=dum[i+1] 
  picky<-match(round(ed1.hr[pick,"JD"]%%1,3), round(pressure.lookup[,1],3))
  ed1.hr[pick,"Pamb.Pa"]<-pressure.lookup[picky,i+1]
}

########################nrc commented this # start # and added the filling


########################nrc end 
##interpolation biases this
########################nrc start
#ps.colors added by nrc 07/18/09                                                                                                         
ps.colors.scw<-as.matrix(c(0.,0.,0., 0.,0.,1., 0.627451,0.1254902,0.9411765, 1.,0.,0., 1.,0.6470588,0.,                                  
                           0.,1.,0., 1.,1.,0., 0.6470588,0.1647059,0.1647059, 0.,1.,1., 0.6784314,0.8470588,0.9019608, 1.,0.8431373,0.,                             
                           0.9333333,0.,0., 0.545098,0,0, 0.7490196,0.7490196,0.7490196, 0.4980392,0.4980392,0.4980392, 0.,0.,0.8039216, 0.,0.,0.545098,            
                           0.3019608,0.3019608,0.3019608), ncol = 3., byrow = T)
########################nrc end

#postscript("Fig.R_JD.ps",colors=ps.colors.scw)
##plot(ed1.hr[, "JD"], ed1.hr[, "R"] ,xlab="Day since 1/1/00",ylab="R (micromoles/m2/s)",pch=3) #nrc
#plot(ed1.hr[, "JDstart(GMT)"], ed1.hr[, "R"] ,xlab="Day since 1/1/00",ylab="R (micromoles/m2/s)",pch=3,
# xlim=c(ed1.hr[1,"JDstart(GMT)"],ed1.hr[(nrow(ed1.hr)),"JDstart(GMT)"]),
# ylim=c(0,30))											#nrc addeed lim  
#lll <- ed1.hr[, "par.filled"] < parthresh & ed1.hr[, "ustar"] > ustarthresh
#points(ed1.hr[, "JD"][lll], (ed1.hr[, "fco2"] + ed1.hr[, "stg.filled"])[
#    lll], col = 4,pch=4)
#lines(uu3, col = 2, lwd = 3)
#points(fill.ta.bkpt, lba.bkpt[, "a1-r"], pch = 15, col = 3, lwd = 3)
#lines(R.lt[,1],R.lt[,2], lty=2, lwd=2)
#dev.off()
#postscript("Fig.R_JD_binned.ps",colors=ps.colors.scw)
#plot(fill.ta.bkpt, lba.bkpt[, "a1-r"], pch = 4,xlab="Day since 1/1/2000",ylab="R")
#lines(uu3, lwd = 3)
#points((lba.r.bkpt[,1]+lba.r.bkpt[,2])/2, lba.r.bkpt[, "Rmean"],col=4,pch=3)
#lines(uu4,col=4)
#mtext(side=3,col=1,adj=.25,"X light curve lim(PAR->0)")
#mtext(side=3,col=4,adj=.75,"+ Night data u*>0.30")
#dev.off()
##---------------------------------------------------------
#zz<-tapply(ed1.hr[,"NEE"],ed1.hr[,"hr.2"],mean,trim=.05,na.rm=T)
#zz1<-tapply(ed1.hr[,"par.filled"],ed1.hr[,"hr.2"],mean,trim=.05,na.rm=T)
##
#postscript("Fig.NEE_PAR_HR.ps", colors=ps.colors.scw)
###plot(zz1,zz,xlab="PAR",ylab="NEE")					#nrc commented
#plot(zz1,zz,xlab="PAR",ylab="NEE",xlim=c(0,600),ylim=c(-10,10))
#lines(zz1,zz)
#text(zz1,zz-1,names(zz))
#dev.off()
#lustar <- ed1.hr[, "par.filled"] < parthresh & ed1.hr[, "ustar"] > ustarthresh
#lpar <- ed1.hr[, "par.filled"] < parthresh 
##nn <- tapply(lustar, round(ed1.hr[, "JD"], -1), sum, na.rm = T)
##nn1 <- tapply(lpar, round(ed1.hr[, "JD"], -1), sum, na.rm = T)
#nn <- tapply(lustar, round(ed1.hr[, "JDstart(GMT)"], -1), sum, na.rm = T)                                                                           
#nn1 <- tapply(lpar, round(ed1.hr[, "JDstart(GMT)"], -1), sum, na.rm = T) 
## nrc all 0
#postscript("Fig.goodpts.ps", colors=ps.colors.scw)
##plot(as.numeric(names(nn)), nn/nn1, pch = 15, type = "o",xlab="Day since 1/1/2000",	#nrc commented
##  ylab="Fraction of good night points/10 days")
#plot(as.numeric(names(nn)), nn/nn1, pch = 15, type = "o",xlab="Day since 1/1/2000",
#  ylab="Fraction of good night points/10 days",
#  xlim=c(ed1.hr[1,"JDstart(GMT)"],ed1.hr[(nrow(ed1.hr)),"JDstart(GMT)"]),ylim=c(0,1))
#abline(h=0, col=3)
#dev.off()
#T.hr<-tapply(ed1.hr[,"T.filled"],ed1.hr[,"hr.2"],mean,na.rm=T,trim=.05) 
#r.hr<-tapply(ed1.hr[,"R"],ed1.hr[,"hr.2"],mean,na.rm=T,trim=.05) 
##postscript("Fig.T_R_hr.ps", colors=ps.colors.scw)
###plot(T.hr,r.hr,xlab="hourly mean T",ylab="hourly mean R",type="o",pch=15,sub="Entire data set") #nrc commented 
#plot(T.hr,r.hr,xlab="hourly mean T",ylab="hourly mean R",type="o",pch=15,sub="Entire data set",
#	 xlim=c(24,27),
#	 ylim=c(7,9))
#text(T.hr,r.hr-.01,names(zz))
#dev.off()
#yr.mean.nee<-(mean(ed1.hr[, "NEE"]) * 1.2e-05 * 10000. * 86400 * 365.25)/1000/1000 
#yr.mean.gee<-(mean(ed1.hr[, "GEE"]) * 1.2e-05 * 10000. * 86400 * 365.25)/1000/1000 
#yr.mean.r<-(mean(ed1.hr[, "R"]) * 1.2e-05 * 10000. * 86400 * 365.25)/1000/1000 
#lba.all.ann.mean<-c(yr.mean.nee,yr.mean.gee,yr.mean.r)
#names(lba.all.ann.mean)<-c("mean.nee","mean.gee","mean.r")
#delta.t<-round(unique(round(diff(ed1.hr[,"JD"]),5))*86400) #time interval in sec.
#postscript("Fig.cumsums.ps", colors=ps.colors.scw)
#par(mfrow=c(2,1))
##plot(ed1.hr[,"JDstart(GMT)"],cumsum(ed1.hr[,"NEE"])*delta.t*12e-9*1e4,type="l",xlab="Day since 1/1/2000",
##	ylab="Cum NEE (kgC/ha)")
#plot(ed1.hr[,"JDstart(GMT)"],cumsum(ed1.hr[,"NEE"])*delta.t*12e-9*1e4,type="l",xlab="Day since 1/1/2000",                                          
#       ylab="Cum NEE (kgC/ha)", 
#       xlim=c(ed1.hr[1,"JDstart(GMT)"],ed1.hr[(nrow(ed1.hr)),"JDstart(GMT)"]),
#       ylim=c(-100,5000)) 
#abline(v=c(732,1097,1462,1828), col=2)
#title(sub=paste("Annual Mean NEE=",round(lba.all.ann.mean[1],1)," Mean GEE=",round(lba.all.ann.mean[2],1)
#                ," Mean R=",round(lba.all.ann.mean[3],1)))
#zzg<-cumsum(ed1.hr[,"GEE"])*delta.t*12e-9*1e4
#zzr<-cumsum(ed1.hr[,"R"])*delta.t*12e-9*1e4
##plot(ed1.hr[,"JD"],zzr,ylim=range(c(-zzg,zzr)),type="l",xlab="Day since 1/1/2000",
#	ylab="Cumulative C exch  (kgC/ha)",
#	xlim=c(ed1.hr[1,"JDstart(GMT)"],ed1.hr[(nrow(ed1.hr)),"JDstart(GMT)"]),
#	ylim=c(-200,17000))
#lines(ed1.hr[,"JD"],-zzg,col=5)
#legend(5,1400,legend=c("GEE","R"),lty=c(1,1),col=c(5,1))
#dev.off()
##look closely at low par values
#nee.day.5par <- tapply(ed1.hr[l.g.fit, "fco2"] + ed1.hr[l.g.fit, "stg.filled"], 
#      round(ed1.hr[l.g.fit, "par.filled"]/5) * 5, mean, na.rm = T, trim = 0.05)
#lustar0 <- ed1.hr[, "ustar"] > ustarthresh
#nee.day.ustar.5par <- tapply(ed1.hr[lustar0 & l.g.fit, "fco2"] + ed1.hr[
#	lustar0 & l.g.fit, "stg.filled"], round(ed1.hr[lustar0 & l.g.fit,
#	"par.filled"]/5) * 5, mean, na.rm = T, trim = 0.05)
#nee.night.ustar <- mean(ed1.hr[lustar0 & l.g.fit, "fco2"] + ed1.hr[lustar0 &
#	l.g.fit, "stg.filled"], na.rm = T, trim = 0.05)
#nee.night.ustar <- mean(ed1.hr[lustar0 & !l.g.fit, "fco2"] + ed1.hr[lustar0 &
#	!l.g.fit, "stg.filled"], na.rm = T, trim = 0.05)
#postscript("Fig.light_nee_all.ps", colors=ps.colors.scw)
##plot(as.numeric(names(nee.day.ustar.5par)), nee.day.ustar.5par, pch = 15, type
##	 = "o",xlab="PAR",ylab="NEE")
#plot(as.numeric(names(nee.day.ustar.5par)), nee.day.ustar.5par, pch = 15, type                                                             
#        = "o",xlab="PAR",ylab="NEE",xlim=c(0,2500),ylim=c(0,30))
#abline(v = 5, col = 5)
#abline(h = nee.night.ustar, lty = 3)
#text(1000,nee.night.ustar+1,"Night mean (u*>.30)")
#text(parthresh+2,-20,"parthresh",col=5,adj=0)
#dev.off()
#postscript("Fig.nee_lowpar.ps", colors=ps.colors.scw)
#ll1 <- as.numeric(names(nee.day.ustar.5par)) <= 200 & as.numeric(names( 
#        nee.day.ustar.5par)) >= 0 
#fit1 <- lsfit(as.numeric(names(nee.day.ustar.5par))[ll1], nee.day.ustar.5par[ 
#        ll1])    
#ll2 <- as.numeric(names(nee.day.ustar.5par)) <= 100 & as.numeric(names( 
#        nee.day.ustar.5par)) >= 0 
#fit2 <- lsfit(as.numeric(names(nee.day.ustar.5par))[ll2], nee.day.ustar.5par[ 
#        ll2])    
#plot(as.numeric(names(nee.day.ustar.5par))[ll1], nee.day.ustar.5par[ll1], pch = 3, type  
#         = "o", xlim = c(0, 200), ylim = c(-10, 10), err = -1,xlab="PAR",ylab="NEE") 
##         = "o", xlim = c(0, 200), ylim = c(0, 10), err = -1,xlab="PAR",ylab="NEE") 
#abline(fit2$coef, lwd = 3) 
#abline(fit1$coef) 
##text(25,3,paste("Intercept PAR<200=",round(fit1$coef[1],2),"Intercept PAR<100=",round(fit2$coef[1],2),
#text(100,3,paste("Intercept PAR<200=",round(fit1$coef[1],2),"Intercept PAR<100=",round(fit2$coef[1],2),
#"(=",round(fit2$coef[1]+7*fit2$coef[2],2)," at PAR=parthresh)",
#     "Night NEE u*>.30 =",round(nee.night.ustar,2)))
#abline(h = nee.night.ustar, lty = 3)
#dev.off()
##
#postscript("Fig.annual.nee.cycles.ps", colors=ps.colors.scw)
##plot(ed1.hr[,"JDstart(GMT)"], cumsum(ed1.hr[,"NEE"]*.432), type="l", xlab="DOY since 2000", 
##	ylab="cum NEE(KgC/ha)")
#plot(ed1.hr[,"JDstart(GMT)"], cumsum(ed1.hr[,"NEE"]*.432), type="l", xlab="DOY since 2000",                                               
#        ylab="cum NEE(KgC/ha)",
#        xlim=c(ed1.hr[1,"JDstart(GMT)"],ed1.hr[(nrow(ed1.hr)),"JDstart(GMT)"]),ylim=c(-100,5000))
#abline(v=c(732,1097,1462,1828, 2193))
#axis(at=julian(rep(1,4),rep(1,4),2002:2005, origin=c(12,31,1999)), side=3, labels=F)
#axis(at=julian(rep(7,4),rep(7,4),2002:2005, origin=c(12,31,1999)), side=3, labels=2002:2005, ticks=F)
##pick<-ed1.hr[,"yr"]==2002
#pick<-ed1.hr[,"yr"]==2009
##plot(ed1.hr[pick,"GMT"], cumsum(ed1.hr[pick,"NEE"]*.432), type="l", ylim=c(-500,3200), 
##	ylab="cum annual NEE (KgC/ha)")
#plot(ed1.hr[pick,"GMT"], cumsum(ed1.hr[pick,"NEE"]*.432), type="l", ylim=c(-500,3200),
#	ylab="cum annual NEE (KgC/ha)", 
#	xlim=c(ed1.hr[1,"JDstart(GMT)"],ed1.hr[(nrow(ed1.hr)),"JDstart(GMT)"])) 
#abline(h=0, lty=2) 
##for ( i in 2003:2005){
#for ( i in 2008:2009){
#	pick<-ed1.hr[,"yr"]==i
#	points(ed1.hr[pick,"GMT"], cumsum(ed1.hr[pick,"NEE"]*.432), type="l", col=i-2000)}
#key(10,3000,col=c(1,3:5), text=2002:2005)
#par(mfrow=c(3,4))
##for ( i in 2002:2005){
#for ( i in 2008:2009){
#	pick<-ed1.hr[,"yr"]==i
#	plot(ed1.hr[pick,"GMT"],cumsum(ed1.hr[pick,"NEE"]*.432), type="l", xlab="DOY", 
#		ylab="cum NEE (kgC/ha)", xlim=c(1,366),	ylim=c(-500,5000), main=paste(i))
#	abline(h=0, lty=2)}
##for ( i in 2002:2005){
#for ( i in 2008:2009){ 
#	pick<-ed1.hr[,"yr"]==i
#dum<-tapply(ed1.hr[pick,"T.filled"],floor(ed1.hr[pick,"GMT"]),mean, trim=0.05)
#plot(as.numeric(names(dum)), dum, type="o", xlab="DOY", ylab="Daily mean temperature (C)", xlim=c(1,366),
#	ylim=c(23,29))}
##nrc no precip available 
##for ( i in 2002:2005){
#for ( i in 2008:2009){
##	pick<-precip[,"Year"]==i
##	plot(precip[pick,"DOY"],cumsum(precip[pick,"mean.precip.mm"]), xlim=c(1,366), ylim=c(0,2500), 
##		ylab="cum precipitation (mm)", type="l")}
#       pick<-ed1.hr[,"JDstart(GMT)"]==i                                                                                                       
#       plot(ed1.hr[pick,"JDstart(GMT)"],cumsum(ed1.hr[pick,"rain"]), xlim=c(1,366), ylim=c(0,2500),                                  
#               ylab="cum precipitation (mm)", type="l")}
#dev.off()