profile.hts<-tower.hts[substring(dimnames(tower.hts)[[1]],1,4)=="prof"]
profile.wts<-c(6.1,-.5*diff(profile.hts,2),1.5)
#select dates
ldate<-pf.co2.fin[,1]>160 & pf.co2.fin[,1] < 195
#
lll<- ldate & pf.co2.fin[,"level"] != 9 & pf.co2.fin[,"level"]!=0 & !is.na(pf.co2.fin[,"co2"])
xx<-pf.co2.fin[lll,1] ;  yy<-profile.hts[pf.co2.fin[lll,"level"]] ; zz<-pf.co2.fin[lll,"co2"]
#uu<-interp(xx,yy,zz,xo=round(martens.data[,2],4),yo=rev(profile.hts))
# select times:  use ed1.fin (hourly), determine if .5 hr must be added
tt<-round(martens.data[,2],4) # selected using Rn times
no67<-tt>183.5 & tt < 185 # remove vacancy -- generalizing needed
tt<-tt[!no67]
co2.interp<-NULL
for(nn in 1:8){
  lnn<-pf.co2.fin[,"level"]==nn & !is.na(pf.co2.fin[,"co2"]) &ldate
  co2.interp<-cbind(co2.interp,approx(x=pf.co2.fin[lnn,1],y=pf.co2.fin[lnn,"co2"],
                                      xo=tt )$y )
}
dimnames(co2.interp)<- list(format(round(tt,4)),as.character(profile.hts))
co2.colmean.profile<-(co2.interp%*%profile.wts)/sum(profile.wts)
lvl9<-pf.co2.fin[,"level"]==9 & !is.na(pf.co2.fin[,"co2"]) &ldate
lvl1<-pf.co2.fin[,"level"]==1 & !is.na(pf.co2.fin[,"co2"]) &ldate
uu<-approx(x=pf.co2.fin[lvl9,1],y=pf.co2.fin[lvl9,"co2"],
           xo=tt )$y 
gig<-lsfit(uu,co2.colmean.profile)$coef
co2.colmean.9<-gig[1]+gig[2]*uu
names(co2.colmean.9)<-format(round(tt,4))
#           Find backgd data with high U*, interpolate to the grid:  Martens, then CO2
#note date selection here
ledate<-ed1.fin[,"doy"]>160 & ed1.fin[,"doy"]<195 & ed1.fin[,"ustar"]>0.2
tth<-ed1.fin[ledate,"hr.run"]  ##windy hours in the period
tth<-tth[!is.na(tth)]
#
pf.hhr<-trunc(pf.co2.fin[,1]*24) # binning the hours
ldumm<-match(pf.hhr,tth)# note date selection also made;  matches to windy hours (tth)
nnc<-(1:length(ldumm))[!is.na(ldumm)&lvl1]
#should be xo=tth for comparison with eddy fluxes
co2.bkg<-approx(x=pf.co2.fin[nnc,1],y=pf.co2.fin[nnc,"co2"],xo=round(tt,4))$y
names(co2.bkg)<-round(tt,4)
#
tt7 <- names(co2.bkg) 
co2.canopy.analysis <- cbind(co2.interp, co2.colmean.profile, co2.colmean.9, 
                             co2.bkg) 
dimnames(co2.canopy.analysis)[[2]][9] <- "colmean.profile" 
dimnames(co2.canopy.analysis) <- list(tt7, dimnames(co2.canopy.analysis)[[2]]) 
#
postscript("Fig.colmeans_martens_67.ps",colors=ps.colors.scw,horizontal=F)
#
par(mfg=c(1,1,2,1))
par(mar=c(4,4,2,4)+.15)
plot(as.numeric(names(co2.colmean.9)),co2.colmean.9,type="l",xlim=c(160,195),
     xlab="DOY 2001",ylab="Column mean carbon dioxide (ppm)")
par(new=T)
plot(as.numeric(names(martens.colmeans)),martens.colmeans,type="l",col=4,xlim=c(160,195),
     axes=F,xlab="",ylab="")
axis(4,srt=90)
mtext(side=4,srt=90,line=3,col=4,"Radon mean (pCi)")
#
par(mfg=c(2,1,2,1))
plot(as.numeric(names(co2.colmean.9)),co2.colmean.9-co2.bkg,type="l",xlim=c(160,195),
     xlab="DOY 2001",ylab="Col. mean carbon dioxide - BKG (ppm)")
par(new=T)
plot(as.numeric(names(martens.colmeans)),martens.colmeans-martens.bkg,type="l",col=4,xlim=c(160,195),
     axes=F,xlab="",ylab="",ylim=c(-.03,.3))
axis(4,srt=90)
mtext(side=4,srt=90,line=3,col=4,"Radon mean - BKG (pCi)")
dev.off()
#
#         plot concentration profile time series, expanded x axis
postscript("Fig.martens_67_expanded.ps",colors=ps.colors.scw, horizontal=F)
par(mfrow=c(4,1),mar=c(4,4,0,0)+.15)
dd<-seq(160,190,5)
for(daystart in dd){
  dayend<-daystart+5     # plot 5-day segements
  plot(0,0,type="n",ylim=range(martens.data[,3:9],na.rm=T),xlim=c(daystart,dayend+1),
       xlab="Day of Year (GMT)",ylab="Rn pCi")
  abline(v=daystart:(dayend+1),lty=2)
  lmart<-martens.data[,2]>=daystart & martens.data[,2]<=dayend
  for(ii in 3:9){
    lines(martens.data[lmart,c(2,ii)],col=ii-2)
  }
  LEGND(dayend,max(martens.data[,3:9],na.rm=T),legend=dimnames(martens.data)[[2]][3:9],
        col=1:7,cex=.5,lty=rep(1,7))
  ldate<-pf.co2.fin[,1]>=daystart & pf.co2.fin[,1] <= dayend
  plot(0,0,type="n",ylim=range(pf.co2.fin[ldate,3],na.rm=T),xlim=c(daystart,dayend+1),
       xlab="Day of Year (GMT)", ylab="CO2 ppm")
  abline(v=daystart:(dayend+1),lty=2)
  for(lvl in 1:8){
    ccc<-(1:8)[9-lvl]
    lll<-pf.co2.fin[,2]==lvl & ldate
    lines(pf.co2.fin[lll,c(1,3)],col=ccc)
  }
  LEGND(dayend,max(pf.co2.fin[ldate,3],na.rm=T),legend=rev(as.character(profile.hts)),
        col=(1:8),cex=.5,lty=rep(1,8))
}
dev.off()
##specialized for the proposal
postscript("Fig.Rn_67_proposal.ps",colors=ps.colors.scw, horizontal=F)
col.martens<-c(1,1,2,3,5,6,8);lty.martens<-c(2,rep(1,6))
par(mfg=c(1,1,4,1),mar=c(0,4,4,4)+.2)
daystart<-190
dayend<-daystart+5     # plot 5-day segements
plot(0,0,type="n",ylim=c(0,1.5),xlim=c(daystart,dayend+1), xlab="",ylab="Rn (pCi)",main=
       "Km 67 time series")
abline(v=daystart:(dayend+1),lty=2)
lmart<-martens.data[,2]>=daystart & martens.data[,2]<=dayend
for(ii in 3:9){
  lines(martens.data[lmart,c(2,ii)],col=col.martens[ii-2],lty=lty.martens[ii-2])
}
LEGND(dayend,1.5,legend=dimnames(martens.data)[[2]][3:9],
      col=col.martens,cex=.5,lty=lty.martens)
par(mfg=c(2,1,4,1),mar=c(0,4,0,4)+.2)
ldate<-pf.co2.fin[,1]>=daystart & pf.co2.fin[,1] <= dayend
plot(0,0,type="n",ylim=range(pf.co2.fin[ldate,3],na.rm=T),xlim=c(daystart,dayend+1),
     xlab="", ylab="")
msupsub(side=2,line=2.5,c("CO","_","2"," (ppm)"),cex=0.8 )
abline(v=daystart:(dayend+1),lty=2)
for(lvl in 1:8){
  ccc<-(1:8)[9-lvl]
  lll<-pf.co2.fin[,2]==lvl & ldate
  lines(pf.co2.fin[lll,c(1,3)],col=ccc)
}
LEGND(dayend,max(pf.co2.fin[ldate,3],na.rm=T),legend=rev(as.character(profile.hts)),
      col=(1:8),cex=.5,lty=rep(1,8))
#
par(mfg=c(3,1,4,1),mar=c(4,4,0,4)+.2)
plot(as.numeric(names(co2.colmean.9)),co2.colmean.9-co2.bkg,type="l",xlim=c(daystart,dayend+1),
     xlab="Day of Year 2001 (GMT)",ylab="",err=-1)
msupsub(side=2,line=2.5,c("col CO","_","2"," -BKG (ppm)"),cex=0.8 )
lines(as.numeric(names(co2.colmean.9)),co2.colmean.profile-co2.bkg,type="l",lty=2,err=-1)
lines(as.numeric(names(co2.colmean.9)),co2.colmean.9-co2.bkg,type="l",lwd=3,err=-1)
par(new=T)
plot(as.numeric(names(martens.colmeans)),martens.colmeans-martens.bkg,type="l",col=4,
     xlim=c(daystart,dayend+1), axes=F,xlab="",ylab="",ylim=c(-.03,.3),err=-1)
axis(4,srt=90,col=4)
mtext(side=4,srt=90,line=1.8,col=4,"Radon mean - BKG\n(pCi)",cex=0.8)
LEGND(dayend,.3,legend=list(c("CO","_","2"," integrated"),c("CO","_","2"," profile"),"Rn profile"),
      lty=c(1,2,1),col=c(1,1,4),cex=0.5)
abline(v=daystart:(dayend+1),lty=2)
par(mfg=c(4,1,4,2),mar=c(4,4,1.2,4)+.2)
n5<-match(as.numeric(names(martens.colmeans)),as.numeric(names(co2.colmean.9)) )
ll1<-as.numeric(names(martens.colmeans))>186
plot((co2.colmean.9-co2.bkg)[n5[ll1]],(martens.colmeans-martens.bkg)[ll1],pch=3,xlab="",ylab=""  )
msupsub(side=2,line=1.9,c("column mean ","^","222","Rn"))
msupsub(side=1,line=1.9,c("column mean CO","_","2","  (ppm)") )
msupsub(side=3,line=0.01,c("col Rn=.011+.0028*col CO","_","2"," ; R","^"," 2","= .8"),cex=0.8 )
mtext(side=3,line=-0.5,"Background subtracted",cex=0.6)
abline(.011,.0028,lwd=4)
#
par(mfg=c(4,2,4,2),mar=c(4,4,1.2,4)+.2)
ll2<-as.numeric(names(co2.colmean.9))>186
plot((co2.colmean.9-co2.bkg)[ll2],(co2.colmean.profile-co2.bkg)[ll2],pch=3,xlab="",ylab="")
msupsub(side=1,line=1.9,c("integrated col mean CO","_","2","  (ppm)") )
msupsub(side=2,line=1.9,c("prof col mean CO","_","2",) )
abline(0,1,lwd=4)
mtext(side=3,line=-0.5,"Background subtracted",cex=0.6)
text(40,59,"1:1",cex=0.9)
dev.off()
