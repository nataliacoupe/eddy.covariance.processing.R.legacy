ind<-cut(as.numeric(ed1.fin[,"par"]),breaks=c(0,5,10,seq(50,2000,50)),labels=
           c(2.5,7.5,30,seq(50,1950,50)+25))
neevpar.1<-tapply(as.numeric(ed1.fin[,"nee"]),ind,mean,na.rm=T)
i.na _ is.na( neevpar.1[3:length(neevpar.1)])
y<-neevpar.1[3:length(neevpar.1)][!i.na]
nofilt<-data.frame(x=as.numeric(names(y)),y=y)

neevpar.filt.1<-tapply(as.numeric(ed1.fin[lstar.1,"nee"]),ind[lstar.1],mean,na.rm=T)
# %% note:  above line moved from below
i.na _ is.na( neevpar.1[3:length(neevpar.1)])
y.filt<-neevpar.filt.1[3:length(neevpar.1)][!i.na]
filt<-data.frame(x=as.numeric(names(y.filt)),y=y.filt)

# fit light curve
param(nofilt,"a1")<-7 ; param(nofilt,"a2")<-(-15) ; param(nofilt,"a3") <- 900
param(filt,"a1")<-7 ; param(filt,"a2")<-(-15) ; param(filt,"a3") <- 900
gig<-nls(y ~ a1 + a2*x /( a3 + x ) , data = nofilt, trace = T)
gog<-nls(y ~ a1 + a2*x /( a3 + x ) , data = filt, trace = T)
coef.1<-gig$parameters
coef.filt.1<-gog$parameters
lll<-ed1.fin[,"par"]>10
lll[is.na(lll)|is.na(ed1.fin[,"nee"])]<-F
alldat<-data.frame(x=ed1.fin[lll,"par"],y=ed1.fin[lll,"nee"])
param(alldat,"a1")<-8 ; param(alldat,"a2")<-(-25) ; param(alldat,"a3") <- 800
gag<-nls(y ~ a1 + a2*x /( a3 + x ) , data = alldat,trace=T)

# %% neevpar.filt.1<-tapply(as.numeric(ed1.fin[lstar.1,"nee"]),ind[lstar.1],mean,na.rm=T)
# %% move this line to above, where it is needed earlier

postscript(paste(Lfigs,folder,"/Fig.nee_v_par.ps",sep=""),colors=ps.colors.scw,horizontal=T)
par(mfcol=c(1,2))
plot(ed1.fin[,c("par","nee")],pch=4,mkh=.04,xlab="PAR lvl-1 microE/sq. m/s",ylab=
       "NEE micromoles/sq. m/s",type="n",ylim=c(-30,20),main="Tapajos km 67 lvl 1")
points(ed1.fin[,c("par","nee")],pch=4,mkh=.04,cex=.6,col=6)
points(as.numeric(names(neevpar.1)),neevpar.1,pch=1,col=1,type="o")
points(as.numeric(names(neevpar.filt.1)),neevpar.filt.1,pch=15,type="o",col=4)
LEGND(1200,20,legend=c("Filtered U*","No Filter"),lty=c(1,1),pch=c(15,1),col=c(4,1),lwd=c(4,2))
xx<-0:2000
plot(xx,coef.1[1]+coef.1[2]*xx/(coef.1[3] + xx),type="l",ylim=c(-20,10),
     xlab="PAR lvl-1 microE/sq. m/s",ylab="NEE micromoles/sq. m/s",main=
       "Curve fit to block means\n (using PAR>10 only)")
lines(xx,coef.filt.1[1]+coef.filt.1[2]*xx/(coef.filt.1[3] + xx),col=4,lwd=4)
points(as.numeric(names(neevpar.1)),neevpar.1,pch=1,col=1,type="p")
points(as.numeric(names(neevpar.filt.1)),neevpar.filt.1,pch=15,type="p",col=4)
subplot(x=c(750,2000),y=c(0,10),fun=expression(
  {plot(xx,coef.1[1]+coef.1[2]*xx/(coef.1[3] + xx),type="l",ylim=c(5,10),xlim=c(0,75),
        xlab="",ylab="",err=-1)
    par(err=-1)
    lines(xx,coef.filt.1[1]+coef.filt.1[2]*xx/(coef.filt.1[3] + xx),col=4,lwd=4)
    points(as.numeric(names(neevpar.1)),neevpar.1,pch=1,col=1,type="p")
    points(as.numeric(names(neevpar.filt.1)),neevpar.filt.1,pch=15,type="p",col=4)}) )

dev.off()