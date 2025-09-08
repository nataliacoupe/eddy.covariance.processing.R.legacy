#luh, Sept. 8, 2004
#start towards creating a lookup table for when ambient pressure is missing from
#the ground system.
#1 torr = 1.0325e5 N/m^2
motif()
plot(gdclm[,"DOY"], gdclm[,"Pamb"]*133.3224, type="b", ylab="ambient pressure N/m^2")	#nrc DoY to DOY
mean(gdclm[,"Pamb"]*133.3224, na.rm=T)
#[1] 97653.81 N/m^2

#building a relationship b/w sonic T and ambT from the chilled mirror to build a look-up table.
#ps.colors added by nrc 07/18/09
ps.colors.scw<-as.matrix(c(0.,0.,0., 0.,0.,1., 0.627451,0.1254902,0.9411765, 1.,0.,0., 1.,0.6470588,0., 
                           0.,1.,0., 1.,1.,0., 0.6470588,0.1647059,0.1647059, 0.,1.,1., 0.6784314,0.8470588,0.9019608, 1.,0.8431373,0.,
                           0.9333333,0.,0., 0.545098,0,0, 0.7490196,0.7490196,0.7490196, 0.4980392,0.4980392,0.4980392, 0.,0.,0.8039216, 0.,0.,0.545098,
                           0.3019608,0.3019608,0.3019608), ncol = 3., byrow = T)

postscript("T.conv.ps",colors=ps.colors.scw)
#mean Temperature at eddy levels, based on a distance weighted mean of the aspirated temperatures.
#profile inlet 1 @ 215 ft. profile inlet 2 @ 170 ft. eddy1 @ 200ft.
#hh1 missing
hh1<-trunc(pfclm[,"JDstart(gmt)"]*24+.1) # hour index, with insurance on rounding added nrc 07/18/09
#luh usually uses hh1 as the rounding of JDstart
#T.asp.1_tapply(2/3*pfclm[,"Tair1(C),"] + 1/3*pfclm[,"Tair2,"], hh1, mean, na.rm=T)
T.asp.1<-tapply(2/3*pfclm[,"Tair1(C)"] + 1/3*pfclm[,"Tair2"], hh1, mean, na.rm=T)     
#partial pressure of H2O
ea<-97592 * ed1[,"h2o(mmol/m)"] * 0.001

#filter for unrealistic water concentrations
bad<-(ea<2000)|(ea>4500)
ea[bad] <- NA
#q=specific humidity, Burman & pochop 1994, pg 38
q<-tapply((0.622*ea)/(97592-0.378*ea), hh1, mean, na.rm=T)
#sonic temperature converted to real temperature
#nrc T.1?? if T.1=Tson from ed1.fin
T.1<-ed1[,"T(C)"]
Tr.1<-(T.1+273.15)/(1+0.61*q)-273.15 
plot(as.numeric(names(fco2.1)), Tr.1, ylim=c(10,31), type="b")
points(as.numeric(names(fco2.1)), T.asp.1, col=3, type="b")
key(21300, 15, col=c(1,3), text=c("Sonic T converted to real T w/ uncal. H2O",
                                  "weighted mean of asp T from profile"))
plot(as.numeric(names(fco2.1)), tapply(ea, hh1,mean, na.rm=T), 
     ylab="partial pressure of H2O, N/m^2 [filtered, uncalibrated]")
plot(as.numeric(names(fco2.1)),T.asp.1-Tr.1, ylab="T.asp.1-Tr.1", type="b")
plot(Tr.1, T.asp.1, xlab="Sonic T converted to real T w/ uncal. H2O", 
     ylab="weighted mean of asp T from profile")
ls.data<-lsfit(Tr.1, T.asp.1)
abline(ls.data, col=3, lwd=3)
text(22,29,paste("amb T = ", round(ls.data$coef[1],2), " + ", round(ls.data$coef[2],2), 
                 "* sonic T", sep=""))
Tr.1<-ls.data$coef[1]+ls.data$coef[2]*Tr.1
plot(Tr.1, T.asp.1, xlab="modeled real T from sonic and asp T", 
     ylab="weighted mean of asp T from profile")
ppm2umol.1.d <- P.amb[names(fco2.1)]*133.3224 /(8.314* (273.15+T.amb.1[names(fco2.1)]))
ppm2umol.1.e<-	P.amb[names(fco2.1)]*133.3224 /(8.314* (273.15+Tr.1))
plot(ppm2umol.1.d, ppm2umol.1.e, xlim=c(38.6, 40), ylim=c(38.6, 40),xlab="Tamb(chilled mirror)", ylab="sonic T", 
     main="density conversion comp w/ different T sources")
abline(1, col=3, lwd=3)
plot(T.1-T.asp.1, tapply(ea, hh1,mean, na.rm=T))

dev.off()

#luh changed this below to allow T and P to both vary
#Rho (mol/m^3) = P (N/m^2) / [R (J/K mol) * T(K)], R = 8.314 J/K mol

#ppm2umol.1 has sonic T varying constant mean P
ppm2umol.1<-(732.4*133.3224)/(8.314* (273.15+T.1[names(fco2.1)]))

#ppm2umol.1b has sonic T and amb P
ppm2umol.1.b <- P.amb[names(fco2.1)]*133.3224 /(8.314* (273.15+T.1[names(fco2.1)]))

#ppm2umol.1c has Tamb(chilled mirror) Temp varying constant mean P
ppm2umol.1.c<-(732.4*133.3224)/(8.314* (273.15+T.amb.1[names(fco2.1)]))

#ppm2umol.1.d has Tamb(chilled mirror) Temp and amb P
ppm2umol.1.d <- P.amb[names(fco2.1)]*133.3224 /(8.314* (273.15+T.amb.1[names(fco2.1)]))
ppm2umol.2.d <- P.amb[names(fco2.2)]*133.3224 /(8.314* (273.15+T.amb.2[names(fco2.2)]))
#ppm2umol.1.e has sonic T and P=1.01325
ppm2umol.1.e <- 1.0325e5/(8.314* (273.15+T.1[names(fco2.1)]))

ppm2umol.1.e<-	P.amb[names(fco2.1)]*133.3224 /(8.314* (273.15+Tr.1))
#scott's version
#ppm2umol.1<-2.678e19*273.15/(273.15+T.1[names(fco2.1)])/(6e23*1e-6)
#ppm2umol.2<-2.678e19*273.15/(273.15+T.2[names(fco2.2)])/(6e23*1e-6)
# above, use actual (sonic, ie virtual) T  (better to use Tamb from chilled mirror?)
#  (note:  ppm2umol and umol2kgyr, set in lba.setup, assume mean T ~= 26)
#
#
postscript("mol.m3.ps", colors=ps.colors.scw)
plot(as.numeric(names(fco2.1)), P.amb*133.3224, type="b", ylab="ambient pressure (N/m^2)")
text(21400, 97975, paste("mean=",round(mean(P.amb*133.3224),1), sep=" "))
text(21400, 97940, paste("monthly variation=",
                         round(100*diff(range(P.amb*133.3224))/mean(P.amb*133.3224),2), "%", sep=""))
text(21400, 97905, paste("diff b/w STP pressure and mean amb P=",
                         round(100*mean(P.amb*133.3224)/1.01325e5-100,2),"%",sep=""))
#
plot(as.numeric(names(fco2.1)), ppm2umol.1, type="b", ylim=c(38,42), ylab="mol/m^3", xlab="June 2003")
points(as.numeric(names(fco2.1)), ppm2umol.1.b, col=2, type="b")
points(as.numeric(names(fco2.1)), ppm2umol.1.c, col=3, type="b")
points(as.numeric(names(fco2.1)), ppm2umol.1.d, col=4, type="b")
points(as.numeric(names(fco2.1)), ppm2umol.1.e, col=5, type="b")
abline(h=ppm2umol, col=6)
key(21300,38.5, col=1:6, text=c("sonic T w/ amb P = 97645N/m^2", "sonic T w/ varying P", "ambT w/ amb P = 97645N/m^2","ambT with varying P", "P=1.01325N/m^2, T=sonic T","orginal constant value STP"))
#
plot(as.numeric(names(fco2.1)), T.1, type="b", ylab="Temp (C)", xlab="June 2003", ylim=c(18,35))
points(as.numeric(names(fco2.1)), Tr.1, col=2, type="b")
points(as.numeric(names(fco2.1)), T.amb.1, col=3, type="b")
abline(h=26, col=4)
key(21300, 35, col=1:3, text=c("sonic Temperature", "real T from sonic T", "amb T from chilled mirror"))
plot(T.amb.1, Tr.1, xlab="amb T from chilled mirror", ylab="sonic T converted to real T", xlim=c(10,32),
     ylim=c(10,32))
abline(1, col=3)
#
plot(as.numeric(names(fco2.1)), T.amb.1, xlab="June 2003", ylab="Temperature", ylim=c(20,35))
abline(h=mean(T.amb.1, na.rm=T), col=1)
points(as.numeric(names(fco2.1)), T.asp.1, col=2)
abline(h=mean(T.asp.1, na.rm=T), col=2)
points(as.numeric(names(fco2.1)), T.asp.2, col=4)
abline(h=mean(T.asp.2, na.rm=T), col=4)
points(as.numeric(names(fco2.1)), Tr.1, col=5)
abline(h=mean(Tr.1, na.rm=T), col=5)
key(21300,35, col=c(1,2,4,5), text=c("Chilled mirror T", "Tair1", "Tair2", "converted sonic T"))
#
#compare the effects on the flux between the orginal conversion and the one based on varying amb P and
#Tamb
plot(as.numeric(names(fco2.1)),nee.1*ppm2umol.1.d, type="b",ylab="NEE (micromoles/sq m/s)", xlab="June 2003")
points(as.numeric(names(fco2.1)),nee.1*ppm2umol, type="b", col=2)
abline(h=0, col=3)
text(21400, -28, col=1,paste("June 2003 sum = ",round(sum(nee.1*ppm2umol.1.d, na.rm=T),2), ", modified density conversion", sep=""))
text(21400, -30, col=2,paste("June 2003 sum = ",round(sum(nee.1*ppm2umol, na.rm=T),2), ", original density conversion", sep=""))
dev.off()

#changed the lba_process.s code to just multiple the ed1 by ppm2umol one time, let's see if it worked.
apply(ed1.fin,2,sum, na.rm=T)-apply(ed1.fin.org,2,sum, na.rm=T)
# hr.run.1 doy.1   fco2.1 T.1 fheat.1 ustar.1      fstor.1     nee.1 par.1
#        0     0 57.40337   0       0       0 4.751755e-13 -27.93051     0
#
# NetRad.1 Tair.1 fh2o.1 wdir.1 Rain.1 WD.1 WS.1 ws.1 h2o.1 co2.1 Tamb.1 Tdew.1
#        0      0      0      0      0    0    0    0     0     0      0      0
#
# Su.1 Sv.1 Sw.1 NEE-filled NEE-filtered lfill.NEE lfilt.NEE
#    0    0    0  -13.87737     9.193566         0         0
apply(ed2.fin,2,sum, na.rm=T)-apply(ed2.fin.org,2,sum, na.rm=T)
# hr.run.2 doy.2   fco2.2 T.2 fheat.2 ustar.2       fstor.2     nee.2 par.2
#        0     0 71.40362   0       0       0 -1.190159e-13 -37.24732     0
#
# NetRad.2 Tair.2 fh2o.2 wdir.2 Rain.2 WD.2 WS.2 ws.2 h2o.2 co2.2 Tamb.2 Tdew.2
#        0      0      0      0      0    0    0    0     0     0      0      0
#
# Su.2 Sv.2 Sw.2 NEE-filled NEE-filtered lfill.NEE lfilt.NEE
#    0    0    0   3.534992     423.9203         0        -1#



stuff<-tapply(ea.1, round(T.1-T.asp.1,1), median, na.rm=T)
stuff2<-tapply(T.1-T.asp.1, round(ea.1, -1), median, na.rm=T)

plot(1+.51*q[1:400], ((273.15+T.1)/(273.15+T.asp.1))[1:400])
points((1+.51*q[daytime][1:400]),(273.15+T.1[daytime][1:400])/(273.15+T.asp.1[daytime][1:400]), col=3)
abline(0,1,col=3)
motif()
plot(1+.51*q[1:400], ((273.15+T.1)/(273.15+Tamb.1))[1:400])
points((1+.51*q[daytime][1:400]),(273.15+T.1[daytime][1:400])/(273.15+Tamb.1[daytime][1:400]), col=3)
abline(0,1,col=3)

motif()
par(mfrow=c(2,1))
plot(1+.51*q[!daytime][1:400], (273.15+T.1[!daytime][1:400])/(273.15+T.asp.1[!daytime][1:400]),
     ylab="Ts/Tasp")
abline(0,1,col=3)
plot(1+.51*q[!daytime][1:400], (273.15+T.1[!daytime][1:400])/(273.15+Tamb.1[!daytime][1:400]),
     ylab="Ts/Tamb")
abline(0,1,col=3)

source("lba_process_luh_2.s")
daytime<-ed1.fin[,"NetRad.1"]>.25
x<-1+.51*q[!daytime][1:400]
y<-(273.15+T.1[!daytime][1:400])/(273.15+T.asp.1[!daytime][1:400])
bad<-is.na(x) | is.na(y)
sigx<-rep(sqrt(var(x[!bad], na.method="omit")), length(x[!bad]))
sigy<-rep(sqrt(var(y[!bad],na.method="omit")),length(y[!bad]))
dummy.june<-fitexy(x[!bad],y[!bad],sigx,sigy)
motif()
par(mfrow=c(1,1))
plot(x[!bad], y[!bad], main="June 2003")
abline(dummy.june$a, dummy.june$b, col=3)

source("lba_process_luh_2.s")
daytime<-ed1.fin[,"NetRad.1"]>.25
daytime<-ed1.fin[,"par.1"]>20
x<-1+.51*q[!daytime]
y<-(273.15+T.1[!daytime])/(273.15+T.asp.1[!daytime])
bad<-is.na(x) | is.na(y)
sigx<-rep(sqrt(var(x[!bad], na.method="omit")), length(x[!bad]))
sigy<-rep(sqrt(var(y[!bad],na.method="omit")),length(y[!bad]))
dummy<-fitexy(x[!bad],y[!bad],sigx,sigy)
motif()
par(mfrow=c(1,1))
plot(x[!bad], y[!bad], main="April 2003")
abline(dummy$a, dummy$b, col=3)
resid<-y[!bad]-dummy$a-dummy$b*x[!bad]
n_length(resid)
resid.n_order(resid)[(.1*n):(.9*n)]
dummy2<-fitexy((x[!bad])[resid.n],(y[!bad])[resid.n],sigx[resid.n],sigy[resid.n])
motif()
par(mfrow=c(1,1))
plot((x[!bad])[resid.n], (y[!bad])[resid.n], main="April 2003", pch=15)
points(x[!bad], y[!bad], col=4)
abline(dummy2$a, dummy2$b, col=3)
abline(dummy$a, dummy$b, col=4)

wv_ed1.fin[,"h2o.1"]*.8/1000
q2_wv*18/(wv*18 +29*(1-wv))
x<-1+.51*q2[!daytime]
y<-(273.15+T.1[!daytime])/(273.15+T.asp.1[!daytime])
bad<-is.na(x) | is.na(y)
sigx<-rep(sqrt(var(x[!bad], na.method="omit")), length(x[!bad]))
sigy<-rep(sqrt(var(y[!bad],na.method="omit")),length(y[!bad]))
dummy<-fitexy(x[!bad],y[!bad],sigx,sigy)
motif()
par(mfrow=c(1,1))
plot(x[!bad], y[!bad], main="April 2003")
abline(dummy$a, dummy$b, col=3)
resid<-y[!bad]-dummy$a-dummy$b*x[!bad]
n_length(resid)
resid.n_order(resid)[(.1*n):(.9*n)]
dummy2<-fitexy((x[!bad])[resid.n],(y[!bad])[resid.n],sigx[resid.n],sigy[resid.n])

G<-function(x)
{
  29/(29*(1-x)+18*x)*(1+.51*x)/(1+.57*x)
}
x<-ed1.fin[,"h2o.1"]/1000
plot(G(.8*x), (273.15+T.1)/(273.15+T.asp.1))
abline(0, 1, col=3)
x1<-G(0.8*x)
y1<-(273.15+T.1)/(273.15+T.asp.1)
bad<-is.na(x1) | is.na(y1)
sigx<-rep(sqrt(var(x[!bad], na.method="omit")), length(x[!bad]))
sigy<-rep(sqrt(var(y[!bad],na.method="omit")),length(y[!bad]))
dummy<-fitexy(x1[!bad],y1[!bad],sigx,sigy)
abline(dummy$a, dummy$b, col=3)
abline(-.003,1, col=4)

motif()
daytime<-(tapply(pfclm[,"PAR1up"], hh1, mean, na.rm=T)>20)[1:400]
x<-tapply(ed1[,"h2o(mmol/m)"]/1000, hh1, mean, na.rm=T)[1:400]
T.asp.1<-tapply(T.asp.1,hh1, mean, na.rm=T)
plot(G(x), ((273.15+T.1)/(273.15+T.asp.1))[1:400])
abline(0, 1, col=3)
x1<-G(x)
y1<-((273.15+T.1)/(273.15+T.asp.1))[1:400]
bad<-is.na(x1) | is.na(y1) | !daytime
sigx<-rep(sqrt(var(x1[!bad], na.method="omit")), length(x1[!bad]))
sigy<-rep(sqrt(var(y1[!bad],na.method="omit")),length(y1[!bad]))
dummy.june<-fitexy(x1[!bad],y1[!bad],sigx,sigy)
#abline(dummy.june$a, dummy.june$b, col=3)
#abline(-.003,1, col=4)
ls.data<-lsfit(x1,y1)
abline(ls.data, col=1)
#yes, the above is consistent with what's done in h2o.cals.s
