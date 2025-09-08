load("ed1.v2.RData")

nn = rep(NA,nrow(ed1.hr))

ed1.final =  cbind(
             ed1.hr[,1:39]
           ,"T.filled"   = nn
           ,"GMT"        = nn
           ,"yr"         = nn
           ,"NEE"        = nn
           ,"R"          = nn
           ,"GEE"        = nn
           ,"R.light"    = nn
           ,"stg.filled"    = nn
           ,"par.filled"    = nn
           ,"par.status"    = nn
           ,"NetRad.filled" = nn
           ,"NetRad.status" = nn
           ,"hr.2"          = nn
           ,"Status"        = nn)

scratch.dir = "/media/ncoupe/Seagate/Data/tapajos/km67data/"
out.file    = "km67.eddyflux.2008.2011.txt"
write.table(ed1.final,paste(scratch.dir,out.file,sep=""),sep=",",row.names=F)
