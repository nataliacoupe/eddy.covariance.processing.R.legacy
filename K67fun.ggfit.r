ggfit <- function(gee,ppfd,l.fit,temp){  
  #..............................................................................
  # original written by LUH
  # modified Jun 26, 2009 nrc and translated to "R" in 2018. Almost a decade -horror!!! 
  # gum <- ggfit(gee.dummy[good],par.filled,day, temp.filled)
  # gee.dummy=nee - R: initial guess      temperature: filled temperature
  # par.filled: filed par                 day: if daytime
  #..............................................................................
  #
  res         <- rep(NA,length(gee))                                                                                       
  respiration <- rep(NA,length(gee))                                                                                       
  lna <- !is.finite(gee)                                                                                           
  lfitted <- TRUE             
  #                                                                                                              
  # use a quadratic fit to see if curvature is significant                                                       
  xx2 <- ppfd^2   
#  pp.coef <- signif(ls.print(lsfit(cbind(ppfd, xx2), gee), print.it = FALSE)$                                        
#                      coef.table[,"p.value"],4)                                                                              
#  cc.coef <- signif(ls.print(lsfit(cbind(ppfd, xx2), gee), print.it = FALSE)$                                        
#                      coef.table[,1],4)               
  dummy0  <- ls.print(lsfit(cbind(ppfd, xx2), gee), print.it = FALSE)
  dummy1  <- dummy0$coef.table[[1]]
  pp.coef <- signif(dummy1[,"Pr(>|t|)"],4)                                                                              
  cc.coef <- signif(dummy1[,1],4)                                                                                      
  print(paste("P-value int:",pp.coef[1],"linear term:",pp.coef[2],                                               
              "quadratic",pp.coef[3]) )  
  #        if(pp.coef[2] > .05 | pp.coef[3] > .05) {    #added conditions nrc 07/30/09
  if (((pp.coef[2] > .05) | (pp.coef[3] > .05)) & (!is.na(pp.coef[2])) & 
      (!is.na(pp.coef[3])) & (!is.na(pp.coef[1]))) { 
    lfitted  <- F                                                                                             
    fit      <- lsfit(ppfd,gee, intercept=F)                                                                      
    res[lna] <- fit$coefficients[1]*ppfd[lna]
    respiration[lna] <- rep(NA,length(lna))
    ccc <- rep(NA,6)
  }                                                                                                      
  else {                                                                                                         
    # use hyperbolic fit                                                                                   
    print("use hyperbolic fit")
    nee.day <- gee[is.finite(ppfd+gee)]                                                                      
    par.day <- ppfd[is.finite(ppfd+gee)]                                                                     
    nee.par <- data.frame(nee = nee.day, par = par.day)                                                    
#    param(nee.par, "a21") <- -5; param(nee.par, "a22") <- (-10); param(nee.par, "a23") <- 80
#    fit2 <- try(nls(nee ~ (a21 + (a22 * par)/(a23 + par)), nee.par))    
    fit2    <- try(nls(nee~(a21 + (a22 * par)/(a23 + par))
                        ,start = list(a21=-5,a22=-10,a23=80), nee.par))
        
    if (data.class(fit2) == "try-error") {
      print(paste("** Using linear fit *  Mean T=",round(mean(temp, na.rm=T))))            
      lfitted  <- F                                                                                     
      fit      <- lsfit(ppfd,gee, intercept=F)                                                              
      res[lna] <- fit$coefficients[1]*par.day[lna]
      respiration[lna] <- rep(NA,length(lna))
      ccc <- rep(NA,6)
      }                                                                                                      
    else {                                                                                         
      aa    <- summary(fit2)$parameters       # aa<-fit2$parameters         
      #p.val<-2*(1-pt((abs(summary(fit2)$parameters[7:9])),summary(fit2)$df[2]))              
      p.val <- 2*(1-pt((abs(aa[7:9])),aa[,"Pr(>|t|)"]))              
      res[lna] <- aa[1] + (aa[2] * ppfd[lna])/(aa[3] + ppfd[lna])                           
      dummy <- aa[1] + (aa[2] * ppfd[lna]*0)/(aa[3] + ppfd[lna]*0);  dummy <- mean(dummy,na.rm=T)   
      respiration <- rep(1,length(lna))*dummy
      ccc  <- c(aa[1:3],p.val)  
    }                                                                                              
  }  # end if    
  print("end regression") 
#  if(!lfitted){ccc<-rep(NA,6)}                                                                                   
  res[!lna]<-gee[!lna]                                                                                           
  res[!l.fit]<-0                                                                                                 
  return(list(res,ccc,respiration))                                                                                     
}                                   
