spike.detection <- function(xdat,z) { 

#.............................................................................
#  Toronto, Canada, March 27, 2019
#.............................................................................  
#  Spike detection method based on Papale et al 2006 
#  Natalia Restrepo
#  University of Arizona
  #.............................................................................  
  
  xdat_i      <- xdat[2:(length(xdat)-1)];
  xdat_iplus1 <- xdat[3:length(xdat)];       xdat_iminus1 = xdat[1:(length(xdat)-2)];
  xdat_diff <- (xdat_i-xdat_iminus1)-(xdat_iplus1-xdat_i);
  xdat_diff <- c(rep(0,1),xdat_diff,rep(0,1));
  
  #value is flagged if 
  Md  = median(xdat_diff[!is.na(xdat_diff)]);
  MAD = median(abs(xdat_diff[!is.na(xdat_diff)]-Md));
  
  # z is threshold value If missing z = 4 More conservative values are z = 5.5 & 7
  if (length(z)==0){    
  z = 4;    
  }
  xdat_flag = xdat*0;
  xdat_flag[xdat_diff>(Md+(z*MAD/0.6745))] = 1;
  xdat_flag[xdat_diff<(Md-(z*MAD/0.6745))] = 1;
  
  xdat_spikefree = xdat;
  xdat_spikefree[xdat_flag == 1] = NA;
  
 return(xdat_spikefree)

}
