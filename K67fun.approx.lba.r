approx.lba <- function(x, y, xout, order=3, nmax = 750000){
  #..........................................................................................
  # function by nrc 2009
  # previously embeded on LUH code
  # make debbuging easier
  #..........................................................................................
  #polynomial interpolator based on algorithms in Press et al., "Numerical Recipes"
  #x must be in ascending order, no dups
  #xout, the points at which the interpolation is to be done, must be given
  #NAs reported for xout out of range
  
  if(sum(diff(x) <= 0) > 0) stop("Error:  x must be in ascending order")
  if(length(x) != length(y)) stop("Error:  Lengths of x and y must be equal")
  print("enter approx.lba")
  
  #test for dataset length;  Nmax must match the dimension given in approx_d.f                                    
  if(length(x)>nmax) stop(paste(length(x), " > nmax (=", nmax, ")"))
  ltt <- xout >= min(x) & xout <= max(x)
  
  #test for bounded values to be interp'd
  write(xout[ltt], file = "tt0")
  # X-values read by approx_d: to interpolate to
  write(as.integer(c(length(x),sum(ltt),order)), file = "dum_qq")
  write(rbind(x, y), file = "dum_qq", append = T, ncol = 2)
  #input file to be read by approx_d
  #system("approx_d < dum_qq")
  
  # interpolates, results to "out_qq"
  yy <- rep(NA, length(xout))
  #        yy[ltt] <- matrix(scan("out_qq"), ncol = 2, byrow = T)[, 2]
  yy[ltt] <- matrix(scan("dum_qq"), ncol = 2, byrow = T)[, 2]
  #        .System("rm dum_qq tt0 out_qq")	#nrc commented 
  return(list(x = xout, y = yy))
}
