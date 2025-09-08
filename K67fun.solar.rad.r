solar.rad <- function(JD,HR,lat,lon)  {
  
  # Natalia Restrepo-Coupe
  # Tucson, Arizona, 2006
  # JD: julian day
  # HR: time hour
  # lat: latitude in degrees
  # lon: longitude in degrees
  # .............................................................................
  # .............................................................................
  # Goudriaan 1986
  # .............................................................................
  JD_rad <-JD;       JD_rad[JD==366] <-365;
  # solar constant (J m-2s-1)
  Scs <- 1370;
  # Solar declination (sigma in degrees) varies with the day of the year
  sigma <- asind(-sind(23.45)*cosd(360*(JD_rad+10)/365));
  # Elevation of the sun above the horizon: solar elevation at hour HR_solar (solar time)
  # beta=asin((sin(lat)*sin(sigma))+(cos(lat)*cos(sigma)*cos(15*(HR-12))));
  # HR_solar=HR-12;     ind=1:size(HR); ind=find(HR_solar<0); HR_solar(ind)=HR_solar(ind)+24;
  sin_beta   <- (sind(lat)*sind(sigma))+(cosd(lat)*cosd(sigma)*cosd(15*(HR-12)));
  beta       <- asin(sin_beta);
  # Daylength
  day_length <- 12+(24*(sind(JD_rad*(lat-sigma)))/180);
  # Extraterrestrial irradiance (J m-2s-1)
  So <- Scs*(1+(0.033*cosd(360*JD_rad/365)))*sin_beta;
  So[So<0]<- 0
  
  # http://mathforum.org/library/drmath/view/56478.html
  P <- asin(0.39795*cos(0.2163108 + 2*atan(0.9671396*tan(0.00860*(JD-186)))));
  day_length <- 24-(24/pi*acos((sin(0.833*pi/180)+sin(lat*pi/180)*sin(P))/cos(lat*pi/180*cos(P))))
  
  # http://answers.google.com/answers/threadview/id/782886.html
  g <- (360/365.25)*(floor(JD)+(HR/24));     #%Fractional year g in degrees:
  # Declination of the sun
  D <- 0.396372-(22.91327*cosd(g))+(4.02543*sind(g))-(0.387205*cosd(2*g))+(0.051967*sind(2*g))-(0.154527*cosd(3*g)) + (0.084798*sind(3*g));     
  # Time correction for solar angle
  TC <-0.004297+(0.107029*cosd(g))-(1.837877*sind(g))-(0.837378*cosd(2*g))-(2.340475*sind(2*g));
  # Solar Hour Angle (SHA)
  SHA <- ((HR-12)*15) + lon + TC;        
  
  SHA[SHA>180]   <- SHA[SHA>180]-360
  SHA[SHA<=-180] <- SHA[SHA<=-180]+360    
  
  # Sun Zenith Angle (SZA):
  cosSZA <- (sind(lat)*sind(D))+(cosd(lat)*cosd(D)*cosd(SHA));                    
  cosSZA[cosSZA<-1] <- -1;    cosSZA[cosSZA>1] <- 1;
  SZA <- acosd(cosSZA);
  # Azimuth Angle
  cosAZ <- (sind(D)-(sind(lat)*cosd(SZA)))/(cosd(lat)*sind(SZA));                 
  cosAZ[cosAZ<-1] <- -1;      cosAZ[cosAZ>1] <- 1;
  AZ <- acosd(cosAZ);
  
  return (So)
}

sind <- function(m) {
  x <- sin(m*pi/180);
  return (x)
}
cosd <- function(m) {
  x <- cos(m*pi/180);
  return (x)
}
tand <- function(m) {
  x <- tan(m*pi/180);
  return (x)
}
asind <- function(m) {
  x <- 180/pi * asin(m);
  return (x)
}
acosd <- function(m) {
  x <- 180 * acos(m)/pi;
  return (x)
}
atand <- function(m) {
  x <- 180 * atan(m)/pi;
  return (x)
}
