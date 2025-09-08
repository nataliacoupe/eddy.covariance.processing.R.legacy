# ..............................................................................
# Convert both datasets to daily resolution.
#Assign the same 8-day grouping index based on their date - min(date) difference.
#Aggregate rain from the second source using the same grouping.
#Join/compare/combine 8-day rain from both datasets.
# ..............................................................................
rain_clean <- function(rain, time_vector) {
  library(lubridate)
  
  # --- Load and clean Belterra data ---
  folder_belterra <- '/media/ncoupe/seagate/Data/tapajos/Belterra/'
  iw <- read.csv(paste0(folder_belterra, "belterra.csv"))
  iw[iw == -999.99] <- NA
  
  Belterra <- list(
    day = iw$DD,
    MM = iw$MM,
    year = iw$YYYY,
    HR = iw$HoraUTC / 100,
    temp = iw$Tair_C,
    RH = iw$RH_per,
    pressure = iw$Pressao_hPA / 10,
    wind = iw$VelVento_ms,
    rain = iw$Chuva_mm
  )
  
  Belterra$dateloc <- make_datetime(
    year = Belterra$year,
    month = Belterra$MM,
    day = Belterra$day,
    hour = floor(Belterra$HR),
    min = round((Belterra$HR - floor(Belterra$HR)) * 60),
    sec = 0,
    tz = "UTC"
  ) - hours(3)
  
  Belterra_df <- data.frame(
    date = as.Date(Belterra$dateloc),
    temp = Belterra$temp,
    RH = Belterra$RH,
    pressure = Belterra$pressure,
    wind = Belterra$wind,
    rain = Belterra$rain
  )
  Belterra_df <- Belterra_df[order(Belterra_df$date), ]
  
  # --- Create 30-min resolution dataframe from input ---
  K67_df <- data.frame(datetime = as.POSIXct(time_vector), rain = rain)
  
  # --- Aggregate to 8-day blocks ---
  K67rain_df <- data.frame(date = as.Date(time_vector), rain = rain)
  min_date <- min(K67rain_df$date, na.rm = TRUE)
  
  Belterra_df$group8day <- as.integer((as.numeric(Belterra_df$date - min_date)) / 8)
  K67rain_df$group8day  <- as.integer((as.numeric(K67rain_df$date - min_date)) / 8)
  
  bel_rain <- aggregate(rain ~ group8day, data = Belterra_df, sum, na.rm = TRUE)
  k67_rain <- aggregate(rain ~ group8day, data = K67rain_df, sum, na.rm = TRUE)
  
  rain_merged <- merge(bel_rain, k67_rain, by = "group8day", suffixes = c("_belterra", "_K67"))
  rain_merged$date <- min_date + days(rain_merged$group8day * 8)
  
  # --- Flag suspicious data ---
  rain_merged$rain_K67[rain_merged$rain_K67 == 0 & rain_merged$rain_belterra > 5] <- NA
  model <- lm(rain_K67 ~ rain_belterra, data = rain_merged)
  rain_merged$predicted_K67 <- predict(model, newdata = rain_merged)
  rain_merged$residual <- rain_merged$rain_K67 - rain_merged$predicted_K67
  threshold <- -0.6 * sd(rain_merged$residual, na.rm = TRUE)
  rain_merged$low_rain_flag <- rain_merged$residual < threshold
  
  # Scatter plot with regression line and flagged low-rain points
  plot(rain_merged$rain_belterra, rain_merged$rain_K67,
       xlab = "Belterra Rain (mm)",
       ylab = "Other Site Rain (mm)",
       main = "8-day Rain Comparison: Belterra vs Other Site",
       pch = 16, col = "gray80")
  # Add regression line
  abline(model, col = "blue", lwd = 2)
  # Highlight points where other site rain is significantly too low
  points(rain_merged$rain_belterra[rain_merged$low_rain_flag],
         rain_merged$rain_K67[rain_merged$low_rain_flag],
         col = "red", pch = 19)
  # Optional: add legend
  legend("topleft",
         legend = c("Normal", "Underestimated Rain", "Regression Line"),
         col = c("gray80", "red", "blue"),
         pch = c(16, 19, NA),
         lty = c(NA, NA, 1),
         lwd = c(NA, NA, 2),
         bty = "n")
  
  # --- Convert flagged 8-day periods to dates ---
  bad_dates <- rain_merged$date[rain_merged$low_rain_flag]
  
  # Check if bad_dates contains valid, non-NA values
  bad_dates <- bad_dates[!is.na(bad_dates)]
  
  # Ensure that bad_dates is not empty
  if(length(bad_dates) > 0) {
    bad_date_ranges <- lapply(bad_dates, function(d) seq.Date(d, by = "day", length.out = 8))
    bad_all_dates <- as.Date(unlist(bad_date_ranges))
  } else {
    bad_all_dates <- Date(NA)  # Empty, no bad dates found
  }
  
  # --- Assign NA in original 30-min series ---
  K67_df$datetime_date <- as.Date(K67_df$datetime)
  
  # Assign NA to the suspicious periods
  if(length(bad_all_dates) > 0) {
    K67_df$rain[K67_df$datetime_date %in% bad_all_dates] <- NA
  }
  
  # Plot the data (ensure correct references)
  plot(K67_df$datetime, K67_df$rain, type = "l", main = "Rainfall (30-min) with Suspicious Data Removed")
  points(K67_df$datetime[K67_df$datetime_date %in% bad_all_dates], K67_df$rain[K67_df$datetime_date %in% bad_all_dates], col = "red")

  # --- Return cleaned rain vector ---
  return(K67_df$rain)
}
