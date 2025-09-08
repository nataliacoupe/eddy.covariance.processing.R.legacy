PAR_clean <- function(PAR, time_vector, treshold) {
  
  # Create data frame
  par_df <- data.frame(
    time = time_vector,
    PAR = PAR,
    date = as.Date(time_vector)
  )
  
  # Scale to total µmol/m² per step (optional)
  par_df$PAR_scaled <- par_df$PAR  # If not scaling, just copy PAR
  
  # Daily total
  daily_PAR <- aggregate(PAR_scaled ~ date, data = par_df, sum, na.rm = TRUE)
  names(daily_PAR)[2] <- "PAR_daily_total"
  
  # Plot full daily PAR
  plot(daily_PAR$date, daily_PAR$PAR_daily_total,
       type = "l", xlab = "Date", ylab = "Daily PAR Total (µmol/m²/day)",
       main = "Daily PAR with Outlier Filter", col = "darkgreen", lwd = 2)
  
  # Detect outliers (> mean + 0.25 × SD)
  mean_PAR <- mean(daily_PAR$PAR_daily_total, na.rm = TRUE)
  sd_PAR <- sd(daily_PAR$PAR_daily_total, na.rm = TRUE)
  threshold <- mean_PAR + treshold * sd_PAR
  daily_PAR$PAR_clean <- ifelse(daily_PAR$PAR_daily_total > threshold, NA, daily_PAR$PAR_daily_total)
  
  # Overlay cleaned values
  points(daily_PAR$date, daily_PAR$PAR_clean, type = "l", col = "red", lwd = 2)
  
  # Get outlier days
  outlier_days <- daily_PAR$date[daily_PAR$PAR_daily_total > threshold]
  
  # Replace PAR with NA for those days in the original time series
  PAR_cleaned <- ifelse(as.Date(time_vector) %in% outlier_days, NA, PAR)
  
  # Return cleaned 30-min vector
  return(PAR_cleaned)
}
