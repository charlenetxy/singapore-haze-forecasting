# ==============================================================================
# Forecasting transboundary haze in Singapore: VARX model
# Part 1 (group work): data cleaning and feature engineering
# Part 2 (my work): VARX model, diagnostics and forecasting
# Data files are not included; see the README for sources.
# ==============================================================================
library(tidyverse)
library(lubridate)
library(tidyverse)
library(caret)
library(glmnet)
library(Hmisc) # For Lag() function

# ==============================================================================
# Part 1 ----
# ==============================================================================
# 1. LOAD RAW DATASETS
psi_raw    <- read_csv("Historical1hrPM2.5.csv")
wind_dir   <- read_csv("HistoricalWindDirectionacrossSingapore2019.csv")
wind_spd   <- read_csv("HistoricalWindSpeedacrossSingapore2019.csv")
fire_raw   <- read_csv("fire_archive_M-C61_825464.csv")

# ==============================================================================
# 2. CLEAN & PROCESS NASA FIRMS FIRE HOTSPOTS
fire_daily <- fire_raw %>%
  # Filter satellite detection confidence >= 30% to remove false alarms
  filter(confidence >= 30) %>%
  mutate(
    Date = ymd(acq_date),
    # Segment fires into Sumatra vs. Kalimantan zones using geographic bounding boxes
    source_zone = case_when(
      latitude >= -6 & latitude <= 6  & longitude >= 95  & longitude <= 106 ~ "Sumatra",
      latitude >= -4 & latitude <= 4  & longitude >= 108 & longitude <= 119 ~ "Kalimantan",
      TRUE ~ "Other"
    )
  ) %>%
  # Keep only the target regions
  filter(source_zone %in% c("Sumatra", "Kalimantan")) %>%
  # Aggregate to daily total Fire Radiative Power (FRP) and fire counts
  group_by(Date, source_zone) %>%
  summarise(
    daily_frp   = sum(frp, na.rm = TRUE),
    daily_count = n(),
    .groups     = "drop"
  ) %>%
  # Pivot wider so Sumatra and Kalimantan become separate numeric feature columns
  pivot_wider(
    names_from  = source_zone,
    values_from = c(daily_frp, daily_count),
    values_fill = 0
  )

# ==============================================================================
# 3. CLEAN & PROCESS WIND DATA (VECTOR DECOMPOSITION)
target_stations <- c("S50", "S24", "S109", "S111", "S104") # Representative Singapore stations

# Standardize Wind Direction (Degrees)
clean_dir <- wind_dir %>%
  filter(station_id %in% target_stations) %>%
  mutate(
    Timestamp = floor_date(ymd_hms(timestamp), unit = "hour"),
    wind_dir_deg = as.numeric(reading_value)
  ) %>%
  group_by(Timestamp) %>%
  summarise(mean_wind_dir = mean(wind_dir_deg, na.rm = TRUE), .groups = "drop")

# Standardize Wind Speed (Knots)
clean_spd <- wind_spd %>%
  filter(station_id %in% target_stations) %>%
  mutate(
    Timestamp = floor_date(ymd_hms(timestamp), unit = "hour"),
    wind_spd_knot = as.numeric(reading_value)
  ) %>%
  group_by(Timestamp) %>%
  summarise(mean_wind_spd = mean(wind_spd_knot, na.rm = TRUE), .groups = "drop")

# Merge wind tables and convert circular angles into Cartesian u and w vectors
wind_hourly <- inner_join(clean_dir, clean_spd, by = "Timestamp") %>%
  mutate(
    rad    = mean_wind_dir * pi / 180,
    # u component: East-West wind velocity vector
    wind_u = -mean_wind_spd * sin(rad),
    # w component: North-South wind velocity vector (positive = Southerly winds pushing towards SG)
    wind_w = -mean_wind_spd * cos(rad)
  )

# ==============================================================================
# 4. CLEAN AIR QUALITY DATA & BUILD THE MASTER TABLE
master_haze_2019 <- psi_raw %>%
  rename(datetime_str = 1) %>%
  mutate(
    Timestamp = dmy_hm(datetime_str),
    Date = as_date(Timestamp)
  ) %>%
  # Filter strictly to the 2019 peak Southwest Monsoon haze window (Aug 1 - Oct 31)
  filter(year(Timestamp) == 2019, month(Timestamp) %in% 8:10) %>%
  select(Timestamp, Date, north, south, east, west, central) %>%
  # Join hourly wind vectors
  left_join(wind_hourly, by = "Timestamp") %>%
  # Join daily Indonesian fire data
  left_join(fire_daily, by = "Date") %>%
  # Replace missing fire days with zero
  replace_na(list(
    daily_frp_Sumatra = 0, daily_frp_Kalimantan = 0,
    daily_count_Sumatra = 0, daily_count_Kalimantan = 0
  )) %>%
  # Create physics-based advection interaction term: Southerly wind * Sumatra Fire Power
  mutate(
    smoke_transport_Sumatra = pmax(0, wind_w) * daily_frp_Sumatra
  ) %>%
  arrange(Timestamp)

# Check final structure of your clean master data frame
dim(master_haze_2019)
head(master_haze_2019)

# ==============================================================================
# Part 2 ----
# ==============================================================================
# install.packages("vars")
# install.packages("tseries")
library(vars)
library(tseries)

# ==============================================================================
# 1. Train/Test sets (Chronological Split) ----

# Training set: August 1 to October 20, 2019
# Test set: October 21 to October 31, 2019
train_df <- master_haze_2019 %>% filter(Timestamp < as.POSIXct("2019-10-21 00:00:00", tz = "UTC"))
test_df  <- master_haze_2019 %>% filter(Timestamp >= as.POSIXct("2019-10-21 00:00:00", tz = "UTC"))
cat("VARX Training observations:", nrow(train_df), "\n")
cat("VARX Testing observations: ", nrow(test_df), "\n")
region_cols <- c("north", "south", "east", "west", "central")
exog_cols   <- c("wind_u", "wind_w", "daily_frp_Sumatra", "smoke_transport_Sumatra")

# Extract Endogenous Matrix Y_t and Exogenous Matrix X_t
Y_train <- as.matrix(train_df[, region_cols])
X_train <- as.matrix(train_df[, exog_cols])
Y_full  <- as.matrix(master_haze_2019[, region_cols])
X_full  <- as.matrix(master_haze_2019[, exog_cols])

# ==============================================================================
# 2. Stationarity Checks (Augmented Dickey-Fuller Test) ----

apply(Y_train, 2, function(x) {
  adf_res <- adf.test(x)
  return(c(p_value = adf_res$p.value))
})

# ==============================================================================
# 3. Optimal Lag Selection & VARX Fit ----

# Determine optimal lag length (p) using AIC/BIC
lag_selection <- VARselect(Y_train, lag.max = 10, type = "const", exogen = X_train)
print(lag_selection$selection)
optimal_p <- lag_selection$selection["AIC(n)"]
cat("Selected Optimal Lag p (AIC):", optimal_p, "\n")

# Fit the VARX(p) System
varx_fit <- VAR(Y_train, p = optimal_p, type = "const", exogen = X_train)
summary(varx_fit) # Fits linear regression equations for each region

# ==============================================================================
# 4. Granger Causality Tests ----
# (To test directional transmission across regions under prevailing winds, 
#   specifically South and West due to the Southwest Monsoon)

for (reg in region_cols) {
  cat("\nGranger Causality - Cause:", reg, "\n")
  print(causality(varx_fit, cause = reg)$Granger)
}

# ==============================================================================
# 5. Impulse Response Functions (IRF Simulation) ----
# (Traces how an incoming smoke shock at the South/West diffuses across Singapore)

# South
irf_south <- irf(
  varx_fit,
  impulse = "south",
  response = c("north", "south", "east", "west", "central"),
  n.ahead = 24, # 24-hour diffusion window
  boot = TRUE,
  ci = 0.95
)
plot(irf_south, main = "Island-Wide PM2.5 Response to South Shock (24-Hour Horizon)")

# West
irf_west <- irf(
  varx_fit,
  impulse = "west",
  response = c("north", "south", "east", "west", "central"),
  n.ahead = 24, # 24-hour diffusion window
  boot = TRUE,
  ci = 0.95
)
plot(irf_west, main = "Island-Wide PM2.5 Response to West Shock (24-Hour Horizon)")

# ==============================================================================
# 6. Forecasting & Evaluation on test set (t+1 and t+6) ----

# Extract coefficient matrices from fitted VARX(p) model:
# Y_t = c + A_1 Y_{t-1} + ... + A_p Y_{t-p} + B X_t
A_mats <- Acoef(varx_fit) # List of p (5x5) endogenous lag coefficient matrices
B_mat  <- Bcoef(varx_fit) # (5 x (5p + 1 + k_exog)) full coefficient matrix

# Separate intercept and exogenous coefficient matrices
const_vec <- B_mat[, "const"]
exog_mat  <- B_mat[, exog_cols, drop = FALSE]

# Helper function to recursively forecast h steps ahead from every origin t in test window
forecast_varx_horizon <- function(h) {
  # Indices in master_haze_2019 corresponding to target_time in Oct 21 - Oct 31
  target_indices <- which(
    master_haze_2019$Timestamp >= as.POSIXct("2019-10-21 00:00:00", tz = "UTC") &
      master_haze_2019$Timestamp <  as.POSIXct("2019-11-01 00:00:00", tz = "UTC")
  )
  
  preds_west  <- numeric(length(target_indices))
  actual_west <- numeric(length(target_indices))
  target_ts   <- master_haze_2019$Timestamp[target_indices]
  
  for (i in seq_along(target_indices)) {
    idx_target <- target_indices[i]
    idx_origin <- idx_target - h # Information available up to time t
    # History buffer of last p observed Y vectors: Y_{t}, Y_{t-1}, ..., Y_{t-p+1}
    Y_hist <- Y_full[(idx_origin - optimal_p + 1):idx_origin, , drop = FALSE]
    # Recursively step forward from step 1 to step h
    for (step in 1:h) {
      idx_step <- idx_origin + step
      x_step   <- X_full[idx_step, ]
      # Start with intercept + exogenous effect
      y_next <- const_vec + as.vector(exog_mat %*% x_step)
      # Add autoregressive lag contributions: sum_{L=1}^p A_L * Y_{idx_step - L}
      for (L in 1:optimal_p) {
        y_lag  <- Y_hist[nrow(Y_hist) - L + 1, ]
        y_next <- y_next + as.vector(A_mats[[L]] %*% y_lag)
      }
      # Append predicted y_next to history buffer for multi-step recursion
      Y_hist <- rbind(Y_hist, y_next)
    }
    preds_west[i]  <- tail(Y_hist, 1)[, "west"]
    actual_west[i] <- Y_full[idx_target, "west"]
  }
  
  rmse <- sqrt(mean((preds_west - actual_west)^2))
  mae  <- mean(abs(preds_west - actual_west))
  r2   <- 1 - sum((actual_west - preds_west)^2) / sum((actual_west - mean(actual_west))^2)
  
  list(
    metrics = tibble(
      horizon = paste0("t+", h, " hr"),
      model   = "VARX",
      RMSE    = rmse,
      MAE     = mae,
      R2      = r2
    ),
    df = tibble(
      Timestamp = target_ts,
      Actual    = actual_west,
      VARX_Predicted = preds_west,
      horizon   = paste0("t+", h, " hr")
    )
  )
}

# Run t+1 and t+6 forecasts
varx_h1 <- forecast_varx_horizon(1)
varx_h6 <- forecast_varx_horizon(6)
phase4_results <- bind_rows(varx_h1$metrics, varx_h6$metrics)
print(phase4_results) # MAE is 4.45 and 6.86 for t+1 and t+6 respectively

# Plot Actual vs VARX Predicted PM2.5 for West Region (t+1 hr and t+6 hr)
eval_varx_df <- bind_rows(varx_h1$df, varx_h6$df)
varx_forecast_plot <- ggplot(eval_varx_df, aes(x = Timestamp)) +
  geom_line(aes(y = Actual, colour = "Actual PM2.5"), alpha = 0.8) +
  geom_line(aes(y = VARX_Predicted, colour = "VARX Forecast"), linetype = "longdash") +
  facet_wrap(~ horizon, ncol = 1) +
  labs(
    title = "VARX Model: Out-of-Sample PM2.5 Forecasts (West Region)",
    subtitle = "Evaluation Horizon: October 21 – October 31, 2019 (t+1 hr vs t+6 hr)",
    x = "Target Timestamp",
    y = "PM2.5 Level (µg/m³)",
    colour = "Legend"
  ) +
  scale_colour_manual(values = c("Actual PM2.5" = "black", "VARX Forecast" = "red")) +
  theme_minimal()

print(varx_forecast_plot)

# ==============================================================================