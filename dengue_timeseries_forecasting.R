# Dengue, Rainfall, and Health Expenditure

# SECTION 0: LIBRARIES 
# Time series
library(fpp2)
library(seasonal)
library(astsa)
library(KFAS)
library(tseries)

# For data
library(utils)
library(tidyr)
library(dplyr)
library(zoo)

# For vizualization
library(ggplot2)
library(ggfortify)

# SECTION 1: IMPORT DATA

# Import data
dengue_hist_r <- read.csv('C:/Users/.../denguecases.csv',
                          header = TRUE, stringsAsFactors = FALSE)
dengue_r <- read.csv('C:/Users/.../doh-epi-dengue-data-2016-2021.csv',
                         skip = 1, header = TRUE, stringsAsFactors = FALSE)
rainfall_r <- read.csv('C:/Users/.../phl-rainfall-subnat-full.csv',
                         header = TRUE, stringsAsFactors = FALSE)
health_exp_r <- read.csv('C:/Users/.../API_PHL_DS2_en_csv_v2_2199.csv',
                         skip = 4, header = TRUE, stringsAsFactors = FALSE)

# Check if the data was imported correctly
head(dengue_hist_r)
head(dengue_r)
head(rainfall_r)
head(health_exp_r)

# Structure of the datasets
str(dengue_hist_r)
str(dengue_r)
str(rainfall_r)
str(health_exp_r)

# Summary of the datasets
summary(dengue_hist_r)
summary(dengue_r)
summary(rainfall_r)
summary(health_exp_r)

# Helper: create date vector for 2018 test year (12 months)
dates_2018 <- seq(as.Date("2018-01-01"), by = "month", length.out = 12)

# SECTION 2: DATASET CLEANING

# DENGUE(2008-2015)
# Cases is per 100,000 population per region
# Get national monthly rate by getting the nationwide average then multiply by (Philippine population / 100,000)
# Population from Philippine Statistics Authority:
# 2008: 88.57 | 2009: 90.35 | 2010: 92.10 | 2011: 93.26
# 2012: 95.91 | 2013: 97.80 | 2014: 99.62 | 2015: 101.56
ph_pop <- data.frame(
  Year = 2008:2015,
  pop  = c(88.57, 90.35, 92.10, 93.26, 95.91, 97.80, 99.62, 101.56)
)

# Parse dates
month_map <- c(Jan=1, Feb=2, Mar=3, Apr=4, May=5, Jun=6,
               Jul=7, Aug=8, Sep=9, Oct=10, Nov=11, Dec=12)

dengue_hist_r$month_num <- month_map[dengue_hist_r$Month]
dengue_hist_r$Year      <- as.integer(dengue_hist_r$Year)

cat("Date parse NAs:", sum(is.na(dengue_hist_r$date)), "\n")
cat("Years covered:", range(dengue_hist_r$Year), "\n")

# Filter from 2008 to 2015
dengue_hist_r <- dengue_hist_r %>%
  filter(Year <= 2015)

View(dengue_hist_r)

# Check nulls
cat("Historical dengue NAs:", sum(is.na(dengue_hist_r$Dengue_Cases)), "\n")

# Regional population shares from PSA 2010 and 2015 census (proportion of national total)
# Source: Philippine Statistics Authority
region_pop_share <- data.frame(
  Region = c("NCR", "CAR", "Region.I", "Region.II", "Region.III",
             "Region.IV.A", "Region.IV.B", "Region.V", "Region.VI",
             "Region.VII", "Region.VIII", "Region.IX", "Region.X",
             "Region.XI", "Region.XII", "CARAGA", "ARMM"),
  pop_share = c(0.1305, 0.0174, 0.0506, 0.0330, 0.1110,
                0.1541, 0.0292, 0.0557, 0.0735,
                0.0726, 0.0433, 0.0381, 0.0490,
                0.0499, 0.0494, 0.0263, 0.0164)
  # Shares sum to 1.0 - derived from 2015 PSA census
)

# Join shares onto the historical data
dengue_hist_r <- dengue_hist_r %>%
  left_join(region_pop_share, by = "Region")

# Weighted average rate across regions, then convert to national case count
dengue_hist_national <- dengue_hist_r %>%
  filter(Year <= 2015) %>%
  group_by(Year, month_num) %>%
  summarise(
    national_rate = sum(Dengue_Cases * pop_share, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(ph_pop, by = "Year") %>%
  mutate(
    total_cases = round(national_rate * (pop * 1e6 / 1e5)),
    month       = sprintf("%04d-%02d", Year, month_num)
  ) %>%
  select(month, total_cases) %>%
  arrange(month)

cat("Historical dengue rows (2008-2015):", nrow(dengue_hist_national), "\n")
View(dengue_hist_national)

# DENGUE(2016-2020)
# Rename columns and parse dates
colnames(dengue_r) <- c("loc", "cases", "deaths", "date", "region")

dengue_r$date <- as.Date(dengue_r$date, format = "%m/%d/%Y")
dengue_r$cases <- as.numeric(dengue_r$cases)
dengue_r$deaths <- as.numeric(dengue_r$deaths)

# Filter from 2016 to 2020
dengue_r <- dengue_r %>%
  filter(date >= as.Date("2016-01-01") & date <= as.Date("2020-12-31"))

# Check null values 
cat("Dengue NAs - cases:", sum(is.na(dengue_r$cases)),
    "| deaths:", sum(is.na(dengue_r$deaths)), "\n") #Only 1 null

# Fill nulls: last observation carried forward for deaths
dengue_r <- dengue_r %>%
  group_by(region) %>%
  arrange(date) %>%
  mutate(
    deaths = na.locf(deaths, fromLast = FALSE, na.rm = FALSE)  # Carry forward
  ) %>%
  ungroup()

View(dengue_r)

cat("After cleaning - cases NAs:", sum(is.na(dengue_r$cases)),
    "| deaths NAs:", sum(is.na(dengue_r$deaths)), "\n")  # No more nulls

# Aggregate: weekly national totals 
dengue_weekly <- dengue_r %>%
  group_by(date) %>%
  summarise(total_cases  = sum(cases,  na.rm = TRUE),
            total_deaths = sum(deaths, na.rm = TRUE)) %>%
  ungroup() %>%
  arrange(date)

View(dengue_weekly)

# Aggregate to monthly
dengue_monthly_new <- dengue_r %>%
  mutate(month = format(date, "%Y-%m")) %>%
  group_by(month) %>%
  summarise(total_cases  = sum(cases,  na.rm = TRUE),
            total_deaths = sum(deaths, na.rm = TRUE)) %>%
  ungroup() %>%
  arrange(month)

View(dengue_monthly_new)

# MERGED DENGUE
dengue_hist_df <- dengue_hist_national %>%
  mutate(total_deaths = NA_real_)  # Deaths not available historically

dengue_monthly <- bind_rows(dengue_hist_df,
                            dengue_monthly_new) %>%
  arrange(month)

cat("Combined dengue monthly rows (2008-2020):", nrow(dengue_monthly), "\n")
View(dengue_monthly)

# RAINFALL
# Parse dates and filter from 2008 to 2020
rainfall_r$date <- as.Date(rainfall_r$date)

rainfall_r <- rainfall_r %>%
  filter(date >= as.Date("2008-01-01") & date <= as.Date("2020-12-31"))

# Check null values 
cat("Rainfall NAs - r1h:", sum(is.na(rainfall_r$r1h)), "\n")


# Aggregate to monthly national average 
# Average across all provinces per month for a single national figure
rainfall_monthly <- rainfall_r %>%
  mutate(month = format(date, "%Y-%m")) %>%
  group_by(month) %>%
  summarise(avg_rainfall = mean(r1h, na.rm = TRUE)) %>%
  ungroup() %>%
  arrange(month)

View(rainfall_monthly)

# HEALTH EXPENDITURE
# Extract CHE % of GDP row 
health_row <- health_exp_r %>%
  filter(Indicator.Code == "SH.XPD.CHEX.GD.ZS")

# Reshape
health_long <- health_row %>%
  select(starts_with("X")) %>%
  pivot_longer(everything(), names_to = "year", values_to = "health_exp") %>%
  mutate(year = as.integer(sub("X", "", year))) %>%
  filter(year >= 2008 & year <= 2020) %>%
  arrange(year)

print(health_long)

# Check null values 
cat("Health exp NAs:", sum(is.na(health_long$health_exp)), "\n")  # No NAs

# Interpolate to monthly (annual to monthly linear spread) 
health_monthly <- data.frame(
  month = format(seq(as.Date("2008-01-01"),
                     as.Date("2020-12-01"), by = "month"), "%Y-%m")
)

# Extract year from each month
health_monthly$year <- as.integer(substr(health_monthly$month, 1, 4))

# Assign the annual health_exp value to every month of that year
health_monthly$health_exp <- health_long$health_exp[match(health_monthly$year, health_long$year)]

cat("Health monthly NAs:", sum(is.na(health_monthly$health_exp)), "\n")
View(health_monthly)


# SECTION 3: DATASET MERGING

merged <- dengue_monthly %>%
  inner_join(rainfall_monthly, by = "month") %>%
  inner_join(health_monthly,   by = "month")

cat("Merged rows:", nrow(merged))
View(merged)

cat("Final NA check - cases:", sum(is.na(merged$total_cases)),
    "| rainfall:", sum(is.na(merged$avg_rainfall)),
    "| health_exp:", sum(is.na(merged$health_exp)), "\n")


# SECTION 4: BUILD TIME SERIES OBJECTS

# Monthly series, start = January 2008, frequency = 12 months/year
dengue_ts <- ts(merged$total_cases,  start = c(2008, 1), frequency = 12)
rainfall_ts <- ts(merged$avg_rainfall, start = c(2008, 1), frequency = 12)
health_ts <- ts(merged$health_exp,   start = c(2008, 1), frequency = 12)

# Overview plots
autoplot(dengue_ts) + ggtitle("Monthly Dengue Cases - Philippines") +
  ylab("Cases") + xlab("Year")
autoplot(rainfall_ts) + ggtitle("Monthly Avg 1-Month Rainfall - Philippines") +
  ylab("Rainfall (mm)") + xlab("Year")
autoplot(health_ts) + ggtitle("Current Health Expenditure (% of GDP)") +
  ylab("CHE % GDP") + xlab("Year")


# SECTION 5: DATASET SPLIT

# 2008-2017 (10 years) = training set
# 2018 (1 year) = test set
# 2019 is excluded due to having a dengue epidemic
# 2020 is also excluded due to drop in cases during the COVID-19 pandemic

dengue_train <- window(dengue_ts,   end = c(2017, 12))
dengue_test <- window(dengue_ts,   start = c(2018,  1), end = c(2018, 12))

rainfall_train <- window(rainfall_ts, end = c(2017, 12))
rainfall_test <- window(rainfall_ts, start = c(2018,  1), end = c(2018, 12))

health_train <- window(health_ts,   end = c(2017, 12))
health_test <- window(health_ts,   start = c(2018,  1), end = c(2018, 12))

cat("Training obs:", length(dengue_train),
    "| Test obs:", length(dengue_test), "\n")  # 120 + 12 = 132


# SECTION 6: STATIONARITY CHECK

# ADF test - p < 0.05 = stationary; p > 0.05 = need differencing (d >= 1)
adf.test(dengue_train) # The p-value is 0.1747 = non-stationary

# Visual check: ACF and PACF of the original series
ggAcf(dengue_train) + ggtitle("ACF - Dengue Cases")  # Non-stationary, spike near lag 12 suggests seasonailty
ggPacf(dengue_train) + ggtitle("PACF - Dengue Cases")  # Cut-off after 1 and 2 suggests AR

# Apply first differencing since ADF gave p = 0.1747 (non-stationary)
dengue_diff <- diff(dengue_train)
adf.test(dengue_diff)  # p-value is now 0.01

ggAcf(dengue_diff) + ggtitle("ACF - Differenced Dengue Cases")  # Shows seasonality
# Consider: ARIMA(1,1,1)(0,1,1)[12], ARIMA(2,1,1)(0,1,1)[12] or ARIMA(2,1,2)(1,1,1)[12]


# SECTION 7: DECOMPOSITION

# Separates the series into trend, seasonality, and remainder (noise).
# Confirms seasonal structure so we know to use SARIMA (not plain ARIMA).
# Also provides a simple STL-based forecast as a benchmark.

# STL Decomposition (robust to outliers) 
dengue_stl <- stl(dengue_train, s.window = "periodic", robust = TRUE)
autoplot(dengue_stl) + ggtitle("STL Decomposition - Dengue Cases (2008-2017)")
# Confirms seasonality; upward trend from 2012-2014 epidemic visible in trend component

# STL Forecast for 2018
stl_fc <- stlf(dengue_train, h = 12)
# Create data frame for forecast components
fc_df <- data.frame(
  date = dates_2018,
  mean = as.numeric(stl_fc$mean),
  lower80 = as.numeric(stl_fc$lower[, 1]),
  upper80 = as.numeric(stl_fc$upper[, 1])
)

# Actual 2018 data as data frame
actual_df <- data.frame(
  date = dates_2018,
  actual = as.numeric(dengue_test)
)

# Plot using ggplot2
ggplot(fc_df, aes(x = date, y = mean)) +
  geom_ribbon(aes(ymin = lower80, ymax = upper80), alpha = 0.2, fill = "blue") +
  geom_line(color = "blue", linewidth = 1) +
  geom_line(data = actual_df, aes(y = actual), color = "red", linewidth = 1) +
  scale_y_continuous(breaks = seq(0, 200000, by = 20000),
                     labels = scales::number) +
  labs(title = "STL Forecast vs Actual 2018",
       y = "Dengue Cases", x = "Month") +
  theme_minimal()

cat("STL RMSE:", sqrt(mean((dengue_test - stl_fc$mean)^2, na.rm = TRUE)), "\n")  #RMSE: 12766.62


# SECTION 8: SMOOTHING - Holt-Winters

# Handles trend + seasonality without needing stationarity.
# Simple and interpretable. Good benchmark before ARIMA models.

# Holt-Winters forecast
hw_fit <- HoltWinters(dengue_train)
hw_fc <- forecast(hw_fit, h = 12)

# Build data frames
fc_df <- data.frame(
  date = dates_2018,
  mean = as.numeric(hw_fc$mean),
  lower80 = as.numeric(hw_fc$lower[, 2]),  # 80% lower
  upper80 = as.numeric(hw_fc$upper[, 2])   # 80% upper
)
actual_df <- data.frame(date = dates_2018, actual = as.numeric(dengue_test))

# Plot
ggplot(fc_df, aes(x = date, y = mean)) +
  geom_ribbon(aes(ymin = lower80, ymax = upper80), alpha = 0.2, fill = "blue") +
  geom_line(color = "blue", linewidth = 1) +
  geom_line(data = actual_df, aes(y = actual), color = "red", linewidth = 1) +
  scale_y_continuous(breaks = seq(0, 200000, by = 20000),
                     labels = scales::number) +
  labs(title = "Holt-Winters Forecast vs Actual 2018",
       y = "Dengue Cases", x = "Month") +
  theme_minimal()

cat("Holt-Winters RMSE:",
    sqrt(mean((dengue_test - hw_fc$mean)^2, na.rm = TRUE)), "\n")  # RMSE: 13841.08  


# SECTION 9: LINEAR REGRESSION (TSLM)

# Shows the direct linear relationship between dengue, rainfall, and health exp.
# Provides interpretable coefficients.
# Baseline before SARIMAX.

lm_data <- data.frame(
  cases = as.numeric(dengue_train),
  rainfall = as.numeric(rainfall_train),
  health_exp = as.numeric(health_train)
)

# Convert to ts so tslm() recognizes trend and season
lm_data_ts <- ts(lm_data, start = c(2008, 1), frequency = 12)

# Fit model - trend and season are built-in dummies from tslm()
lm_fit <- tslm(cases ~ trend + season + rainfall + health_exp,
               data = lm_data_ts)
summary(lm_fit) #
checkresiduals(lm_fit)

# Forecast 2018 - newdata must have same column names as the formula
lm_newdata <- data.frame(
  rainfall = as.numeric(rainfall_test),
  health_exp = as.numeric(health_test)
)
lm_fc <- forecast(lm_fit, newdata = lm_newdata)

# Build data frames for plotting
fc_df <- data.frame(
  date = dates_2018,
  mean = as.numeric(lm_fc$mean),
  lower80 = as.numeric(lm_fc$lower[, 1]),
  upper80 = as.numeric(lm_fc$upper[, 1])
)
actual_df <- data.frame(date = dates_2018, actual = as.numeric(dengue_test))

# Plot
ggplot(fc_df, aes(x = date, y = mean)) +
  geom_ribbon(aes(ymin = lower80, ymax = upper80), alpha = 0.2, fill = "blue") +
  geom_line(color = "blue", linewidth = 1) +
  geom_line(data = actual_df, aes(y = actual), color = "red", linewidth = 1) +
  scale_y_continuous(labels = scales::number) +
  labs(title = "TSLM Forecast vs Actual 2018",
       y = "Dengue Cases", x = "Month") +
  theme_minimal()

cat("TSLM RMSE:", sqrt(mean((dengue_test - lm_fc$mean)^2, na.rm = TRUE)), "\n")  # RMSE: 10651.72


# SECTION 10: ARIMA

fit_arima <- auto.arima(dengue_train,
                        seasonal      = TRUE,
                        stepwise      = FALSE,
                        approximation = FALSE,
                        d             = 1)
summary(fit_arima)
checkresiduals(fit_arima)

# Forecast 2018
fc_arima <- forecast(fit_arima, h = 12)

# Build data frames for plotting
fc_df <- data.frame(
  date = dates_2018,
  mean = as.numeric(fc_arima$mean),
  lower80 = as.numeric(fc_arima$lower[, 1]),
  upper80 = as.numeric(fc_arima$upper[, 1])
)
actual_df <- data.frame(date = dates_2018, actual = as.numeric(dengue_test))

# Plot
ggplot(fc_df, aes(x = date, y = mean)) +
  geom_ribbon(aes(ymin = lower80, ymax = upper80), alpha = 0.2, fill = "blue") +
  geom_line(color = "blue", linewidth = 1) +
  geom_line(data = actual_df, aes(y = actual), color = "red", linewidth = 1) +
  scale_y_continuous(breaks = seq(0, 200000, by = 20000),
                     labels = scales::number) +
  labs(title = "ARIMA Forecast vs Actual 2018",
       y = "Dengue Cases", x = "Month") +
  theme_minimal()

cat("ARIMA RMSE:", sqrt(mean((dengue_test - fc_arima$mean)^2, na.rm = TRUE)), "\n")  # RMSE: 13520.82
# Note: adding seasonal differencing (D=1) produced RMSE of 14605.23, so it was disregarded


# SECTION 11: SARIMAX - rainfall only

# Dengue is driven by rainfall (mosquito breeding sites fill up after rain)
# Adding rainfall as xreg lets the model accounts for this
# SARIMAX = SARIMA + external regressors (xreg).

xreg_rain_train <- cbind(rainfall = as.numeric(rainfall_train))
xreg_rain_test  <- cbind(rainfall = as.numeric(rainfall_test))

# ARIMA(1,1,1)(0,1,1)[12]
# Spike at ACF and PACF lag 1 (ARMA(1,1))
# SMA(1) for seasonal at lag 12 + Seasonal differencing D=1
fit_sarimax_A <- Arima(dengue_train,
                       order    = c(1, 1, 1),
                       seasonal = c(0, 1, 1),
                       xreg     = xreg_rain_train)
summary(fit_sarimax_A)
checkresiduals(fit_sarimax_A)

# ARIMA(2,1,1)(0,1,1)[12]
# PACF lags 1-2 + ACF lag 1 MA
# SMA(1) for seasonal + Seasonal differencing D=1
fit_sarimax_B <- Arima(dengue_train,
                       order    = c(2, 1, 1),
                       seasonal = c(0, 1, 1),
                       xreg     = xreg_rain_train)
summary(fit_sarimax_B)
checkresiduals(fit_sarimax_B)

# ARIMA(2,1,2)(1,1,1)[12]
# Mixed ARMA + Seasonal differencing D=1
fit_sarimax_C <- Arima(dengue_train,
                       order    = c(2, 1, 2),
                       seasonal = c(1, 1, 1),
                       xreg     = xreg_rain_train)
summary(fit_sarimax_C)
checkresiduals(fit_sarimax_C)

# Try auto.arima
fit_sarimax_auto <- auto.arima(dengue_train,
                               xreg          = xreg_rain_train,
                               seasonal      = TRUE,
                               stepwise      = FALSE,
                               approximation = FALSE,
                               d             = 1,
                               D             = 1)
summary(fit_sarimax_auto)
checkresiduals(fit_sarimax_auto)

# Compare AIC
cat("SARIMAX (Rain) AIC Comparison \n")
cat("Candidate A - ARIMA(1,1,1)(0,1,1)[12]  AIC:", AIC(fit_sarimax_A), "\n")  # 2240.335
cat("Candidate B - ARIMA(2,1,1)(0,1,1)[12]  AIC:", AIC(fit_sarimax_B), "\n")  # 2235.603
cat("Candidate C - ARIMA(2,1,2)(1,1,1)[12]  AIC:", AIC(fit_sarimax_C), "\n")  # 2227.773
cat("Auto.arima AIC:", AIC(fit_sarimax_auto), "\n") # 2237.203

fit_sarimax <- fit_sarimax_C

fc_sarimax <- forecast(fit_sarimax, xreg = xreg_rain_test, h = 12)

# Build data frames for plotting
fc_df <- data.frame(
  date    = dates_2018,
  mean    = as.numeric(fc_sarimax$mean),
  lower80 = as.numeric(fc_sarimax$lower[, 1]),
  upper80 = as.numeric(fc_sarimax$upper[, 1])
)
actual_df <- data.frame(date = dates_2018, actual = as.numeric(dengue_test))

# Plot
ggplot(fc_df, aes(x = date, y = mean)) +
  geom_ribbon(aes(ymin = lower80, ymax = upper80), alpha = 0.2, fill = "blue") +
  geom_line(color = "blue", linewidth = 1) +
  geom_line(data = actual_df, aes(y = actual), color = "red", linewidth = 1) +
  scale_y_continuous(breaks = seq(0, 200000, by = 20000),
                     labels = scales::number) +
  labs(title = paste("SARIMAX (+ Rainfall) Forecast vs Actual 2018 -",
                     fit_sarimax$series),
       y = "Dengue Cases", x = "Month") +
  theme_minimal()

cat("SARIMAX (rain) RMSE:",
    sqrt(mean((dengue_test - fc_sarimax$mean)^2, na.rm = TRUE)), "\n")


# SECTION 12: SARIMAX - rainfall + health expenditure

xreg_full_train <- cbind(rainfall   = as.numeric(rainfall_train),
                         health_exp = as.numeric(health_train))

xreg_full_test  <- cbind(rainfall   = as.numeric(rainfall_test),
                         health_exp = as.numeric(health_test))

# ARIMA(1,1,1)(0,1,1)[12]
fit_full_A <- Arima(dengue_train,
                    order    = c(1, 1, 1),
                    seasonal = c(0, 1, 1),
                    xreg     = xreg_full_train)
summary(fit_full_A)
checkresiduals(fit_full_A)

# ARIMA(2,1,1)(0,1,1)[12]
fit_full_B <- Arima(dengue_train,
                    order    = c(2, 1, 1),
                    seasonal = c(0, 1, 1),
                    xreg     = xreg_full_train)
summary(fit_full_B)
checkresiduals(fit_full_B)

# ARIMA(2,1,2)(1,1,1)[12]
fit_full_C <- Arima(dengue_train,
                    order    = c(2, 1, 2),
                    seasonal = c(1, 1, 1),
                    xreg     = xreg_full_train)
summary(fit_full_C)
checkresiduals(fit_full_C)

# Auto.arima cross-check
# Useful to verify whether manual candidates beat the automated search
fit_full_auto <- auto.arima(dengue_train,
                            xreg          = xreg_full_train,
                            seasonal      = TRUE,
                            stepwise      = FALSE,
                            approximation = FALSE,
                            d             = 1,
                            D             = 1)
summary(fit_full_auto)
checkresiduals(fit_full_auto)

# Compare AIC
cat("SARIMAX (Full) AIC Comparison \n")
cat("Candidate A - ARIMA(1,1,1)(0,1,1)[12] AIC:", AIC(fit_full_A),    "\n")  # 2237.268
cat("Candidate B - ARIMA(2,1,1)(0,1,1)[12] AIC:", AIC(fit_full_B),    "\n")  # 2232.985
cat("Candidate C - ARIMA(2,1,2)(1,1,1)[12] AIC:", AIC(fit_full_C),    "\n")  # 2226.007
cat("Auto.arima AIC:", AIC(fit_full_auto), "\n")  # 2236.991

fit_full <- fit_full_C

# Forecast 2018 - clip negatives as safety net
fc_full    <- forecast(fit_full, xreg = xreg_full_test, h = 12)
fc_mean    <- pmax(as.numeric(fc_full$mean), 0)
fc_lower80 <- pmax(as.numeric(fc_full$lower[,1]),0)
fc_upper80 <- pmax(as.numeric(fc_full$upper[,1]),0)

fc_df <- data.frame(
  date    = dates_2018,
  mean    = fc_mean,
  lower80 = fc_lower80,
  upper80 = fc_upper80
)
actual_df <- data.frame(date = dates_2018, actual = as.numeric(dengue_test))

ggplot(fc_df, aes(x = date, y = mean)) +
  geom_ribbon(aes(ymin = lower80, ymax = upper80), alpha = 0.2, fill = "blue") +
  geom_line(color = "blue", linewidth = 1) +
  geom_line(data = actual_df, aes(y = actual), color = "red", linewidth = 1) +
  scale_y_continuous(labels = scales::number) +
  labs(title = "SARIMAX (Rainfall + Health Exp) Forecast vs Actual 2018",
       y = "Dengue Cases", x = "Month") +
  theme_minimal()

cat("SARIMAX (full) RMSE:",
    sqrt(mean((dengue_test - fc_mean)^2, na.rm = TRUE)), "\n")


# SECTION 13: STATE SPACE MODEL + KALMAN FILTER (KFAS)

# Decomposes dengue into hidden states: level, trend, and seasonal pattern.
# Kalman filter estimates these states optimally even when data is noisy.

# Define structural model: local level + monthly seasonal 
ss_model <- SSModel(
  dengue_train ~ SSMtrend(degree = 1, Q = NA) +   #degree-1: level only
    SSMseasonal(period = 12, Q = NA),
  H = NA
)

# Fit model - estimates all variance parameters 
ss_fit <- fitSSM(ss_model, inits = rep(0.1, 3), method = "BFGS")
cat("Converged:", ss_fit$optim.out$convergence == 0, "\n")

# Kalman smoother - extract level and seasonal hidden states 
kfs_out <- KFS(ss_fit$model, smoothing = c("state", "signal"))

level_comp <- as.numeric(kfs_out$alphahat[, "level"])
seasonal_comp <- as.numeric(kfs_out$alphahat[, "sea_dummy1"])

smoother_df <- data.frame(
  date = seq(as.Date("2008-01-01"), by = "month", length.out = length(dengue_train)),
  observed = as.numeric(dengue_train),
  level = level_comp,
  seasonal = seasonal_comp
)

ggplot(smoother_df, aes(x = date)) +
  geom_line(aes(y = observed, color = "Observed"), linewidth = 1) +
  geom_line(aes(y = level, color = "Level"),    linewidth = 1) +
  geom_line(aes(y = seasonal, color = "Seasonal"), linewidth = 1, linetype = "dashed") +
  scale_color_manual(values = c("Observed" = "black",
                                "Level"    = "blue",
                                "Seasonal" = "red")) +
  labs(title = "Kalman Smoother: Observed vs Level vs Seasonal",
       y = "Dengue Cases", x = "Month", color = NULL) +
  theme_minimal()

# Forecast 2018 with 95% confidence interval 
ss_fc <- predict(ss_fit$model, n.ahead = 12,
                 interval = "confidence", level = 0.95)

ss_mean <- pmax(as.numeric(ss_fc[, "fit"]), 0)
ss_lower <- pmax(as.numeric(ss_fc[, "lwr"]), 0)
ss_upper <- pmax(as.numeric(ss_fc[, "upr"]), 0)

train_df <- data.frame(
  date = seq(as.Date("2008-01-01"), by = "month", length.out = length(dengue_train)),
  cases = as.numeric(dengue_train)
)
fc_df <- data.frame(
  date = dates_2018,
  mean = ss_mean,
  lower = ss_lower,
  upper = ss_upper
)
actual_df <- data.frame(date = dates_2018, actual = as.numeric(dengue_test))

ggplot() +
  geom_line(data = train_df, aes(x = date, y = cases), color = "black", linewidth = 1) +
  geom_ribbon(data = fc_df, aes(x = date, ymin = lower, ymax = upper), alpha = 0.2, fill = "darkgreen") +
  geom_line(data = fc_df, aes(x = date, y = mean), color = "darkgreen", linewidth = 1) +
  geom_line(data = actual_df, aes(x = date, y = actual), color = "red", linewidth = 1) +
  scale_y_continuous(labels = scales::number) +
  labs(title = "State Space / Kalman Forecast vs Actual 2018",
       y = "Dengue Cases", x = "Month") +
  theme_minimal()

cat("State Space RMSE:",
    sqrt(mean((as.numeric(dengue_test) - ss_mean)^2, na.rm = TRUE)), "\n")  # 15276.6 


# SECTION 14: MODEL COMPARISON SUMMARY

rmse <- function(actual, predicted) {
  sqrt(mean((actual - predicted)^2, na.rm = TRUE))
}

# AIC: model fit quality on training data (lower = better, same data only)
cat("AIC - Training Fit (lower = better) \n")
cat("ARIMA AIC:", AIC(fit_arima), "\n")  # 2439.002
cat("SARIMAX + Rain AIC:", AIC(fit_sarimax), "\n")  # 2227.773 
cat("SARIMAX + Full AIC:", AIC(fit_full), "\n")  # 2226.007 

# RMSE: forecast accuracy on 2018 test set (lower = better)
cat("\n RMSE - 2018 Test Set (lower = better predictive accuracy) \n")
cat("STL RMSE:", rmse(dengue_test, stl_fc$mean), "\n")  # 12766.62 
cat("Holt-Winters RMSE:", rmse(dengue_test, hw_fc$mean), "\n")  # 13841.08  
cat("TSLM RMSE:", rmse(dengue_test, lm_fc$mean), "\n")  # 10651.72 
cat("ARIMA RMSE:", rmse(dengue_test, fc_arima$mean), "\n")  # 13520.82
cat("SARIMAX + Rain RMSE:", rmse(dengue_test, fc_sarimax$mean),"\n")  # 11929.75 
cat("SARIMAX + Full RMSE:", rmse(dengue_test, fc_full$mean), "\n")  # 12159.99  
cat("State Space/Kalman RMSE:", rmse(as.numeric(dengue_test), ss_fc[, "fit"]), "\n")  # 15276.6


# SECTION 15: TEN-YEAR FORECAST (2019-2028)

# Base: 2008-2018 (training + test, excludes 2019 epidemic and 2020 COVID)
dengue_base_ts   <- window(dengue_ts,   end = c(2018, 12))
rainfall_base_ts <- window(rainfall_ts, end = c(2018, 12))
health_base_ts   <- window(health_ts,   end = c(2018, 12))

# Date vectors
dates_fc  <- seq(as.Date("2019-01-01"), by = "month", length.out = 120)  # Jan 2019-Dec 2028
train_df5 <- data.frame(
  date  = seq(as.Date("2008-01-01"), by = "month", length.out = length(dengue_base_ts)),
  cases = as.numeric(dengue_base_ts)
)

# Covariate projections (shared by TSLM and SARIMAX)
# Rainfall: repeat average seasonal cycle from 2016-2018
rainfall_cycle <- tapply(
  as.numeric(window(rainfall_ts, start = c(2016,1), end = c(2018,12))),
  cycle(window(rainfall_ts,      start = c(2016,1), end = c(2018,12))),
  mean)
rainfall_proj <- rep(rainfall_cycle, length.out = 120)

# Health exp: linear trend extrapolated from 2016-2018
health_2016_2018 <- as.numeric(window(health_ts, start = c(2016,1), end = c(2018,12)))
health_trend     <- coef(lm(health_2016_2018 ~ seq_along(health_2016_2018)))
health_proj      <- health_trend[1] + health_trend[2] * (length(health_2016_2018) + 1:120)


# STL
stl_base <- stl(dengue_base_ts, s.window = "periodic", robust = TRUE)
stl_fc10 <- forecast(stl_base, h = 120)

stl10_df <- data.frame(
  date    = dates_fc,
  mean    = pmax(as.numeric(stl_fc10$mean),      0),
  lower80 = pmax(as.numeric(stl_fc10$lower[,1]), 0),
  upper80 = pmax(as.numeric(stl_fc10$upper[,1]), 0),
  lower95 = pmax(as.numeric(stl_fc10$lower[,2]), 0),
  upper95 = pmax(as.numeric(stl_fc10$upper[,2]), 0)
)

ggplot() +
  geom_line(data = train_df5, aes(x = date, y = cases),
            color = "black", linewidth = 0.8) +
  geom_ribbon(data = stl10_df, aes(x = date, ymin = lower95, ymax = upper95),
              alpha = 0.10, fill = "purple") +
  geom_ribbon(data = stl10_df, aes(x = date, ymin = lower80, ymax = upper80),
              alpha = 0.20, fill = "purple") +
  geom_line(data = stl10_df, aes(x = date, y = mean),
            color = "purple", linewidth = 1) +
  geom_vline(xintercept = as.Date("2019-01-01"),
             linetype = "dashed", color = "gray40") +
  scale_y_continuous(labels = scales::number) +
  labs(title = "STL: 10-Year Forecast (2019-2028)",
       subtitle = "Shaded bands = 80% and 95% prediction intervals",
       y = "Monthly Dengue Cases", x = NULL) +
  theme_minimal()

cat("STL 10yr forecast range:",
    round(min(stl10_df$mean)), "to", round(max(stl10_df$mean)), "\n")  # 25623 - 35539


# TSLM
lm_base_data <- data.frame(
  cases      = as.numeric(dengue_base_ts),
  rainfall   = as.numeric(rainfall_base_ts),
  health_exp = as.numeric(health_base_ts)
)
lm_base_ts  <- ts(lm_base_data, start = c(2008, 1), frequency = 12)
lm_base_fit <- tslm(cases ~ trend + season + rainfall + health_exp,
                    data = lm_base_ts)
summary(lm_base_fit)

lm_fc10 <- forecast(lm_base_fit,
                    newdata = data.frame(rainfall   = rainfall_proj,
                                         health_exp = health_proj))

tslm10_df <- data.frame(
  date    = dates_fc,
  mean    = pmax(as.numeric(lm_fc10$mean),      0),
  lower80 = pmax(as.numeric(lm_fc10$lower[,1]), 0),
  upper80 = pmax(as.numeric(lm_fc10$upper[,1]), 0),
  lower95 = pmax(as.numeric(lm_fc10$lower[,2]), 0),
  upper95 = pmax(as.numeric(lm_fc10$upper[,2]), 0)
)

ggplot() +
  geom_line(data = train_df5, aes(x = date, y = cases),
            color = "black", linewidth = 0.8) +
  geom_ribbon(data = tslm10_df, aes(x = date, ymin = lower95, ymax = upper95),
              alpha = 0.10, fill = "darkorange") +
  geom_ribbon(data = tslm10_df, aes(x = date, ymin = lower80, ymax = upper80),
              alpha = 0.20, fill = "darkorange") +
  geom_line(data = tslm10_df, aes(x = date, y = mean),
            color = "darkorange", linewidth = 1) +
  geom_vline(xintercept = as.Date("2019-01-01"),
             linetype = "dashed", color = "gray40") +
  scale_y_continuous(labels = scales::number) +
  labs(title = "TSLM: 10-Year Forecast (2019-2028)",
       subtitle = "Projected covariates: seasonal rainfall avg + linear health exp trend",
       y = "Monthly Dengue Cases", x = NULL) +
  theme_minimal()

cat("TSLM 10yr forecast range:",
    round(min(tslm10_df$mean)), "to", round(max(tslm10_df$mean)), "\n")


# SARIMAX (Rainfall)
xreg_base_rain <- cbind(rainfall = as.numeric(rainfall_base_ts))
xreg_proj_rain <- cbind(rainfall = rainfall_proj)

# Refit best SARIMAX rain model (Candidate C: ARIMA(2,1,2)(1,1,1)[12])
fit_sarimax_base <- Arima(dengue_base_ts,
                          order    = c(2, 1, 2),
                          seasonal = c(1, 1, 1),
                          xreg     = xreg_base_rain)
summary(fit_sarimax_base)
checkresiduals(fit_sarimax_base)

fc_sarimax10 <- forecast(fit_sarimax_base, xreg = xreg_proj_rain, h = 120)

sarimax10_df <- data.frame(
  date    = dates_fc,
  mean    = pmax(as.numeric(fc_sarimax10$mean),      0),
  lower80 = pmax(as.numeric(fc_sarimax10$lower[,1]), 0),
  upper80 = pmax(as.numeric(fc_sarimax10$upper[,1]), 0),
  lower95 = pmax(as.numeric(fc_sarimax10$lower[,2]), 0),
  upper95 = pmax(as.numeric(fc_sarimax10$upper[,2]), 0)
)

ggplot() +
  geom_line(data = train_df5, aes(x = date, y = cases),
            color = "black", linewidth = 0.8) +
  geom_ribbon(data = sarimax10_df, aes(x = date, ymin = lower95, ymax = upper95),
              alpha = 0.10, fill = "steelblue") +
  geom_ribbon(data = sarimax10_df, aes(x = date, ymin = lower80, ymax = upper80),
              alpha = 0.20, fill = "steelblue") +
  geom_line(data = sarimax10_df, aes(x = date, y = mean),
            color = "steelblue", linewidth = 1) +
  geom_vline(xintercept = as.Date("2019-01-01"),
             linetype = "dashed", color = "gray40") +
  scale_y_continuous(labels = scales::number) +
  labs(title = "SARIMAX (+ Rainfall): 10-Year Forecast (2019-2028)",
       subtitle = "Projected rainfall: 2016-2018 seasonal average cycle",
       y = "Monthly Dengue Cases", x = NULL) +
  theme_minimal()

cat("SARIMAX 10yr forecast range:",
    round(min(sarimax10_df$mean)), "to", round(max(sarimax10_df$mean)), "\n")


# Combined
ggplot() +
  geom_line(data = train_df5,
            aes(x = date, y = cases, color = "Historical"),
            linewidth = 0.9) +
  geom_ribbon(data = stl10_df,
              aes(x = date, ymin = lower80, ymax = upper80),
              alpha = 0.12, fill = "purple") +
  geom_line(data = stl10_df,
            aes(x = date, y = mean, color = "STL"), linewidth = 1) +
  geom_ribbon(data = tslm10_df,
              aes(x = date, ymin = lower80, ymax = upper80),
              alpha = 0.12, fill = "darkorange") +
  geom_line(data = tslm10_df,
            aes(x = date, y = mean, color = "TSLM"), linewidth = 1) +
  geom_ribbon(data = sarimax10_df,
              aes(x = date, ymin = lower80, ymax = upper80),
              alpha = 0.12, fill = "steelblue") +
  geom_line(data = sarimax10_df,
            aes(x = date, y = mean, color = "SARIMAX (Rain)"), linewidth = 1) +
  geom_vline(xintercept = as.Date("2019-01-01"),
             linetype = "dashed", color = "gray40") +
  annotate("text", x = as.Date("2019-03-01"), y = Inf,
           label = "Forecast →", vjust = 2, hjust = 0,
           size = 3.5, color = "gray40") +
  scale_color_manual(values = c(
    "Historical"     = "black",
    "STL"            = "purple",
    "TSLM"           = "darkorange",
    "SARIMAX (Rain)" = "steelblue"
  )) +
  scale_y_continuous(labels = scales::number) +
  labs(title = "10-Year Dengue Forecast Comparison (2019-2028)",
       subtitle = "Top models by 2018 RMSE - 80% intervals shown",
       y = "Monthly Dengue Cases", x = NULL, color = "Model") +
  theme_minimal() +
  theme(legend.position = "bottom")


# Summary
fc_summary <- data.frame(
  Month           = format(dates_fc, "%Y-%m"),
  STL             = round(stl10_df$mean),
  STL_Lower80     = round(stl10_df$lower80),
  STL_Upper80     = round(stl10_df$upper80),
  TSLM            = round(tslm10_df$mean),
  TSLM_Lower80    = round(tslm10_df$lower80),
  TSLM_Upper80    = round(tslm10_df$upper80),
  SARIMAX_Rain    = round(sarimax10_df$mean),
  SX_Lower80      = round(sarimax10_df$lower80),
  SX_Upper80      = round(sarimax10_df$upper80)
)

fc_summary$Year <- substr(fc_summary$Month, 1, 4)

annual_fc <- fc_summary %>%
  group_by(Year) %>%
  summarise(
    STL_Annual          = sum(STL),
    TSLM_Annual         = sum(TSLM),
    SARIMAX_Rain_Annual = sum(SARIMAX_Rain)
  )

print(annual_fc)
View(fc_summary)
