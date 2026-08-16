# Dengue Incidence Forecasting in the Philippines

Time series forecasting of monthly dengue cases in the Philippines (2008-2020), using rainfall and health expenditure as exogenous predictors, then projecting a 10-year forecast (2019-2028).

## Overview

This project explores the relationship between dengue incidence, rainfall, and health expenditure (% of GDP) in the Philippines. Data from three separate dengue sources (2008-2015 regional case-rate data, 2016-2020 case-level DOH data) is cleaned, reconciled to national monthly totals, and merged with rainfall and health expenditure series. Six models are trained on 2008-2017 data, tested against actual 2018 figures, and the three best performers are used to generate a 10-year forecast (2019-2028). 2019 and 2020 were excluded from training/testing since they reflect a dengue epidemic and the COVID-19 case drop, respectively, both of which are outliers that would distort model fit.

## Models Evaluated

| Model | Test RMSE (2018) |
|---|---|
| **TSLM** (Time Series Linear Model, + rainfall + health exp.) | **10,651.72** |
| SARIMAX (rainfall only) — ARIMA(2,1,2)(1,1,1)[12] | 11,929.75 |
| SARIMAX (rainfall + health exp.) — ARIMA(2,1,2)(1,1,1)[12] | 12,159.99 |
| STL Decomposition | 12,766.62 |
| ARIMA(1,1,1) (no seasonal differencing) | 13,520.82 |
| Holt-Winters | 13,841.08 |
| State Space / Kalman Filter (local level + seasonal) | 15,276.60 |

TSLM had the lowest test RMSE, with both SARIMAX variants close behind. For each SARIMAX configuration, three candidate orders were compared by AIC before selecting the best (ARIMA(2,1,2)(1,1,1)[12] won in both cases), and cross-checked against `auto.arima`.

**STL, TSLM, and SARIMAX (rainfall)**, the three top performers by test RMSE, were carried forward to produce the final 10-year forecast.

![alt text](https://github.com/pcalliv/dengue-timeseries-forecasting/blob/main/10-year-forecasts.png?raw=true "10-Year Forecasts")

## Data Sources

- Dengue cases (2008-2015, regional rates): [Kaggle - Dengue Cases in the Philippines](https://www.kaggle.com/datasets/vincentgupo/dengue-cases-in-the-philippines)
- Dengue cases (2016-2020, case-level DOH data): [Kaggle - Dengue Cases in the Philippines](https://www.kaggle.com/datasets/grosvenpaul/dengue-cases-in-the-philippines)
- Rainfall: [HDX - Philippines Subnational Rainfall](https://data.humdata.org/dataset/phl-rainfall-subnational)
- Health Expenditure (Current Health Expenditure, % of GDP): [World Bank - Philippines](https://data.worldbank.org/country/philippines)
- Regional population shares and national population figures: Philippine Statistics Authority (2010, 2015 census)

## Tech Stack

- **Language:** R
- **Time series:** `fpp2`, `seasonal`, `astsa`, `KFAS`, `tseries`
- **Data wrangling:** `dplyr`, `tidyr`, `zoo`, `utils`
- **Visualization:** `ggplot2`, `ggfortify`

## Repository Structure

```
dengue-timeseries-forecasting/
├── data/                             # source CSVs (see Data Sources above)
├── 10-year-forecasts.png             # combined forecast plot of all three top models
├── LICENSE
├── dengue_timeseries_forecasting.R   # full pipeline: cleaning, modeling, forecasting
└── README.md
```

> **Note:** the script currently has hardcoded local file paths (`C:/Users/...`) for the four source CSVs. Update the `read.csv()` calls near the top of the script to point to your own local copies before running.

## How to Run

1. Clone the repo
2. Install required packages:
   ```r
   install.packages(c("fpp2", "seasonal", "astsa", "KFAS", "tseries",
                       "dplyr", "tidyr", "zoo", "ggplot2", "ggfortify"))
   ```
3. Download the four source CSVs linked above and update the file paths in the "IMPORT DATA" section at the top of the script
4. Run the script top to bottom in RStudio

## What I Learned / Challenges

- The two dengue data sources (2008-2015 and 2016-2020) used completely different formats as one gave regional case *rates* per 100,000 population, and the other gave raw case *counts*. Combining them into a single consistent national monthly series required converting the rate-based data to counts using PSA population and regional population-share figures, since concatenating them directly would have created a discontinuity.
- Seasonal differencing in the SARIMAX models was necessary to capture the seasonality of dengue cases. An initial test without seasonal differencing produced forecasts that were nearly flat lines, failing to reflect the strong seasonal fluctuations visible in the actual data.
- Comparing six models fairly required consistent train/test splits and explicitly excluding the 2019 epidemic and 2020 pandemic-affected years, since including either made every model's test RMSE look artificially worse for reasons unrelated to actual model quality. Including the 2019 epidemic inflated the numbers forecasted, and using the year 2020 as test data is similarly problematic as there was a significant drop in cases due to the pandemic, making it a bad year to test models.
- For the 10-year forecast, rainfall was projected forward using the 2016-2018 seasonal average cycle (since rainfall is cyclical, not trending), while health expenditure was extrapolated using a simple linear trend from the same period. These two different projection strategies were chosen to match how each variable actually behaves.

## Status

Completed as part of graduate coursework. Full model comparison, diagnostics (ACF/PACF, residual checks), and the 10-year forecast are in the script; a written report with full interpretation is available separately.

## License

MIT
