# Forecasting Transboundary Haze in Singapore

A group project on forecasting hourly PM2.5 in Singapore's West region one hour (t+1) and six hours (t+6) ahead during the August–October 2019 haze episode, using regional air quality, wind and satellite fire data from Sumatra. Our group compared five models, with each member allocated one model to build. This repository contains my work on the VARX model.

Tools: R (vars, tseries).

## Dataset
Four datasets were used (excluded from this repository due to file size):
* [Historical 1hr PM2.5](https://data.gov.sg/datasets/d_6c0d5fc34838b12472475fdb73c0af29/view) (data.gov.sg)
* [Historical Wind Direction across Singapore 2019](https://data.gov.sg/datasets/d_8cf41a4413991a19ce9bcb4d6f5aa121/view) (data.gov.sg)
* [Historical Wind Speed across Singapore 2019](https://data.gov.sg/datasets/d_e35b3c9f4f191e4735767972f7c7b3cb/view) (data.gov.sg)
* NASA FIRMS archive (MODIS Collection 6.1). The dataset can be recreated via the [FIRMS Archive Download Tool](https://firms.modaps.eosdis.nasa.gov/download/)

The training window was 1 August to 20 October 2019 (1,944 hourly observations), and the test window was 21–31 October 2019.

## My Role & Contributions
* Built and evaluated the VARX pipeline, which includes stationarity testing, lag-order selection, Granger causality tests, orthogonalised impulse response functions, and out-of-sample forecasting.
* Authored the model comparison, limitations, and conclusion sections of the group report.
* The other models (Elastic Net, Random Forest, SVM and SAR) were built by my teammates, and their results are included only for comparison.

## Methodology

### 1. Data Cleaning & Feature Engineering (Standardised across models)
* Retained fire detections within Sumatra with at least 30% confidence and aggregated them by day. Days with no fires detected were set to 0.
* Decomposed wind speed and direction into east–west and north–south components, and built a smoke-transport interaction term (northward wind × Sumatran fire power).

### 2. VARX Model
* Modelled the five regional PM2.5 series together, with lagged regional PM2.5 as endogenous variables and wind components, fire power and smoke transport as exogenous variables.
* Verified stationarity using Augmented Dickey-Fuller (ADF) tests, and selected the lag order by AIC.
* Tested spatial dependence using Granger causality tests, and traced how a shock in one region spreads using orthogonalised impulse response functions (Cholesky decomposition, 24-hour window, bootstrapped confidence intervals).
* Evaluated on the 21–31 October test window with mean absolute error (MAE), at t+1 and t+6 hours, for the West region.

## Results

(To be continued)
