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

### Diagnostics
* All five regional series were stationary in levels (ADF p < 0.01), so no differencing was needed. AIC selected a lag order of 3.
* Granger causality tests were significant across all five regions (p < 0.001). This shows strong interdependence between regions, which is expected given Singapore's small size.
* Impulse responses showed that a shock in the South peaked in the other regions about 2 hours later, whereas a shock in the West produced smaller spillovers that peaked about 4 hours after the shock.

![VARX impulse responses to South shock](images/VARX_South_IRF.png)
*[Response of each region's PM2.5 to a shock in the South over a 24-hour horizon.]*

![VARX impulse responses to West shock](images/VARX_West_IRF.png)
*[Response of each region's PM2.5 to a shock in the West over a 24-hour horizon.]*

### Forecast accuracy (West region, test MAE in µg/m³)

| Model | t+1 hr | t+6 hr |
|---|---|---|
| SAR | 4.35 | 7.29 |
| **VARX** | **4.45** | **6.86** |
| SVM (linear) | 4.51 | 6.85 |
| Elastic Net | 5.44 | 7.38 |
| Random Forest | 5.44 | 8.53 |
| Persistence (reference) | 4.56 | 7.70 |

![VARX forecasts vs actual West PM2.5](images/VARX_Actual_Predicted_West.png)
*[VARX(3) forecasts against observed West-region PM2.5, 21–31 October 2019. The forecasts are smoother than the observed readings and lag sudden spikes.]*

At t+1, SAR achieved the lowest MAE, with VARX and linear SVM closely behind. At t+6, VARX and linear SVM were effectively tied. Overall, spatial and regularised linear models performed better. While the VARX model could capture the broader trajectory, it underpredicted extreme peaks and overpredicted clean-air periods. For t+6 hr predictions, the VARX model reacted to abrupt spikes only after they appeared in recent observations.

## Reflection
* The VARX model's improvement compared to the persistence benchmark is modest at t+1 but becomes much larger at t+6.
* Aggregating fire detections to daily totals assigns full-day fire activity to earlier hours of the same day, which introduces look-ahead bias. Satellite detection timestamps could be incorporated to eliminate this bias.
* The t+6 forecasts rely on observed wind rather than forecasted wind. An operational system would depend on weather forecasts, which would likely increase the forecast error.
* The evaluation was restricted to a single 11-day window from the 2019 haze episode. Testing on other episodes (e.g., 2015, 2026) would better establish the generalisability of our results.
* The models minimise symmetric MAE, which penalises missed hazardous spikes and false alarms equally. An asymmetric loss function or prediction intervals would better align with public health advisory thresholds.

## Files
* [Code (R script)](haze_forecasting_varx.R)
