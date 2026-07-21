# Australian Retail Turnover Forecasting

## Project Overview

This project analyses and forecasts monthly Australian retail turnover using time-series modelling in R.

I completed this project as part of the Time Series Analysis course during the third semester of the Master of Analytics program at RMIT University.

## Dataset

The dataset contains 519 monthly observations covering the period from April 1982 to June 2025.

The data was obtained from the Australian Bureau of Statistics.

## Tools and Technologies Used

- R
- RStudio
- Time-series analysis
- SARIMA modelling
- Forecasting
- Statistical diagnostics
- Data visualisation

## Project Workflow

1. Data exploration and time-series visualisation
2. Box-Cox transformation
3. Seasonal and non-seasonal differencing
4. SARIMA model identification
5. Model estimation and comparison
6. Residual diagnostic testing
7. Intervention analysis
8. Forecast generation

## Model Evaluation

The competing models were evaluated using:

- Akaike Information Criterion (AIC)
- Corrected Akaike Information Criterion (AICc)
- Bayesian Information Criterion (BIC)
- Likelihood-ratio tests
- Residual diagnostics

## Final Model

The selected model was a SARIMA(2,1,1)(2,1,2)[12] model estimated using maximum likelihood.

## Additional Considerations

The analysis accounted for major disruptions affecting Australian retail turnover, including:

- The introduction of the Goods and Services Tax in 2000
- COVID-19 disruptions during 2020 and 2021

## Key Output

The final model was used to produce forecasts for the following ten months.

## Repository Files

- `retail_turnover_forecasting.R` – R script containing the analysis
- `retail_turnover_forecasting.Rmd` – R Markdown source file, if included
- `retail_turnover_forecasting.html` – rendered project report, if included
- `retail_turnover_data.csv` – dataset used in the analysis, if included
