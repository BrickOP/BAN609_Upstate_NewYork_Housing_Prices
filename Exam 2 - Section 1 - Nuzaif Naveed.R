# Clear the environment #
rm(list = ls())

library(oosanalysis)
library("dplyr")
library("ggplot2")
library(lmtest)
library("sandwich")
library('tseries')
library("tidyverse")
library("purrr")
library(urca)
library(fUnitRoots)
library("forecast")

# Set WD #

setwd("D:/MS Data Analytics/Fall 2024/BAN 609/Data")

# Importing & formatting the Data #

HPI <- read.csv("HPI.Fall24.csv")
Macro <- read.csv("Macro.Fall24.csv")

# Subsetting the data #

HPI_CA <- HPI[HPI$cbsa == 23420,]

# Creating year & quarter variables in Macro #

Macro$DATE <- as.Date(Macro$DATE, format="%m/%d/%Y")
Macro$yr <- year(Macro$DATE)
Macro$month <- month(Macro$DATE)
Macro$qtr <- (Macro$month - 1) %/% 3 + 1

# Merging the DataSets #

data <- merge(HPI_CA, Macro, by=c("yr","qtr"))

# Test for Stationarity #

variables <- c("index_nsa","UNRATE","CPI","RGDPPC","MORTGAGE30US","BAA","M2S","T10Y3M","NASDAQ")

results_C <- list()

for (i in variables) {
  ts_data <- ts(data[[i]])
  result <- adfTest(ts_data, type = "c")
  results_C[[i]] <- result@test[["p.value"]][[1]]
}

ADFT <- do.call(rbind,results_C)

# Results from ADF Test

# > ADFT
# [,1]
# index_nsa    0.9568756 = We fail to reject the null hypothesis of a unit root (nonstationarity)
# UNRATE       0.0801455 = We reject the null hypothesis of nonstationarity at the 10% level. We find evidence of stationarity. 
# CPI          0.9900000 = We fail to reject the null hypothesis of a unit root (nonstationarity)
# RGDPPC       0.9607195 = We fail to reject the null hypothesis of a unit root (nonstationarity)
# MORTGAGE30US 0.2026731 = We fail to reject the null hypothesis of a unit root (nonstationarity)
# BAA          0.2246189 = We fail to reject the null hypothesis of a unit root (nonstationarity)
# M2S          0.9900000 = We fail to reject the null hypothesis of a unit root (nonstationarity)
# T10Y3M       0.1267494 = We fail to reject the null hypothesis of a unit root (nonstationarity)
# NASDAQ       0.9900000 = We fail to reject the null hypothesis of a unit root (nonstationarity)

# Making the non-stationarity variables into stationarity variables #

data <- data %>%
  mutate(
    index_nsa_gr = ((index_nsa / dplyr::lag(index_nsa) -1) * 100),
    IGR = ((CPI / dplyr::lag(CPI) -1) * 100),
    RGDPPCGR = ((RGDPPC / dplyr::lag(RGDPPC) -1) * 100),
    MGR = ((MORTGAGE30US / dplyr::lag(MORTGAGE30US) -1) * 100),
    BAAGR = ((BAA / dplyr::lag(BAA) -1) * 100),
    M2SGR = ((M2S / dplyr::lag(M2S) -1) * 100),
    T10Y3MGR = ((T10Y3M / dplyr::lag(T10Y3M) -1) * 100),
    NASDAQGR = ((NASDAQ / dplyr::lag(NASDAQ) -1) * 100)
  ) %>%
  na.omit(index_nsa_gr, IGR, RGDPPCGR, MGR, BAAGR, M2SGR, T10Y3MGR, NASDAQGR)

# Test for Stationarity again after creating differenced variables #

variables <- c("index_nsa_gr","IGR","RGDPPCGR","MGR","BAAGR","M2SGR","T10Y3MGR","NASDAQGR")

results_C <- list()

for (i in variables) {
  ts_data <- ts(data[[i]])
  result <- adfTest(ts_data, type = "c")
  results_C[[i]] <- result@test[["p.value"]][[1]]
}

ADFT <- do.call(rbind,results_C)

# Results from ADF Test on growth rates

# [,1]
# index_nsa_gr 0.03139978 = We reject the null hypothesis of nonstationarity at the 5% level. We find evidence of stationarity. 
# IGR          0.01000000 = We reject the null hypothesis of nonstationarity at the 1% level. We find evidence of stationarity. 
# RGDPPCGR     0.01000000 = We reject the null hypothesis of nonstationarity at the 1% level. We find evidence of stationarity. 
# MGR          0.01000000 = We reject the null hypothesis of nonstationarity at the 1% level. We find evidence of stationarity. 
# BAAGR        0.01000000 = We reject the null hypothesis of nonstationarity at the 1% level. We find evidence of stationarity. 
# M2SGR        0.01000000 = We reject the null hypothesis of nonstationarity at the 1% level. We find evidence of stationarity. 
# T10Y3MGR     0.01000000 = We reject the null hypothesis of nonstationarity at the 1% level. We find evidence of stationarity. 
# NASDAQGR     0.01000000 = We reject the null hypothesis of nonstationarity at the 1% level. We find evidence of stationarity. 

# Estimating ARDL model (2,2) with Housing Price Return and Inflation (growth rate in CPI).

data$lag1_HPR <- dplyr::lag(data$index_nsa_gr, n = 1L)
data$lag2_HPR <- dplyr::lag(data$index_nsa_gr, n = 2L)
data$lag1_IGR <- dplyr::lag(data$IGR, n = 1L)
data$lag2_IGR <- dplyr::lag(data$IGR, n = 2L)

data <- na.omit(data)

regression1 <- lm(index_nsa_gr ~ lag1_HPR + lag2_HPR + lag1_IGR + lag2_IGR, data = data)

# Checking for heteroskedasticity

bptest(regression1)

# studentized Breusch-Pagan test
# 
# data:  regression1
# BP = 8.9213, df = 4, p-value = 0.0631

# We reject the null hypothesis of homoskedasticity at the 10% level and find evidence of heteroskedasticity.
# We will do the white test to confirm

#Obtain squared residuals

data$residuals_sq <- residuals(regression1)^2

# Create the White test regression

white_model <- lm(residuals_sq ~ lag1_HPR + lag2_HPR + lag1_IGR + lag2_IGR +
                    I(lag1_HPR^2) + I(lag2_HPR^2) + I(lag1_IGR^2) + I(lag2_IGR^2) + 
                    I(lag1_HPR*lag2_HPR) + I(lag1_HPR*lag1_IGR) + I(lag1_HPR*lag2_IGR) +
                    I(lag2_HPR*lag1_IGR) + I(lag2_HPR*lag2_IGR) + 
                    I(lag1_IGR*lag2_IGR), data = data)

# Perform the F-test for significance
wtest <- lrtest(regression1, white_model)
print(wtest)

# Likelihood ratio test
# 
# Model 1: index_nsa_gr ~ lag1_HPR + lag2_HPR + lag1_IGR + lag2_IGR
# Model 2: residuals_sq ~ lag1_HPR + lag2_HPR + lag1_IGR + lag2_IGR + I(lag1_HPR^2) + 
#   I(lag2_HPR^2) + I(lag1_IGR^2) + I(lag2_IGR^2) + I(lag1_HPR * 
#                                                       lag2_HPR) + I(lag1_HPR * lag1_IGR) + I(lag1_HPR * lag2_IGR) + 
#   I(lag2_HPR * lag1_IGR) + I(lag2_HPR * lag2_IGR) + I(lag1_IGR * 
#                                                         lag2_IGR)
# #Df  LogLik Df  Chisq Pr(>Chisq)    
# 1   6 -282.63                         
# 2  16 -435.40 10 305.54  < 2.2e-16 ***
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# We reject the null hypothesis at 1% level of homoskedasticity and find evidence of heteroskedasticity. 

# Adjusting for heteroskedasticity, as such we utilized heteroskedastically corrected standard errors. 

coeftest(regression1, vcov. = vcovHC(regression1, type = "HC1"))

# t test of coefficients:
#   
#   Estimate Std. Error t value  Pr(>|t|)    
# (Intercept)  0.867237   0.283415  3.0600  0.002701 ** 
#   lag1_HPR     0.394745   0.087784  4.4968 1.537e-05 ***
#   lag2_HPR     0.417728   0.079742  5.2385 6.530e-07 ***
#   lag1_IGR    -0.184687   0.292304 -0.6318  0.528633    
# lag2_IGR    -0.850774   0.334666 -2.5422  0.012219 *  
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# lag1_HPR: After accounting for heteroskedasticity, we reject the null hypothesis at 1% level.
# We find statistical significance of this variable after utilizing heteroskedastically corrected standard errors.
# lag2_HPR: After accounting for heteroskedasticity, we reject the null hypothesis at 1% level.
# We find statistical significance of this variable after utilizing heteroskedastically corrected standard errors.
# lag1_IGR: After accounting for heteroskedasticity, we fail to reject the null hypothesis even after utilizing 
# heteroskedastically corrected standard errors.
# lag2_IGR: After accounting for heteroskedasticity, we reject the null hypothesis at 5% level.
# We find statistical significance of this variable after utilizing heteroskedastically corrected standard errors.


summary(regression1)

# Call:
#   lm(formula = index_nsa_gr ~ lag1_HPR + lag2_HPR + lag1_IGR + 
#        lag2_IGR, data = data)
# 
# Residuals:
#   Min      1Q  Median      3Q     Max 
# -6.7777 -1.3401 -0.0035  1.0575  5.6862 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  0.86724    0.31830   2.725  0.00735 ** 
#   lag1_HPR     0.39475    0.08114   4.865 3.32e-06 ***
#   lag2_HPR     0.41773    0.08234   5.073 1.36e-06 ***
#   lag1_IGR    -0.18469    0.37041  -0.499  0.61892    
# lag2_IGR    -0.85077    0.36931  -2.304  0.02286 *  
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 2.099 on 127 degrees of freedom
# Multiple R-squared:  0.5519,	Adjusted R-squared:  0.5378 
# F-statistic: 39.11 on 4 and 127 DF,  p-value: < 2.2e-16

# # Comparing results with OLS standard errors

# lag1_HPR = We reject the null hypothesis at 1% level. After accounting for heteroskedasticity the results are similar.
# lag2_HPR = We reject the null hypothesis at 1% level. After accounting for heteroskedasticity the results are similar.
# lag1_IGR = We fail to reject the null. Even after we corrected the standard errors, the results did not change significantly.
# lag2_IGR =  We reject the null hypothesis at 1% level. After accounting for heteroskedasticity the results are similar.

# Test for Serial Correlation 

bgtest(regression1, order = 2)

# Breusch-Godfrey test for serial correlation of order up to 2
# 
# data:  regression1
# LM test = 5.7322, df = 2, p-value = 0.05692

# We reject the null hypothesis at 10% level of No Serial Correlation, in favor of serial correlation.

# Newey West SE 

coeftest(regression1, vcov = NeweyWest(regression1))

# t test of coefficients:
#   
#   Estimate Std. Error t value  Pr(>|t|)    
# (Intercept)  0.867237   0.233232  3.7183 0.0002996 ***
#   lag1_HPR     0.394745   0.096061  4.1093 7.067e-05 ***
#   lag2_HPR     0.417728   0.079016  5.2866 5.268e-07 ***
#   lag1_IGR    -0.184687   0.253332 -0.7290 0.4673250    
# lag2_IGR    -0.850774   0.291654 -2.9171 0.0041795 ** 
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

summary(regression1)
# 
# Call:
#   lm(formula = index_nsa_gr ~ lag1_HPR + lag2_HPR + lag1_IGR + 
#        lag2_IGR, data = data)
# 
# Residuals:
#   Min      1Q  Median      3Q     Max 
# -6.7777 -1.3401 -0.0035  1.0575  5.6862 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)  0.86724    0.31830   2.725  0.00735 ** 
#   lag1_HPR     0.39475    0.08114   4.865 3.32e-06 ***
#   lag2_HPR     0.41773    0.08234   5.073 1.36e-06 ***
#   lag1_IGR    -0.18469    0.37041  -0.499  0.61892    
# lag2_IGR    -0.85077    0.36931  -2.304  0.02286 *  
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 2.099 on 127 degrees of freedom
# Multiple R-squared:  0.5519,	Adjusted R-squared:  0.5378 
# F-statistic: 39.11 on 4 and 127 DF,  p-value: < 2.2e-16

# Comparing results after using Newey West standard errors which accounts for heteroskedasticity and serial correlation.

# lag1_HPR = We reject the null hypothesis at 1% level after accounting for heteroskedasticity and serial correlation similiar to the OLS standard errors.
# lag2_HPR = We reject the null hypothesis at 1% level after accounting for heteroskedasticity and serial correlation similiar to the OLS standard errors.
# lag1_IGR = We fail to reject the null hypothesis even after accounting for heteroskedasticity and serial correlation similiar to the OLS standard errors.
# lag2_IGR = We reject the null hypothesis at 1% level after accounting for heteroskedasticity and serial correlation similiar to the OLS standard errors.

# Estimating & Determining the best forecasting models 

acf(data$index_nsa_gr)
pacf(data$index_nsa_gr)

# Looks like 2nd lag is good as per the pacf yt = gamma0 + gamma1yt-2

model1 <- lm(index_nsa_gr ~ dplyr::lag(index_nsa_gr, n = 2L), data = data)
model2 <- lm(index_nsa_gr ~ dplyr::lag(index_nsa_gr, n = 2L) + dplyr::lag(index_nsa_gr, n = 3L), data = data)
model3 <- lm(index_nsa_gr ~ dplyr::lag(index_nsa_gr, n = 2L) + dplyr::lag(index_nsa_gr, n = 3L) + dplyr::lag(index_nsa_gr, n = 4L), data = data)
model4 <- lm(index_nsa_gr ~ dplyr::lag(index_nsa_gr, n = 2L) + dplyr::lag(index_nsa_gr, n = 3L) + dplyr::lag(index_nsa_gr, n = 4L) + dplyr::lag(index_nsa_gr, n = 5L), data = data)
model5 <- lm(index_nsa_gr ~ dplyr::lag(index_nsa_gr, n = 2L) + dplyr::lag(index_nsa_gr, n = 3L) + dplyr::lag(index_nsa_gr, n = 4L) + dplyr::lag(index_nsa_gr, n = 5L) + dplyr::lag(index_nsa_gr, n = 6L), data = data)

models <- list(model1, model2, model3, model4, model5)
aic_values <- sapply(models, AIC)
bic_values <- sapply(models, BIC)

# > aic_values
# [1] 594.2686 588.0185
# > bic_values
# [1] 602.8712 599.4578


# First we estimated 2 models, in our first baseline model we used 2 lags and in the 2nd model we used 2 & 3 lags.
# we found with both AIC and BIC model 2 was doing better,we had smallar values. 

# > aic_values
# [1] 594.2686 588.0185 584.3618
# > bic_values
# [1] 602.8712 599.4578 598.6219

# after estimating a 3rd model with 2 3 & 4 lags, we found with AIC & BIC that Model 3 was doing better.
# But in BIC we found that model 2 and model 3 had values close to each other. So I decided to add another model. 

# > aic_values
# [1] 594.2686 588.0185 584.3618 582.0508
# > bic_values
# [1] 602.8712 599.4578 598.6219 599.1159

# After estimating model 4 with 2,3,4,5 lag, as per AIC model 4 was found better, but as per BIC Model 3 does better.
# We decided to estimate another one. 

# > aic_values
# [1] 594.2686 588.0185 584.3618 582.0508 567.8877
# > bic_values
# [1] 602.8712 599.4578 598.6219 599.1159 587.7417

# After estimating the model 5 with 2,3,4,5,6 lags, we found with AIC & BIC, model 5 performs significantly better than the other ones.

# After checking with AIC and BIC values where the values went significantly down after adding the 6th lag
# and after looking at the data, we will go with AR(5) model

# Out of sample forecasting

data$lag2_HPR <- dplyr::lag(data$index_nsa_gr, n = 2L)
data$lag3_HPR <- dplyr::lag(data$index_nsa_gr, n = 3L)
data$lag4_HPR <- dplyr::lag(data$index_nsa_gr, n = 4L)
data$lag5_HPR <- dplyr::lag(data$index_nsa_gr, n = 5L)
data$lag6_HPR <- dplyr::lag(data$index_nsa_gr, n = 6L)

data <- na.omit(data)

init_train_size <- floor(0.50 * nrow(data))

model0 <- function(data) lm(index_nsa_gr ~ 1, data = data) 
model1 <- function(data) lm(index_nsa_gr ~ lag2_HPR + lag3_HPR + lag4_HPR + lag5_HPR + lag6_HPR, data = data)
model2 <- function(data) lm(index_nsa_gr ~ lag2_HPR + lag3_HPR + lag4_HPR + lag5_HPR + lag6_HPR + lag2_IGR , data = data)
model3 <- function(data) lm(index_nsa_gr ~ lag2_HPR + lag3_HPR + lag4_HPR + lag5_HPR + lag6_HPR + lag2_IGR + UNRATE + RGDPPCGR , data = data)
model4 <- function(data) lm(index_nsa_gr ~ lag2_HPR + lag3_HPR + lag4_HPR + lag5_HPR + lag6_HPR + lag2_IGR + UNRATE + RGDPPCGR + MGR , data = data)

colnames(data)
mean_model_Forecast   <- recursive_forecasts(model0, data, init_train_size, "rolling")
AR5_model_Forecast  <- recursive_forecasts(model1, data, init_train_size, "rolling")
ARDL5_model_Forecast  <- recursive_forecasts(model2, data, init_train_size, "rolling")
ARDL51_model_Forecast  <- recursive_forecasts(model3, data, init_train_size, "rolling")
ARDL52_model_Forecast  <- recursive_forecasts(model4, data, init_train_size, "rolling")


Results1               <- clarkwest(model0,model1,data,init_train_size,window = "rolling")
# $mu
# [1] 6.374472
# 
# $avar
# [1] 311.4207
# 
# $pvalue
# [1] 0.00207135

# We reject the null hypothesis at 1% level. We find evidence that model 1 is superior than model of the mean.

Results2               <- clarkwest(model0,model2,data,init_train_size,window = "rolling")
# $mu
# [1] 5.92742
# 
# $avar
# [1] 344.6169
# 
# $pvalue
# [1] 0.005632702

# We reject the null hypothesis at 1% level. We find evidence that model 2 is superior than model of the mean.

Results3               <- clarkwest(model0,model3,data,init_train_size,window = "rolling")
# $mu
# [1] 4.924482
# 
# $avar
# [1] 304.7398
# 
# $pvalue
# [1] 0.01257593

# We reject the null hypothesis at 5% level. We find evidence that model 3 is superior than model of the mean.
Results4               <- clarkwest(model0,model4,data,init_train_size,window = "rolling")
# $mu
# [1] 4.793371
# 
# $avar
# [1] 314.7504
# 
# $pvalue
# [1] 0.015996

# We reject the null hypothesis at 5% level. We find evidence that model 4 is superior than model of the mean.
Results5               <- clarkwest(model1,model2,data,init_train_size,window = "rolling")
# $mu
# [1] 0.4853461
# 
# $avar
# [1] 16.36359
# 
# $pvalue
# [1] 0.1704676

# We fail to reject the null hypothesis that they have equal accuracy.We did not find evidence that model 2 is better than model 1.
Results6               <- clarkwest(model1,model3,data,init_train_size,window = "rolling")
# $mu
# [1] 0.5676553
# 
# $avar
# [1] 41.46259
# 
# $pvalue
# [1] 0.2420498

# We fail to reject the null hypothesis that they have equal accuracy.We did not find evidence that model 3 is better than model 1.
Results7               <- clarkwest(model1,model4,data,init_train_size,window = "rolling")
# $mu
# [1] 0.4087156
# 
# $avar
# [1] 41.35283
# 
# $pvalue
# [1] 0.3069641

# We fail to reject the null hypothesis that they have equal accuracy.We did not find evidence that model 4 is better than model 1.
Results8               <- clarkwest(model2,model3,data,init_train_size,window = "rolling")
# $mu
# [1] -0.1649961
# 
# $avar
# [1] 16.52337
# 
# $pvalue
# [1] 0.6263407

# We fail to reject the null hypothesis that they have equal accuracy.We did not find evidence that model 3 is better than model 2.
Results9               <- clarkwest(model2,model4,data,init_train_size,window = "rolling")
# $mu
# [1] -0.3428889
# 
# $avar
# [1] 15.64672
# 
# $pvalue
# [1] 0.7542854

# We fail to reject the null hypothesis that they have equal accuracy.We did not find evidence that model 4 is better than model 2.
Results10               <- clarkwest(model3,model4,data,init_train_size,window = "rolling")
# $mu
# [1] -0.1667517
# 
# $avar
# [1] 0.2583545
# 
# $pvalue
# [1] 0.9953922

# We fail to reject the null hypothesis that they have equal accuracy.We did not find evidence that model 4 is better than model 3.

# Even after estimating unique models and comparing them with each other using clark west. I feel like we should be 
# following the principle of parsimony here, because adding more differenced variables could be overfitting the model
# model 2 with changes in inflation and lagged HPI variables seems to have better statistical significance among the others

# Estimating R squared OOS (couldn't understand how to calculate so used chatgpt)
forecast_df <- data.frame(
  actual = data$index_nsa_gr[-(1:init_train_size)],  # Exclude training set rows
  mean_forecast = mean_model_Forecast,
  AR5_forecast = AR5_model_Forecast,
  ARDL5_forecast = ARDL5_model_Forecast,
  ARDL51_forecast = ARDL51_model_Forecast,
  ARDL52_forecast = ARDL52_model_Forecast
)

# Compute squared forecast errors for each model
forecast_df$error_mean <- (forecast_df$actual - forecast_df$mean_forecast)^2
forecast_df$error_AR5 <- (forecast_df$actual - forecast_df$AR5_forecast)^2
forecast_df$error_ARDL5 <- (forecast_df$actual - forecast_df$ARDL5_forecast)^2
forecast_df$error_ARDL51 <- (forecast_df$actual - forecast_df$ARDL51_forecast)^2
forecast_df$error_ARDL52 <- (forecast_df$actual - forecast_df$ARDL52_forecast)^2

# Calculate the MSFE for each model
msfe_mean <- mean(forecast_df$error_mean, na.rm = TRUE)
msfe_AR5 <- mean(forecast_df$error_AR5, na.rm = TRUE)
msfe_ARDL5 <- mean(forecast_df$error_ARDL5, na.rm = TRUE)
msfe_ARDL51 <- mean(forecast_df$error_ARDL51, na.rm = TRUE)
msfe_ARDL52 <- mean(forecast_df$error_ARDL52, na.rm = TRUE)

# Calculate R-squared OOS for each model
R2_OOS_AR5 <- 1 - (msfe_AR5 / msfe_mean)
R2_OOS_ARDL5 <- 1 - (msfe_ARDL5 / msfe_mean)
R2_OOS_ARDL51 <- 1 - (msfe_ARDL51 / msfe_mean)
R2_OOS_ARDL52 <- 1 - (msfe_ARDL52 / msfe_mean)

# Print the results
cat("R-squared OOS for AR5 Model:", R2_OOS_AR5, "\n")
cat("R-squared OOS for ARDL5 Model:", R2_OOS_ARDL5, "\n")
cat("R-squared OOS for ARDL51 Model:", R2_OOS_ARDL51, "\n")
cat("R-squared OOS for ARDL52 Model:", R2_OOS_ARDL52, "\n")

# > # Print the results
#   > cat("R-squared OOS for AR5 Model:", R2_OOS_AR5, "\n")
# R-squared OOS for AR5 Model: 0.1420623 
# > cat("R-squared OOS for ARDL5 Model:", R2_OOS_ARDL5, "\n")
# R-squared OOS for ARDL5 Model: 0.1392816 
# > cat("R-squared OOS for ARDL51 Model:", R2_OOS_ARDL51, "\n")
# R-squared OOS for ARDL51 Model: -0.008730113 
# > cat("R-squared OOS for ARDL52 Model:", R2_OOS_ARDL52, "\n")
# R-squared OOS for ARDL52 Model: -0.03429949 

# AR5 and ARDL5 their Rsquared OOS values shows that both of these models outperforms the mean model, when the rest of the two has negative values. They perform worse than the mean model.

