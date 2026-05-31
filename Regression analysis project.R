# ==========================================
# 1. LOAD LIBRARIES AND DATA
# ==========================================
library(readxl)
library(lmtest)
library(sjPlot)
library(skedastic)
library(ggplot2)
library(sandwich)
library(car)

# Load the main database sheet
df <- read_excel("who_ambient_air_quality_database_version_2024_(v6.1).xlsx", 
                 sheet = "Update 2024 (V6.1)")

# ==========================================
# 2. CROSS-SECTIONAL FILTERING (2019-2021)
# ==========================================
# Using a 3-year window to ensure we capture Low-Income countries.
# Note: Dropped the 'Income Group' column because it had severe multicollinearity 
# with 'who_region' (since specific regions contain almost all the low-income nations).
clean_df <- subset(df, year >= 2019 & year <= 2021)

# ==========================================
# 3. DATA CLEANING & TYPE CONVERSION
# ==========================================
# Remove actual NAs and "NA" strings for all core variables
clean_df <- clean_df[
  !is.na(clean_df$pm25_concentration) & clean_df$pm25_concentration != "NA" &
  !is.na(clean_df$population) & clean_df$population != "NA" &
  !is.na(clean_df$who_region) & clean_df$who_region != "NA" &
  !is.na(clean_df$type_of_stations)   & clean_df$type_of_stations != "NA" &
  !is.na(clean_df$iso3)  & clean_df$iso3 != "NA", 
]

# Convert Character (chr) to Numeric (num) so we can do math
clean_df$pm25_concentration <- as.numeric(clean_df$pm25_concentration)
clean_df$population <- as.numeric(clean_df$population)
clean_df$latitude <- as.numeric(clean_df$latitude)
clean_df$longitude <- as.numeric(clean_df$longitude)

# Remove zero or negative values to allow for Log transformations
clean_df <- subset(clean_df, pm25_concentration > 0 & population > 0)

# ==========================================
# 4. VARIABLE ENGINEERING (7 TOTAL)
# ==========================================

# Clean station types to single categories (e.g., "Urban")
clean_df$station_type_simple <- sub(",.*", "", clean_df$type_of_stations)

# Convert all qualitative variables to Factors
clean_df$who_region <- as.factor(clean_df$who_region)
clean_df$station_type_simple <- as.factor(clean_df$station_type_simple)

unique(clean_df$station_type_simple)
# ==========================================
# 5. FINAL DATASET
# ==========================================
final_df <- clean_df[, c("pm25_concentration", "population", "latitude", 
                         "longitude", "who_region", "station_type_simple", 
                          "iso3")]
# Initial filtered dataset has 1785 rows. (Outliers will be dropped during diagnostics).


# ==========================================
# 6. DESCRIPTIVE STATS
# ==========================================
summary(final_df)


# ==========================================
# 7. Model Selection 1
# ==========================================
# First we need to select the model we want to use
# Linear Model
hist(final_df$population)
model_lin <- lm(pm25_concentration ~ population + latitude + longitude, data = final_df)

# Mixed Model 
model_mixed <- lm(log(pm25_concentration) ~ log(population) + latitude + longitude, data = final_df)

# Log-Lin Model
model_loglin <- lm(log(pm25_concentration) ~ population + latitude + longitude, 
                   data = final_df)

# ADJUSTED R^2 ON A SHARED SCALE

actual_y <- final_df$pm25_concentration
n <- nrow(final_df)

#  predictions from the three models on the ORIGINAL scale
pred_lin <- predict(model_lin, newdata = final_df)
pred_mixed <- exp(predict(model_mixed, newdata = final_df)) # Back-transformed
pred_loglin <- exp(predict(model_loglin, newdata = final_df)) # Back-transformed

# Sum of Squared Errors (SSEs) on the original scale
SSE_lin <- sum((actual_y - pred_lin)^2)
SSE_mixed<- sum((actual_y - pred_mixed)^2)
SSE_loglin <- sum((actual_y - pred_loglin)^2)

SST_total <- sum((actual_y - mean(actual_y))^2)

k <- 3 #Number of Predictors

# Scaled Adjusted R-squared
adj_r2_lin_scaled <- 1 - ((SSE_lin / SST_total) * ((n - 1) / (n - k - 1)))
adj_r2_mixed_scaled <- 1 - ((SSE_mixed / SST_total) * ((n - 1) / (n - k - 1)))
adj_r2_loglin_scaled <- 1 - ((SSE_loglin / SST_total) * ((n - 1) / (n - k - 1)))

adj_r2_lin_scaled # 19.9% This means that roughly 20% of the variation in pm25 is explained 
# by this model
adj_r2_mixed_scaled # 12% This means that roughly 12% of the variation in pm25 is explained 
# by this model
adj_r2_loglin_scaled # 12% This means that roughly 12% of the variation in pm25 is explained 
# by this model

# Based on the adjusted R^2 values it is clear the winner is the original linear
# model. This is likely because the log models had an overcorrection in the 
# variables that they were trying to normalize which made the actual explanatory
# power of the models to reduce substantially.


# Ramsey RESET Test
#H0: The model functional form is correctly specified; no non-linear combinations of the predictors are omitted.
#H1: The model functional form is not correctly specified; some non-linear combinations of the predictors are omitted.

resettest(model_lin) # RESET = 331.59 p-value < 2.2e-16
# The H0 is rejected on all common significance levels, providing strong evidence 
# that our linear model suffers from functional form misspecification or omitted non-linear structures.

# ==========================================
# 8a. Model Selection 2:ANOVA
# ==========================================

# H0 (Restricted): The coefficients for the qualitative variables are all zero.
# (qualitative variables don't matter).
# H1 (Unrestricted): At least one qualitative variable coefficient is 
# significantly different from zero.
# (Region and/or station_types are essential predictors)

# Unrestricted: includes everything
model_unres <- lm(pm25_concentration ~ population + latitude +
                    longitude + who_region + station_type_simple,
                  data = final_df)

summary(model_unres)

# Restricted: drops the region and station type
model_res <- lm(pm25_concentration ~ population + latitude +
                  longitude, data = final_df)

# ANOVA F-test
anova(model_res, model_unres)
# We can see that the RSS reduces in model_unres compared to model_res which means that
# more of the previously unexplained error is accounted for (gaining roughly 25% in explained variance).

# The test stat of the F-test is 47.876
# This means that the systematic variance captured per qualitative variable added to the model
# is 47.88 times larger than the variance of the random background noise (the residual variance)
# present in the dataset.

# The H0 is rejected on all common significance levels
# We are choosing Model_unres because it captures the "Regional,
# Social, and Economic" differences that the baseline model missed.

# ==========================================
# 8b. Testing for Structural Slopes (Interactions)
# ==========================================
model_interaction <- lm(pm25_concentration ~ population * who_region + latitude + longitude + 
                          station_type_simple, data = final_df)


# --- VISUALIZING THE INTERACTION WITH SJPLOT ---
plot_model(model_interaction, 
           type = "pred", 
           terms = c("population", "who_region"),
           title = "The Marginal Effect of Population on PM2.5 by WHO Region",
           axis.title = c("City Population", "Predicted PM2.5 Concentration (µg/m³)")) +
  theme_minimal()
anova(model_unres, model_interaction)
# While the joint F-test indicated that the regional population interactions
# were statistically discernible, the absolute gain in explanatory power was negligible
# so we continue using model_unres

# ==========================================
# 9. Visualizing and Testing for Heteroskedasticity
# ==========================================
final_df$sq_errors <- model_unres$residuals^2

ggplot(final_df, aes(x = pm25_concentration, y = sq_errors )) + geom_point()
# We can see from the visualization that there is clear "fanning out" of the sq_errors
# As pm25 increases which means we can infer heteroskedasticity already, but let's 
# make sure by testing for it

# H0: The residuals in our model are perfectly homoskedastic (Var(ε_i) = σ²)
# H1: The residuals in our model are heteroskedastic (Var(ε_i) != σ²)

#The white test
white_basic <- white(model_unres, interactions = FALSE)

# Test Statistic
white_basic$statistic # 199.7874

# p-value
white_basic$p.value # 3.656625e-26

# On all common significance levels our H0 is rejected

# The Breusch-Pagan Test
bptest(model_unres, studentize = TRUE) #BP = 102.09, df = 16, p-value = 1.401e-14

# H0 is once again rejected on all common significance levels

# To determine whether the standard Breusch-Pagan or the studentized Koenker-corrected 
# version is appropriate, we run the Kolmogorov-Smirnov test to check for severe deviations 
# from a standard normal curve.
# H0: The distribution of the residuals is normal
# H1: The distribution of the residuals is not normal
ks.test(model_unres$residuals, "pnorm") # D = 0.31857, p-value < 2.2e-16
# H0 rejected. Since residuals are non-normal, the Koenker correction is strictly required.

hist(model_unres$residuals) # looks to have a long right tail and more peaked than normal


# ==========================================
# 10. Addressing Heteroskedasticity
# ==========================================
# got this error: hatvalues (leverages) equal to or very close to 1 for the following cases:
# 35, 961, 992 so I came back to delete those three rows as doing so would not
# greatly affect the accuracy of my results because of the large n
# Final dataset has 1782 rows
final_df_clean <- final_df[-c(35, 961, 992), ]


# --- VARIABLE ENGINEERING UPDATE ---
final_df_clean$station_grouped <- as.character(final_df_clean$station_type_simple)
final_df_clean$station_grouped[!final_df_clean$station_grouped %in%
                                 c("Urban", "Suburban", "Rural")] <- "Other" 
final_df_clean$station_grouped <- as.factor(final_df_clean$station_grouped)


# Re-estimate the final unrestricted model on the outlier-adjusted data
model_unres_final <- lm(pm25_concentration ~ population + latitude + longitude + 
                          who_region + station_grouped, data = final_df_clean)
levels(final_df_clean$station_grouped)

robust_cov <- vcovHC(model_unres_final, type = "HC1")
final_output <- coeftest(model_unres_final, vcov = robust_cov )# the p-values have HC SEs now
print(final_output)

levels(final_df_clean$who_region)
table(final_df_clean$who_region)
summary(model_unres_final)

# Results note: All predictors are statistically significant (Pr(>|t|) < 0.001). 
# R2 = 38.53%. Base reference groups are WHO Region 2 and Station Group "Other".

# ==========================================
# 11. Testing for multicollinearity
# ==========================================
vif_values<-vif(model_unres_final)
vif_values

# We see that adjusted GVIF^(1/(2*Df)) values fall comfortably within acceptable econometric limits. 
# Longitude represents our upper bound with an adjusted metric of 3.14, which yields a 
# VIF equivalent of 3.14^2 ≈ 9.86. This is entirely acceptable and expected given the 
# natural collinearity between a city's physical coordinates and its macro WHO regional grouping. 
# Because all other adjusted VIF equivalents remain below 3, the model is structurally stable, 
# free from harmful multicollinearity, and safe for inference.

# Tolerance = 1 / (Adjusted GVIF)^2
gvif_adjusted <- vif_values[, "GVIF^(1/(2*Df))"]
tolerance_values <- 1 / (gvif_adjusted^2)
tolerance_values


# ==========================================
# 12. Extra Visualizations
# ==========================================

# Adding predictions from our best model to the clean dataframe
final_df_clean$predicted_pm25 <- predict(model_unres_final, newdata = final_df_clean)

# Plot Predicted vs Actual
ggplot(final_df_clean, aes(x = pm25_concentration, y = predicted_pm25)) +
  geom_point(alpha = 0.4, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red") +
  labs(title = "Model Performance: Predicted vs. Actual PM2.5",
       x = "Actual PM2.5 Concentration",
       y = "Predicted PM2.5 Concentration") 

# Histogram of PM2.5
ggplot(final_df_clean, aes(x = pm25_concentration)) +
  geom_histogram(bins = 40, fill = "steelblue", color = "white") +
  labs(title = "Distribution of PM2.5 Concentration",
       x = "PM2.5 (µg/m³)", y = "Frequency")

# Boxplot of PM2.5 by WHO region
ggplot(final_df_clean, aes(x = who_region, y = pm25_concentration, fill = who_region)) +
  geom_boxplot() +
  labs(title = "PM2.5 Concentration by WHO Region",
       x = "WHO Region", y = "PM2.5 (µg/m³)")

# Boxplot of PM2.5 by station type
ggplot(final_df_clean, aes(x = station_grouped, y = pm25_concentration,
                           fill = station_grouped)) +
  geom_boxplot() +
  labs(title = "PM2.5 Concentration by Station Type",
       x = "Station Type", y = "PM2.5 (µg/m³)")

# Scatter plot: population vs PM2.5
ggplot(final_df_clean, aes(x = population, y = pm25_concentration)) +
  geom_point(alpha = 0.3, color = "darkblue") +
  geom_smooth(method = "lm", color = "red", linetype = "solid") +
  labs(title = "PM2.5 vs. Population",
       x = "Population", y = "PM2.5 (µg/m³)")


