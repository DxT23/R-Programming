# Load dataset and required libraries
# The dataset contains three populations that will be used for simulation
df <- readxl::read_excel("Taylor Enwongoabasi James + Atieh Haya Ibrahim.xlsx")
library(psych)
library(boot)

# Inspect dataset structure and basic descriptive statistics
# This helps verify that variables are numeric and usable for analysis
describe(df)

# Visualizations of the three populations
hist(df$`1. adatsor`)
hist(df$`2. adatsor`)
hist(df$`3. adatsor`)

boxplot(df$`1. adatsor`)
boxplot(df$`2. adatsor`)
boxplot(df$`3. adatsor`)

# Define sample sizes used in the simulation
# Small, moderate, and large samples allow comparison of estimation accuracy
# Alpha = 0.04 corresponds to a 96% confidence level
n_small <- 8
n_moderate <- 40
n_large <- 200
alpha <- 0.04

# Degrees of freedom for chi-square confidence intervals of standard deviation
d_freedom_small <- n_small-1
d_freedom_moderate <- n_moderate-1
d_freedom_large <- n_large-1

# Critical Z value for constructing confidence intervals for the mean
z <- qnorm(1-alpha/2)

# Compute true population parameters (mean and standard deviation)
# These values are used to evaluate whether confidence intervals are accurate
true_mean_pop1 <- mean(df$`1. adatsor`)
true_mean_pop2 <- mean(df$`2. adatsor`)
true_mean_pop3 <- mean(df$`3. adatsor`)
true_sd_pop1 <- sd(df$`1. adatsor`) 
true_sd_pop2 <- sd(df$`2. adatsor`)
true_sd_pop3 <- sd(df$`3. adatsor`)

# Bootstrap helper function: computes standard deviation for resampled data
boot_fn <- function(data, indices) {
  return(sd(data[indices]))
}
# Function to compute 96% bootstrap confidence interval for standard deviation
# Uses percentile method with 10,000 resamples
get_boot_ci <- function(sample_row){
  boot_results <- boot(data = as.numeric(sample_row), statistic = boot_fn, R = 10000)
  boot_CI <- boot.ci(boot_results, conf = 0.96, type = "perc")
  return(c(lower_sd = boot_CI$percent[4], upper_sd = boot_CI$percent[5]))
}


# --------------------------------------------------------------------------------
# SMALL SAMPLE SIMULATION (n = 8)
# Generate 500 samples with replacement and compute:
# - Confidence intervals for the mean (Z-based)
# - Confidence intervals for SD (chi-square)
# - Bootstrap confidence intervals for SD
# Then calculate hit rates for each method
# --------------------------------------------------------------------------------

# Set seed for reproducibility so results can be replicated exactly
set.seed(23)
samples1 <- sample(df$`1. adatsor`, 8, replace = TRUE)

# Loop to generate the remaining 499 samples (first sample already created above)
for (index in 1: (500-1)){
  set.seed(23+index)
  samples1 <- rbind(samples1, 
                   sample(df$`1. adatsor`, 8, replace = TRUE))
}
s1 <- as.data.frame(samples1)

# Calculate sample statistics and construct confidence intervals for the mean
# Using normal approximation (Z-distribution)
sds1 <- apply(s1, 1, FUN = sd)
means1  <- rowMeans(s1)
SEs_1 <- sds1/sqrt(n_small)
delta1 <- SEs_1 * z
lower_means1 <-means1 - delta1
upper_means1 <- means1 + delta1
s1$CI_means_Lower <- lower_means1
s1$CI_means_Upper <- upper_means1

# Compute hit rate: proportion of intervals that contain the true population mean
hit_rate_mean1 <- (sum(s1$CI_means_Lower <= true_mean_pop1 &
                    s1$CI_means_Upper >= true_mean_pop1))/500 
      

# Construct confidence intervals for standard deviation using chi-square distribution
sds1_CI_lower <- sqrt((d_freedom_small * sds1^2) / qchisq(1-alpha/2, d_freedom_small))
sds1_CI_upper <- sqrt((d_freedom_small * sds1^2) / qchisq(alpha/2, d_freedom_small))
s1$sd_CI_lower <- sds1_CI_lower
s1$sd_CI_upper <- sds1_CI_upper

# Compute hit rate for chi-square based SD confidence intervals
hit_rate_sd1 <- (sum(s1$sd_CI_lower <= true_sd_pop1 &
                      s1$sd_CI_upper >= true_sd_pop1))/500 

# Compute bootstrap confidence intervals for standard deviation
boot_sd_CI_1 <- t(apply(X = s1[, 1:8], MARGIN = 1, FUN = get_boot_ci)) 

# Compute hit rate for bootstrap SD confidence intervals
hit_rate_boot1 <- (sum(boot_sd_CI_1[,1] <= true_sd_pop1 &
                        boot_sd_CI_1[,2] >= true_sd_pop1))/500

# Repeat the same procedure for Population 2 and Population 3
samples2 <- sample(df$`2. adatsor`, 8, replace = TRUE)
for (index in 1: (500-1)) {
  set.seed(23+index)
  samples2 <- rbind(samples2, 
                    sample(df$`2. adatsor`, 8, replace = TRUE))
}
s2 <- as.data.frame(samples2)

sds2 <- apply(s2, 1, FUN = sd)
means2  <- rowMeans(s2)
SEs_2 <- sds2/sqrt(n_small)
delta2 <- SEs_2 * z
lower_means2 <-means2 - delta2
upper_means2 <- means2 + delta2
s2$CI_means_Lower <- lower_means2
s2$CI_means_Upper <- upper_means2

hit_rate_mean2 <- (sum(s2$CI_means_Lower <= true_mean_pop2 &
                         s2$CI_means_Upper >= true_mean_pop2))/500 # 0.948

# Standard dev CI
sds2_CI_lower <- sqrt((d_freedom_small * sds2^2) / qchisq(1-alpha/2, d_freedom_small))
sds2_CI_upper <- sqrt((d_freedom_small * sds2^2) / qchisq(alpha/2, d_freedom_small))
s2$sd_CI_lower <- sds2_CI_lower
s2$sd_CI_upper <- sds2_CI_upper

hit_rate_sd2 <- (sum(s2$sd_CI_lower <= true_sd_pop2 &
                       s2$sd_CI_upper >= true_sd_pop2))/500

#Bootstrap SD_CI
boot_sd_CI_2 <- t(apply(X = s2[, 1:8], MARGIN = 1, FUN = get_boot_ci)) 

hit_rate_boot2 <- (sum(boot_sd_CI_2[,1] <= true_sd_pop2 &
                         boot_sd_CI_2[,2] >= true_sd_pop2))/500

samples3 <- sample(df$`3. adatsor`, 8, replace = TRUE)
for (index in 1: (500-1)) {
  set.seed(23+index)
  samples3 <- rbind(samples3, 
                    sample(df$`3. adatsor`, 8, replace = TRUE))
}
s3 <- as.data.frame(samples3)

sds3 <- apply(s3, 1, FUN = sd)
means3  <- rowMeans(s3)
SEs_3 <- sds3/sqrt(n_small)
delta3 <- SEs_3 * z
lower_means3 <-means3 - delta3
upper_means3 <- means3 + delta3
s3$CI_means_Lower <- lower_means3
s3$CI_means_Upper <- upper_means3

hit_rate_mean3 <- (sum(s3$CI_means_Lower <= true_mean_pop3 &
                         s3$CI_means_Upper >= true_mean_pop3))/500 #0.944

# Standard dev CI
sds3_CI_lower <- sqrt((d_freedom_small * sds3^2) / qchisq(1-alpha/2, d_freedom_small))
sds3_CI_upper <- sqrt((d_freedom_small * sds3^2) / qchisq(alpha/2, d_freedom_small))
s3$sd_CI_lower <- sds3_CI_lower
s3$sd_CI_upper <- sds3_CI_upper

hit_rate_sd3 <- (sum(s3$sd_CI_lower <= true_sd_pop3 &
                       s3$sd_CI_upper >= true_sd_pop3))/500

#Bootstrap SD_CI
boot_sd_CI_3 <- t(apply(X = s3[, 1:8], MARGIN = 1, FUN = get_boot_ci)) 

hit_rate_boot3 <- (sum(boot_sd_CI_3[,1] <= true_sd_pop3 &
                         boot_sd_CI_3[,2] >= true_sd_pop3))/500


# -------------------------------------------------------------------------------
# MODERATE SAMPLE SIMULATION (n = 40)
# Same procedure as above, but with larger sample size to examine 
# improvement in estimation accuracy
# -------------------------------------------------------------------------------
  
set.seed(23)
samples4 <- sample(df$`1. adatsor`, 40, replace = TRUE)

for (index in 1: (500-1)){
  set.seed(23+index)
  samples4 <- rbind(samples4, 
                    sample(df$`1. adatsor`, 40, replace = TRUE))
}
s4 <- as.data.frame(samples4)

sds4 <- apply(s4, 1, FUN = sd)
means4  <- rowMeans(s4)
SEs_4 <- sds4/sqrt(n_moderate)
delta4 <- SEs_4 * z
lower_means4 <-means4 - delta4
upper_means4 <- means4 + delta4
s4$CI_means_Lower <- lower_means4
s4$CI_means_Upper <- upper_means4

hit_rate_mean4 <- (sum(s4$CI_means_Lower <= true_mean_pop1 &
                         s4$CI_means_Upper >= true_mean_pop1))/500

# Standard dev CI
sds4_CI_lower <- sqrt((d_freedom_moderate * sds4^2) / qchisq(1-alpha/2, d_freedom_moderate))
sds4_CI_upper <- sqrt((d_freedom_moderate * sds4^2) / qchisq(alpha/2, d_freedom_moderate))
s4$sd_CI_lower <- sds4_CI_lower
s4$sd_CI_upper <- sds4_CI_upper

hit_rate_sd4 <- (sum(s4$sd_CI_lower <= true_sd_pop1 &
                       s4$sd_CI_upper >= true_sd_pop1))/500

#Bootstrap SD_CI
boot_sd_CI_4 <- t(apply(X = s4[, 1:40], MARGIN = 1, FUN = get_boot_ci))

hit_rate_boot4 <- (sum(boot_sd_CI_4[,1] <= true_sd_pop1 &
                         boot_sd_CI_4[,2] >= true_sd_pop1))/500

samples5 <- sample(df$`2. adatsor`, 40, replace = TRUE)
for (index in 1: (500-1)) {
  set.seed(23+index)
  samples5 <- rbind(samples5, 
                    sample(df$`2. adatsor`, 40, replace = TRUE))
}
s5 <- as.data.frame(samples5)

sds5 <- apply(s5, 1, FUN = sd)
means5  <- rowMeans(s5)
SEs_5 <- sds5/sqrt(n_moderate)
delta5 <- SEs_5 * z
lower_means5 <-means5 - delta5
upper_means5 <- means5 + delta5
s5$CI_means_Lower <- lower_means5
s5$CI_means_Upper <- upper_means5

hit_rate_mean5 <- (sum(s5$CI_means_Lower <= true_mean_pop2 &
                         s5$CI_means_Upper >= true_mean_pop2))/500

# Standard dev CI
sds5_CI_lower <- sqrt((d_freedom_moderate * sds5^2) / qchisq(1-alpha/2, d_freedom_moderate))
sds5_CI_upper <- sqrt((d_freedom_moderate * sds5^2) / qchisq(alpha/2, d_freedom_moderate))
s5$sd_CI_lower <- sds5_CI_lower
s5$sd_CI_upper <- sds5_CI_upper

hit_rate_sd5 <- (sum(s5$sd_CI_lower <= true_sd_pop2 &
                       s5$sd_CI_upper >= true_sd_pop2))/500

#Bootstrap SD_CI
boot_sd_CI_5 <- t(apply(X = s5[, 1:40], MARGIN = 1, FUN = get_boot_ci)) 

hit_rate_boot5 <- (sum(boot_sd_CI_5[,1] <= true_sd_pop2 &
                         boot_sd_CI_5[,2] >= true_sd_pop2))/500


samples6 <- sample(df$`3. adatsor`, 40, replace = TRUE)
for (index in 1: (500-1)) {
  set.seed(23+index)
  samples6 <- rbind(samples6, 
                    sample(df$`3. adatsor`, 40, replace = TRUE))
}
s6 <- as.data.frame(samples6)

sds6 <- apply(s6, 1, FUN = sd)
means6  <- rowMeans(s6)
SEs_6 <- sds6/sqrt(n_moderate)
delta6 <- SEs_6 * z
lower_means6 <-means6 - delta6
upper_means6 <- means6 + delta6
s6$CI_means_Lower <- lower_means6
s6$CI_means_Upper <- upper_means6

hit_rate_mean6 <- (sum(s6$CI_means_Lower <= true_mean_pop3 &
                         s6$CI_means_Upper >= true_mean_pop3))/500

# Standard dev CI
sds6_CI_lower <- sqrt((d_freedom_moderate * sds6^2) / qchisq(1-alpha/2, d_freedom_moderate))
sds6_CI_upper <- sqrt((d_freedom_moderate * sds6^2) / qchisq(alpha/2, d_freedom_moderate))
s6$sd_CI_lower <- sds6_CI_lower
s6$sd_CI_upper <- sds6_CI_upper

hit_rate_sd6 <- (sum(s6$sd_CI_lower <= true_sd_pop3 &
                       s6$sd_CI_upper >= true_sd_pop3))/500

#Bootstrap SD_CI
boot_sd_CI_6 <- t(apply(X = s6[, 1:40], MARGIN = 1, FUN = get_boot_ci)) 

hit_rate_boot6 <- (sum(boot_sd_CI_6[,1] <= true_sd_pop3 &
                         boot_sd_CI_6[,2] >= true_sd_pop3))/500

#---------------------------------------------------------------------------------------
# LARGE SAMPLE SIMULATION (n = 200)
# Large sample size expected to produce more accurate and stable confidence intervals
#---------------------------------------------------------------------------------------

samples7 <- sample(df$`1. adatsor`, 200, replace = TRUE)
for (index in 1: (500-1)) {
  set.seed(23+index)
  samples7 <- rbind(samples7, 
                    sample(df$`1. adatsor`, 200, replace = TRUE))
}
s7 <- as.data.frame(samples7)

sds7 <- apply(s7, 1, FUN = sd)
means7  <- rowMeans(s7)
SEs_7 <- sds7/sqrt(n_large)
delta7 <- SEs_7 * z
lower_means7 <-means7 - delta7
upper_means7 <- means7 + delta7
s7$CI_means_Lower <- lower_means7
s7$CI_means_Upper <- upper_means7

hit_rate_mean7 <- (sum(s7$CI_means_Lower <= true_mean_pop1 &
                         s7$CI_means_Upper >= true_mean_pop1))/500

# Standard dev CI
sds7_CI_lower <- sqrt((d_freedom_large * sds7^2) / qchisq(1-alpha/2, d_freedom_large))
sds7_CI_upper <- sqrt((d_freedom_large * sds7^2) / qchisq(alpha/2, d_freedom_large))
s7$sd_CI_lower <- sds7_CI_lower
s7$sd_CI_upper <- sds7_CI_upper

hit_rate_sd7 <- (sum(s7$sd_CI_lower <= true_sd_pop1 &
                       s7$sd_CI_upper >= true_sd_pop1))/500

#Bootstrap SD_CI
boot_sd_CI_7 <- t(apply(X = s7[, 1:200], MARGIN = 1, FUN = get_boot_ci))

hit_rate_boot7 <- (sum(boot_sd_CI_7[,1] <= true_sd_pop1 &
                         boot_sd_CI_7[,2] >= true_sd_pop1))/500

samples8 <- sample(df$`2. adatsor`, 200, replace = TRUE)
for (index in 1: (500-1)) {
  set.seed(23+index)
  samples8 <- rbind(samples8, 
                    sample(df$`2. adatsor`, 200, replace = TRUE))
}
s8 <- as.data.frame(samples8)

sds8 <- apply(s8, 1, FUN = sd)
means8  <- rowMeans(s8)
SEs_8 <- sds8/sqrt(n_large)
delta8 <- SEs_8 * z
lower_means8 <-means8 - delta8
upper_means8 <- means8 + delta8
s8$CI_means_Lower <- lower_means8
s8$CI_means_Upper <- upper_means8

hit_rate_mean8 <- (sum(s8$CI_means_Lower <= true_mean_pop2 &
                         s8$CI_means_Upper >= true_mean_pop2))/500

# Standard dev CI
sds8_CI_lower <- sqrt((d_freedom_large * sds8^2) / qchisq(1-alpha/2, d_freedom_large))
sds8_CI_upper <- sqrt((d_freedom_large * sds8^2) / qchisq(alpha/2, d_freedom_large))
s8$sd_CI_lower <- sds8_CI_lower
s8$sd_CI_upper <- sds8_CI_upper

hit_rate_sd8 <- (sum(s8$sd_CI_lower <= true_sd_pop2 &
                       s8$sd_CI_upper >= true_sd_pop2))/500

#Bootstrap SD_CI
boot_sd_CI_8 <- t(apply(X = s8[, 1:200], MARGIN = 1, FUN = get_boot_ci)) 

hit_rate_boot8 <- (sum(boot_sd_CI_8[,1] <= true_sd_pop2 &
                         boot_sd_CI_8[,2] >= true_sd_pop2))/500



samples9 <- sample(df$`3. adatsor`, 200, replace = TRUE)
for (index in 1: (500-1)) {
  set.seed(23+index)
  samples9 <- rbind(samples9, 
                    sample(df$`3. adatsor`, 200, replace = TRUE))
}
s9 <- as.data.frame(samples9)

sds9 <- apply(s9, 1, FUN = sd)
means9  <- rowMeans(s9)
SEs_9 <- sds9/sqrt(n_large)
delta9 <- SEs_9 * z
lower_means9 <-means9 - delta9
upper_means9 <- means9 + delta9
s9$CI_means_Lower <- lower_means9
s9$CI_means_Upper <- upper_means9

hit_rate_mean9 <- (sum(s9$CI_means_Lower <= true_mean_pop3 &
                         s9$CI_means_Upper >= true_mean_pop3))/500

# Standard dev CI
sds9_CI_lower <- sqrt((d_freedom_large * sds9^2) / qchisq(1-alpha/2, d_freedom_large))
sds9_CI_upper <- sqrt((d_freedom_large * sds9^2) / qchisq(alpha/2, d_freedom_large))
s9$sd_CI_lower <- sds9_CI_lower
s9$sd_CI_upper <- sds9_CI_upper

hit_rate_sd9 <- (sum(s9$sd_CI_lower <= true_sd_pop3 &
                       s9$sd_CI_upper >= true_sd_pop3))/500
#Bootstrap SD_CI
boot_sd_CI_9 <- t(apply(X = s9[, 1:200], MARGIN = 1, FUN = get_boot_ci)) 

hit_rate_boot9 <- (sum(boot_sd_CI_9[,1] <= true_sd_pop3 &
                         boot_sd_CI_9[,2] >= true_sd_pop3))/500
# Combine all results into a summary table
# Includes hit rates for mean, chi-square SD, and bootstrap SD across all populations and sample sizes
hit_rates_table <- data.frame(
  Population = rep(c("Pop 1", "Pop 2", "Pop 3"), each = 3),
  n = rep(c(8, 40, 200), times = 3),
  Mean_Hit_Rate <- c(hit_rate_mean1, hit_rate_mean4, hit_rate_mean7,
                    hit_rate_mean2, hit_rate_mean5, hit_rate_mean8,
                    hit_rate_mean3, hit_rate_mean6, hit_rate_mean9),
  Chi_squared_SD_Hit_Rate <- c(hit_rate_sd1, hit_rate_sd4, hit_rate_sd7,
                  hit_rate_sd2, hit_rate_sd5, hit_rate_sd8,
                  hit_rate_sd3, hit_rate_sd6, hit_rate_sd9)
  

)

hit_rates_table$Boot_SD_Hit_Rate <- c(hit_rate_boot1, hit_rate_boot4, hit_rate_boot7,
                      hit_rate_boot2, hit_rate_boot5, hit_rate_boot8,
                      hit_rate_boot3, hit_rate_boot6, hit_rate_boot9)

# Rename the columns to something short
colnames(hit_rates_table) <- c("Population", "n", "Mean_Hit", "Chi2_SD_Hit", "Boot_SD_Hit")

# Display final results
print(hit_rates_table)




