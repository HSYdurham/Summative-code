rm(list=ls())
graphics.off()
library(lme4)
library(lmerTest)
library(sjPlot)
library(ggplot2)
library(stargazer)
MST <- read.csv("https://andygolightly.github.io/teaching/MATH43515/summative/shengyu.csv",  
                header=TRUE)
MST$Treatment<-MST$Trt
attach(MST)

# For Table 1
summary_stats_1 <- data.frame(
  Variable = c("Responset1", "Responset2", "Responset3"),
  Mean = sapply(MST[, c("Responset1", "Responset2", "Responset3")], mean),
  SD = sapply(MST[, c("Responset1", "Responset2", "Responset3")], sd),
  Min = sapply(MST[, c("Responset1", "Responset2", "Responset3")], min),
  Max = sapply(MST[, c("Responset1", "Responset2", "Responset3")], max)
)
knitr::kable(summary_stats_1, 
             caption = "Summary Statistics for Stress Levels Over Time",
             digits = 3)

# For Table 2 (frequencies for categorical variables)
summary_stats_2 <- data.frame(
  Variable = c("Treatment", "Gender", "Size"),
  Count = c(sum(MST$Trt == 1), sum(MST$Gender == 1), sum(MST$Size == 1)),
  Proportion = c(sum(MST$Trt == 1) / nrow(MST), sum(MST$Gender == 1) / nrow(MST), sum(MST$Size == 1) / nrow(MST))
)
knitr::kable(summary_stats_2,
             caption = "Proportions of the Sample who are Treated, Female or Work in a Large Hospital",
             digits = 3)

par(oma=c(0,0,3,0))
par(mfrow=c(1,3))
boxplot(Responset1~Trt, data = MST)
boxplot(Responset2~Trt, data = MST)
boxplot(Responset3~Trt, data = MST)
mtext('Figure 1: Boxplots of Response by Treatment Group', side=3, outer=TRUE, line=1)

#reshape the data from wide to long format
MST_long <- reshape(
  MST,
  varying = c("Responset1", "Responset2", "Responset3"),  # Wide format columns
  v.names = "Response",                                     # New response column
  timevar = "Time",                                         # Time variable name
  times = 1:3,                                              # Time points
  direction = "long"
)

MST_long <- MST_long[order(MST_long$id), ]  # Sort by ID
rownames(MST_long) <- NULL
head(MST_long)
attach(MST_long)

table3 <- aggregate(
  data = MST,
  Trt ~ Hospital,
  FUN = function(x) {
    data.frame(
      N_obs = length(x),
      N_treated = sum(x == 1),
      Prop_treated = round(sum(x == 1) / length(x), 3)
    )
  }
)

table3 <- cbind(Hospital = table3$Hospital, table3$Trt)
colnames(table3) <- c("Hospital", "# obs", "# treated", "Proportion treated")

knitr::kable(table3,
             caption = "Number of Observations and Proportion Treated in each Hospital")

model1<-lmer(Response~1+(1|Hospital/id))


# Extract variance components for variance partition
var_components <- VarCorr(model1)
var_residual <- attr(VarCorr(model1), "sc")^2  # Level 1 (time)
var_id <- var_components$id[1,1]               # Level 2 (individual)
var_hospital <- var_components$Hospital[1,1]   # Level 3 (hospital)

total_var <- var_residual + var_id + var_hospital

# Calculate Variance Partition Coefficients (VPC)
vpc_hospital <- var_hospital / total_var
vpc_id <- var_id / total_var
vpc_residual <- var_residual / total_var

# Create variance partition table
vpc_table <- data.frame(
  Level = c("Hospital (Level 3)", "Individual/Nurse (Level 2)", "Time/Residual (Level 1)"),
  Variance = c(var_hospital, var_id, var_residual),
  VPC = c(vpc_hospital, vpc_id, vpc_residual),
  Percentage = c(vpc_hospital*100, vpc_id*100, vpc_residual*100)
)

# Create variance partition table
vpc_table <- data.frame(
  Level = c("Hospital (Level 3)", "Individual/Nurse (Level 2)", "Time/Residual (Level 1)"),
  Variance = c(var_hospital, var_id, var_residual),
  VPC = c(vpc_hospital, vpc_id, vpc_residual),
  Percentage = c(vpc_hospital*100, vpc_id*100, vpc_residual*100)
)
knitr::kable(vpc_table,
             caption = "Variance Partition Coefficients (VPC)",
             digits = 3)
# Calculate Intraclass Correlation Coefficients (ICC)
icc_level3 <- var_hospital / (var_hospital + var_id + var_residual)  # ICC for hospitals
icc_level2 <- (var_id + var_hospital) / (var_id + var_residual + var_hospital)  # ICC for individuals within hospitals

icc_table <- data.frame(
  ICC_Type = c("ICC(1): Individuals within Hospitals", 
               "ICC(2): Hospitals"),
  ICC_Value = c(icc_level2, icc_level3)
)
knitr::kable(icc_table,
             caption = "Intraclass Correlation Coefficients (ICC)",
             digits = 3)


##two-level model
model2<-lmer(Response~Treatment
             +Time+Experience+Gender+Size+(1|Hospital), REML=FALSE)# random intercept

knitr::kable(as.data.frame(summary(model2)$coefficients),
             caption = 'Two-Level Model with Random Intercept)',
             digits = 3)##
model3<-lmer(Response~Trt+Time+Experience+Gender+Size+(Trt|Hospital), REML=FALSE)#random intercept and slope
knitr::kable(as.data.frame(summary(model3)$coefficients),
             caption = 'Two Level Model with Random Intercept and Slope for Treatment',
             digits = 3)

anova_result<-anova(model2, model3)
knitr::kable(as.data.frame(anova_result),
             caption = 'Model Comparison- Likelihood Ratio Test (Model 2 v.s. Model 3)',
             digits = 3)

##Forest plot for treatment effects by hospital
# Extract fixed effect and random slopes
fixed_effects <- fixef(model3)
random_effects <- ranef(model3)$Hospital
hospital_ids <- rownames(random_effects)

# Hospital-specific treatment effects = fixed effect + random slope
hospital_effects <- fixed_effects["Trt"] + random_effects$Trt

# Get variance-covariance of random effects to estimate uncertainty
vc <- VarCorr(model3)$Hospital
random_slope_var <- vc[2, 2]  # Variance of Trt slope
hospital_se <- sqrt(random_slope_var)  # SD of random slopes

# Create forest plot data
forest_data <- data.frame(
  Hospital = hospital_ids,
  Effect = hospital_effects,
  CI_Lower = hospital_effects - 1.96 * hospital_se,
  CI_Upper = hospital_effects + 1.96 * hospital_se
)

# Sort by effect size for better visualization
forest_data <- forest_data[order(forest_data$Effect), ]
forest_data$Hospital <- factor(forest_data$Hospital, levels = forest_data$Hospital)

# Extract OLS estimate and CI
model_ols<-lm(Response~Trt+Gender+Size+Experience+Time)
ols_coef <- coef(model_ols)["Trt"]
ols_ci <- confint(model_ols, "Trt", level = 0.95)

# Create forest plot

ggplot(forest_data, aes(x = reorder(Hospital, Effect), y = Effect)) +
  geom_point(size = 3, color = "steelblue") +
  geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper), width = 0.2, color = "steelblue") +
  geom_hline(yintercept = fixed_effects["Trt"], linetype = "dashed", color = "red", linewidth = 1, alpha = 0.7) +
  geom_hline(yintercept = ols_coef, linetype = "solid", color = "darkgreen", linewidth = 1.2, alpha = 0.7) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = ols_ci[1], ymax = ols_ci[2], fill = "darkgreen", alpha = 0.15) +
  annotate("text", x = 19, y = ols_coef, label = "OLS Estimate (95% CI)", vjust = -0.5, color = "darkgreen", size = 3.5, fontface = "bold") +
  coord_flip() +
  labs(title = "Figure 2: Hospital-Specific Treatment Effects with 95% Confidence Intervals\nComparing Mixed Model vs. Classical OLS",
       y = "Treatment Effect on Response",
       x = "Hospital") +
  theme_minimal() +
  theme(axis.text = element_text(size = 10))

par(oma=c(0,0,3,0))
par(mfrow=c(2,3))
plot(fitted(model3), resid(model3), xlab='Fitted Response', ylab='Residuals', main = 'Residuals v.s. Fitted')
abline(h=0, col='red', lty='dashed')
# Lag-1 autocorrelation plot
residuals <- resid(model3)
plot(residuals[-length(residuals)], residuals[-1], 
     xlab='Residual(i)', ylab='Residual(i+1)', 
     main='Lag-1 Autocorrelation Plot')
abline(h=0, v=0, col='gray', lty='dashed')
qqnorm(resid(model3), main='Q-Q Plot: Residuals' )
qqline(resid(model3), col='red')
qqnorm(ranef(model3)$Hospital[,1], main = 'Q-Q Plot: Hospital Random Intercepts')
qqline(ranef(model3)$Hospital[,1], col='red')
qqnorm(ranef(model3)$Hospital[,2], main = 'Q-Q Plot: Hospital Random Slopes')
qqline(ranef(model3)$Hospital[,2], col='red')
mtext('Figure 3: Model Diagnostics - Residuals, Autocorrelation, and Random Effects', side=3, outer=TRUE, line=-1)

model4<-lmer(Response~Treatment*Time+Gender+Size+Experience+(Time|Hospital/id), REML = FALSE)

knitr::kable(as.data.frame(summary(model4)$coefficients),
             caption = 'Three-Level Model with Random Intercept and Slope for Time',
             digits = 3)


# Visualization: Treatment effects over time
fixed_coef <- fixef(model4)
time_points <- 1:3

# Calculate treatment effect at each time point
# Effect = Treatment coefficient + (Treatment:Time interaction * time)
treatment_effect <- fixed_coef["Treatment"] + fixed_coef["Treatment:Time"] * (time_points - 1)

# Calculate 95% confidence intervals
vc <- vcov(model4)
treatment_idx <- which(names(fixed_coef) == "Treatment")
time_idx <- which(names(fixed_coef) == "Treatment:Time")

# Variance of treatment effect at each time point
se_treatment_effect <- sqrt(
  vc[treatment_idx, treatment_idx] + 
  vc[time_idx, time_idx] * (time_points - 1)^2 + 
  2 * vc[treatment_idx, time_idx] * (time_points - 1)
)

# Create data for plotting
treatment_time_data <- data.frame(
  Time = time_points,
  Effect = treatment_effect,
  CI_Lower = treatment_effect - 1.96 * se_treatment_effect,
  CI_Upper = treatment_effect + 1.96 * se_treatment_effect
)


ggplot(treatment_time_data, aes(x = Time, y = Effect)) +
  geom_ribbon(aes(ymin = CI_Lower, ymax = CI_Upper), fill = "steelblue", alpha = 0.2) +
  geom_line(color = "steelblue", size = 1.2) +
  geom_point(color = "steelblue", size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", alpha = 0.5) +
  labs(title = "Figure 4: Treatment Effect Over Time (with 95% CI)",
       x = "Time Point",
       y = "Treatment Effect on Response") +
  theme_minimal() +
  scale_x_continuous(breaks = c(1, 2, 3)) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

par(mfrow=c(2,4), mar=c(4,4,2,1), oma=c(1,1,1,1))
plot(fitted(model4), resid(model4), xlab='Fitted Response', ylab='Residuals', main = 'Residuals v.s. Fitted')
abline(h=0, col='red', lty='dashed')
# Lag-1 autocorrelation plot
residuals_m4 <- resid(model4)
plot(residuals_m4[-length(residuals_m4)], residuals_m4[-1], 
     xlab='Residual(i)', ylab='Residual(i+1)', 
     main='Lag-1 Autocorrelation Plot')
abline(h=0, v=0, col='gray', lty='dashed')
qqnorm(resid(model4), main='Q-Q Plot: Residuals' )
qqline(resid(model4), col='red')
qqnorm(ranef(model4)$Hospital[,1], main = 'Q-Q Plot: Hospital Random Intercepts')
qqline(ranef(model4)$Hospital[,1], col='red')
qqnorm(ranef(model4)$Hospital[,2], main = 'Q-Q Plot: Hospital Random Slopes (Time)')
qqline(ranef(model4)$Hospital[,2], col='red')
qqnorm(ranef(model4)$id[,1], main = 'Q-Q Plot: Individual Random Intercepts')
qqline(ranef(model4)$id[,1], col='red')
qqnorm(ranef(model4)$id[,2], main = 'Q-Q Plot: Individual Random Slopes (Time)')
qqline(ranef(model4)$id[,2], col='red')
mtext('Figure 5: Model 4 Diagnostics - Residuals, Autocorrelation, and Random Effects', side=3, outer=TRUE, line=-1)