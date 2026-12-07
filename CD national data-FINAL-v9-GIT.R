## ----packages, echo = FALSE, message = FALSE, warning=FALSE--------------------------------------------------------------------
rm(list = ls())
library(rpart)
library(epitools)
library(tidyverse)
library(ggpubr)
library(rstatix)
library(car)
library(ggplot2)
library(Hmisc)
library(dplyr)
library(splines)
library(scales)
library(tidyr)



## ----data----------------------------------------------------------------------------------------------------------------------
adms<-read.csv("..........")
jobs<-read.csv("..........")
pubs<-read.csv("..........")
TTD<-read.csv("..........")



## ------------------------------------------------------------------------------------------------------------------------------
#factor variables
adms$Institution=factor(adms$Institution,levels = unique(adms$Institution))
levels(adms$Institution)

adms$Year.F=adms$Year
adms$Year.F<-factor(adms$Year,levels = unique(adms$Year.F))
levels(adms$Year.F)

adms$Period<-factor(adms$Period,levels = unique(adms$Period))
levels(adms$Period)
table(adms$Period)

# MSTP vs non MSTP variable
adms$MSTP <- ifelse(adms$Institution %in% c("A", "B", "C", "D"),
                      "yes",
                      "no")
adms$MSTP <- factor(adms$MSTP)
table(adms$MSTP)



## ------------------------------------------------------------------------------------------------------------------------------

## Basic summary statistics + SD

# Keep numeric columns only
num_df <- adms[ , sapply(adms, is.numeric), drop = FALSE]

# Treat Inf/-Inf/NaN as NA before summarizing
num_df[] <- lapply(num_df, function(x) { 
  x[is.infinite(x) | is.nan(x)] <- NA
  x
})

core_names <- c("Min.", "1st Qu.", "Median", "Mean", "3rd Qu.", "Max.")

summary_table <- do.call(rbind, lapply(names(num_df), function(v) {
  x <- num_df[[v]]
  s <- summary(x)
  core_vals <- as.numeric(s[core_names])
  na_cnt <- if ("NA's" %in% names(s)) as.numeric(s["NA's"]) else 0
  
  # Compute SD with NA removed
  sd_val <- stats::sd(x, na.rm = TRUE)
  
  # Insert SD right after Mean
  mean_idx <- match("Mean", core_names)          # index of "Mean" in core_names
  vals_with_sd <- append(core_vals, sd_val, after = mean_idx - 1)
  names_with_sd <- append(core_names, "SD", after = mean_idx - 1)
  
  # Build row
  data.frame(variable = v,
             t(vals_with_sd),
             NA_count = na_cnt,
             check.names = FALSE)
}))

# Set column names (variable + the stats incl. SD + NA_count)
colnames(summary_table) <- c("variable",
                             append(core_names, "SD", after = match("Mean", core_names) - 1),
                             "NA_count")


## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(received_total ~ Period, data = adms)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(received_total ~ Period, data = adms)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(received_total ~ Period, data = adms)
pairwise.wilcox.test(adms$received_total, adms$Period, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(received_total ~ Period, data = adms)
welch_fit
pairwise.t.test(adms$received_total,adms$Period,p.adjust.method = "BH", pool.sd = FALSE)

#Visualization: Mean ± 95% CI
ggplot(adms, aes(x = Period, y = received_total)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "Period",
    y = "Mean number received"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(adms, aes(x = Period, y = received_total)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "Period",
    y = "Number of received"
  ) +
  theme_minimal()


## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(accepted_total ~ Period, data = adms)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(accepted_total ~ Period, data = adms)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(accepted_total ~ Period, data = adms)
pairwise.wilcox.test(adms$accepted_total, adms$Period, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(accepted_total ~ Period, data = adms)
welch_fit
pairwise.t.test(adms$accepted_total,adms$Period,p.adjust.method = "BH", pool.sd = FALSE)

#Visualization: Mean ± 95% CI
ggplot(adms, aes(x = Period, y = accepted_total)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "Period",
    y = "Mean number accepted"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(adms, aes(x = Period, y = accepted_total)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "Period",
    y = "Number accepted"
  ) +
  theme_minimal()


## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(matriculated_total ~ Period, data = adms)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(matriculated_total ~ Period, data = adms)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(matriculated_total ~ Period, data = adms)
pairwise.wilcox.test(adms$matriculated_total, adms$Period, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(matriculated_total ~ Period, data = adms)
welch_fit
pairwise.t.test(adms$matriculated_total,adms$Period,p.adjust.method = "BH", pool.sd = FALSE)

#Visualization: Mean ± 95% CI
ggplot(adms, aes(x = Period, y = matriculated_total)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "Period",
    y = "Mean number matriculated"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(adms, aes(x = Period, y = matriculated_total)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "Period",
    y = "Number matriculated"
  ) +
  theme_minimal()


## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(received_total ~ MSTP, data = adms)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(received_total ~ MSTP, data = adms)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(received_total ~ MSTP, data = adms)
pairwise.wilcox.test(adms$received_total, adms$MSTP, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(received_total ~ MSTP, data = adms)
welch_fit
pairwise.t.test(adms$received_total,adms$MSTP,p.adjust.method = "BH", pool.sd = FALSE)

#Visualization: Mean ± 95% CI
ggplot(adms, aes(x = MSTP, y = received_total)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "MSTP",
    y = "Mean number received"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(adms, aes(x = MSTP, y = received_total)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "MSTP",
    y = "Number of received"
  ) +
  theme_minimal()


## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(accepted_total ~ MSTP, data = adms)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(accepted_total ~ MSTP, data = adms)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(accepted_total ~ MSTP, data = adms)
pairwise.wilcox.test(adms$accepted_total, adms$MSTP, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(accepted_total ~ MSTP, data = adms)
welch_fit
pairwise.t.test(adms$accepted_total,adms$MSTP,p.adjust.method = "BH", pool.sd = FALSE)

aggregate(accepted_total ~ MSTP, data = adms, FUN = mean)

#Visualization: Mean ± 95% CI
ggplot(adms, aes(x = MSTP, y = accepted_total)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "MSTP",
    y = "Mean number accepted"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(adms, aes(x = MSTP, y = accepted_total)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "MSTP",
    y = "Number accepted"
  ) +
  theme_minimal()



## ------------------------------------------------------------------------------------------------------------------------------
# Function to compute mean and 95% CI
mean_ci <- function(x) {
  m <- mean(x, na.rm = TRUE)
  n <- sum(!is.na(x))
  se <- sd(x, na.rm = TRUE) / sqrt(n)
  ci <- qt(0.975, df = n - 1) * se
  c(mean = m, lower = m - ci, upper = m + ci)
}

# Apply aggregate
res <- aggregate(accepted_total ~ MSTP, data = adms, FUN = mean_ci)

# Convert to a clean data frame
res_out <- data.frame(
  MSTP = res$MSTP,
  mean = res$accepted_total[, "mean"],
  lower_95CI = res$accepted_total[, "lower"],
  upper_95CI = res$accepted_total[, "upper"]
)

res_out


## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(matriculated_total ~ MSTP, data = adms)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(matriculated_total ~ MSTP, data = adms)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(matriculated_total ~ MSTP, data = adms)
pairwise.wilcox.test(adms$matriculated_total, adms$MSTP, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(matriculated_total ~ MSTP, data = adms)
welch_fit
pairwise.t.test(adms$matriculated_total,adms$MSTP,p.adjust.method = "BH", pool.sd = FALSE)

#Visualization: Mean ± 95% CI
ggplot(adms, aes(x = MSTP, y = matriculated_total)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "MSTP",
    y = "Mean number matriculated"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(adms, aes(x = MSTP, y = matriculated_total)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "MSTP",
    y = "Number matriculated"
  ) +
  theme_minimal()


## ------------------------------------------------------------------------------------------------------------------------------
# prepare the cumulative data by MSTP
adms_cum <- adms %>%
  arrange(MSTP, Year) %>%
  group_by(MSTP) %>%
  mutate(
    cum_matriculated = cumsum(coalesce(matriculated_total, 0))
  ) %>%
  ungroup()

ggplot(adms_cum, aes(x = Year, y = cum_matriculated, color = MSTP)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = c("no" = "black", "yes" = "gray60")) +
  labs(
    x = "Year",
    y = "# Matriculated",
    color = "MSTP"
  ) +
  theme_classic(base_size = 20) +
  theme(
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 18),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.position = c(0.05, 0.95),
    legend.justification = c(0, 1),
    legend.background = element_rect(
      fill = "white",
      color = "black"
    )
  )



## ------------------------------------------------------------------------------------------------------------------------------

dim(jobs)
#delete deceased individual (ID=94)
jobs<-jobs[-94,]
str(jobs)


#factor variables
jobs$Institution=factor(jobs$Institution,levels = unique(jobs$Institution))
levels(jobs$Institution)

jobs$Year.grad=jobs$year.graduated.with.both.degrees

jobs$Period<-factor(jobs$period,levels = unique(jobs$period))
levels(jobs$Period)
table(jobs$Period)

# Vector of labels in code order
career_labels <- c(
  "Academia tenure track",
  "Academia non-tenure track",
  "Advanced training - postdoctoral",
  "Internship",
  "Advanced training - residency",
  "Advanced training - other",
  "Business, industry",
  "Non-profit",
  "Government",
  "Self-employment, other",
  "Clinical practice",
  "Unreported"
)

jobs$first<- factor(jobs$First.position.after.graduation,
                      levels = 1:12,
                      labels = career_labels)
levels(jobs$first)
table(jobs$first)

jobs$current<- factor(jobs$Current.or.last.known.employment.as.of.March.2025,
                    levels = 1:12,
                    labels = career_labels)
levels(jobs$current)
table(jobs$current)

jobs$academic.ever<-factor(jobs$Did.the.trainee.ever.have.an.academic.position, levels=c("yes","no"),labels=c("yes","no"))
levels(jobs$academic.ever)
table(jobs$academic.ever)

jobs$NIH.ever<-factor(jobs$Has.the.trainee.ever.received.NIH.funding.as.PI, levels=c("yes","no"),labels=c("yes","no"))
levels(jobs$NIH.ever)
table(jobs$NIH.ever)



## ------------------------------------------------------------------------------------------------------------------------------

stopifnot("Institution" %in% names(jobs))

# Identify categorical columns (factor or character)
cat_cols <- c("Period", "Year.grad", "first", "current", "academic.ever", "NIH.ever")
cat_df_all <- jobs[, cat_cols, drop = FALSE]
dim(cat_df_all)
head(cat_df_all)

summarize_cat_df <- function(df_cat, group_name) {
  res <- do.call(rbind, lapply(names(df_cat), function(v) {
    x <- df_cat[[v]]
    tbl <- table(x, useNA = "ifany")    # includes NA level if present
    n_total <- length(x)
    n_nonmiss <- sum(!is.na(x))
    prop_out_of_total <- as.numeric(tbl) / n_total
    prop_out_of_non.missing <- as.numeric(tbl) / ifelse(n_nonmiss > 0, n_nonmiss, NA_real_)
    # For the NA row, set prop_nonmiss to NA
    nm <- names(tbl)
    prop_out_of_non.missing[is.na(nm)] <- NA_real_
    data.frame(Group = group_name,
               variable = v,
               level = nm,
               count = as.integer(tbl),
               prop_out_of_total = prop_out_of_total,
               prop_out_of_non.missing = prop_out_of_non.missing,
               stringsAsFactors = FALSE)
  }))
  rownames(res) <- NULL
  res
}

# Overall
overall_cat <- summarize_cat_df(cat_df_all, "Overall")

# Write to CSV
write.csv(overall_cat, "jobs_categorical_proportions_overall.csv", row.names = FALSE)



## ------------------------------------------------------------------------------------------------------------------------------


#crostabulate periods with variables
jobs$Period <- factor(jobs$Period, levels = c("1995-2010", "2011-2019", "2020-2025"))
tab <- table(jobs$first,jobs$Period)
xtabfjp<-cbind(tab, ColPct = round(prop.table(tab, 2), 3))
xtabfjp
write.csv(xtabfjp, "first_jobs_by_period.csv", row.names = TRUE)


tab <- xtabs(~ first + Period, data = jobs)

# Optional cleanup: drop empty rows/cols (if some levels are unused)
tab <- tab[rowSums(tab) > 0, colSums(tab) > 0]

# Use simulated p-values because exact method not working for this data
ft_sim <- fisher.test(tab, simulate.p.value = TRUE, B = 10000)
ft_sim$p.value
ft_sim


## ------------------------------------------------------------------------------------------------------------------------------


#crostabulate periods with variables
jobs$Period <- factor(jobs$Period, levels = c("1995-2010", "2011-2019", "2020-2025"))
tab <- table(jobs$current,jobs$Period)
xtabfjp<-cbind(tab, ColPct = round(prop.table(tab, 2), 3))
xtabfjp
write.csv(xtabfjp, "current_jobs_by_period.csv", row.names = TRUE)



tab <- xtabs(~ current + Period, data = jobs)

# Optional cleanup: drop empty rows/cols (if some levels are unused)
tab <- tab[rowSums(tab) > 0, colSums(tab) > 0]

# Use simulated p-values because exact method not working for this data
ft_sim <- fisher.test(tab, simulate.p.value = TRUE, B = 10000)
ft_sim$p.value
ft_sim


## ------------------------------------------------------------------------------------------------------------------------------

# 1) Chi-square test (2x3)
jobs$Period <- factor(jobs$Period, levels = c("1995-2010", "2011-2019", "2020-2025"))
tab <- xtabs(~ academic.ever + Period, data = jobs)
xtabfjp<-cbind(tab, ColPct = round(prop.table(tab, 2), 3))
xtabfjp

chisq.test(tab)

write.csv(xtabfjp, "academic ever_by_period.csv", row.names = TRUE)




## ------------------------------------------------------------------------------------------------------------------------------

# 1) Chi-square test (2x3)
jobs$Period <- factor(jobs$Period, levels = c("1995-2010", "2011-2019", "2020-2025"))
tab <- xtabs(~ NIH.ever + Period, data = jobs)
xtabfjp<-cbind(tab, ColPct = round(prop.table(tab, 2), 3))
xtabfjp

chisq.test(tab)


write.csv(xtabfjp, "NIH ever_by_period.csv", row.names = TRUE)



## ------------------------------------------------------------------------------------------------------------------------------

# 1) Chi-square test (2x3)
tab <- xtabs(~  NIH.ever + academic.ever, data = jobs)
# rows are NIH.ever
xtabfjp<-cbind(tab, ColPct = round(prop.table(tab, 2), 3))
xtabfjp

chisq.test(tab)

fit <- glm(NIH.ever ~ academic.ever, data = jobs, family = binomial())

# Odds ratios and 95% Wald confidence intervals
results <- exp(cbind(OR = coef(fit), confint.default(fit)))
round(results[-1, , drop = FALSE], 3)


write.csv(xtabfjp, "academic ever vs NIH award ever.csv", row.names = TRUE)





## ------------------------------------------------------------------------------------------------------------------------------

dim(pubs)
str(pubs)
table(pubs$period)

pubs$Period<-factor(pubs$period,levels = c("1973-2010", "2011-2019", "2020-2025"),labels = c("1973-2010", "2011-2019", "2020-2025"))
table(pubs$Period)

pubs$Institution=factor(pubs$Institution,levels = unique(pubs$Institution))
levels(pubs$Institution)

pubs$Year.grad=pubs$year.graduated.with.both.degrees

pubs$pubs.in.training<-pubs$No..of.publications.during.the.training.period
pubs$first.author.in.training<-pubs$No..of.first.author.publications.during.the.training.period
pubs$pubs.after.training<-pubs$No..of.publications.after.the.training.period
str(pubs)



## ------------------------------------------------------------------------------------------------------------------------------
## Basic summary statistics + SD

# Identify numerical columns 
num_cols <- c("Institution", "Period", "Year.grad", "pubs.in.training", "first.author.in.training", "pubs.after.training")
pubs <- pubs[, num_cols, drop = FALSE]
dim(pubs)
head(pubs)
num_df <- pubs[ , sapply(pubs, is.numeric), drop = FALSE]


# summarize these variables

# (Optional but robust) Treat Inf/-Inf/NaN as NA before summarizing
num_df[] <- lapply(num_df, function(x) { 
  x[is.infinite(x) | is.nan(x)] <- NA
  x
})

core_names <- c("Min.", "1st Qu.", "Median", "Mean", "3rd Qu.", "Max.")

summary_table <- do.call(rbind, lapply(names(num_df), function(v) {
  x <- num_df[[v]]
  s <- summary(x)
  core_vals <- as.numeric(s[core_names])
  na_cnt <- if ("NA's" %in% names(s)) as.numeric(s["NA's"]) else 0
  
  # Compute SD with NA removed
  sd_val <- stats::sd(x, na.rm = TRUE)
  
  # Insert SD right after Mean
  mean_idx <- match("Mean", core_names)          # index of "Mean" in core_names
  vals_with_sd <- append(core_vals, sd_val, after = mean_idx - 1)
  names_with_sd <- append(core_names, "SD", after = mean_idx - 1)
  
  # Build row
  data.frame(variable = v,
             t(vals_with_sd),
             NA_count = na_cnt,
             check.names = FALSE)
}))

# Set column names (variable + the stats incl. SD + NA_count)
colnames(summary_table) <- c("variable",
                             append(core_names, "SD", after = match("Mean", core_names) - 1),
                             "NA_count")

# Write to CSV
write.csv(summary_table, "pubs_summary_numeric.csv", row.names = FALSE)





## ------------------------------------------------------------------------------------------------------------------------------

## Summary statistics by period + Overall

stopifnot("Period" %in% names(pubs))  # ensure grouping column exists

# Identify numeric columns once (same columns used for all groups)
num_cols <- sapply(pubs, is.numeric)
num_df_all <- pubs[, num_cols, drop = FALSE]

# Helper to clean Inf/NaN and compute summary row-wise for a data.frame
summarize_numeric_df <- function(df_num) {
  # Clean Inf/NaN -> NA
  df_num[] <- lapply(df_num, function(x) { x[is.infinite(x) | is.nan(x)] <- NA; x })
  
  core_names <- c("Min.", "1st Qu.", "Median", "Mean", "3rd Qu.", "Max.")
  
  out <- do.call(rbind, lapply(names(df_num), function(v) {
    x <- df_num[[v]]
    s <- summary(x)
    core_vals <- as.numeric(s[core_names])
    sd_val    <- stats::sd(x, na.rm = TRUE)
    na_cnt    <- if ("NA's" %in% names(s)) as.numeric(s["NA's"]) else 0
    
    # Insert SD right after Mean
    mean_idx <- match("Mean", core_names)
    vals_with_sd <- append(core_vals, sd_val, after = mean_idx - 1)
    
    data.frame(variable = v, t(vals_with_sd), NA_count = na_cnt, check.names = FALSE)
  }))
  
  colnames(out) <- c("variable",
                     append(core_names, "SD", after = match("Mean", core_names) - 1),
                     "NA_count")
  rownames(out) <- NULL
  out
}

# Overall summary
overall_tbl <- summarize_numeric_df(num_df_all)
overall_tbl$Group <- "Overall"

# Per-period summaries
by_inst_list <- split(pubs, pubs$Period)
by_inst_tbls <- lapply(names(by_inst_list), function(inst) {
  df_i <- by_inst_list[[inst]][, num_cols, drop = FALSE]  # same numeric cols
  tbl  <- summarize_numeric_df(df_i)
  tbl$Group <- inst
  tbl
})

# Combine: period first, then overall (or vice versa)
summary_combined <- do.call(rbind, c(by_inst_tbls, list(overall_tbl)))
# Put Group first
summary_combined <- summary_combined[, c("Group", setdiff(names(summary_combined), "Group"))]

# Write to CSV
write.csv(summary_combined, "pubs_summary_by_period_and_overall.csv", row.names = FALSE)




## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(pubs.in.training ~ Period, data = pubs)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(pubs.in.training ~ Period, data = pubs)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(pubs.in.training ~ Period, data = pubs)
pairwise.wilcox.test(pubs$pubs.in.training, pubs$Period, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(pubs.in.training ~ Period, data = pubs)
welch_fit
pairwise.t.test(pubs$pubs.in.training,pubs$Period,p.adjust.method = "BH", pool.sd = FALSE)

#Visualization: Mean ± 95% CI
ggplot(pubs, aes(x = Period, y = pubs.in.training)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "Period",
    y = "Publications during training"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(pubs, aes(x = Period, y = pubs.in.training)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "Period",
    y = "Publications during training"
  ) +
  theme_minimal()


## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(first.author.in.training ~ Period, data = pubs)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(first.author.in.training ~ Period, data = pubs)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(first.author.in.training ~ Period, data = pubs)
pairwise.wilcox.test(pubs$first.author.in.training, pubs$Period, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(first.author.in.training ~ Period, data = pubs)
welch_fit
pairwise.t.test(pubs$first.author.in.training,pubs$Period,p.adjust.method = "BH", pool.sd = FALSE)

#Visualization: Mean ± 95% CI
ggplot(pubs, aes(x = Period, y = first.author.in.training)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "Period",
    y = "First author publications during training"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(pubs, aes(x = Period, y = first.author.in.training)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "Period",
    y = "First author publications during training"
  ) +
  theme_minimal()




## ------------------------------------------------------------------------------------------------------------------------------

dim(TTD)
TTD$Period<-factor(TTD$Period,levels = c("1990-2005","2006-2013","2014-2019"),labels = c("1990-2005","2006-2013","2014-2019"))
table(TTD$Period)

TTD$Institution=factor(TTD$Institution,levels = unique(TTD$Institution))
levels(TTD$Institution)

TTD$Year.enrolled=TTD$Year.when.enrolled

TTD$Time.to.Degree<-TTD$Time.to.Degree..both.DVM.and.PhD.
str(TTD)



## ------------------------------------------------------------------------------------------------------------------------------


## Basic summary statistics + SD (base R)

# Identify numerical columns 
num_cols <- c("Institution", "Period", "Year.enrolled", "Time.to.Degree")
TTD <- TTD[, num_cols, drop = FALSE]
dim(TTD)
head(TTD)
num_df <- TTD[ , sapply(TTD, is.numeric), drop = FALSE]


# summarize these variables

# (Optional but robust) Treat Inf/-Inf/NaN as NA before summarizing
num_df[] <- lapply(num_df, function(x) { 
  x[is.infinite(x) | is.nan(x)] <- NA
  x
})

core_names <- c("Min.", "1st Qu.", "Median", "Mean", "3rd Qu.", "Max.")

summary_table <- do.call(rbind, lapply(names(num_df), function(v) {
  x <- num_df[[v]]
  s <- summary(x)
  core_vals <- as.numeric(s[core_names])
  na_cnt <- if ("NA's" %in% names(s)) as.numeric(s["NA's"]) else 0
  
  # Compute SD with NA removed
  sd_val <- stats::sd(x, na.rm = TRUE)
  
  # Insert SD right after Mean
  mean_idx <- match("Mean", core_names)          # index of "Mean" in core_names
  vals_with_sd <- append(core_vals, sd_val, after = mean_idx - 1)
  names_with_sd <- append(core_names, "SD", after = mean_idx - 1)
  
  # Build row
  data.frame(variable = v,
             t(vals_with_sd),
             NA_count = na_cnt,
             check.names = FALSE)
}))

# Set column names (variable + the stats incl. SD + NA_count)
colnames(summary_table) <- c("variable",
                             append(core_names, "SD", after = match("Mean", core_names) - 1),
                             "NA_count")

# Write to CSV
write.csv(summary_table, "TTD_summary_numeric.csv", row.names = FALSE)




## ------------------------------------------------------------------------------------------------------------------------------

## Summary statistics by period + Overall (base R)

stopifnot("Period" %in% names(TTD))  # ensure grouping column exists

# Identify numeric columns once (same columns used for all groups)
num_cols <- sapply(TTD, is.numeric)
num_df_all <- TTD[, num_cols, drop = FALSE]

# Helper to clean Inf/NaN and compute summary row-wise for a data.frame
summarize_numeric_df <- function(df_num) {
  # Clean Inf/NaN -> NA
  df_num[] <- lapply(df_num, function(x) { x[is.infinite(x) | is.nan(x)] <- NA; x })
  
  core_names <- c("Min.", "1st Qu.", "Median", "Mean", "3rd Qu.", "Max.")
  
  out <- do.call(rbind, lapply(names(df_num), function(v) {
    x <- df_num[[v]]
    s <- summary(x)
    core_vals <- as.numeric(s[core_names])
    sd_val    <- stats::sd(x, na.rm = TRUE)
    na_cnt    <- if ("NA's" %in% names(s)) as.numeric(s["NA's"]) else 0
    
    # Insert SD right after Mean
    mean_idx <- match("Mean", core_names)
    vals_with_sd <- append(core_vals, sd_val, after = mean_idx - 1)
    
    data.frame(variable = v, t(vals_with_sd), NA_count = na_cnt, check.names = FALSE)
  }))
  
  colnames(out) <- c("variable",
                     append(core_names, "SD", after = match("Mean", core_names) - 1),
                     "NA_count")
  rownames(out) <- NULL
  out
}

# Overall summary
overall_tbl <- summarize_numeric_df(num_df_all)
overall_tbl$Group <- "Overall"

# Per-period summaries
by_inst_list <- split(TTD, TTD$Period)
by_inst_tbls <- lapply(names(by_inst_list), function(inst) {
  df_i <- by_inst_list[[inst]][, num_cols, drop = FALSE]  # same numeric cols
  tbl  <- summarize_numeric_df(df_i)
  tbl$Group <- inst
  tbl
})

# Combine: period first, then overall (or vice versa)
summary_combined <- do.call(rbind, c(by_inst_tbls, list(overall_tbl)))
# Put Group first
summary_combined <- summary_combined[, c("Group", setdiff(names(summary_combined), "Group"))]

# Write to CSV
write.csv(summary_combined, "TTD_summary_by_period_and_overall.csv", row.names = FALSE)





## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(Time.to.Degree ~ Period, data = TTD)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(Time.to.Degree ~ Period, data = TTD)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(Time.to.Degree ~ Period, data = TTD)
pairwise.wilcox.test(TTD$Time.to.Degree, TTD$Period, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(Time.to.Degree ~ Period, data = TTD)
welch_fit
pairwise.t.test(TTD$Time.to.Degree,TTD$Period,p.adjust.method = "BH", pool.sd = FALSE)

#Visualization: Mean ± 95% CI
ggplot(TTD, aes(x = Period, y = Time.to.Degree)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "Period",
    y = "Time.to.Degree"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(TTD, aes(x = Period, y = Time.to.Degree)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "Period",
    y = "Time.to.Degree"
  ) +
  theme_minimal()


## ------------------------------------------------------------------------------------------------------------------------------
## make new dataset for analysis
TTD_corrected<-TTD



## ------------------------------------------------------------------------------------------------------------------------------
# Fit ANOVA model
fit <- aov(Time.to.Degree ~ Period, data = TTD_corrected)
# ANOVA table
summary(fit)

#Assumptions
#Normality of residuals:
plot(fit, 2)
shapiro.test(residuals(fit))
#Homogeneity of variance (Levene test):
leveneTest(Time.to.Degree ~ Period, data = TTD_corrected)

##If both assumptions hold
TukeyHSD(fit)

##If either assumption does not hold
#Normality violated
#Kruskal–Wallis test (non‑parametric)
kruskal.test(Time.to.Degree ~ Period, data = TTD_corrected)
pairwise.wilcox.test(TTD_corrected$Time.to.Degree, TTD_corrected$Period, p.adjust.method = "BH")
#Variance unequal
#Welch’s ANOVA (robust to heteroskedasticity)
welch_fit <- oneway.test(Time.to.Degree ~ Period, data = TTD_corrected)
welch_fit
pairwise.t.test(TTD_corrected$Time.to.Degree,TTD_corrected$Period,p.adjust.method = "BH", pool.sd = FALSE)

#Visualization: Mean ± 95% CI
ggplot(TTD_corrected, aes(x = Period, y = Time.to.Degree)) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.15) +
  labs(
    x = "Period when enrolled",
    y = "Time.to.Degree"
  ) +
  theme_minimal()


#Visualization: Box-plot
ggplot(TTD_corrected, aes(x = Period, y = Time.to.Degree)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.6) +
  labs(
    x = "Period when enrolled",
    y = "Time.to.Degree"
  ) +
  theme_minimal()

# Visualization: Box-plot with mean shown
ggplot(TTD_corrected, aes(x = Period, y = Time.to.Degree)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.12, height = 0, alpha = 0.6, size = 2) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,        # diamond shape
    size = 4,
    fill = "red",
    color = "black",
    stroke = 1.2
  ) +
  labs(
    x = "Year when enrolled",
    y = "Time to Degree (years)"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.title   = element_text(size = 20),
    axis.text    = element_text(size = 18),
    plot.title   = element_text(size = 22, face = "bold"),
    plot.subtitle = element_text(size = 16)
  )

export.plot(file.prefix=paste("TTD by graduation period-Boxplot-Corrected dataset",sep='_'),export.formats="jpg",width=10,height=6)


