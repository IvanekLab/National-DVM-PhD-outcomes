## ----data----------------------------------------------------------------------------------------------------------------------
adms<-read.csv("....")
jobs<-read.csv("....")
pubs<-read.csv("....")
TTD<-read.csv("....")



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

dim(jobs)
#data management for received_total, accepted_total, matriculated_total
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

dim(TTD)
TTD$Period<-factor(TTD$Period,levels = c("1990-2005","2006-2013","2014-2019"),labels = c("1990-2005","2006-2013","2014-2019"))
table(TTD$Period)

TTD$Institution=factor(TTD$Institution,levels = unique(TTD$Institution))
levels(TTD$Institution)

TTD$Year.enrolled=TTD$Year.when.enrolled

TTD$Time.to.Degree<-TTD$Time.to.Degree..both.DVM.and.PhD.
str(TTD)



## ------------------------------------------------------------------------------------------------------------------------------
TTD_corrected<-TTD



## ------------------------------------------------------------------------------------------------------------------------------
TTD<-TTD_corrected
str(TTD)


## ------------------------------------------------------------------------------------------------------------------------------
library(glmmTMB)
library(performance)
library(emmeans)
library(car)
library(dplyr)
library(lme4)
library(lmerTest)


## ----countGLMM-----------------------------------------------------------------------------------------------------------------

run_count_glmm <- function(data,
                            outcome,
                            predictor,
                            random_effect,
                            covariates   = NULL) {

  # ----------------------------------------------------------
  # 0. Build formula components
  # ----------------------------------------------------------
  fixed_terms  <- paste(c(predictor, covariates), collapse = " + ")
  random_term  <- paste0("(1 | ", random_effect, ")")
  rhs          <- paste(c(fixed_terms, random_term), collapse = " + ")
  model_formula <- as.formula(paste(outcome, "~", rhs))

  cat("\n\n=============================================\n")
  cat("COUNT OUTCOME ANALYSIS:", outcome, "\n")
  cat("Predictor:    ", predictor, "\n")
  cat("Random effect:", random_effect, "\n")
  if (!is.null(covariates)) cat("Covariates:   ", paste(covariates, collapse = ", "), "\n")
  cat("Formula:      ", deparse(model_formula), "\n")
  cat("=============================================\n")

  # ----------------------------------------------------------
  # 1. Fit NB GLMM (nbinom2) — primary model
  # ----------------------------------------------------------
  cat("\n\n--- Fitting NB GLMM (nbinom2) ---\n")
  nb_model <- tryCatch(
    glmmTMB(model_formula, data = data, family = nbinom2),
    error   = function(e) { message("NB GLMM fitting error: ", conditionMessage(e)); NULL },
    warning = function(w) { message("NB GLMM fitting warning: ", conditionMessage(w))
                             suppressWarnings(glmmTMB(model_formula, data = data, family = nbinom2)) }
  )

  # ----------------------------------------------------------
  # 2. Fit Poisson GLMM — fallback if NB fails to converge
  # ----------------------------------------------------------
  cat("\n--- Fitting Poisson GLMM (fallback if NB does not converge) ---\n")
  pois_model <- tryCatch(
    glmmTMB(model_formula, data = data, family = poisson),
    error   = function(e) { message("Poisson GLMM fitting error: ", conditionMessage(e)); NULL },
    warning = function(w) { message("Poisson GLMM fitting warning: ", conditionMessage(w))
                             suppressWarnings(glmmTMB(model_formula, data = data, family = poisson)) }
  )

  # ----------------------------------------------------------
  # 3. Decide which model(s) to report
  # ----------------------------------------------------------
  # Check convergence via glmmTMB's internal convergence flag.
  # glmmTMB stores convergence information in fit$sdr$pdHess:
  #   TRUE  = Hessian is positive-definite → converged
  #   FALSE = convergence problem
  nb_converged <- !is.null(nb_model) &&
    isTRUE(nb_model$sdr$pdHess) &&
    !any(is.na(nb_model$sdr$gradient))

  pois_converged <- !is.null(pois_model) &&
    isTRUE(pois_model$sdr$pdHess) &&
    !any(is.na(pois_model$sdr$gradient))

  cat("\nNB convergence:      ", nb_converged, "\n")
  cat("Poisson convergence: ", pois_converged, "\n")

  if (!nb_converged && !pois_converged) {
    warning("Both NB and Poisson GLMMs failed to converge. ",
            "Review data, formula, and random-effect structure before proceeding.")
    return(invisible(list(nb = nb_model, poisson = pois_model)))
  }

  # Identify which models to report (always try NB first)
  models_to_report <- list()
  if (nb_converged)   models_to_report[["NB GLMM (nbinom2)"]]  <- nb_model
  if (pois_converged) models_to_report[["Poisson GLMM"]]       <- pois_model

  if (!nb_converged && pois_converged) {
    cat("\n[NOTE] NB GLMM did not converge — reporting Poisson GLMM only.",
        "\n       Interpret Poisson results cautiously; check for overdispersion (Section 6).\n")
  }

  # ----------------------------------------------------------
  # 4. Inner reporting function — applied to each converged model
  # ----------------------------------------------------------
  .report_count_model <- function(model, model_name) {

    cat("\n\n=============================================\n")
    cat("RESULTS:", model_name, "\n")
    cat("=============================================\n")

    # --- 4a. Summary ---
    cat("\n--- 1. Model summary ---\n")
    print(summary(model))

    # --- 4b. glmmTMB diagnostics for any warnings ---
    # diagnose() checks gradient, Hessian, and random-effect variance components.
    # Run early so warnings are visible alongside the summary.
    cat("\n--- 2. glmmTMB diagnostics (diagnose) ---\n")
    try(glmmTMB::diagnose(model), silent = FALSE)

    # --- 4c. Type III Wald test ---
    # car::Anova() with type = "III" gives the omnibus Wald chi-square for
    # each term. When the predictor has only two levels this reduces to the
    # standard Wald test (chi-square = z²).
    cat("\n--- 3. Type III Wald test (omnibus for multi-level predictors;",
        "\n       equivalent to standard Wald test for binary predictors) ---\n")
    try(print(car::Anova(model, type = "III")), silent = TRUE)

    # --- 4d. ICC ---
    # Proportion of total outcome variance attributable to between-institution
    # differences. Computed on the latent (link) scale via performance::icc().
    cat("\n--- 4. ICC (", random_effect, " clustering) ---\n", sep = "")
    try(print(performance::icc(model)), silent = TRUE)

    # --- 4e. Estimated marginal means + BH-adjusted pairwise contrasts ---
    # emmeans() back-transforms to the response scale (counts/rates) via
    # type = "response"; pairwise differences are on the log scale,
    # and their back-transformed version gives rate ratios.
    cat("\n--- 5. Estimated marginal means + BH-adjusted pairwise contrasts ---\n")
    cat("    Link scale: differences in log means\n")
    cat("    Response scale: estimated counts (or rates if offset supplied)\n")
    em <- try(emmeans::emmeans(model, as.formula(paste("~", predictor))), silent = TRUE)
    if (!inherits(em, "try-error")) {
      cat("\nMarginal means (link scale):\n")
      print(em)
      cat("\nMarginal means (response scale):\n")
      print(summary(em, type = "response"))
      cat("\nPairwise contrasts (BH-adjusted; link scale — differences in log means):\n")
      print(pairs(em, adjust = "BH"))
      # Response-scale contrasts = rate ratios (identical to IRR for Poisson/NB)
      cat("\nPairwise contrasts (BH-adjusted; response scale — rate ratios):\n")
      print(pairs(em, adjust = "BH", type = "response"))
    } else {
      cat("[emmeans failed — skipping marginal means]\n")
    }

    # --- 4f. IRR with Wald 95% CIs ---
    # Exponentiate fixed-effect estimates and their Wald confidence intervals.
    # For offset models these are truly incidence rate ratios; without an
    # offset they are count ratios (mean ratios).
    cat("\n--- 6. Incidence rate ratios (IRR) with Wald 95% CIs ---\n")
    try({
      coef_table  <- summary(model)$coefficients$cond      # conditional model coefficients
      est         <- coef_table[, "Estimate"]
      se          <- coef_table[, "Std. Error"]
      z_crit      <- qnorm(0.975)
      irr_table   <- data.frame(
        Term    = rownames(coef_table),
        IRR     = round(exp(est),                     3),
        CI_low  = round(exp(est - z_crit * se),       3),
        CI_high = round(exp(est + z_crit * se),       3),
        p_value = round(coef_table[, "Pr(>|z|)"],     4)
      )
      print(irr_table, row.names = FALSE)
      cat("Note: IRR = exp(beta). CIs are Wald (symmetric on log scale).\n")
      if (is.null(offset_var))
        cat("No offset supplied — these are count ratios, not incidence rate ratios.\n")
    }, silent = TRUE)

    # --- 4g. Pearson dispersion ratio ---
    # Ratio > 1 indicates more variability than the model predicts.
    # Heuristic thresholds: < 1.2 acceptable; 1.2–2 mild; > 2 problematic.
    # Overdispersion in a Poisson model is an argument for switching to NB.
    cat("\n--- 7. Overdispersion screen (Pearson dispersion ratio) ---\n")
    try({
      rp             <- residuals(model, type = "pearson")
      rdf            <- df.residual(model)
      pearson_chisq  <- sum(rp^2)
      ratio          <- pearson_chisq / rdf
      p_val          <- pchisq(pearson_chisq, df = rdf, lower.tail = FALSE)
      cat("Pearson chi-square:  ", round(pearson_chisq, 2), "\n")
      cat("Residual df:         ", rdf, "\n")
      cat("Dispersion ratio:    ", round(ratio, 3), "\n")
      cat("p-value:             ", signif(p_val, 3), "\n")
      cat("Interpretation:      ",
          if (ratio < 1.2) "No meaningful overdispersion — family appears adequate."
          else if (ratio < 2) "Mild overdispersion — monitor; NB preferred if currently using Poisson."
          else "Overdispersion detected — NB GLMM strongly preferred over Poisson.",
          "\n")
      cat("Note: Thresholds are heuristics. A ratio < 1.2 does not confirm good fit;\n",
          "      a ratio > 2 does not identify the cause (zeros, clusters, etc.).\n")
    }, silent = TRUE)

    # --- 4h. Outlier screen ---
    # Flags observations whose Pearson residual exceeds ±3 in absolute value.
    # Row indices refer to positions in the residual vector, which may differ
    # from original data row numbers if any observations were dropped by glmmTMB.
    cat("\n--- 8. Outlier screen (|Pearson residual| > 3) ---\n")
    try({
      rp       <- residuals(model, type = "pearson")
      outliers <- which(abs(rp) > 3)
      if (length(outliers) > 0) {
        cat("Potential outliers:", length(outliers), "observation(s)\n")
        print(data.frame(
          residual_vector_position = outliers,
          pearson_residual         = round(rp[outliers], 3)
        ), row.names = FALSE)
        cat("Note: Positions are in the residual vector, not necessarily original row numbers.\n")
      } else {
        cat("No observations with |Pearson residual| > 3.\n")
      }
    }, silent = TRUE)

    # --- 4i. Residual diagnostic plots ---
    # For count GLMMs, Pearson residuals need not follow a normal distribution
    # even under a correctly specified model — the Q-Q and histogram are
    # mainly useful for detecting gross departures or outliers.
    cat("\n--- 9. Residual diagnostic plots (see figures) ---\n")
    try({
      op <- par(mfrow = c(2, 2))
      on.exit(par(op), add = TRUE)   # restore par on exit even if a plot fails

      # Panel 1: Residuals vs Fitted
      plot(fitted(model), residuals(model, type = "pearson"),
           xlab = "Fitted values",
           ylab = "Pearson residuals",
           main = paste("Residuals vs Fitted —", model_name))
      abline(h = 0, lty = 2, col = "red")

      # Panel 2: Normal Q-Q of Pearson residuals
      qqnorm(residuals(model, type = "pearson"),
             main = paste("Normal Q-Q —", model_name))
      qqline(residuals(model, type = "pearson"), col = "red")

      # Panel 3: Histogram of Pearson residuals
      hist(residuals(model, type = "pearson"),
           main = paste("Histogram of Pearson residuals —", model_name),
           xlab = "Pearson residuals",
           col  = "gray80",
           border = "white")

      # Panel 4: Scale-Location (spread vs level)
      plot(fitted(model), sqrt(abs(residuals(model, type = "pearson"))),
           xlab = "Fitted values",
           ylab = expression(sqrt("|Pearson residuals|")),
           main = paste("Scale-Location —", model_name))
      abline(h = 0, lty = 2, col = "red")
    }, silent = TRUE)

    invisible(list(model = model, em = if (!inherits(em, "try-error")) em else NULL))
  }  # end .report_count_model()

  # ----------------------------------------------------------
  # 5. Run reporting for each converged model
  # ----------------------------------------------------------
  nb_out   <- if (nb_converged)   .report_count_model(nb_model,   "NB GLMM (nbinom2)") else NULL
  pois_out <- if (pois_converged) .report_count_model(pois_model, "Poisson GLMM")      else NULL

  # ----------------------------------------------------------
  # 6. AIC comparison (if both models converged)
  # ----------------------------------------------------------
  if (nb_converged && pois_converged) {
    cat("\n\n=============================================\n")
    cat("AIC COMPARISON — NB vs Poisson\n")
    cat("=============================================\n")
    aic_table <- AIC(nb_model, pois_model)
    rownames(aic_table) <- c("NB GLMM (nbinom2)", "Poisson GLMM")
    print(aic_table)
    best <- rownames(aic_table)[which.min(aic_table$AIC)]
    cat("\nLower AIC is preferred. Best-fitting model:", best, "\n")
    cat("Note: NB GLMM is generally preferred for overdispersed counts.",
        "\n      Poisson results are reported as a fallback when NB does not converge.\n")
  }

    invisible(list(
    nb      = nb_model,
    poisson = pois_model,
    em_nb   = if (!is.null(nb_out))   nb_out$em   else NULL,
    em_pois = if (!is.null(pois_out)) pois_out$em else NULL
  ))
}


## ------------------------------------------------------------------------------------------------------------------------------
# Load rlang for %||% operator
library(rlang)

# Fallback definition (in case rlang not available)
if (!exists("%||%")) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
}


## ------------------------------------------------------------------------------------------------------------------------------
# --- 1a. Received applications
m_received <-run_count_glmm(
   data          = adms,
   outcome       = "received_total",
   predictor     = "Period",
   random_effect = "Institution",
   covariates    = NULL
 ) 
m_received  


## ------------------------------------------------------------------------------------------------------------------------------
# --- 1b. Accepted applications
m_accepted<-run_count_glmm(
   data          = adms,
   outcome       = "accepted_total",
   predictor     = "Period",
   random_effect = "Institution",
   covariates    = NULL
 ) 
m_accepted


## ------------------------------------------------------------------------------------------------------------------------------
# --- 1c. Matriculated students
m_matriculated<-run_count_glmm(
   data          = adms,
   outcome       = "matriculated_total",
   predictor     = "Period",
   random_effect = "Institution",
   covariates    = NULL
 ) 
m_matriculated  



## ------------------------------------------------------------------------------------------------------------------------------
# --- 2a. Total publications during training
m_pubs <-run_count_glmm(
   data          = pubs,
   outcome       = "pubs.in.training",
   predictor     = "Period",
   random_effect = "Institution",
   covariates    = NULL
 ) 
m_pubs  


## ------------------------------------------------------------------------------------------------------------------------------
# --- 2b. First-author publications during training
m_first <-run_count_glmm(
   data          = pubs,
   outcome       = "first.author.in.training",
   predictor     = "Period",
   random_effect = "Institution",
   covariates    = NULL
 ) 
m_first  



## ----GLMMnumerical-------------------------------------------------------------------------------------------------------------
run_numerical_glmm <- function(data,
                                outcome,
                                predictor,
                                random_effect,
                                covariates = NULL) {

  # ----------------------------------------------------------
  # 0. Build formula
  # ----------------------------------------------------------
  fixed_terms   <- paste(c(predictor, covariates), collapse = " + ")
  random_term   <- paste0("(1 | ", random_effect, ")")
  rhs           <- paste(c(fixed_terms, random_term), collapse = " + ")
  model_formula <- as.formula(paste(outcome, "~", rhs))

  cat("\n\n=============================================\n")
  cat("NUMERICAL OUTCOME ANALYSIS:", outcome, "\n")
  cat("Predictor:    ", predictor, "\n")
  cat("Random effect:", random_effect, "\n")
  if (!is.null(covariates)) cat("Covariates:   ", paste(covariates, collapse = ", "), "\n")
  cat("Formula:      ", deparse(model_formula), "\n")
  cat("=============================================\n")

  # ----------------------------------------------------------
  # 1. Levene's test for homoscedasticity
  # ----------------------------------------------------------
  # Tests whether outcome variance is equal across levels of the predictor.
  # A significant result (p < 0.05) suggests heteroscedasticity, which
  # violates the LMM assumption of constant residual variance and motivates
  # fitting a heteroscedastic glmmTMB model (dispformula = ~predictor).
  cat("\n--- 1. Levene's test for homoscedasticity ---\n")
  levene_violated <- FALSE
  try({
    levene_formula <- as.formula(paste(outcome, "~", predictor))
    lev            <- car::leveneTest(levene_formula, data = data, center = median)
    print(lev)
    levene_p       <- lev[1, "Pr(>F)"]
    if (!is.na(levene_p) && levene_p < 0.05) {
      levene_violated <- TRUE
      cat("\n[NOTE] Levene's test significant (p =", round(levene_p, 4), ").",
          "\n       Heteroscedasticity likely — glmmTMB Gaussian model with",
          "\n       dispformula = ~", predictor, "will also be fitted",
          "\n       and both models compared with AIC.\n")
    } else {
      cat("\nLevene's test not significant — homoscedasticity assumption not violated.",
          "\n       LMM (lme4) is the primary model.\n")
    }
  }, silent = TRUE)

  # ----------------------------------------------------------
  # 2. Fit LMM via lme4/lmerTest — primary model
  # ----------------------------------------------------------
  # lmerTest extends lme4 to supply Satterthwaite-adjusted denominator df
  # and p-values for fixed effects, which are reported in the summary.
  cat("\n--- Fitting LMM (lme4/lmerTest) ---\n")
  lmm_model <- tryCatch(
    lmerTest::lmer(model_formula, data = data, REML = TRUE),
    error   = function(e) { message("LMM fitting error: ",   conditionMessage(e)); NULL },
    warning = function(w) { message("LMM fitting warning: ", conditionMessage(w))
                             suppressWarnings(lmerTest::lmer(model_formula, data = data,
                                                             REML = TRUE)) }
  )

  lmm_converged <- !is.null(lmm_model) &&
    length(lmm_model@optinfo$conv$lme4) == 0

  cat("LMM convergence: ", lmm_converged, "\n")

  # ----------------------------------------------------------
  # 3. Fit heteroscedastic Gaussian LMM via glmmTMB
  #    — fitted only if Levene's test is violated
  # ----------------------------------------------------------
  # dispformula = ~predictor allows residual variance to differ across
  # levels of the predictor, directly addressing the heteroscedasticity
  # flagged by Levene's test. Without dispformula the glmmTMB Gaussian
  # model assumes constant variance (identical to the LMM assumption)
  # and provides no advantage.
  glmmtmb_model     <- NULL
  glmmtmb_converged <- FALSE

  if (levene_violated) {
    cat("\n--- Fitting heteroscedastic Gaussian GLMM (glmmTMB, dispformula = ~",
        predictor, ") ---\n")
    glmmtmb_model <- tryCatch(
      glmmTMB(model_formula, data = data, family = gaussian,
              dispformula = as.formula(paste("~", predictor))),
      error   = function(e) { message("glmmTMB Gaussian fitting error: ",   conditionMessage(e)); NULL },
      warning = function(w) { message("glmmTMB Gaussian fitting warning: ", conditionMessage(w))
                               suppressWarnings(
                                 glmmTMB(model_formula, data = data, family = gaussian,
                                         dispformula = as.formula(paste("~", predictor)))
                               ) }
    )

    glmmtmb_converged <- !is.null(glmmtmb_model) &&
      isTRUE(glmmtmb_model$sdr$pdHess) &&
      !any(is.na(glmmtmb_model$sdr$gradient))

    cat("glmmTMB convergence: ", glmmtmb_converged, "\n")
  }

  # ----------------------------------------------------------
  # 4. Guard: at least one model must have converged
  # ----------------------------------------------------------
  if (!lmm_converged && !glmmtmb_converged) {
    warning("No models converged. Review data, formula, and random-effect structure.")
    return(invisible(list(lmm = lmm_model, glmmtmb = glmmtmb_model)))
  }

  # Collect converged models in reporting order (LMM first)
  models_to_report <- list()
  if (lmm_converged)     models_to_report[["LMM (lme4/lmerTest)"]]                    <- lmm_model
  if (glmmtmb_converged) models_to_report[["Gaussian GLMM (glmmTMB, heteroscedastic)"]] <- glmmtmb_model

  # ----------------------------------------------------------
  # 5. Inner reporting function — applied to each converged model
  # ----------------------------------------------------------
  .report_numerical_model <- function(model, model_name) {

    is_lmm     <- inherits(model, "lmerModLmerTest") || inherits(model, "lmerMod")
    is_glmmtmb <- inherits(model, "glmmTMB")

    cat("\n\n=============================================\n")
    cat("RESULTS:", model_name, "\n")
    cat("=============================================\n")

    # --- 5a. Summary ---
    # For LMM: fixed-effect estimates with Satterthwaite t-tests and p-values.
    # For glmmTMB: fixed-effect estimates with Wald z-tests and p-values;
    # the dispersion model coefficients show how residual variance differs
    # across predictor levels (log scale).
    cat("\n--- 2. Model summary ---\n")
    print(summary(model))

    # --- 5b. glmmTMB diagnostics (glmmTMB models only) ---
    # diagnose() checks gradient, Hessian, and variance components.
    if (is_glmmtmb) {
      cat("\n--- 3. glmmTMB diagnostics (diagnose) ---\n")
      try(glmmTMB::diagnose(model), silent = FALSE)
    }

    # --- 5c. Type III Wald test ---
    # For LMM: car::Anova() uses Satterthwaite df (F-test).
    # For glmmTMB: car::Anova() uses chi-square Wald test.
    # With a binary predictor the omnibus test reduces to the standard
    # Wald test for that single coefficient.
    cat("\n--- 4. Type III Wald test",
        "\n       (omnibus for multi-level predictors;",
        "\n       equivalent to standard Wald test for binary predictors) ---\n")
    try(print(car::Anova(model, type = "III")), silent = TRUE)

    # --- 5d. ICC ---
    # Proportion of total outcome variance attributable to between-group
    # differences in the random effect.
    cat("\n--- 5. ICC (", random_effect, " clustering) ---\n", sep = "")
    try(print(performance::icc(model)), silent = TRUE)

    # --- 5e. Estimated marginal means + BH-adjusted pairwise contrasts ---
    # For a Gaussian (identity link) model, emmeans operates on the response
    # scale directly — means are in the original outcome units and pairwise
    # contrasts are mean differences.
    cat("\n--- 6. Estimated marginal means + BH-adjusted pairwise contrasts ---\n")
    cat("    Scale: original outcome units (identity link)\n")
    cat("    Pairwise contrasts: mean differences\n")
    em <- try(emmeans::emmeans(model, as.formula(paste("~", predictor))), silent = TRUE)
    if (!inherits(em, "try-error")) {
      cat("\nMarginal means (with 95% CI):\n")
      print(em)
      cat("\nPairwise contrasts (BH-adjusted; mean differences):\n")
      print(pairs(em, adjust = "BH"))
    } else {
      cat("[emmeans failed — skipping marginal means]\n")
    }

    # --- 5f. Shapiro-Wilk test of normality (residuals) ---
    # Tests whether Pearson residuals are consistent with a normal distribution.
    # The test is reliable for n < 5000; for larger samples even trivial
    # departures become significant — rely on the Q-Q plot in that case.
    # A significant result (p < 0.05) suggests non-normality of residuals,
    # which may indicate model misspecification or the need for transformation.
    cat("\n--- 7. Shapiro-Wilk test of normality (Pearson residuals) ---\n")
    try({
      rp <- residuals(model, type = "pearson")
      if (length(rp) > 5000) {
        cat("[NOTE] n > 5000 — Shapiro-Wilk not computed; inspect Q-Q plot instead.\n")
      } else {
        sw <- shapiro.test(rp)
        print(sw)
        cat("Interpretation: ",
            if (sw$p.value >= 0.05) "No significant departure from normality."
            else "Significant departure from normality — inspect Q-Q plot and histogram.",
            "\n")
      }
    }, silent = TRUE)

    # --- 5g. Outlier screen ---
    # Flags observations whose Pearson residual exceeds ±3 in absolute value.
    # For a Gaussian model, Pearson residuals equal standardised residuals.
    # Row indices refer to positions in the residual vector.
    cat("\n--- 8. Outlier screen (|Pearson residual| > 3) ---\n")
    try({
      rp       <- residuals(model, type = "pearson")
      outliers <- which(abs(rp) > 3)
      if (length(outliers) > 0) {
        cat("Potential outliers:", length(outliers), "observation(s)\n")
        print(data.frame(
          residual_vector_position = outliers,
          pearson_residual         = round(rp[outliers], 3)
        ), row.names = FALSE)
        cat("Note: Positions are in the residual vector, not necessarily original row numbers.\n")
      } else {
        cat("No observations with |Pearson residual| > 3.\n")
      }
    }, silent = TRUE)

    # --- 5h. Residual diagnostic plots ---
    # For a Gaussian model, Pearson residuals should approximate normality
    # and show no pattern against fitted values if the model is well specified.
    cat("\n--- 9. Residual diagnostic plots (see figures) ---\n")
    try({
      op <- par(mfrow = c(2, 2))
      on.exit(par(op), add = TRUE)

      # Panel 1: Residuals vs Fitted
      plot(fitted(model), residuals(model, type = "pearson"),
           xlab = "Fitted values",
           ylab = "Pearson residuals",
           main = paste("Residuals vs Fitted —", model_name))
      abline(h = 0, lty = 2, col = "red")

      # Panel 2: Normal Q-Q
      # Departures from the line suggest non-normality of residuals.
      qqnorm(residuals(model, type = "pearson"),
             main = paste("Normal Q-Q —", model_name))
      qqline(residuals(model, type = "pearson"), col = "red")

      # Panel 3: Histogram of Pearson residuals
      hist(residuals(model, type = "pearson"),
           main   = paste("Histogram of Pearson residuals —", model_name),
           xlab   = "Pearson residuals",
           col    = "gray80",
           border = "white")

      # Panel 4: Scale-Location
      # A flat loess line suggests constant variance (homoscedasticity).
      plot(fitted(model), sqrt(abs(residuals(model, type = "pearson"))),
           xlab = "Fitted values",
           ylab = expression(sqrt("|Pearson residuals|")),
           main = paste("Scale-Location —", model_name))
      abline(h = 0, lty = 2, col = "red")
    }, silent = TRUE)

    invisible(list(model = model, em = if (!inherits(em, "try-error")) em else NULL))
  }  # end .report_numerical_model()

  # ----------------------------------------------------------
  # 6. Report each converged model
  # ----------------------------------------------------------
  lmm_out     <- if (lmm_converged)     .report_numerical_model(lmm_model,     "LMM")
else NULL
  glmmtmb_out <- if (glmmtmb_converged) .report_numerical_model(glmmtmb_model, "glmmTMB, heteroscedastic") else NULL

  # ----------------------------------------------------------
  # 7. AIC comparison (if both models converged)
  # ----------------------------------------------------------
  # AIC is computed on the ML (not REML) fit for the LMM so that it is
  # comparable with the glmmTMB likelihood. lme4::lmer is refitted with
  # REML = FALSE for this purpose only; the REML fit is used for inference.
  if (lmm_converged && glmmtmb_converged) {
    cat("\n\n=============================================\n")
    cat("AIC COMPARISON — LMM vs Gaussian GLMM (glmmTMB, heteroscedastic)\n")
    cat("=============================================\n")
    lmm_ml <- tryCatch(
      lmerTest::lmer(model_formula, data = data, REML = FALSE),
      error = function(e) { message("Could not refit LMM with ML for AIC: ",
                                    conditionMessage(e)); NULL }
    )
    if (!is.null(lmm_ml)) {

      # Compute each value independently and print immediately —
      # avoids silent NA from cross-class dispatch in a combined AIC() call
      cat("\nLMM (lme4/lmerTest) — ML fit:\n")
      cat("  logLik: ", tryCatch(as.numeric(logLik(lmm_ml)),  error = function(e) "failed"), "\n")
      cat("  df:     ", tryCatch(attr(logLik(lmm_ml), "df"),  error = function(e) "failed"), "\n")
      cat("  AIC:    ", tryCatch(AIC(lmm_ml),                 error = function(e) "failed"), "\n")

      cat("\nGaussian GLMM (glmmTMB, heteroscedastic):\n")
      cat("  logLik: ", tryCatch(as.numeric(logLik(glmmtmb_model)),  error = function(e) "failed"), "\n")
      cat("  df:     ", tryCatch(attr(logLik(glmmtmb_model), "df"),  error = function(e) "failed"), "\n")
      cat("  AIC:    ", tryCatch(AIC(glmmtmb_model),                 error = function(e) "failed"), "\n")

      # Compare only if both AIC values are numeric
      aic_lmm     <- tryCatch(AIC(lmm_ml),          error = function(e) NA)
      aic_glmmtmb <- tryCatch(AIC(glmmtmb_model),   error = function(e) NA)

      if (!is.na(aic_lmm) && !is.na(aic_glmmtmb)) {
        best <- if (aic_lmm < aic_glmmtmb) "LMM (lme4/lmerTest) — ML fit" else
                                            "Gaussian GLMM (glmmTMB, heteroscedastic)"
        cat("\nLower AIC is preferred. Best-fitting model:", best, "\n")
      } else {
        cat("\n[WARNING] One or both AIC values could not be computed — comparison unreliable.\n")
      }
      cat("\nNote: LMM was refitted with REML = FALSE solely for AIC comparison.\n",
            "      All inference above uses the REML fit.\n")
    } else {
      cat("[AIC comparison skipped — LMM ML refit failed]\n")
    }
  }
  invisible(list(
    lmm        = lmm_model,
    glmmtmb    = glmmtmb_model,
    em_lmm     = if (!is.null(lmm_out))     lmm_out$em     else NULL,
    em_glmmtmb = if (!is.null(glmmtmb_out)) glmmtmb_out$em else NULL
  ))
}


## ------------------------------------------------------------------------------------------------------------------------------
m_ttd_lmm <- run_numerical_glmm(
   data          = TTD_corrected,
   outcome       = "Time.to.Degree",
   predictor     = "Period",
   random_effect = "Institution",
   covariates    = NULL
 )
 m_ttd_lmm$lmm
 m_ttd_lmm$glmmtmb   # NULL if Levene's test was not violated


## ------------------------------------------------------------------------------------------------------------------------------

run_binary_glmm <- function(data,
                             outcome,
                             predictor,
                             random_effect,
                             covariates = NULL) {

  # ----------------------------------------------------------
  # 0. Formulae
  # ----------------------------------------------------------
  fixed_terms  <- paste(c(predictor, covariates), collapse = " + ")
  glmm_formula <- as.formula(paste(outcome, "~", fixed_terms,
                                   "+ (1 |", random_effect, ")"))
  glm_formula  <- as.formula(paste(outcome, "~", fixed_terms))

  # ----------------------------------------------------------
  # 1. Fit Logistic GLMM
  # ----------------------------------------------------------
  cat("\n\n=============================================\n")
  cat("LOGISTIC GLMM\n")
  cat("=============================================\n")

  glmm_model <- tryCatch(
    glmmTMB(glmm_formula, data = data, family = binomial(link = "logit")),
    error   = function(e) { message("GLMM error: ",   conditionMessage(e)); NULL },
    warning = function(w) { message("GLMM warning: ", conditionMessage(w))
      suppressWarnings(glmmTMB(glmm_formula, data = data,
                               family = binomial(link = "logit"))) }
  )

  glmm_converged <- !is.null(glmm_model) &&
    isTRUE(glmm_model$sdr$pdHess) && !any(is.na(glmm_model$sdr$gradient))
  cat("Convergence:", glmm_converged, "\n")

  if (glmm_converged) {

    # 1a. Summary
    cat("\n--- 1. Model summary ---\n")
    print(summary(glmm_model))

    # 1b. diagnose() — checks gradient, Hessian, random-effect variance;
    #     most relevant for GLMM where convergence issues are more common
    cat("\n--- 2. glmmTMB diagnostics ---\n")
    try(glmmTMB::diagnose(glmm_model), silent = FALSE)

    # 1c. Type III Wald test
    # With a binary predictor this reduces to the standard Wald test (chi-square = z²)
    cat("\n--- 3. Type III Wald test ---\n")
    try(print(car::Anova(glmm_model, type = "III")), silent = FALSE)
    

    # 1d. ICC — meaningful only when a random effect is present
    cat("\n--- 4. ICC (", random_effect, " clustering) ---\n", sep = "")
    try(print(performance::icc(glmm_model)), silent = TRUE)

    # 1e. Marginal means + BH pairwise contrasts
    cat("\n--- 5. Marginal means + BH-adjusted pairwise contrasts ---\n")
    em_glmm <- try(emmeans::emmeans(glmm_model,
                                    as.formula(paste("~", predictor))),
                   silent = TRUE)
    if (!inherits(em_glmm, "try-error")) {
      cat("\nLink scale (log-odds):\n")
      print(em_glmm)
      cat("\nResponse scale (predicted probabilities):\n")
      print(summary(em_glmm, type = "response"))
      cat("\nPairwise contrasts — link scale (log-odds differences):\n")
      print(pairs(em_glmm, adjust = "BH"))
      cat("\nPairwise contrasts — response scale (differences in proportions):\n")
      print(pairs(regrid(em_glmm, transform = "response"), adjust = "BH"))
    }

    # 1f. Odds ratios with Wald 95% CIs
    cat("\n--- 6. Odds ratios (OR) with Wald 95% CIs ---\n")
    try({
      ct  <- summary(glmm_model)$coefficients$cond
      z   <- qnorm(0.975)
      print(data.frame(
        Term    = rownames(ct),
        OR_GLMM      = round(exp(ct[, "Estimate"]),                          3),
        CI_low  = round(exp(ct[, "Estimate"] - z * ct[, "Std. Error"]), 3),
        CI_high = round(exp(ct[, "Estimate"] + z * ct[, "Std. Error"]), 3),
        p_value = round(ct[, "Pr(>|z|)"], 4)
      ), row.names = FALSE)
    }, silent = FALSE)

    # 1g. Residual plots
    # Pearson residuals for a binomial GLMM are discrete — Q-Q and histogram
    # are retained for outlier detection only; residuals vs fitted and
    # scale-location are the primary fit checks
    cat("\n--- 7. Residual diagnostic plots (see figures) ---\n")
    try({
      op <- par(mfrow = c(2, 2))
      on.exit(par(op), add = TRUE)
      plot(fitted(glmm_model), residuals(glmm_model, type = "pearson"),
           xlab = "Fitted (predicted probability)", ylab = "Pearson residuals",
           main = "Residuals vs Fitted — GLMM")
      abline(h = 0, lty = 2, col = "red")
      qqnorm(residuals(glmm_model, type = "pearson"), main = "Normal Q-Q — GLMM")
      qqline(residuals(glmm_model, type = "pearson"), col = "red")
      hist(residuals(glmm_model, type = "pearson"),
           main = "Histogram — GLMM", xlab = "Pearson residuals",
           col = "gray80", border = "white")
      plot(fitted(glmm_model), sqrt(abs(residuals(glmm_model, type = "pearson"))),
           xlab = "Fitted (predicted probability)",
           ylab = expression(sqrt("|Pearson residuals|")),
           main = "Scale-Location — GLMM")
      abline(h = 0, lty = 2, col = "red")
    }, silent = TRUE)

    # 1h. Outlier screen
    cat("\n--- 8. Outlier screen (|Pearson residual| > 3) ---\n")
    try({
      rp       <- residuals(glmm_model, type = "pearson")
      outliers <- which(abs(rp) > 3)
      if (length(outliers) > 0) {
        cat("Potential outliers:", length(outliers), "observation(s)\n")
        print(data.frame(position         = outliers,
                         pearson_residual = round(rp[outliers], 3)),
              row.names = FALSE)
      } else {
        cat("No observations with |Pearson residual| > 3.\n")
      }
    }, silent = TRUE)

  } else {
    cat("[GLMM did not converge — skipping GLMM results]\n")
  }

  # ----------------------------------------------------------
  # 2. Fit standard Logistic GLM
  # ----------------------------------------------------------
  cat("\n\n=============================================\n")
  cat("LOGISTIC GLM (no random effect)\n")
  cat("=============================================\n")

  glm_model <- tryCatch(
    glmmTMB(glm_formula, data = data, family = binomial(link = "logit")),
    error   = function(e) { message("GLM error: ",   conditionMessage(e)); NULL },
    warning = function(w) { message("GLM warning: ", conditionMessage(w))
      suppressWarnings(glmmTMB(glm_formula, data = data,
                               family = binomial(link = "logit"))) }
  )

  glm_converged <- !is.null(glm_model) &&
    isTRUE(glm_model$sdr$pdHess) && !any(is.na(glm_model$sdr$gradient))
  cat("Convergence:", glm_converged, "\n")

  if (glm_converged) {

    # 2a. Summary
    cat("\n--- 1. Model summary ---\n")
    print(summary(glm_model))

    # 2b. Type III Wald test
    # diagnose() omitted — no random-effect structure to check in GLM
    # With a binary predictor this reduces to the standard Wald test (chi-square = z²)
    cat("\n--- 2. Type III Wald test ---\n")
    try(print(car::Anova(glm_model, type = "III")), silent = FALSE)
    

    # 2c. Marginal means + BH pairwise contrasts
    cat("\n--- 3. Marginal means + BH-adjusted pairwise contrasts ---\n")
    em_glm <- try(emmeans::emmeans(glm_model,
                                   as.formula(paste("~", predictor))),
                  silent = TRUE)
    if (!inherits(em_glm, "try-error")) {
      cat("\nLink scale (log-odds):\n")
      print(em_glm)
      cat("\nResponse scale (predicted probabilities):\n")
      print(summary(em_glm, type = "response"))
      cat("\nPairwise contrasts — link scale (log-odds differences):\n")
      print(pairs(em_glm, adjust = "BH"))
      cat("\nPairwise contrasts — response scale (differences in proportions):\n")
      print(pairs(regrid(em_glm, transform = "response"), adjust = "BH"))
    }

    # 2d. Odds ratios with Wald 95% CIs
    cat("\n--- 4. Odds ratios (OR) with Wald 95% CIs ---\n")
    try({
      ct  <- summary(glm_model)$coefficients$cond
      z   <- qnorm(0.975)
      print(data.frame(
        Term    = rownames(ct),
        OR_GLM      = round(exp(ct[, "Estimate"]),                          3),
        CI_low  = round(exp(ct[, "Estimate"] - z * ct[, "Std. Error"]), 3),
        CI_high = round(exp(ct[, "Estimate"] + z * ct[, "Std. Error"]), 3),
        p_value = round(ct[, "Pr(>|z|)"], 4)
      ), row.names = FALSE)
    }, silent = FALSE)

    # 2e. Overdispersion screen — more relevant for GLM since the random
    #     effect in the GLMM absorbs between-cluster heterogeneity that
    #     would otherwise inflate the dispersion ratio
    cat("\n--- 5. Overdispersion screen (Pearson dispersion ratio) ---\n")
    try({
      rp    <- residuals(glm_model, type = "pearson")
      rdf   <- df.residual(glm_model)
      ratio <- sum(rp^2) / rdf
      cat("Dispersion ratio:", round(ratio, 3), "\n")
      cat("Interpretation:  ",
          if (ratio < 1.2) "No meaningful overdispersion."
          else if (ratio < 2) "Mild overdispersion."
          else "Overdispersion detected — consider GLMM or alternative family.", "\n")
    }, silent = TRUE)

    # 2f. Residual plots
    # Pattern in GLM residuals vs fitted is evidence for unmodelled
    # clustering, supporting use of the GLMM
    cat("\n--- 6. Residual diagnostic plots (see figures) ---\n")
    try({
      op <- par(mfrow = c(2, 2))
      on.exit(par(op), add = TRUE)
      plot(fitted(glm_model), residuals(glm_model, type = "pearson"),
           xlab = "Fitted (predicted probability)", ylab = "Pearson residuals",
           main = "Residuals vs Fitted — GLM")
      abline(h = 0, lty = 2, col = "red")
      qqnorm(residuals(glm_model, type = "pearson"), main = "Normal Q-Q — GLM")
      qqline(residuals(glm_model, type = "pearson"), col = "red")
      hist(residuals(glm_model, type = "pearson"),
           main = "Histogram — GLM", xlab = "Pearson residuals",
           col = "gray80", border = "white")
      plot(fitted(glm_model), sqrt(abs(residuals(glm_model, type = "pearson"))),
           xlab = "Fitted (predicted probability)",
           ylab = expression(sqrt("|Pearson residuals|")),
           main = "Scale-Location — GLM")
      abline(h = 0, lty = 2, col = "red")
    }, silent = TRUE)

    # 2g. Outlier screen
    cat("\n--- 7. Outlier screen (|Pearson residual| > 3) ---\n")
    try({
      rp       <- residuals(glm_model, type = "pearson")
      outliers <- which(abs(rp) > 3)
      if (length(outliers) > 0) {
        cat("Potential outliers:", length(outliers), "observation(s)\n")
        print(data.frame(position         = outliers,
                         pearson_residual = round(rp[outliers], 3)),
              row.names = FALSE)
      } else {
        cat("No observations with |Pearson residual| > 3.\n")
      }
    }, silent = TRUE)

  } else {
    cat("[GLM did not converge — skipping GLM results]\n")
  }

  # ----------------------------------------------------------
  # 3. AIC comparison
  # ----------------------------------------------------------
  if (glmm_converged && glm_converged) {
    cat("\n\n=============================================\n")
    cat("AIC COMPARISON — Logistic GLMM vs Logistic GLM\n")
    cat("=============================================\n")

    cat("\nLogistic GLMM:\n")
    cat("  logLik:", tryCatch(as.numeric(logLik(glmm_model)), error = function(e) "failed"), "\n")
    cat("  df:    ", tryCatch(attr(logLik(glmm_model), "df"), error = function(e) "failed"), "\n")
    cat("  AIC:   ", tryCatch(AIC(glmm_model),                error = function(e) "failed"), "\n")

    cat("\nLogistic GLM:\n")
    cat("  logLik:", tryCatch(as.numeric(logLik(glm_model)),  error = function(e) "failed"), "\n")
    cat("  df:    ", tryCatch(attr(logLik(glm_model),  "df"), error = function(e) "failed"), "\n")
    cat("  AIC:   ", tryCatch(AIC(glm_model),                 error = function(e) "failed"), "\n")

    aic_glmm <- tryCatch(AIC(glmm_model), error = function(e) NA)
    aic_glm  <- tryCatch(AIC(glm_model),  error = function(e) NA)

    if (!is.na(aic_glmm) && !is.na(aic_glm)) {
      best <- if (aic_glmm < aic_glm) "Logistic GLMM" else "Logistic GLM"
      cat("\nLower AIC is preferred. Best-fitting model:", best, "\n")
      cat("Note: lower AIC for GLMM indicates clustering by", random_effect,
          "meaningfully improves fit.\n")
    } else {
      cat("\n[WARNING] One or both AIC values unavailable.\n")
    }
  }

    invisible(list(
    glmm    = glmm_model,
    glm     = glm_model,
    em_glmm = if (exists("em_glmm") && !inherits(em_glmm, "try-error")) em_glmm else NULL,
    em_glm  = if (exists("em_glm")  && !inherits(em_glm,  "try-error")) em_glm  else NULL
  ))
}


## ------------------------------------------------------------------------------------------------------------------------------
# Ensure binary outcomes are correctly coded as 0/1 factors
# (yes = 1, no = 0 for interpretability)
jobs$academic.ever <- factor(jobs$academic.ever, levels = c("no", "yes"))
jobs$NIH.ever      <- factor(jobs$NIH.ever,      levels = c("no", "yes"))


## ------------------------------------------------------------------------------------------------------------------------------
 m_nih <- run_binary_glmm(
   data          = jobs,
   outcome       = "NIH.ever",       # 0/1 integer or two-level factor
   predictor     = "Period",
   random_effect = "Institution",
   covariates    = NULL  # or NULL
 )
 m_nih$glmm
 m_nih$glm



## ------------------------------------------------------------------------------------------------------------------------------
 m_nih_acad <- run_binary_glmm(
   data          = jobs,
   outcome       = "NIH.ever",       # 0/1 integer or two-level factor
   predictor     = "academic.ever",
   random_effect = "Institution",
   covariates    = NULL  # or NULL
 )
 m_nih_acad$glmm
 m_nih_acad$glm



## ------------------------------------------------------------------------------------------------------------------------------
 m_nih_acad <- run_binary_glmm(
   data          = jobs,
   outcome       = "NIH.ever",       # 0/1 integer or two-level factor
   predictor     = "academic.ever",
   random_effect = "Institution",
   covariates    = "Period"  # or NULL
 )
 m_nih_acad$glmm
 m_nih_acad$glm



## ------------------------------------------------------------------------------------------------------------------------------
library(mclogit)

m_first_pos <- mblogit(
  first ~ Period,
  random = ~ 1 | Institution,
  data = jobs
)
cat("\n--- Multinomial GLMM: first position ~ Period ---\n")
print(summary(m_first_pos))

# Wald test for overall Period effect
cat("\n--- Omnibus test (Wald) for Period on first position ---\n")
print(car::Anova(m_first_pos, type = "III"))



## ------------------------------------------------------------------------------------------------------------------------------
library(mclogit)

m_current_pos <- mblogit(
  current ~ Period,
  random = ~ 1 | Institution,
  data = jobs
)
cat("\n--- Multinomial GLMM: current position ~ Period ---\n")
print(summary(m_current_pos))

cat("\n--- Omnibus test (Wald) for Period on current position ---\n")
print(car::Anova(m_current_pos, type = "III"))


## ------------------------------------------------------------------------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(emmeans)
library(tidyr)

# Shared theme for consistency
theme_pub <- theme_classic(base_size = 18) +
  theme(
    axis.title    = element_text(size = 20),
    axis.text     = element_text(size = 16),
    plot.title    = element_text(size = 20, face = "bold"),
    plot.subtitle = element_text(size = 14),
    legend.title  = element_text(size = 16),
    legend.text   = element_text(size = 14),
    strip.text    = element_text(size = 16, face = "bold")
  )



## ------------------------------------------------------------------------------------------------------------------------------
# Model-based marginal means on the response scale
em_received <- as.data.frame(emmeans(m_received$em_nb, ~ Period, type = "response"))

p_received_b <- ggplot() +
  # Boxplot (background) — Tukey whiskers (1.5 × IQR), outliers hidden since jittered points already show them
  geom_boxplot(data = adms,
               aes(x = Period, y = received_total),
               width = 0.5, fill = "gray90", color = "gray50",
               outlier.shape = NA, alpha = 0.6) +
  # Raw data (jittered points)
  geom_jitter(data = adms,
              aes(x = Period, y = received_total),
              width = 0.15, height = 0, alpha = 0.4, size = 2,
              color = "gray40") +
  # Model-based 95% CI
  geom_errorbar(data = em_received,
                aes(x = Period, ymin = asymp.LCL, ymax = asymp.UCL),
                width = 0.15, linewidth = 1.1) +
  # Model-based mean
  geom_point(data = em_received,
             aes(x = Period, y = response),
             size = 5, shape = 21, fill = "red", color = "black", stroke = 1) +
  labs(
    x = "Period",
    y = "Received applications (per year)",
    title = "Received applications by period",
    subtitle = "Boxplot = raw distribution; Red = NB GLMM estimate with 95% CI"
  ) +
  theme_pub

print(p_received_b)



## ------------------------------------------------------------------------------------------------------------------------------
em_ttd <- as.data.frame(emmeans(m_ttd_lmm$lmm, ~ Period))
#em_ttd <- as.data.frame(emmeans(m_ttd_lmm$glmmtmb, ~ Period))

p_ttd_b <- ggplot() +
  # Boxplot (background); Tukey whiskers (1.5 × IQR), outliers hidden since raw data shown
  geom_boxplot(data = TTD_corrected,
               aes(x = Period, y = Time.to.Degree),
               width = 0.5, fill = "gray90", color = "gray50",
               outlier.shape = NA, alpha = 0.6) +
  # Raw data (jittered points)
  geom_jitter(data = TTD_corrected,
              aes(x = Period, y = Time.to.Degree),
              width = 0.15, height = 0, alpha = 0.4, size = 2,
              color = "gray40") +
  # Model-based 95% CI
  geom_errorbar(data = em_ttd,
                aes(x = Period, ymin = lower.CL, ymax = upper.CL),
                width = 0.15, linewidth = 1.1) +
  # Model-based mean
  geom_point(data = em_ttd,
             aes(x = Period, y = emmean),
             size = 5, shape = 21, fill = "red", color = "black", stroke = 1) +
  labs(
    x = "Period",
    y = "Time to degree (years)",
    title = "Time to degree by period",
    subtitle = "Boxplot = raw distribution; Red = LMM model estimate with 95% CI"
  ) +
  theme_pub

print(p_ttd_b)


## ------------------------------------------------------------------------------------------------------------------------------
em_pubs <- as.data.frame(emmeans(m_pubs$em_nb, ~ Period, type = "response"))

p_pubs_b <- ggplot() +
  # Boxplot (background),Tukey whiskers (1.5 × IQR), outliers hidden since raw dats shown
  geom_boxplot(data = pubs,
               aes(x = Period, y = pubs.in.training),
               width = 0.5, fill = "gray90", color = "gray50",
               outlier.shape = NA, alpha = 0.6) +
  # Raw data (jittered points)
  geom_jitter(data = pubs,
              aes(x = Period, y = pubs.in.training),
              width = 0.15, height = 0, alpha = 0.4, size = 2,
              color = "gray40") +
  # Model-based 95% CI
  geom_errorbar(data = em_pubs,
                aes(x = Period, ymin = asymp.LCL, ymax = asymp.UCL),
                width = 0.15, linewidth = 1.1) +
  # Model-based mean
  geom_point(data = em_pubs,
             aes(x = Period, y = response),
             size = 5, shape = 21, fill = "red", color = "black", stroke = 1) +
  labs(
    x = "Period",
    y = "Publication number",
    title = "Total publications during training by period",
    subtitle = "Boxplot = raw distribution; Red = NB GLMM estimate with 95% CI"
  ) +
  theme_pub

print(p_pubs_b)


## ------------------------------------------------------------------------------------------------------------------------------
em_first <- as.data.frame(emmeans(m_first$em_nb, ~ Period, type = "response"))

p_first_b <- ggplot() +
  # Boxplot (background),Tukey whiskers (1.5 × IQR), outliers hidden since raw dats shown
  geom_boxplot(data = pubs,
               aes(x = Period, y = first.author.in.training),
               width = 0.5, fill = "gray90", color = "gray50",
               outlier.shape = NA, alpha = 0.6) +
  # Raw data (jittered points)
  geom_jitter(data = pubs,
              aes(x = Period, y = first.author.in.training),
              width = 0.15, height = 0, alpha = 0.4, size = 2,
              color = "gray40") +
  # Model-based 95% CI
  geom_errorbar(data = em_first,
                aes(x = Period, ymin = asymp.LCL, ymax = asymp.UCL),
                width = 0.15, linewidth = 1.1) +
  # Model-based mean
  geom_point(data = em_first,
             aes(x = Period, y = response),
             size = 5, shape = 21, fill = "red", color = "black", stroke = 1) +
  labs(
    x = "Period",
    y = "Publication number",
    title = "First-author publications during training by period",
    subtitle = "Boxplot = raw distribution; Red = NB GLMM estimate with 95% CI"
  ) +
  theme_pub

print(p_first_b)


## ------------------------------------------------------------------------------------------------------------------------------

# --- Model-based estimated marginal probabilities ---
em_nih <- as.data.frame(emmeans(m_nih$em_glmm, ~ Period, type = "response"))
#em_nih <- as.data.frame(emmeans(m_nih$em_glm, ~ Period, type = "response"))


# Standardize column name (prob vs response across emmeans versions)
if ("response" %in% names(em_nih)) {
  em_nih <- em_nih |> dplyr::rename(prob = response)
}

# --- Order Period chronologically ---
em_nih$Period <- factor(em_nih$Period,
                        levels = c("1995-2010", "2011-2019", "2020-2025"))

# --- Plot ---
p_nih_a <- ggplot(em_nih, aes(x = Period, y = prob)) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                width = 0.1, linewidth = 1.1) +
  geom_point(size = 5, shape = 21, fill = "red", color = "black", stroke = 1) +
  scale_y_continuous(labels = scales::percent,
                     limits = c(0, 0.75),
                     breaks = seq(0, 0.75, 0.25)) +
  labs(
    x = "Period",
    y = "P(ever received NIH funding)",
    title = "Ever received NIH funding by period",
    subtitle = "Logistic GLMM estimated marginal probabilities with 95% CI"
  ) +
  theme_pub

print(p_nih_a)



## ------------------------------------------------------------------------------------------------------------------------------
setwd(dir.figures)
save_figs <- TRUE   # set TRUE to save
if (save_figs) {
  ggsave("fig_received_by_period_B.png", p_received_b, width = 10, height = 6, dpi = 300)
  ggsave("fig_ttd_by_period_B.png",      p_ttd_b,      width = 10, height = 6, dpi = 300)
  ggsave("fig_pubs_by_period_B.png",     p_pubs_b,     width = 10, height = 6, dpi = 300)
  ggsave("fig_first_pubs_by_period_B.png",p_first_b,     width = 10, height = 6, dpi = 300)
  ggsave("fig_nih_by_period_A.png",      p_nih_a,      width = 10, height = 6, dpi = 300)
}



## ------------------------------------------------------------------------------------------------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)


## ------------------------------------------------------------------------------------------------------------------------------
inst_summary <- adms |>
  group_by(Institution, MSTP) |>
  summarise(
    n_years            = sum(!is.na(received_total)),  # number of years contributed
    mean_received      = mean(received_total,     na.rm = TRUE),
    mean_accepted      = mean(accepted_total,     na.rm = TRUE),
    mean_matriculated  = mean(matriculated_total, na.rm = TRUE),
    median_received    = median(received_total,     na.rm = TRUE),
    median_accepted    = median(accepted_total,     na.rm = TRUE),
    median_matriculated = median(matriculated_total, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n--- Institution-level summary ---\n")
print(inst_summary)


## ------------------------------------------------------------------------------------------------------------------------------
# Wrapper for a single outcome
compare_mstp <- function(data, outcome_col, outcome_label) {

  x_yes <- data[[outcome_col]][data$MSTP == "yes"]
  x_no  <- data[[outcome_col]][data$MSTP == "no"]

  cat("\n=============================================\n")
  cat("OUTCOME:", outcome_label, "\n")
  cat("=============================================\n")

  cat("\nMSTP = yes (n =", length(x_yes), "institutions):\n")
  cat("  Values:", round(x_yes, 2), "\n")
  cat("  Mean =", round(mean(x_yes), 2),
      " Median =", round(median(x_yes), 2),
      " SD =", round(sd(x_yes), 2), "\n")

  cat("\nMSTP = no (n =", length(x_no), "institutions):\n")
  cat("  Values:", round(x_no, 2), "\n")
  cat("  Mean =", round(mean(x_no), 2),
      " Median =", round(median(x_no), 2),
      " SD =", round(sd(x_no), 2), "\n")

  cat("\nMean difference (yes - no) =", round(mean(x_yes) - mean(x_no), 2), "\n")
  cat("Median difference (yes - no) =",
      round(median(x_yes) - median(x_no), 2), "\n")

  # Primary test: exact Wilcoxon rank-sum (best for n = 9)
  cat("\n--- Wilcoxon rank-sum test (primary) ---\n")
  wt <- suppressWarnings(
    wilcox.test(x_yes, x_no, exact = TRUE, conf.int = TRUE)
  )
  print(wt)

  # Sensitivity: Welch's t-test
  cat("\n--- Welch's t-test (sensitivity check) ---\n")
  tt <- t.test(x_yes, x_no)
  print(tt)

  # Effect size: rank-biserial correlation from Wilcoxon
  U <- wt$statistic
  n1 <- length(x_yes); n2 <- length(x_no)
  rank_biserial <- 1 - (2 * U) / (n1 * n2)
  cat("\n--- Effect size ---\n")
  cat("Rank-biserial correlation (from Wilcoxon):",
      round(rank_biserial, 3), "\n")
  cat("Cohen's d (from means):",
      round((mean(x_yes) - mean(x_no)) /
              sqrt(((n1 - 1) * var(x_yes) + (n2 - 1) * var(x_no)) /
                     (n1 + n2 - 2)), 3), "\n")

  invisible(list(wilcox = wt, ttest = tt))
}


## ------------------------------------------------------------------------------------------------------------------------------
res_received     <- compare_mstp(inst_summary, "mean_received",     "Mean received applications per institution")
res_accepted     <- compare_mstp(inst_summary, "mean_accepted",     "Mean accepted applications per institution")
res_matriculated <- compare_mstp(inst_summary, "mean_matriculated", "Mean matriculated students per institution")



## ------------------------------------------------------------------------------------------------------------------------------
summarize_result <- function(res, label) {

  # Helper to safely coerce to numeric and round
  safe_round <- function(x, digits = 2) {
    if (is.null(x) || length(x) == 0) return(NA_real_)
    x <- suppressWarnings(as.numeric(x))
    if (length(x) == 0 || !is.finite(x[1])) return(NA_real_)
    round(x[1], digits)
  }

  # Extract Welch's t-test mean difference (mean_x - mean_y)
  mean_diff_val <- if (!is.null(res$ttest$estimate) &&
                       length(res$ttest$estimate) == 2) {
    as.numeric(res$ttest$estimate[1] - res$ttest$estimate[2])
  } else NA_real_

  # Extract Wilcoxon Hodges-Lehmann shift (if available)
  wilcox_diff <- if (!is.null(res$wilcox$estimate)) {
    as.numeric(res$wilcox$estimate)
  } else NA_real_

  # Extract Wilcoxon CI safely
  wilcox_ci_low  <- if (!is.null(res$wilcox$conf.int)) res$wilcox$conf.int[1] else NA_real_
  wilcox_ci_high <- if (!is.null(res$wilcox$conf.int)) res$wilcox$conf.int[2] else NA_real_

  data.frame(
    outcome        = label,
    mean_diff      = safe_round(mean_diff_val),
    wilcox_diff    = safe_round(wilcox_diff),
    wilcox_CI_low  = safe_round(wilcox_ci_low),
    wilcox_CI_high = safe_round(wilcox_ci_high),
    wilcox_p       = signif(res$wilcox$p.value, 3),
    welch_t_p      = signif(res$ttest$p.value, 3),
    cohens_d       = safe_round(res$cohens_d),
    rank_biserial  = safe_round(res$rank_biserial),
    stringsAsFactors = FALSE
  )
}

final_table <- bind_rows(
  summarize_result(res_received,     "Mean received applications"),
  summarize_result(res_accepted,     "Mean accepted applications"),
  summarize_result(res_matriculated, "Mean matriculated students")
)

cat("\n\n============================================\n")
cat("SUMMARY OF INSTITUTION-LEVEL MSTP COMPARISONS (n = 9)\n")
cat("============================================\n")
print(final_table, row.names = FALSE)

# Save
setwd(dir.results); 
write.csv(final_table, "mstp_institution_level_comparisons.csv", row.names = FALSE)


## ------------------------------------------------------------------------------------------------------------------------------
final_table$wilcox_p_BH <- p.adjust(final_table$wilcox_p, method = "BH")
final_table$welch_p_BH  <- p.adjust(final_table$welch_t_p, method = "BH")

cat("\n--- With BH-adjusted p-values across the 3 outcomes ---\n")
print(final_table[, c("outcome", "wilcox_p", "wilcox_p_BH",
                      "welch_t_p", "welch_p_BH")],
      row.names = FALSE)



## ------------------------------------------------------------------------------------------------------------------------------
# Long format for faceted plotting
inst_long <- inst_summary |>
  select(Institution, MSTP,
         `Received` = mean_received,
         `Accepted` = mean_accepted,
         `Matriculated` = mean_matriculated) |>
  pivot_longer(cols = c(Received, Accepted, Matriculated),
               names_to = "Outcome", values_to = "Value") |>
  mutate(Outcome = factor(Outcome,
                          levels = c("Received", "Accepted", "Matriculated")))

# Faceted boxplot with individual institutions overlaid
p_mstp <- ggplot(inst_long, aes(x = MSTP, y = Value)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(aes(color = MSTP), width = 0.12, height = 0,
              size = 3, alpha = 0.85) +
  stat_summary(fun = mean, geom = "point",
               shape = 23, size = 4, fill = "red", color = "black") +
  facet_wrap(~ Outcome, scales = "free_y") +
  scale_color_manual(values = c("no" = "black", "yes" = "gray50")) +
  labs(
    x = "MSTP status",
    y = "Institution-level mean across years",
    title = "MSTP vs non-MSTP comparison at the institution level (n = 9)",
    subtitle = "Points = individual institutions; red diamond = group mean"
  ) +
  theme_classic(base_size = 16) +
  theme(
    strip.text     = element_text(size = 16, face = "bold"),
    axis.title     = element_text(size = 16),
    axis.text      = element_text(size = 14),
    legend.position = "none"
  )

print(p_mstp)

# Optional: save the figure
setwd(dir.figures); 
ggsave("mstp_institution_level_comparisons.png",
        plot = p_mstp, width = 10, height = 5, dpi = 300)


