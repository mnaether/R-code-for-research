### PRIMARY OUTCOMES ANCOVAS R code for Manuscript "Testing a Meaning-Centered 
### Intervention for Internalizing Symptoms: A Randomized Controlled Trial" by 
### Marcel Näther, Brian D. Ostafin, Mirjam I. Frey, Lourens J. Waldorp,
### Reinout W. Wiers, and Peter J. de Jong


# ==============================================================================
# 0. PACKAGES AND SETTINGS
# ==============================================================================

library(car)         
library(emmeans)     
library(effectsize)  
library(writexl)     


options(contrasts = c("contr.sum", "contr.poly"))

DATA_FILE   <- "RCT_final.csv"
OUT_DIR     <- "ancova_output"
OUTLIER_CUT <- 3
dir.create(OUT_DIR, showWarnings = FALSE)

dat <- read.csv(DATA_FILE)
dat$Condition <- factor(dat$Condition)

dat$id <- seq_len(nrow(dat))

cat("\nORIGINAL GROUP SIZES:\n")
print(table(dat$Condition))


# ==============================================================================
# 1. ANALYSIS SPECIFICATIONS
# ==============================================================================

centred_name <- c(
  MLQ_Presence_Sum_T1 = "MLQ_T1_c",
  MLQ_Presence_Sum_T2 = "MLQ_T2_c",
  DASS_Sum_T1         = "DASS_T1_c",
  DASS_Sum_T2         = "DASS_T2_c"
)

analyses <- list(
  
  Meaning_T2 = list(
    label      = "Meaning T2, adjusted for T1",
    dv         = "MLQ_Presence_Sum_T2",
    covariates = c("MLQ_Presence_Sum_T1"),
    final      = "Condition + MLQ_T1_c + Condition:MLQ_T1_c"
  ),
  
  Meaning_T3 = list(
    label      = "Meaning T3, adjusted for T1 + T2 (preregistered)",
    dv         = "MLQ_Presence_Sum_T3",
    covariates = c("MLQ_Presence_Sum_T1", "MLQ_Presence_Sum_T2"),
    final      = "Condition + MLQ_T1_c + MLQ_T2_c"
  ),
  
  Meaning_T3_noT2 = list(
    label      = "Meaning T3, adjusted for T1 only",
    dv         = "MLQ_Presence_Sum_T3",
    covariates = c("MLQ_Presence_Sum_T1"),
    final      = "Condition + MLQ_T1_c + Condition:MLQ_T1_c"
  ),
  
  DASS_T2 = list(
    label      = "DASS T2, adjusted for T1",
    dv         = "DASS_Sum_T2",
    covariates = c("DASS_Sum_T1"),
    final      = "Condition + DASS_T1_c + Condition:DASS_T1_c"
  ),
  
  DASS_T3 = list(
    label      = "DASS T3, adjusted for T1 + T2 (preregistered)",
    dv         = "DASS_Sum_T3",
    covariates = c("DASS_Sum_T1", "DASS_Sum_T2"),
    final      = "Condition + DASS_T1_c + DASS_T2_c +
                  Condition:DASS_T1_c + Condition:DASS_T2_c"
  ),
  
  DASS_T3_noT2 = list(
    label      = "DASS T3, adjusted for T1 only",
    dv         = "DASS_Sum_T3",
    covariates = c("DASS_Sum_T1"),
    final      = "Condition + DASS_T1_c + Condition:DASS_T1_c"
  )
)


# ==============================================================================
# 2. HELPER FUNCTIONS
# ==============================================================================


prepare_data <- function(spec) {
  vars <- c(spec$dv, spec$covariates, "Condition", "id")
  d <- droplevels(dat[complete.cases(dat[, vars]), vars])
  for (v in spec$covariates) d[[centred_name[[v]]]] <- d[[v]] - mean(d[[v]])
  d
}


fit_lm <- function(d, dv, rhs) {
  f <- as.formula(paste(dv, "~", rhs))
  m <- lm(f, data = d)
  m$call$formula <- f
  m
}


as_table <- function(x) {
  data.frame(Term = rownames(x), as.data.frame(x),
             row.names = NULL, check.names = FALSE)
}


# ==============================================================================
# 3. ASSUMPTION CHECKS (tables)
# ==============================================================================

check_assumptions <- function(d, spec, model) {
  
  res   <- residuals(model)
  rs    <- rstudent(model)
  cook  <- cooks.distance(model)
  cov_c <- unname(centred_name[spec$covariates])
  
  sw  <- shapiro.test(res)
  lev <- car::leveneTest(res, d$Condition, center = median)
  ncv <- car::ncvTest(model)
  
  tests <- data.frame(
    Assumption = c("Normality of residuals",
                   "Equal residual variance across conditions",
                   "Constant residual variance across fitted values"),
    Test       = c("Shapiro-Wilk", "Levene (median-centred)",
                   "Breusch-Pagan (car::ncvTest)"),
    Statistic  = c(unname(sw$statistic), lev$`F value`[1], ncv$ChiSquare),
    df1        = c(NA, lev$Df[1], ncv$Df),
    df2        = c(NA, lev$Df[2], NA),
    p_value    = c(sw$p.value, lev$`Pr(>F)`[1], ncv$p)
  )
  
  outliers <- data.frame(
    id = d$id, Condition = d$Condition,
    Studentized_residual = rs,
    Potential_outlier    = abs(rs) > OUTLIER_CUT,
    Cooks_distance       = cook,
    Influential_4_over_n = cook > 4 / nrow(d),
    row.names = NULL
  )
  
  v   <- car::vif(fit_lm(d, spec$dv, paste(c("Condition", cov_c), collapse = " + ")))
  vif <- if (is.matrix(v)) as_table(v) else data.frame(Term = names(v), VIF = unname(v))
  
  list(Tests = tests, Outliers = outliers, VIF = vif)
}


# ==============================================================================
# 4. ASSUMPTION CHECKS (plots, one PDF per analysis)
# ==============================================================================

plot_assumptions <- function(d, spec, model, file) {
  
  res    <- residuals(model)
  rs     <- rstudent(model)
  groups <- levels(d$Condition)
  cols   <- seq_along(groups) + 1
  pcol   <- cols[as.integer(d$Condition)]
  cov_c  <- unname(centred_name[spec$covariates])
  
  pdf(file, width = 11, height = 8.5)
  on.exit(dev.off())
  
  # Normality
  par(mfrow = c(1, 1))
  car::qqPlot(res, main = paste(spec$label, "- residual Q-Q"),
              ylab = "Residual", id = FALSE)
  
  par(mfrow = n2mfrow(length(groups)))
  for (g in groups) {
    car::qqPlot(res[d$Condition == g], main = paste("Residual Q-Q:", g),
                ylab = "Residual", id = FALSE)
  }
  
  # Homoscedasticity + linearity
  par(mfrow = c(1, 2))
  plot(fitted(model), res, pch = 19, cex = 0.7, col = pcol,
       xlab = "Fitted", ylab = "Residual", main = "Residuals vs fitted")
  abline(h = 0, lty = 2)
  lines(lowess(fitted(model), res), col = "grey30")
  legend("topright", legend = groups, col = cols, pch = 19, bty = "n", cex = 0.8)
  
  boxplot(res ~ d$Condition, col = cols, xlab = "Condition",
          ylab = "Residual", main = "Residual spread by condition")
  
  # Linearity + homogeneity of regression slopes
  par(mfrow = n2mfrow(length(cov_c)))
  for (x in cov_c) {
    plot(d[[x]], d[[spec$dv]], pch = 19, cex = 0.7, col = pcol,
         xlab = x, ylab = spec$dv, main = paste(spec$dv, "~", x))
    for (i in seq_along(groups)) {
      abline(lm(reformulate(x, spec$dv), data = d[d$Condition == groups[i], ]),
             col = cols[i], lwd = 2)
    }
    legend("topleft", legend = groups, col = cols, lwd = 2, bty = "n", cex = 0.8)
  }
  
  # Outliers and influence
  par(mfrow = c(1, 2))
  plot(rs, pch = 19, cex = 0.7, col = pcol, ylab = "Studentized residual",
       main = "Studentized residuals")
  abline(h = c(-OUTLIER_CUT, OUTLIER_CUT), col = "red", lty = 2)
  
  plot(cooks.distance(model), type = "h", ylab = "Cook's distance",
       main = "Cook's distance")
  abline(h = 4 / nrow(d), col = "red", lty = 2)
}


# ==============================================================================
# 5. RUN ALL ANALYSES
# ==============================================================================

results <- list()

for (name in names(analyses)) {
  
  spec  <- analyses[[name]]
  d     <- prepare_data(spec)
  cov_c <- unname(centred_name[spec$covariates])
  
  cat("\n\n==================================================================\n")
  cat(spec$label, "   (N =", nrow(d), "of", nrow(dat), ")\n")
  cat("==================================================================\n")
  
  # Step 1: screening (homogeneity of regression slopes) ------------------------
  screen_model   <- fit_lm(d, spec$dv,
                           paste0("Condition * (", paste(cov_c, collapse = " + "), ")"))
  screen_typeIII <- car::Anova(screen_model, type = 3)
  
  cat("\n-- Screening: all Condition x covariate interactions, Type III --\n")
  print(screen_typeIII)
  
  # Step 2: final model (manually specified) -------------------------------------
  final_model <- fit_lm(d, spec$dv, spec$final)
  cat("\n-- Final model:", spec$dv, "~", spec$final, "\n")
  
  # Step 3: assumption checks ---------------------------------------------------
  assumptions <- check_assumptions(d, spec, final_model)
  plot_assumptions(d, spec, final_model,
                   file.path(OUT_DIR, paste0("assumption_plots_", name, ".pdf")))
  
  cat("\n-- Assumption tests --\n")
  print(assumptions$Tests, digits = 3, row.names = FALSE)
  out_ids <- assumptions$Outliers$id[assumptions$Outliers$Potential_outlier]
  cat("Potential outliers (|studentized residual| >", OUTLIER_CUT, "):",
      if (length(out_ids)) paste(out_ids, collapse = ", ") else "none", "\n")
  
  # Step 4: main results --------------------------------------------------------
  final_typeIII <- car::Anova(final_model, type = 3)
  eta <- effectsize::eta_squared(final_typeIII, partial = TRUE)
  emm <- emmeans::emmeans(final_model, ~ Condition)   # at covariate means
  

  sd_raw   <- effectsize::sd_pooled(reformulate("Condition", spec$dv), data = d)
  cohens_d <- emmeans::eff_size(emm, sigma = sd_raw, edf = nrow(d) - 2)
  
  cat("\n-- Final model, Type III ANCOVA --\n");  print(final_typeIII)
  cat("\n-- Partial eta squared --\n");           print(eta)
  cat("\n-- Estimated marginal means --\n");      print(emm)
  cat("\n-- Adjusted Cohen's d (pooled raw SD =", round(sd_raw, 3), ") --\n")
  print(cohens_d)
  
  # Step 5: sensitivity analyses ------------------------------------------------
  no_outliers <- if (length(out_ids)) {
    car::Anova(update(final_model, data = d[!d$id %in% out_ids, ]), type = 3)
  }
  hc3 <- car::Anova(final_model, type = 3, white.adjust = "hc3")
  
  if (!is.null(no_outliers)) {
    cat("\n-- Sensitivity: without potential outliers --\n"); print(no_outliers)
  }
  cat("\n-- Sensitivity: HC3 robust tests --\n"); print(hc3)
  
  results[[name]] <- list(
    label = spec$label,
    summary = data.frame(
      DV = spec$dv, Covariates = paste(spec$covariates, collapse = " + "),
      Final_model = paste(spec$dv, "~", gsub("\\s+", " ", spec$final)),
      N = nrow(d), N_outliers = length(out_ids),
      Outlier_ids = paste(out_ids, collapse = ", ")
    ),
    group_n        = as.data.frame(table(Condition = d$Condition), responseName = "N"),
    screen_typeIII = as_table(screen_typeIII),
    final_typeIII  = as_table(final_typeIII),
    eta            = as.data.frame(eta),
    emm            = as.data.frame(emm),
    cohens_d       = data.frame(as.data.frame(cohens_d), pooled_raw_SD = sd_raw),
    no_outliers    = if (!is.null(no_outliers)) as_table(no_outliers),
    hc3            = as_table(hc3),
    assumptions    = assumptions
  )
}


# ==============================================================================
# 6. EXPORT TO EXCEL
# ==============================================================================

stack <- function(getter) {
  parts <- Filter(Negate(is.null), lapply(results, function(r) {
    x <- getter(r)
    if (is.null(x)) return(NULL)
    data.frame(Analysis = r$label, x, row.names = NULL, check.names = FALSE)
  }))
  if (!length(parts)) return(data.frame(Note = "None"))
  all_cols <- unique(unlist(lapply(parts, names)))
  out <- do.call(rbind, lapply(parts, function(x) {
    x[setdiff(all_cols, names(x))] <- NA
    x[all_cols]
  }))
  num <- vapply(out, is.numeric, logical(1))
  out[num] <- lapply(out[num], round, 4)
  out
}

write_xlsx(
  list(
    Summary             = stack(function(r) r$summary),
    Sample_sizes        = stack(function(r) r$group_n),
    Screening_TypeIII   = stack(function(r) r$screen_typeIII),
    Final_TypeIII       = stack(function(r) r$final_typeIII),
    Partial_eta2        = stack(function(r) r$eta),
    Marginal_means      = stack(function(r) r$emm),
    Cohens_d            = stack(function(r) r$cohens_d),
    Sens_no_outliers    = stack(function(r) r$no_outliers),
    Sens_HC3            = stack(function(r) r$hc3),
    Assump_tests        = stack(function(r) r$assumptions$Tests),
    Assump_outliers     = stack(function(r) r$assumptions$Outliers),
    Assump_VIF          = stack(function(r) r$assumptions$VIF)
  ),
  file.path(OUT_DIR, "ANCOVA_results.xlsx")
)

cat("\n\nDone. Output written to:", normalizePath(OUT_DIR), "\n")


