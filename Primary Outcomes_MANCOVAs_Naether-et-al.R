### PRIMARY OUTCOMES MANCOVAS R code for Manuscript "Testing a Meaning-Centered 
### Intervention for Internalizing  Symptoms: A Randomized Controlled Trial" by 
### Marcel Näther, Brian D. Ostafin, Mirjam I. Frey, Lourens J. Waldorp,
### Reinout W. Wiers, and Peter J. de Jong
  
# ==============================================================================
# 0. PACKAGES AND SETTINGS
# ==============================================================================



library(car)
library(MVN)
library(biotools)
library(writexl)

options(contrasts = c("contr.sum", "contr.poly"))

DATA_FILE <- "RCT_final.csv"
OUT_DIR   <- "mancova_output"
dir.create(OUT_DIR, showWarnings = FALSE)

dat <- read.csv(DATA_FILE)
dat$Condition <- factor(dat$Condition)

cat("\nORIGINAL GROUP SIZES:\n")
print(table(dat$Condition))


# ==============================================================================
# 1. ANALYSIS SPECIFICATIONS
# ==============================================================================

centred_name <- c(
  MLQ_Presence_Sum_T1 = "MLQ_T1_c",
  DASS_Sum_T1         = "DASS_T1_c",
  MLQ_Presence_Sum_T2 = "MLQ_T2_c",
  DASS_Sum_T2         = "DASS_T2_c"
)

analyses <- list(
  
  Combined_T2_T3 = list(
    label      = "Combined T2 + T3, adjusted for T1",
    outcomes   = c("MLQ_Presence_Sum_T2", "MLQ_Presence_Sum_T3",
                   "DASS_Sum_T2", "DASS_Sum_T3"),
    covariates = c("MLQ_Presence_Sum_T1", "DASS_Sum_T1"),
    final      = "Condition * (MLQ_T1_c + DASS_T1_c)"
  ),
  
  T2 = list(
    label      = "T2, adjusted for T1",
    outcomes   = c("MLQ_Presence_Sum_T2", "DASS_Sum_T2"),
    covariates = c("MLQ_Presence_Sum_T1", "DASS_Sum_T1"),
    final      = "Condition * (MLQ_T1_c + DASS_T1_c)"
  ),
  
  T3_adj_T2 = list(
    label      = "T3, adjusted for T1 + T2",
    outcomes   = c("MLQ_Presence_Sum_T3", "DASS_Sum_T3"),
    covariates = c("MLQ_Presence_Sum_T1", "DASS_Sum_T1",
                   "MLQ_Presence_Sum_T2", "DASS_Sum_T2"),
    final      = "Condition + MLQ_T1_c + DASS_T1_c + MLQ_T2_c + DASS_T2_c +
                  Condition:DASS_T1_c"
  )
)


# ==============================================================================
# 2. HELPER FUNCTIONS
# ==============================================================================

prepare_data <- function(spec) {
  vars <- c(spec$outcomes, spec$covariates, "Condition")
  d <- droplevels(dat[complete.cases(dat[, vars]), vars])
  for (v in spec$covariates) d[[centred_name[[v]]]] <- d[[v]] - mean(d[[v]])
  d
}

fit_mlm <- function(d, outcomes, rhs) {
  lm(as.formula(paste0("cbind(", paste(outcomes, collapse = ", "), ") ~ ", rhs)),
     data = d)
}

pillai_table <- function(model) {
  av   <- car::Anova(model, type = 3, test.statistic = "Pillai")
  p    <- ncol(av$SSPE)
  dfe  <- av$error.df
  terms <- setdiff(names(av$SSP), "(Intercept)")
  
  do.call(rbind, lapply(terms, function(term) {
    q   <- av$df[[term]]
    eig <- Re(eigen(solve(av$SSPE, av$SSP[[term]]), only.values = TRUE)$values)
    V   <- sum(eig / (1 + eig))
    s   <- min(p, q)
    m   <- (abs(p - q) - 1) / 2
    n   <- (dfe - p - 1) / 2
    df1 <- s * (2 * m + s + 1)
    df2 <- s * (2 * n + s + 1)
    Fv  <- (df2 / df1) * V / (s - V)
    data.frame(Term = term, Df = q, Pillai = V, approx_F = Fv,
               num_Df = df1, den_Df = df2,
               p_value = pf(Fv, df1, df2, lower.tail = FALSE))
  }))
}

as_table <- function(m, first = "Variable") {
  out <- data.frame(rownames(m), m, row.names = NULL, check.names = FALSE)
  names(out)[1] <- first
  out
}


# ==============================================================================
# 3. ASSUMPTION CHECKS (tables)
# ==============================================================================

check_assumptions <- function(d, spec, model) {
  
  res <- as.data.frame(residuals(model))
  names(res) <- spec$outcomes
  p     <- ncol(res)
  cov_c <- unname(centred_name[spec$covariates])
  
  # Multivariate normality
  mardia <- do.call(rbind, lapply(levels(d$Condition), function(g) {
    m <- MVN::mvn(res[d$Condition == g, ], mvn_test = "mardia")
    data.frame(Condition = g, m$multivariate_normality)
  }))
  
  # Homogeneity of covariance matrices
  bm  <- biotools::boxM(res, grouping = d$Condition)
  box <- data.frame(Chi_sq = unname(bm$statistic), df = unname(bm$parameter),
                    p_value = bm$p.value)
  
  # Multivariate outliers
  cutoff <- qchisq(.999, df = p)
  maha <- do.call(rbind, lapply(levels(d$Condition), function(g) {
    r  <- res[d$Condition == g, ]
    D2 <- mahalanobis(r, colMeans(r), cov(r))
    data.frame(Condition = g, Row = rownames(r), Mahalanobis_D2 = D2,
               Cutoff_p001 = cutoff, Potential_outlier = D2 > cutoff)
  }))
  
  # Multicollinearity
  vif_fit <- lm(reformulate(c("Condition", cov_c), response = spec$outcomes[1]),
                data = d)
  v   <- car::vif(vif_fit)
  vif <- if (is.matrix(v)) as_table(v, "Term") else
    data.frame(Term = names(v), VIF = unname(v))
  
  # Correlations between dependent variables
  rcov <- cov(res)
  eig  <- eigen(rcov, only.values = TRUE)$values
  
  list(
    Mardia              = mardia,
    Box_M               = box,
    Mahalanobis         = maha,
    VIF                 = vif,
    Correlations        = as_table(cor(d[, spec$outcomes]), "Outcome"),
    Residual_covariance = as_table(rcov, "Outcome"),
    Residual_eigenvalues = data.frame(Eigenvalue = seq_along(eig), Value = eig,
                                      Positive_definite = min(eig) > 1e-8)
  )
}


# ==============================================================================
# 4. ASSUMPTION CHECKS
# ==============================================================================

plot_assumptions <- function(d, spec, model, file) {
  
  res <- as.matrix(residuals(model)); colnames(res) <- spec$outcomes
  fit <- as.matrix(fitted(model));    colnames(fit) <- spec$outcomes
  p      <- ncol(res)
  groups <- levels(d$Condition)
  cols   <- seq_along(groups) + 1
  cov_c  <- unname(centred_name[spec$covariates])
  
  pdf(file, width = 11, height = 8.5)
  on.exit(dev.off())
  
  # Normal Q-Q plots of residuals with confidence envelope
  par(mfrow = n2mfrow(p))
  for (y in spec$outcomes) {
    car::qqPlot(res[, y], main = paste("Normal Q-Q:", y), ylab = "Residual",
                id = FALSE)
  }
  
  # Linearity, homoscedasticity
  par(mfrow = n2mfrow(p))
  for (y in spec$outcomes) {
    plot(fit[, y], res[, y], pch = 19, cex = 0.7,
         col = cols[as.integer(d$Condition)], xlab = "Fitted", ylab = "Residual",
         main = paste("Residuals vs fitted:", y))
    abline(h = 0, lty = 2)
    lines(lowess(fit[, y], res[, y]), col = "grey30")
  }
  legend("topright", legend = groups, col = cols, pch = 19, bty = "n", cex = 0.8)
  
  # Homogeneity of variance
  par(mfrow = n2mfrow(p))
  for (y in spec$outcomes) {
    boxplot(res[, y] ~ d$Condition, col = cols, xlab = "Condition",
            ylab = "Residual", main = paste("Residual spread:", y))
  }
  
  # Multivariate normality + outliers
  par(mfrow = n2mfrow(length(groups)))
  for (i in seq_along(groups)) {
    r  <- res[d$Condition == groups[i], , drop = FALSE]
    D2 <- mahalanobis(r, colMeans(r), cov(r))
    qqplot(qchisq(ppoints(length(D2)), df = p), D2, pch = 19, cex = 0.7,
           col = cols[i], xlab = paste0("Chi-square quantiles (df = ", p, ")"),
           ylab = "Squared Mahalanobis distance",
           main = paste("Multivariate Q-Q:", groups[i]))
    abline(0, 1, lty = 2)
    abline(h = qchisq(.999, p), col = "red", lty = 3)
  }
  
  # Linearity + homogeneity of regression slopes
  for (y in spec$outcomes) {
    par(mfrow = n2mfrow(length(cov_c)))
    for (x in cov_c) {
      plot(d[[x]], d[[y]], pch = 19, cex = 0.7,
           col = cols[as.integer(d$Condition)], xlab = x, ylab = y,
           main = paste(y, "~", x))
      for (i in seq_along(groups)) {
        abline(lm(reformulate(x, y), data = d[d$Condition == groups[i], ]),
               col = cols[i], lwd = 2)
      }
    }
    legend("topleft", legend = groups, col = cols, lwd = 2, bty = "n", cex = 0.8)
  }
}


# ==============================================================================
# 5. RUN ALL THREE ANALYSES
# ==============================================================================

results <- list()

for (name in names(analyses)) {
  
  spec  <- analyses[[name]]
  d     <- prepare_data(spec)
  cov_c <- unname(centred_name[spec$covariates])
  
  cat("\n\n==================================================================\n")
  cat(spec$label, "   (N =", nrow(d), ")\n")
  cat("==================================================================\n")
  
  # Step 1: screening model with all Condition x covariate interactions
  screen_rhs   <- paste0("Condition * (", paste(cov_c, collapse = " + "), ")")
  screen_model <- fit_mlm(d, spec$outcomes, screen_rhs)
  cat("\n-- Screening (all interactions): Type III, Pillai --\n")
  print(car::Anova(screen_model, type = 3, test.statistic = "Pillai"))
  
  # Step 2: final model (manually specified)
  final_model <- fit_mlm(d, spec$outcomes, spec$final)
  cat("\n-- Final MANCOVA: Type III, Pillai --\n")
  print(car::Anova(final_model, type = 3, test.statistic = "Pillai"))
  
  # Step 3: assumption checks
  assumptions <- check_assumptions(d, spec, final_model)
  plot_assumptions(d, spec, final_model,
                   file.path(OUT_DIR, paste0("assumption_plots_", name, ".pdf")))
  
  cat("\n-- Box's M --\n");  print(assumptions$Box_M)
  cat("\n-- Mardia --\n");   print(assumptions$Mardia)
  cat("\nPotential multivariate outliers:",
      sum(assumptions$Mahalanobis$Potential_outlier), "\n")
  
  results[[name]] <- list(
    label       = spec$label,
    group_n     = as.data.frame(table(Condition = d$Condition),
                                responseName = "N"),
    screening   = pillai_table(screen_model),
    final       = pillai_table(final_model),
    assumptions = assumptions
  )
}


# ==============================================================================
# 6. EXPORT TO EXCEL
# ==============================================================================

stack <- function(getter) {
  parts <- lapply(results, function(r)
    data.frame(Analysis = r$label, getter(r), row.names = NULL,
               check.names = FALSE))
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
    Sample_sizes        = stack(function(r) r$group_n),
    Screening_MANCOVA   = stack(function(r) r$screening),
    Final_MANCOVA       = stack(function(r) r$final),
    Assump_Mardia       = stack(function(r) r$assumptions$Mardia),
    Assump_BoxM         = stack(function(r) r$assumptions$Box_M),
    Assump_Mahalanobis  = stack(function(r) r$assumptions$Mahalanobis),
    Assump_VIF          = stack(function(r) r$assumptions$VIF),
    Assump_Correlations = stack(function(r) r$assumptions$Correlations),
    Assump_Resid_cov    = stack(function(r) r$assumptions$Residual_covariance),
    Assump_Eigenvalues  = stack(function(r) r$assumptions$Residual_eigenvalues)
  ),
  file.path(OUT_DIR, "MANCOVA_results.xlsx")
)

cat("\n\nDone. Output written to:", normalizePath(OUT_DIR), "\n")
