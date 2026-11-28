MODEL_N400 <- N400 ~ Group * ROI + (1 | Subject)

MODELS_COMPARED <- list(
  Full         = N400 ~ Group * ROI + (1 | Subject),
  Additive     = N400 ~ Group + ROI + (1 | Subject),
  ROI_only     = N400 ~ ROI + (1 | Subject),
  Group_only   = N400 ~ Group + (1 | Subject),
  Subject_only = N400 ~ 1 + (1 | Subject))

MODELS_BAYES <- list(
  Full         = N400 ~ Group * ROI + Subject,
  Additive     = N400 ~ Group + ROI + Subject,
  ROI_only     = N400 ~ ROI + Subject,
  Group_only   = N400 ~ Group + Subject,
  Subject_only = N400 ~ Subject)

n400_analysis <- function(col, bound) {
  set.seed(20260924)
  d <- clean_cells(col)

  m <- lmer(MODEL_N400, data = d, REML = FALSE)

  fixed <- as.data.frame(coef(summary(m)))
  fixed <- cbind(Term = rownames(fixed), fixed)
  rownames(fixed) <- NULL
  names(fixed)[names(fixed) == "Pr(>|t|)"] <- "p_raw"
  fixed$CI_L <- fixed$Estimate - qt(.975, fixed$df) * fixed$`Std. Error`
  fixed$CI_U <- fixed$Estimate + qt(.975, fixed$df) * fixed$`Std. Error`

  omnibus <- as.data.frame(joint_tests(m, lmer.df = "satterthwaite"))
  omnibus$p_FDR <- p.adjust(omnibus$p.value, "BH")

  fits <- lapply(MODELS_COMPARED, function(f) lmer(f, data = d, REML = FALSE))

  r2 <- function(x) {
    vf <- var(as.vector(getME(x, "X") %*% fixef(x)))
    vr <- as.numeric(VarCorr(x)$Subject)
    c(vf, vf + vr) / (vf + vr + sigma(x)^2)
  }
  fit <- data.frame(Model = names(fits),
                    N = sapply(fits, nobs),
                    AIC = sapply(fits, AIC),
                    BIC = sapply(fits, BIC),
                    logLik = sapply(fits, function(x) as.numeric(logLik(x))),
                    n_parameters = sapply(fits, function(x) attr(logLik(x), "df")),
                    Singular = sapply(fits, isSingular),
                    R2_marginal = sapply(fits, function(x) r2(x)[1]),
                    R2_conditional = sapply(fits, function(x) r2(x)[2]),
                    row.names = NULL)

  s <- d %>% group_by(Subject, Group) %>% summarise(N400 = mean(N400), .groups = "drop")
  x_ci <- s$N400[s$Group == "CI"]
  x_nh <- s$N400[s$Group == "NH"]
  p_lo <- t.test(x_ci, x_nh, mu = -bound, alternative = "greater")$p.value
  p_hi <- t.test(x_ci, x_nh, mu = bound, alternative = "less")$p.value
  ci90 <- t.test(x_ci, x_nh, conf.level = .90)$conf.int
  bf_t <- extractBF(ttestBF(x = x_ci, y = x_nh, rscale = sqrt(2) / 2))$bf
  tost <- data.frame(N_CI = length(x_ci), N_NH = length(x_nh),
                     Mean_difference_CI_minus_NH = mean(x_ci) - mean(x_nh),
                     Bound = bound, CI90_L = ci90[1], CI90_U = ci90[2],
                     p_lower_component = p_lo, p_upper_component = p_hi,
                     p_TOST = max(p_lo, p_hi), BF10_ttest = bf_t, BF01_ttest = 1 / bf_t)

  bayes_model <- function(f) lmBF(f, data = d, whichRandom = "Subject", rscaleFixed = "medium",
                                  rscaleRandom = "nuisance", iterations = 50000, progress = FALSE)
  bf_models <- lapply(MODELS_BAYES, bayes_model)
  bayes <- data.frame(
    Test = c("Interaction", "Group_given_ROI_additive", "ROI_given_Group_additive",
             "Group_all_terms", "All_fixed_terms"),
    Numerator = c("Full", "Additive", "Additive", "Full", "Full"),
    Denominator = c("Additive", "ROI_only", "Group_only", "ROI_only", "Subject_only"))
  ex <- lapply(seq_len(nrow(bayes)), function(i)
    extractBF(bf_models[[bayes$Numerator[i]]] / bf_models[[bayes$Denominator[i]]], logbf = TRUE))
  bayes$BF10 <- exp(sapply(ex, `[[`, "bf"))
  bayes$BF01 <- 1 / bayes$BF10
  bayes$Numerical_error <- sapply(ex, `[[`, "error")

  list(fixed_results = fixed, omnibus_results = omnibus, fit_results = fit,
       bf_results = bayes, tost_results = tost)
}

N400_amplitude_results <- n400_analysis("ERP_N400", bound = 1)
N400_latency_results <- n400_analysis("ERP_N400_LATENCY", bound = 50)

both <- function(part) bind_rows(list(Amplitude = N400_amplitude_results[[part]],
                                      Latency = N400_latency_results[[part]]), .id = "Response")
tost <- both("tost_results")
tost$p_FDR_two_outcomes <- p.adjust(tost$p_TOST, "BH")

report(N400_amplitude_results$fixed_results, "Table1_N400_amplitude",
       "Table 1: N400 amplitude, mixed model N400 ~ Group * ROI + (1 | Subject)")
report(N400_latency_results$fixed_results, "Table2_N400_latency",
       "Table 2: N400 latency, mixed model N400 ~ Group * ROI + (1 | Subject)")
report(both("omnibus_results"), "TableS3_omnibus_tests", "Table S3: omnibus tests")
report(both("fit_results"), "TableS4_model_fit", "Table S4: model fit")
report(both("bf_results"), "TableS5_Bayes_factors", "Table S5: Bayes factors")
report(tost, "TableS6_equivalence", "Table S6: equivalence tests")
writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "session_info.txt"))
