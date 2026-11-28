by_group <- function(v, g) { x <- wide[[v]][wide$Group == g]; x[!is.na(x)] }

mann_whitney <- function(v, label) {
  x_nh <- by_group(v, "NH"); x_ci <- by_group(v, "CI")
  n1 <- length(x_nh); n2 <- length(x_ci); N <- n1 + n2
  w <- wilcox.test(x_ci, x_nh, exact = FALSE, correct = FALSE)
  U <- min(w$statistic, n1 * n2 - w$statistic)
  ties <- table(c(x_ci, x_nh))
  Z <- (U - n1 * n2 / 2) / sqrt(n1 * n2 / 12 * ((N + 1) - sum(ties^3 - ties) / (N * (N - 1))))
  rk <- rank(c(x_ci, x_nh))
  bf <- extractBF(ttestBF(x = rk[seq_len(n2)], y = rk[-seq_len(n2)], rscale = sqrt(2) / 2))$bf
  data.frame(Outcome = label, Test = "Mann-Whitney U", NH_n = n1, CI_n = n2,
             NH_M = mean(x_nh), NH_SD = sd(x_nh), NH_median = median(x_nh),
             CI_M = mean(x_ci), CI_SD = sd(x_ci), CI_median = median(x_ci),
             Statistic = U, Z = Z, p = w$p.value, Effect = abs(Z) / sqrt(N), BF10 = bf)
}

t_compare <- function(v, label) {
  x_nh <- by_group(v, "NH"); x_ci <- by_group(v, "CI")
  tt <- t.test(x_ci, x_nh, var.equal = TRUE)
  sp <- sqrt(((length(x_ci) - 1) * var(x_ci) + (length(x_nh) - 1) * var(x_nh)) /
               (length(x_ci) + length(x_nh) - 2))
  data.frame(Outcome = label, Test = "Independent-samples t",
             NH_n = length(x_nh), CI_n = length(x_ci),
             NH_M = mean(x_nh), NH_SD = sd(x_nh), NH_median = median(x_nh),
             CI_M = mean(x_ci), CI_SD = sd(x_ci), CI_median = median(x_ci),
             Statistic = unname(tt$statistic), p = tt$p.value,
             Effect = (mean(x_ci) - mean(x_nh)) / sp,
             BF10 = extractBF(ttestBF(x = x_ci, y = x_nh, rscale = sqrt(2) / 2))$bf,
             Mean_diff_CI_minus_NH = mean(x_ci) - mean(x_nh),
             CI_L = tt$conf.int[1], CI_U = tt$conf.int[2])
}

group_comparisons <- bind_rows(
  mann_whitney("age", "Age at testing"),
  t_compare("iq", "Estimated IQ"),
  mann_whitney("sentence_in_noise", "Speech-in-noise recognition (%)"),
  t_compare("digitforward", "Forward digit span"),
  mann_whitney("accuracy_congruent", "Accuracy, congruent trials (%)"),
  mann_whitney("accuracy_incongruent", "Accuracy, incongruent trials (%)"))
primary <- group_comparisons$Outcome %in% c("Speech-in-noise recognition (%)", "Forward digit span")
group_comparisons$p_FDR_primary <- NA
group_comparisons$p_FDR_primary[primary] <- p.adjust(group_comparisons$p[primary], "BH")

sex_table <- table(wide$Group, wide$gender)
sex_test <- chisq.test(sex_table, correct = FALSE)
sex <- data.frame(NH_F = sex_table["NH", "F"], NH_M = sex_table["NH", "M"],
                  CI_F = sex_table["CI", "F"], CI_M = sex_table["CI", "M"],
                  Chisq = unname(sex_test$statistic), df = unname(sex_test$parameter),
                  p = sex_test$p.value)

normality <- bind_rows(lapply(c("age", "iq", "digitforward", "sentence_in_noise",
                                "imp_age", "imp_use", eeg_vars), function(v)
  bind_rows(lapply(c("NH", "CI"), function(g) {
    x <- wide_clean[[v]][wide_clean$Group == g]
    x <- x[!is.na(x)]
    if (length(unique(x)) < 3) return(NULL)
    sw <- shapiro.test(x)
    data.frame(Variable = v, Group = g, N = length(x), W = unname(sw$statistic),
               p = sw$p.value, Normal = sw$p.value >= .05)
  }))))

outlier_rates <- data.frame(Group = c("NH", "CI"))
outlier_rates$N_observations <- sapply(outlier_rates$Group, function(g)
  sum(!is.na(wide[wide$Group == g, eeg_vars])))
outlier_rates$N_excluded <- sapply(outlier_rates$Group, function(g)
  sum(is.na(wide_clean[wide_clean$Group == g, eeg_vars])) - sum(is.na(wide[wide$Group == g, eeg_vars])))
outlier_rates$Percent_excluded <- round(100 * outlier_rates$N_excluded / outlier_rates$N_observations, 1)

n400_vs_zero <- clean_cells("ERP_N400") %>%
  group_by(Group, ROI) %>%
  summarise(N = n(), M = mean(N400), SD = sd(N400), t = unname(t.test(N400)$statistic), df = n() - 1,
            p = t.test(N400)$p.value,
            BF10 = extractBF(ttestBF(N400, mu = 0, rscale = sqrt(2) / 2))$bf, .groups = "drop") %>%
  mutate(p_FDR = p.adjust(p, "BH")) %>%
  as.data.frame()

pdf(file.path(OUTPUT_DIR, "LME_residual_diagnostics.pdf"), width = 9, height = 4.5)
residual_checks <- bind_rows(lapply(c("ERP_N400", "ERP_N400_LATENCY"), function(col) {
  m <- lmer(N400 ~ Group * ROI + (1 | Subject), data = clean_cells(col), REML = FALSE)
  par(mfrow = c(1, 2))
  plot(fitted(m), resid(m), xlab = "Fitted", ylab = "Residual", main = col)
  abline(h = 0, lty = 2)
  qqnorm(resid(m), main = col)
  qqline(resid(m))
  sw <- shapiro.test(resid(m))
  data.frame(Model = col, N = nobs(m), Residual_W = unname(sw$statistic),
             Residual_p = sw$p.value, Singular = isSingular(m))
}))
invisible(dev.off())

ci_group <- wide_clean[wide_clean$Group == "CI", ]
spearman_table <- function(vars, labels) {
  pairs <- combn(seq_along(vars), 2)
  res <- bind_rows(lapply(seq_len(ncol(pairs)), function(k) {
    a <- vars[pairs[1, k]]; b <- vars[pairs[2, k]]
    ok <- complete.cases(ci_group[, c(a, b)])
    ct <- suppressWarnings(cor.test(ci_group[[a]][ok], ci_group[[b]][ok],
                                    method = "spearman", exact = FALSE))
    data.frame(Var1 = labels[pairs[1, k]], Var2 = labels[pairs[2, k]], N = sum(ok),
               rho = unname(ct$estimate), p = ct$p.value)
  }))
  res$p_FDR <- p.adjust(res$p, "BH")
  res
}
rois <- c("FC", "C", "CP")
S10 <- spearman_table(c("imp_age", "imp_use", paste0("ERP_N400_", rois)),
                      c("Implant age", "Implant use", paste("N400", rois)))
S11 <- spearman_table(c("imp_age", "imp_use", paste0("Theta_N400_", rois)),
                      c("Implant age", "Implant use", paste("Theta", rois)))

SUPP <- list(group_comparisons = group_comparisons, sex = sex, normality = normality,
             outlier_rates = outlier_rates, n400_vs_zero = n400_vs_zero,
             residual_checks = residual_checks, S10 = S10, S11 = S11)

report(group_comparisons, "TableS2_group_comparisons", "Table S2 and demographics: group comparisons")
report(sex, "Sex_by_group", "Sex by group")
report(normality, "Normality_Shapiro_Wilk", "Shapiro-Wilk normality (EEG after outlier exclusion)")
report(outlier_rates, "Outlier_rates", "Outlier exclusion rates")
report(n400_vs_zero, "N400_effect_vs_zero", "N400 effect against zero, by group and ROI")
report(residual_checks, "LME_residual_checks", "LME residual checks")
report(S10, "TableS10_N400_implant", "Table S10: N400 and implant variables")
report(S11, "TableS11_theta_implant", "Table S11: theta and implant variables")
