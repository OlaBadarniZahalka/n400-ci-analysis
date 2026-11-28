MODEL_POWER     <- Power ~ Group
MODEL_BEHAVIOUR <- Behaviour ~ EEG

osc <- wide_clean
osc$GroupFactor <- factor(osc$Group, levels = c("NH", "CI"))

group_test <- function(band, roi) {
  d <- data.frame(Power = osc[[paste0(band, "_N400_", roi)]], Group = osc$GroupFactor)
  d <- d[!is.na(d$Power), ]

  m <- lm(MODEL_POWER, data = d)

  s <- coef(summary(m))[2, ]
  ci <- confint(m)[2, ]
  x_ci <- d$Power[d$Group == "CI"]
  x_nh <- d$Power[d$Group == "NH"]
  sp <- sqrt(((length(x_nh) - 1) * var(x_nh) + (length(x_ci) - 1) * var(x_ci)) / (nrow(d) - 2))
  bf <- extractBF(ttestBF(formula = MODEL_POWER, data = d, rscale = sqrt(2) / 2))$bf
  data.frame(ROI = roi, Band = band, N = nrow(d), Beta = s[[1]], SE = s[[2]], t = s[[3]],
             df = df.residual(m), p = s[[4]], CI_L = ci[[1]], CI_U = ci[[2]],
             d = abs(mean(x_ci) - mean(x_nh)) / sp, BF10 = bf, BF01 = 1 / bf,
             AIC = AIC(m), BIC = BIC(m))
}

behaviour_test <- function(pred, bh) {
  d <- data.frame(Behaviour = osc[[bh]], EEG = osc[[pred]])
  d <- d[complete.cases(d), ]

  m <- lm(MODEL_BEHAVIOUR, data = d)

  s <- coef(summary(m))[2, ]
  ci <- confint(m)[2, ]
  bf <- extractBF(correlationBF(x = d$EEG, y = d$Behaviour, rscale = "medium"))$bf
  data.frame(Predictor = pred, Behaviour = bh, N = nrow(d), Pearson_r = cor(d$EEG, d$Behaviour),
             Beta = s[[1]], SE = s[[2]], t = s[[3]], df = df.residual(m), p_raw = s[[4]],
             CI_L = ci[[1]], CI_U = ci[[2]], R2 = summary(m)$r.squared, BF10 = bf, BF01 = 1 / bf,
             AIC = AIC(m), BIC = BIC(m))
}

grid <- expand.grid(band = c("Theta", "Alpha", "Beta"), roi = c("FC", "C", "CP"),
                    stringsAsFactors = FALSE)
group_results <- bind_rows(Map(group_test, grid$band, grid$roi))
group_results$p_FDR_family <- p.adjust(group_results$p, "BH")

grid <- expand.grid(bh = c("sentence_in_noise", "digitforward"),
                    pred = c(paste0("Theta_N400_", c("FC", "C", "CP")), paste0("ERP_N400_", c("FC", "C", "CP"))),
                    stringsAsFactors = FALSE)
behav_results <- bind_rows(Map(behaviour_test, grid$pred, grid$bh))
behav_results$FDR_family <- ifelse(grepl("^Theta", behav_results$Predictor), "Theta", "ERP")
behav_results <- behav_results %>% group_by(FDR_family) %>%
  mutate(p_FDR_family = p.adjust(p_raw, "BH")) %>% ungroup() %>% as.data.frame()

report(group_results, "TableS7_oscillation_group_differences",
       "Table S7: oscillatory power, linear model Power ~ Group (one model per band and ROI)")
report(filter(behav_results, FDR_family == "ERP"), "TableS8_N400_behaviour",
       "Table S8: linear regression Behaviour ~ N400 amplitude (one model per ROI and outcome)")
report(filter(behav_results, FDR_family == "Theta"), "TableS9_theta_behaviour",
       "Table S9: linear regression Behaviour ~ theta power (one model per ROI and outcome)")
