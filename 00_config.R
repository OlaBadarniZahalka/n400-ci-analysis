DATA_DIR <- getwd()
OUTPUT_DIR <- file.path(DATA_DIR, "output")
dir.create(OUTPUT_DIR, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(lme4); library(lmerTest)
  library(emmeans); library(BayesFactor)
})

dat <- read.csv(file.path(DATA_DIR, "study_data.csv"), stringsAsFactors = FALSE)
stopifnot(all(abs(dat$ERP_N400 - (dat$INCONG_amp - dat$CONG_amp)) < 1e-6))

long <- dat %>%
  mutate(Subject = factor(Subject),
         Group = factor(Group, levels = c("CI", "NH")),
         ROI = factor(ROI, levels = c("FC", "C", "CP"))) %>%
  arrange(Subject, ROI)

wide <- long %>%
  select(Subject, Group, age, gender, iq, imp_age, imp_use, digitforward,
         sentence_in_noise, accuracy_congruent, accuracy_incongruent, ROI, ERP_N400, Theta_N400, Alpha_N400, Beta_N400) %>%
  pivot_wider(names_from = ROI, names_glue = "{.value}_{ROI}",
              values_from = c(ERP_N400, Theta_N400, Alpha_N400, Beta_N400)) %>%
  as.data.frame()

eeg_vars <- c(paste0("ERP_N400_", levels(long$ROI)),
              as.vector(outer(c("Theta", "Alpha", "Beta"), levels(long$ROI), paste, sep = "_N400_")))

wide_clean <- wide %>%
  group_by(Group) %>%
  mutate(across(all_of(eeg_vars),
                ~ replace(.x, .x < mean(.x, na.rm = TRUE) - 2 * sd(.x, na.rm = TRUE) |
                              .x > mean(.x, na.rm = TRUE) + 2 * sd(.x, na.rm = TRUE), NA))) %>%
  ungroup() %>%
  as.data.frame()

clean_cells <- function(col) {
  long %>%
    transmute(N400 = .data[[col]], Group, ROI, Subject) %>%
    filter(!is.na(N400)) %>%
    group_by(Group, ROI) %>%
    filter(between(N400, mean(N400) - 2 * sd(N400), mean(N400) + 2 * sd(N400))) %>%
    ungroup() %>%
    as.data.frame()
}

report <- function(x, name, title) {
  cat("\n==", title, "==\n")
  print(as.data.frame(x), digits = 4, row.names = FALSE)
  f <- file.path(OUTPUT_DIR, paste0(name, ".csv"))
  tryCatch(write.csv(x, f, row.names = FALSE),
           error = function(e) warning("Could not write ", f, ". Is it open in Excel?", call. = FALSE))
}
