# =====================================================================
# LINEAR MIXED-EFFECTS MODELS - EDA 
# =====================================================================

cat("\014")
rm(list = ls())

# Load required packages
library(lmerTest)
library(lme4)
library(pbkrtest)
library(interactions)
library(ggplot2)
library(emmeans)
library(dplyr)

# Set working directory to script location (if running in RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# Reproducibility and execution settings
set.seed(42)
N_SIM <- 1000            # Number of parametric bootstrap iterations
RUN_BOOTSTRAP <- FALSE   # Set to TRUE to recompute PBmodcomp; FALSE loads cached .rds files

ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# Helper function for parametric bootstrap model comparison
test_effect <- function(full_model, term, nsim = N_SIM) {
  null_model <- update(full_model, as.formula(paste(". ~ . -", term)))
  
  full_model_lme4 <- as(full_model, "lmerMod")
  null_model_lme4 <- as(null_model, "lmerMod")
  
  full_model_lme4@call[[1]] <- quote(lme4::lmer)
  null_model_lme4@call[[1]] <- quote(lme4::lmer)
  
  pb_results <- pbkrtest::PBmodcomp(full_model_lme4, null_model_lme4, nsim = nsim)
  
  message(sprintf("\n--- %s ---", term))
  print(summary(pb_results), digits = 4)
  
  return(pb_results)
}

# =====================================================================
# 1. DATA IMPORT AND PREPROCESSING
# =====================================================================

my_data <- read.csv("DATA_EDA.csv", header = TRUE)
my_data <- subset(my_data, FREQUENCY >= 0.05 & FREQUENCY <= 0.25)

# Prepare variables and sum-to-zero contrasts
my_data$ID <- as.factor(my_data$ID)
my_data$IPCC <- log(as.numeric(my_data$DC) + 1)
my_data$FREQUENCY <- as.numeric(my_data$FREQUENCY) - mean(my_data$FREQUENCY)

my_data$CONDITION <- factor(
  my_data$CONDITION,
  levels = c("Single_Resting", "Paired_Resting", "Paired_Watching", "Observing", "Sending")
)

my_data$SEX <- factor(
  my_data$DIRECTED_SEX,
  levels = c("F_to_M", "M_to_F", "Males", "Females"),
  labels = c("Mixed", "Mixed", "Males", "Females")
)

contrasts(my_data$CONDITION) <- contr.sum
contrasts(my_data$SEX) <- contr.sum

# =====================================================================
# 2. MODEL 1: MAIN EFFECTS OF CONDITION, SEX, AND FREQUENCY
# =====================================================================
message("\n=== MODEL 1 ===\n")

mod_1 <- lmer(IPCC ~ CONDITION + SEX + FREQUENCY + (1 | ID),
              data = my_data, control = ctrl)
summary(mod_1)

terms_mod1 <- c("CONDITION", "SEX", "FREQUENCY")

if (RUN_BOOTSTRAP || !file.exists("results_mod1_fixed_effects.rds")) {
  results_mod1 <- lapply(terms_mod1, function(term) test_effect(mod_1, term))
  names(results_mod1) <- terms_mod1
  saveRDS(results_mod1, file = "results_mod1_fixed_effects.rds")
} else {
  results_mod1 <- readRDS("results_mod1_fixed_effects.rds")
}
print(results_mod1)

# --- Condition Pairwise Comparisons ---
message("\n=== CONDITION PAIRWISE COMPARISONS ===\n")

emm_cond <- emmeans(mod_1, ~ CONDITION, lmerTest.limit = 6210, pbkrtest.limit = 6210)
summary(emm_cond, infer = TRUE)

if (file.exists("EDA_PAIRWISE_CONDITION.rds")) {
  pairwise_cond <- readRDS("EDA_PAIRWISE_CONDITION.rds")
} else {
  pairwise_cond <- pairs(emm_cond, adjust = "tukey")
  saveRDS(pairwise_cond, file = "EDA_PAIRWISE_CONDITION.rds")
}
print(pairwise_cond)

# --- Descriptive Summary & Plot (Model 1) ---
my_data %>%
  group_by(CONDITION) %>%
  summarize(
    N = sum(!is.na(IPCC)),
    Mean = mean(IPCC, na.rm = TRUE),
    SE = sd(IPCC, na.rm = TRUE) / sqrt(N),
    .groups = "drop"
  ) %>%
  print()

plot_ipcc <- function(data, title, y0 = 0.01, y1 = 0.065, first_tick = 0.02, brk_by = 0.01) {
  x_left <- 0.4
  y_brk  <- (y0 + first_tick) / 2
  h      <- 0.02 * (y1 - y0)
  w      <- 0.07
  gap    <- 0.035 * (y1 - y0)
  
  ggplot(data, aes(x = CONDITION, y = IPCC)) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.08, linewidth = 0.7) +
    stat_summary(fun = mean, geom = "point", size = 2.2) +
    labs(title = title, x = "CONDITION", y = "IPCC") +
    scale_x_discrete(
      labels = function(x) gsub("_", "\n", x),
      expand = expansion(add = 0.6)
    ) +
    scale_y_continuous(
      breaks = seq(first_tick, y1, by = brk_by),
      expand = expansion(0)
    ) +
    coord_cartesian(ylim = c(y0, y1), clip = "off") +
    annotate("rect", xmin = x_left - w, xmax = x_left + w,
             ymin = y_brk - gap, ymax = y_brk + gap, fill = "white", colour = NA) +
    annotate("segment", x = x_left - w, xend = x_left + w,
             y = y_brk - gap - h, yend = y_brk - gap + h, colour = "grey20", linewidth = 0.8) +
    annotate("segment", x = x_left - w, xend = x_left + w,
             y = y_brk + gap - h, yend = y_brk + gap + h, colour = "grey20", linewidth = 0.8) +
    theme_minimal() +
    theme(
      panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 1),
      plot.title   = element_text(hjust = 0.5, face = "bold", size = 16, margin = margin(b = 10)),
      axis.title   = element_text(face = "bold", size = 14),
      axis.title.x = element_text(vjust = -0.5, margin = margin(t = 0)),
      axis.title.y = element_text(angle = 90, vjust = 1, hjust = 0, margin = margin(r = 20)),
      axis.text    = element_text(face = "bold", size = 12),
      legend.position = "none"
    )
}

p_mod1 <- plot_ipcc(my_data, "IPCC in EDA across Conditions")
print(p_mod1)

# =====================================================================
# 3. MODEL 3: AROUSAL AND VALENCE MODERATION ACROSS SOCIAL CONDITIONS
# =====================================================================

message("\n=== MODEL 3 ===\n")

# Filter active stimulus-exposure conditions and mean-center continuous predictors
my_data_m3 <- subset(my_data, CONDITION %in% c("Paired_Watching", "Observing", "Sending"))
my_data_m3$CONDITION <- droplevels(my_data_m3$CONDITION)

my_data_m3$AROUSAL <- as.numeric(my_data_m3$AROUSAL) - mean(my_data_m3$AROUSAL, na.rm = TRUE)
my_data_m3$VALENCE <- as.numeric(my_data_m3$VALENCE) - mean(my_data_m3$VALENCE, na.rm = TRUE)

contrasts(my_data_m3$CONDITION) <- contr.sum
contrasts(my_data_m3$SEX) <- contr.sum

mod_3 <- lmer(
  IPCC ~ AROUSAL * CONDITION + VALENCE * CONDITION + SEX + FREQUENCY +
    (1 + CONDITION + AROUSAL + VALENCE | ID),
  data = my_data_m3, control = ctrl
)
summary(mod_3)

# --- Fixed Effects (Main Effects, Interactions, and Covariates) ---
if (RUN_BOOTSTRAP || !file.exists("results_mod3_fixed_effects.rds")) {
  # 1. Main effect of Valence (ML comparison)
  mod_f_val <- lmer(IPCC ~ AROUSAL * CONDITION + VALENCE + SEX + FREQUENCY +
                      (1 + CONDITION + AROUSAL + VALENCE | ID),
                    data = my_data_m3, REML = FALSE, control = ctrl)
  mod_n_val <- lmer(IPCC ~ AROUSAL * CONDITION + SEX + FREQUENCY +
                      (1 + CONDITION + AROUSAL + VALENCE | ID),
                    data = my_data_m3, REML = FALSE, control = ctrl)
  class(mod_f_val) <- "lmerMod"
  class(mod_n_val) <- "lmerMod"
  res_valence <- PBmodcomp(mod_f_val, mod_n_val, nsim = N_SIM)
  
  # 2. Main effect of Arousal (ML comparison)
  mod_f_aro <- lmer(IPCC ~ AROUSAL + VALENCE * CONDITION + SEX + FREQUENCY +
                      (1 + CONDITION + AROUSAL + VALENCE | ID),
                    data = my_data_m3, REML = FALSE, control = ctrl)
  mod_n_aro <- lmer(IPCC ~ VALENCE * CONDITION + SEX + FREQUENCY +
                      (1 + CONDITION + AROUSAL + VALENCE | ID),
                    data = my_data_m3, REML = FALSE, control = ctrl)
  class(mod_f_aro) <- "lmerMod"
  class(mod_n_aro) <- "lmerMod"
  res_arousal <- PBmodcomp(mod_f_aro, mod_n_aro, nsim = N_SIM)
  
  # 3. Interactions and covariates
  results_mod3 <- list(
    "AROUSAL"           = res_arousal,
    "VALENCE"           = res_valence,
    "AROUSAL:CONDITION" = test_effect(mod_3, "AROUSAL:CONDITION"),
    "VALENCE:CONDITION" = test_effect(mod_3, "VALENCE:CONDITION"),
    "SEX"               = test_effect(mod_3, "SEX"),
    "FREQUENCY"         = test_effect(mod_3, "FREQUENCY")
  )
  saveRDS(results_mod3, file = "results_mod3_fixed_effects.rds")
} else {
  results_mod3 <- readRDS("results_mod3_fixed_effects.rds")
}

# Print unified summary table for all Model 3 fixed effects
summary_table_m3 <- do.call(rbind, lapply(names(results_mod3), function(term) {
  test_tab <- summary(results_mod3[[term]])$test
  data.frame(
    Term = term,
    Stat_PB = test_tab["PBtest", "stat"],
    p_value_PB = test_tab["PBtest", "p.value"],
    stringsAsFactors = FALSE
  )
}))
print(summary_table_m3, digits = 4)

# --- Simple Slopes Estimation & Testing (Arousal by Condition) ---
emm_options(pbkrtest.limit = 4000, lmerTest.limit = 4000)

trends_arousal <- emtrends(mod_3, ~ CONDITION, var = "AROUSAL")
print(summary(trends_arousal, infer = c(TRUE, TRUE)))

# Dummy-coded interaction terms to isolate condition-specific slopes via PBmodcomp
my_data_m3$AROUSAL_PW <- my_data_m3$AROUSAL * (my_data_m3$CONDITION == "Paired_Watching")
my_data_m3$VALENCE_PW <- my_data_m3$VALENCE * (my_data_m3$CONDITION == "Paired_Watching")
my_data_m3$AROUSAL_O  <- my_data_m3$AROUSAL * (my_data_m3$CONDITION == "Observing")
my_data_m3$VALENCE_O  <- my_data_m3$VALENCE * (my_data_m3$CONDITION == "Observing")
my_data_m3$AROUSAL_S  <- my_data_m3$AROUSAL * (my_data_m3$CONDITION == "Sending")
my_data_m3$VALENCE_S  <- my_data_m3$VALENCE * (my_data_m3$CONDITION == "Sending")

if (RUN_BOOTSTRAP || !file.exists("results_mod3_posthoc.rds")) {
  # Slope: Arousal in Paired Watching
  m_f_pw <- lme4::lmer(IPCC ~ CONDITION + AROUSAL + VALENCE + AROUSAL_O + AROUSAL_S + VALENCE_O + VALENCE_S + SEX + FREQUENCY + (1 + CONDITION + AROUSAL + VALENCE | ID), data = my_data_m3, control = ctrl)
  m_r_pw <- lme4::lmer(IPCC ~ CONDITION + VALENCE + AROUSAL_O + AROUSAL_S + VALENCE_O + VALENCE_S + SEX + FREQUENCY + (1 + CONDITION + AROUSAL + VALENCE | ID), data = my_data_m3, control = ctrl)
  res_A_PW <- PBmodcomp(m_f_pw, m_r_pw, nsim = N_SIM)
  
  # Slope: Arousal in Observing
  m_f_o <- lme4::lmer(IPCC ~ CONDITION + AROUSAL + VALENCE + AROUSAL_PW + AROUSAL_S + VALENCE_PW + VALENCE_S + SEX + FREQUENCY + (1 + CONDITION + AROUSAL + VALENCE | ID), data = my_data_m3, control = ctrl)
  m_r_o <- lme4::lmer(IPCC ~ CONDITION + VALENCE + AROUSAL_PW + AROUSAL_S + VALENCE_PW + VALENCE_S + SEX + FREQUENCY + (1 + CONDITION + AROUSAL + VALENCE | ID), data = my_data_m3, control = ctrl)
  res_A_O <- PBmodcomp(m_f_o, m_r_o, nsim = N_SIM)
  
  # Slope: Arousal in Sending
  m_f_s <- lme4::lmer(IPCC ~ CONDITION + AROUSAL + VALENCE + AROUSAL_O + AROUSAL_PW + VALENCE_O + VALENCE_PW + SEX + FREQUENCY + (1 + CONDITION + AROUSAL + VALENCE | ID), data = my_data_m3, control = ctrl)
  m_r_s <- lme4::lmer(IPCC ~ CONDITION + VALENCE + AROUSAL_O + AROUSAL_PW + VALENCE_O + VALENCE_PW + SEX + FREQUENCY + (1 + CONDITION + AROUSAL + VALENCE | ID), data = my_data_m3, control = ctrl)
  res_A_S <- PBmodcomp(m_f_s, m_r_s, nsim = N_SIM)
  
  slopes_arousal_results <- list(
    A_PW_Slope = res_A_PW,
    A_O_Slope  = res_A_O,
    A_S_Slope  = res_A_S
  )
  saveRDS(slopes_arousal_results, file = "results_mod3_posthoc.rds")
} else {
  slopes_arousal_results <- readRDS("results_mod3_posthoc.rds")
}
print(slopes_arousal_results)

# --- Interaction Plot (Model 3) ---
p_mod3 <- interact_plot(
  mod_3,
  pred = AROUSAL,
  modx = CONDITION,
  interval = TRUE,
  plot.points = FALSE,
  y.label = "IPCC",
  x.label = "AROUSAL",
  legend.main = "CONDITION",
  modx.labels = c("Paired\nWatching", "Observing", "Sending"),
  facet.modx = TRUE
) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  scale_y_continuous(
    breaks = c(-0.025, 0, 0.025, 0.05, 0.075, 0.1),
    labels = function(x) ifelse(abs(x) < .Machine$double.eps^0.5, "0", sprintf("%.3f", x))
  ) +
  coord_cartesian(ylim = c(-0.025, 0.10)) +
  labs(title = "Variation of IPCC in EDA with AROUSAL") +
  scale_color_manual(values = rep("grey25", 3)) +
  scale_fill_manual(values = rep("grey65", 3)) +
  theme_minimal() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 9),
    plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
    panel.border = element_rect(color = "grey60", fill = NA, linewidth = 0.1),
    panel.spacing = unit(0.5, "lines"),
    axis.title = element_text(face = "bold", size = 8),
    axis.text = element_text(face = "bold", size = 8)
  )
print(p_mod3)

# =====================================================================
# 4. MODEL 5: DIRECTIONALITY IN MIXED-SEX DYADS
# =====================================================================
message("\n=== MODEL 5 ===\n")

# Reload raw dataset to preserve original F_to_M and M_to_F labels
my_data_raw <- read.csv("DATA_EDA.csv", header = TRUE)
my_data_raw <- subset(my_data_raw, FREQUENCY >= 0.05 & FREQUENCY <= 0.25)

my_data_m5 <- my_data_raw %>%
  filter(DIRECTED_SEX %in% c("M_to_F", "F_to_M")) %>%
  mutate(
    ID = as.factor(ID),
    IPCC = log(as.numeric(DC) + 1),
    FREQUENCY = as.numeric(FREQUENCY) - mean(FREQUENCY),
    CONDITION = factor(CONDITION, levels = c("Single_Resting", "Paired_Resting", "Paired_Watching", "Observing", "Sending")),
    DIRECTION = factor(
      case_when(
        DIRECTED_SEX == "F_to_M" ~ "f-->m",
        DIRECTED_SEX == "M_to_F" ~ "m-->f"
      )
    )
  )

contrasts(my_data_m5$CONDITION) <- contr.sum
contrasts(my_data_m5$DIRECTION) <- contr.sum

mod_5 <- lmer(IPCC ~ CONDITION + DIRECTION + FREQUENCY + (1 | ID),
              data = my_data_m5, control = ctrl)
summary(mod_5)

terms_mod5 <- c("DIRECTION", "CONDITION", "FREQUENCY")

if (RUN_BOOTSTRAP || !file.exists("results_mod5_fixed_effects.rds")) {
  results_mod5 <- lapply(terms_mod5, function(term) test_effect(mod_5, term))
  names(results_mod5) <- terms_mod5
  saveRDS(results_mod5, file = "results_mod5_fixed_effects.rds")
} else {
  results_mod5 <- readRDS("results_mod5_fixed_effects.rds")
}
print(results_mod5)
