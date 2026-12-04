# =====================================================================
# LINEAR MIXED-EFFECTS MODELS - HRV (HF-HRV: 0.15 - 0.40 Hz)
# =====================================================================

# Load required packages
library(lmerTest)
library(lme4)
library(pbkrtest)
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

my_data <- read.csv("DATA_HRV.csv", header = TRUE)
my_data <- subset(my_data, FREQUENCY >= 0.15 & FREQUENCY <= 0.40)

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
# 2. MODEL 2: MAIN EFFECTS OF CONDITION, SEX, AND FREQUENCY
# =====================================================================
message("\n=== MODEL 2 ===\n")

mod_2 <- lmer(
  IPCC ~ CONDITION + SEX + FREQUENCY + (1 + CONDITION + FREQUENCY | ID),
  data = my_data, control = ctrl
)
summary(mod_2)

terms_mod2 <- c("CONDITION", "SEX", "FREQUENCY")

if (RUN_BOOTSTRAP || !file.exists("results_mod2_fixed_effects.rds")) {
  results_mod2 <- lapply(terms_mod2, function(term) test_effect(mod_2, term))
  names(results_mod2) <- terms_mod2
  saveRDS(results_mod2, file = "results_mod2_fixed_effects.rds")
} else {
  results_mod2 <- readRDS("results_mod2_fixed_effects.rds")
}

print(results_mod2)

# =====================================================================
# 3. MODEL 4: AROUSAL AND VALENCE ACROSS SOCIAL CONDITIONS
# =====================================================================
message("\n=== MODEL 4 ===\n")

# Filter active stimulus-exposure conditions and mean-center continuous predictors
my_data_m4 <- subset(my_data, CONDITION %in% c("Paired_Watching", "Observing", "Sending"))
my_data_m4$CONDITION <- droplevels(my_data_m4$CONDITION)

my_data_m4$AROUSAL <- as.numeric(my_data_m4$AROUSAL) - mean(my_data_m4$AROUSAL, na.rm = TRUE)
my_data_m4$VALENCE <- as.numeric(my_data_m4$VALENCE) - mean(my_data_m4$VALENCE, na.rm = TRUE)

contrasts(my_data_m4$CONDITION) <- contr.sum
contrasts(my_data_m4$SEX) <- contr.sum

mod_4 <- lmer(
  IPCC ~ AROUSAL * CONDITION + VALENCE * CONDITION + SEX + FREQUENCY +
    (1 + CONDITION * AROUSAL + FREQUENCY + VALENCE | ID),
  data = my_data_m4, control = ctrl
)
summary(mod_4)

# --- Fixed Effects (Main Effects, Interactions, and Covariates) ---
if (RUN_BOOTSTRAP || !file.exists("results_mod4_fixed_effects.rds")) {
  # Main effect of Valence (ML comparison)
  mod_f_val <- lmer(IPCC ~ AROUSAL * CONDITION + VALENCE + SEX + FREQUENCY +
                      (1 + CONDITION * AROUSAL + FREQUENCY + VALENCE | ID),
                    data = my_data_m4, REML = FALSE, control = ctrl)
  mod_n_val <- lmer(IPCC ~ AROUSAL * CONDITION + SEX + FREQUENCY +
                      (1 + CONDITION * AROUSAL + FREQUENCY + VALENCE | ID),
                    data = my_data_m4, REML = FALSE, control = ctrl)
  class(mod_f_val) <- "lmerMod"
  class(mod_n_val) <- "lmerMod"
  res_valence <- PBmodcomp(mod_f_val, mod_n_val, nsim = N_SIM)
  
  # Main effect of Arousal (ML comparison)
  mod_f_aro <- lmer(IPCC ~ AROUSAL + VALENCE * CONDITION + SEX + FREQUENCY +
                      (1 + CONDITION * AROUSAL + FREQUENCY + VALENCE | ID),
                    data = my_data_m4, REML = FALSE, control = ctrl)
  mod_n_aro <- lmer(IPCC ~ VALENCE * CONDITION + SEX + FREQUENCY +
                      (1 + CONDITION * AROUSAL + FREQUENCY + VALENCE | ID),
                    data = my_data_m4, REML = FALSE, control = ctrl)
  class(mod_f_aro) <- "lmerMod"
  class(mod_n_aro) <- "lmerMod"
  res_arousal <- PBmodcomp(mod_f_aro, mod_n_aro, nsim = N_SIM)
  
  # Interactions and covariates
  results_mod4 <- list(
    "AROUSAL"           = res_arousal,
    "VALENCE"           = res_valence,
    "AROUSAL:CONDITION" = test_effect(mod_4, "AROUSAL:CONDITION"),
    "VALENCE:CONDITION" = test_effect(mod_4, "VALENCE:CONDITION"),
    "SEX"               = test_effect(mod_4, "SEX"),
    "FREQUENCY"         = test_effect(mod_4, "FREQUENCY")
  )
  saveRDS(results_mod4, file = "results_mod4_fixed_effects.rds")
} else {
  results_mod4 <- readRDS("results_mod4_fixed_effects.rds")
}

summary_table_m4 <- do.call(rbind, lapply(names(results_mod4), function(term) {
  test_tab <- summary(results_mod4[[term]])$test
  data.frame(
    Term = term,
    Stat_PB = test_tab["PBtest", "stat"],
    p_value_PB = test_tab["PBtest", "p.value"],
    stringsAsFactors = FALSE
  )
}))
print(summary_table_m4, digits = 4)

# =====================================================================
# 4. MODEL 6: DIRECTIONALITY IN MIXED-SEX DYADS
# =====================================================================
message("\n=== MODEL 6 ===\n")

# Reload raw dataset to preserve directional labels (F_to_M, M_to_F)
my_data_raw <- read.csv("DATA_HRV.csv", header = TRUE)
my_data_raw <- subset(my_data_raw, FREQUENCY >= 0.15 & FREQUENCY <= 0.40)

my_data_m6 <- my_data_raw %>%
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

contrasts(my_data_m6$CONDITION) <- contr.sum
contrasts(my_data_m6$DIRECTION) <- contr.sum

mod_6 <- lmer(
  IPCC ~ DIRECTION + CONDITION + FREQUENCY + (1 + DIRECTION | ID),
  data = my_data_m6, control = ctrl
)
summary(mod_6)

terms_mod6 <- c("DIRECTION", "CONDITION", "FREQUENCY")

if (RUN_BOOTSTRAP || !file.exists("results_mod6_fixed_effects.rds")) {
  results_mod6 <- lapply(terms_mod6, function(term) test_effect(mod_6, term))
  names(results_mod6) <- terms_mod6
  saveRDS(results_mod6, file = "results_mod6_fixed_effects.rds")
} else {
  results_mod6 <- readRDS("results_mod6_fixed_effects.rds")
}
print(results_mod6)

# --- Descriptive Summary & Marginal Means (Direction) ---
my_data_m6 %>%
  group_by(DIRECTION) %>%
  summarize(
    N = sum(!is.na(IPCC)),
    Mean = mean(IPCC, na.rm = TRUE),
    SD = sd(IPCC, na.rm = TRUE),
    SE = SD / sqrt(N),
    .groups = "drop"
  ) %>%
  print()

emm_dir <- emmeans(mod_6, ~ DIRECTION, lmer.df = "kenward-roger", pbkrtest.limit = 6210)
print(summary(emm_dir))

ci_dir <- as.data.frame(confint(pairs(emm_dir, adjust = "none")))
print(ci_dir[, c("contrast", "estimate", "SE", "df", "lower.CL", "upper.CL")])

# --- Direction Plot (Model 6) ---
p_mod6 <- ggplot(my_data_m6, aes(x = DIRECTION, y = IPCC)) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.10, linewidth = 1.2) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  coord_cartesian(ylim = c(0.04, 0.06)) +
  labs(
    title = "IPCC in HF-HRV in Mixed-Sex Dyads",
    x = "DIRECTION",
    y = "IPCC"
  ) +
  theme_minimal() +
  theme(
    panel.border = element_rect(colour = "grey60", fill = NA, linewidth = 1),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16, margin = margin(b = 10)),
    axis.title = element_text(face = "bold", size = 14),
    axis.title.x = element_text(vjust = -0.5, margin = margin(t = 0)),
    axis.title.y = element_text(angle = 90, vjust = 1, hjust = 0, margin = margin(r = 20)),
    axis.text = element_text(face = "bold", size = 12),
    legend.position = "none"
  )
print(p_mod6)

