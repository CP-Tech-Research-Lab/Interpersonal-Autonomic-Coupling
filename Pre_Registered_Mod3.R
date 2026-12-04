# =====================================================================
# LINEAR MIXED-EFFECTS MODELS - EDA
# =====================================================================

# Setup
cat("\014")
rm(list = ls())

# Load required packages
library(lmerTest)
library(lme4)
library(pbkrtest)
library(interactions)
library(ggplot2)
library(emmeans)

set.seed(42)

# Toggle: TRUE = run parametric bootstrap from scratch and save .rds;
#         FALSE = load previously saved .rds results and print them
RUN_BOOTSTRAP <- FALSE

# =====================================================================
# DATA IMPORT AND PREPROCESSING
# =====================================================================

# Get file path relative to script location
script_dir <- dirname(rstudioapi::getSourceEditorContext()$path)
file_path <- file.path(script_dir, "DATA_EDA.csv")

# Import and filter data (EDAsymp band: 0.05-0.25 Hz)
my_data <- read.csv(file_path, header = TRUE)
my_data <- subset(my_data, FREQUENCY >= 0.05 & FREQUENCY <= 0.25)

# Prepare variables
my_data$ID <- as.factor(my_data$ID)
my_data$IPCC <- log(as.numeric(my_data$DC) + 1)
my_data$FREQUENCY <- as.numeric(my_data$FREQUENCY) - mean(my_data$FREQUENCY)
my_data$CONDITION <- factor(
  my_data$CONDITION,
  levels = c("Single_Resting", "Paired_Resting", "Paired_Watching", "Observing", "Sending")
)
my_data$DIRECTED_SEX <- factor(
  my_data$DIRECTED_SEX, 
  levels = c("F_to_M", "M_to_F", "Males", "Females")
)

# Set contrasts
contrasts(my_data$CONDITION) <- contr.sum
contrasts(my_data$DIRECTED_SEX) <- contr.sum
contrasts(my_data$ID) <- contr.sum

# Setting controls for LMER model
ctrl <- lmerControl(
  optimizer = "bobyqa",
  optCtrl = list(maxfun = 2e5)
)

N <- 1000

# Helper function for parametric bootstrap model comparison
test_effect <- function(full_model, term, nsim = N) {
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
# PRE-REGISTERED MODEL 3 
# =====================================================================

message("\n=== PRE-REGISTERED MODEL 3 ===\n")

# Filter and prepare data for Model 3
my_data_m2 <- subset(my_data, CONDITION %in% c("Paired_Watching", "Observing", "Sending"))
my_data_m2$CONDITION <- droplevels(my_data_m2$CONDITION)

# Center arousal and valence
my_data_m2$AROUSAL <- as.numeric(my_data_m2$AROUSAL) - mean(my_data_m2$AROUSAL)
my_data_m2$VALENCE <- as.numeric(my_data_m2$VALENCE) - mean(my_data_m2$VALENCE)

# Reset contrasts for filtered data
contrasts(my_data_m2$CONDITION) <- contr.sum
contrasts(my_data_m2$DIRECTED_SEX) <- contr.sum
contrasts(my_data_m2$ID) <- contr.sum

# Fit model with interaction terms
mod_3 <- lmer(IPCC ~ AROUSAL*CONDITION + VALENCE*CONDITION + DIRECTED_SEX + FREQUENCY + (1 | ID), 
              data = my_data_m2, control = ctrl)

prereg_rds_path <- file.path(script_dir, "results_prereg_mod3.rds")

if (RUN_BOOTSTRAP) {
  #----------------------------------------------------
  #                TESTING VALENCE
  #----------------------------------------------------
  mod_f_val <- lmer(IPCC ~ AROUSAL * CONDITION + VALENCE + DIRECTED_SEX + FREQUENCY + (1 | ID), 
                    data = my_data_m2, REML = FALSE, control = ctrl)
  
  mod_n_val <- lmer(IPCC ~ AROUSAL * CONDITION + DIRECTED_SEX + FREQUENCY + (1 | ID), 
                    data = my_data_m2, REML = FALSE, control = ctrl)
  
  class(mod_f_val) <- "lmerMod"
  class(mod_n_val) <- "lmerMod"
  
  results_VALENCE <- PBmodcomp(mod_f_val, mod_n_val, nsim = N)
  message("\n--- VALENCE ---")
  print(summary(results_VALENCE), digits = 4)
  
  #----------------------------------------------------
  #                TESTING AROUSAL
  #----------------------------------------------------
  mod_f_aro <- lmer(IPCC ~ AROUSAL + VALENCE * CONDITION + DIRECTED_SEX + FREQUENCY + (1 | ID), 
                    data = my_data_m2, REML = FALSE, control = ctrl)
  
  mod_n_aro <- lmer(IPCC ~ VALENCE * CONDITION + DIRECTED_SEX + FREQUENCY + (1 | ID), 
                    data = my_data_m2, REML = FALSE, control = ctrl)
  
  class(mod_f_aro) <- "lmerMod"
  class(mod_n_aro) <- "lmerMod"
  
  results_AROUSAL <- PBmodcomp(mod_f_aro, mod_n_aro, nsim = N)
  message("\n--- AROUSAL ---")
  print(summary(results_AROUSAL), digits = 4)
  
  results_prereg_mod3 <- list(
    "AROUSAL"           = results_AROUSAL,
    "VALENCE"           = results_VALENCE,
    "AROUSAL:CONDITION" = test_effect(mod_3, "AROUSAL:CONDITION"),
    "VALENCE:CONDITION" = test_effect(mod_3, "VALENCE:CONDITION"),
    "DIRECTED_SEX"      = test_effect(mod_3, "DIRECTED_SEX"),
    "FREQUENCY"         = test_effect(mod_3, "FREQUENCY")
  )
  saveRDS(results_prereg_mod3, prereg_rds_path)
  
} else {
  message("Loading saved bootstrap results from: ", prereg_rds_path)
  results_prereg_mod3 <- readRDS(prereg_rds_path)
  for (term_name in names(results_prereg_mod3)) {
    message(sprintf("\n--- %s ---", term_name))
    print(summary(results_prereg_mod3[[term_name]]), digits = 4)
  }
}

# =====================================================================
# SLOPES ESTIMATION
# =====================================================================
# Estimating the effect of Arousal and Valence on IPCC in three experimental 
# conditions involving emotional stimuli exposure: Paired Watching, Observing, Sending.

# We obtained the slopes using emtrends, while the significance was tested 
# with PBtest, coherently with the rest of the analysis

emm_options(pbkrtest.limit = 4000, lmerTest.limit = 4000)

# AROUSAL
message("\n Arousal*Condition Slopes \n")
arousal_slopes <- summary(emtrends(mod_3, ~ CONDITION, var = "AROUSAL"))[, c("CONDITION", "AROUSAL.trend")]
print(arousal_slopes)
# =====================================================================
# TESTING SLOPES
# =====================================================================

posthoc_rds_path <- file.path(script_dir, "results_posthoc_mod3.rds")

if (RUN_BOOTSTRAP) {
  # Interaction Effects Isolation
  my_data_m2$AROUSAL_PW <- my_data_m2$AROUSAL*(my_data_m2$CONDITION == "Paired_Watching")
  my_data_m2$VALENCE_PW <- my_data_m2$VALENCE*(my_data_m2$CONDITION == "Paired_Watching")
  my_data_m2$AROUSAL_O  <- my_data_m2$AROUSAL*(my_data_m2$CONDITION == "Observing")
  my_data_m2$VALENCE_O  <- my_data_m2$VALENCE*(my_data_m2$CONDITION == "Observing")
  my_data_m2$AROUSAL_S  <- my_data_m2$AROUSAL*(my_data_m2$CONDITION == "Sending")
  my_data_m2$VALENCE_S  <- my_data_m2$VALENCE*(my_data_m2$CONDITION == "Sending")
  
  # AROUSAL*PAIRED_WATCHING
  message("\n Testing Slope : AROUSAL*PAIRED WATCHING \n")
  m_f <- lme4::lmer(IPCC ~ CONDITION + AROUSAL + VALENCE + AROUSAL_O + AROUSAL_S + VALENCE_O + VALENCE_S + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m2, control = ctrl)
  m_r <- lme4::lmer(IPCC ~ CONDITION + VALENCE + AROUSAL_O + AROUSAL_S + VALENCE_O + VALENCE_S + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m2, control = ctrl)
  results_A_PW <- PBmodcomp(m_f, m_r, nsim = N)
  print(summary(results_A_PW), digits = 4)
  
  # AROUSAL*OBSERVING
  message("\n Testing Slope : AROUSAL*OBSERVING \n")
  m_f <- lme4::lmer(IPCC ~ CONDITION + AROUSAL + VALENCE + AROUSAL_PW + AROUSAL_S + VALENCE_PW + VALENCE_S + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m2, control = ctrl)
  m_r <- lme4::lmer(IPCC ~ CONDITION + VALENCE + AROUSAL_PW + AROUSAL_S + VALENCE_PW + VALENCE_S + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m2, control = ctrl)
  results_A_O <- PBmodcomp(m_f, m_r, nsim = N)
  print(summary(results_A_O), digits = 4)
  
  # AROUSAL*SENDING
  message("\n Testing Slope : AROUSAL*SENDING \n")
  m_f <- lme4::lmer(IPCC ~ CONDITION + AROUSAL + VALENCE + AROUSAL_O + AROUSAL_PW + VALENCE_O + VALENCE_PW + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m2, control = ctrl)
  m_r <- lme4::lmer(IPCC ~ CONDITION + VALENCE + AROUSAL_O + AROUSAL_PW + VALENCE_O + VALENCE_PW + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m2, control = ctrl)
  results_A_S <- PBmodcomp(m_f, m_r, nsim = N)
  print(summary(results_A_S), digits = 4)
  
  results_posthoc_mod3 <- list(
    "AROUSAL_Paired_Watching" = results_A_PW,
    "AROUSAL_Observing"       = results_A_O,
    "AROUSAL_Sending"         = results_A_S
  )
  saveRDS(results_posthoc_mod3, posthoc_rds_path)
  
} else {
  message("Loading saved post-hoc slope results from: ", posthoc_rds_path)
  results_posthoc_mod3 <- readRDS(posthoc_rds_path)
  for (slope_name in names(results_posthoc_mod3)) {
    message(sprintf("\n--- %s ---", slope_name))
    print(summary(results_posthoc_mod3[[slope_name]]), digits = 4)
  }
}

# =====================================================================
# GRAPHS - AROUSAL X CONDITION
# =====================================================================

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
