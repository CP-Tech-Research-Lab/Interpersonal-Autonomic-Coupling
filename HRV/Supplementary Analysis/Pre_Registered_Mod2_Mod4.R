# =====================================================================
# LINEAR MIXED-EFFECTS MODELS - HF-HRV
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
file_path <- file.path(script_dir, "DATA_HRV.csv")

# Import and filter data (HF band: 0.15-0.40 Hz)
my_data <- read.csv(file_path, header = TRUE)
my_data <- subset(my_data, FREQUENCY >= 0.15 & FREQUENCY <= 0.40)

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

# Function for parametric bootstrap model comparison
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
# MODEL 2
# =====================================================================

message("=== MODEL 2 ===\n")

mod_2 <- lmer(IPCC ~ CONDITION + DIRECTED_SEX + FREQUENCY + (1 | ID), 
              data = my_data, control = ctrl)

mod2_rds_path <- file.path(script_dir, "results_prereg_mod2.rds")

if (RUN_BOOTSTRAP) {
  results_mod2 <- list(
    "CONDITION"    = test_effect(mod_2, "CONDITION"),
    "DIRECTED_SEX" = test_effect(mod_2, "DIRECTED_SEX"),
    "FREQUENCY"    = test_effect(mod_2, "FREQUENCY")
  )
  saveRDS(results_mod2, mod2_rds_path)
} else {
  message("Loading saved Model 2 bootstrap results from: ", mod2_rds_path)
  results_mod2 <- readRDS(mod2_rds_path)
  for (term_name in names(results_mod2)) {
    message(sprintf("\n--- %s ---", term_name))
    print(summary(results_mod2[[term_name]]), digits = 4)
  }
}

# =====================================================================
# GRAPH - CONDITION PAIRWISE COMPARISONS
# =====================================================================

message("\n=== CONDITION PAIRWISE COMPARISONS ===\n")
# Uploading CONDITION pairwise comparisons results
file_path <- file.path(script_dir, "results_HRV_condition.rds")

results_CONDITION_PAIRWISE <- readRDS(file_path)
print(results_CONDITION_PAIRWISE)

p_cond <- ggplot(my_data, aes(x = CONDITION, y = IPCC)) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2, linewidth = 1.2) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  labs(
    title = "IPCC in HF-HRV across Conditions",
    x = "CONDITION",
    y = "IPCC"
  ) +
  scale_x_discrete(labels = function(x) gsub("_", "\n", x)) +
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
print(p_cond)

# =====================================================================
# GRAPH - DIRECTED_SEX PAIRWISE COMPARISONS
# =====================================================================

message("\n=== DIRECTED_SEX PAIRWISE COMPARISONS ===\n")
# Uploading DIRECTED_SEX pairwise comparisons results
file_path <- file.path(script_dir, "results_HRV_directed_sex.rds")

results_DIRECTED_SEX_PAIRWISE <- readRDS(file_path)
print(results_DIRECTED_SEX_PAIRWISE)

p_sex <- ggplot(my_data, aes(x = DIRECTED_SEX, y = IPCC)) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2, linewidth = 1.2) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  labs(
    title = "IPCC in HF-HRV across Directed Sex Combinations",
    x = "DIRECTED_SEX",
    y = "IPCC"
  ) +
  scale_x_discrete(labels = c(
    "F_to_M"  = "f-->m",
    "M_to_F"  = "m-->f",
    "Males"   = "m-->m",
    "Females" = "f-->f"
  )) +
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
print(p_sex)

# =====================================================================
# MODEL 4
# =====================================================================

message("\n=== MODEL 4 ===\n")

# Filter and prepare data for Model 4
my_data_m4 <- subset(my_data, CONDITION %in% c("Paired_Watching", "Observing", "Sending"))
my_data_m4$CONDITION <- droplevels(my_data_m4$CONDITION)

# Center arousal and valence
my_data_m4$AROUSAL <- as.numeric(my_data_m4$AROUSAL) - mean(my_data_m4$AROUSAL)
my_data_m4$VALENCE <- as.numeric(my_data_m4$VALENCE) - mean(my_data_m4$VALENCE)

# Reset contrasts for filtered data
contrasts(my_data_m4$CONDITION) <- contr.sum
contrasts(my_data_m4$DIRECTED_SEX) <- contr.sum
contrasts(my_data_m4$ID) <- contr.sum

# Fit model with interaction terms
mod_4 <- lmer(IPCC ~ AROUSAL*CONDITION + VALENCE*CONDITION + DIRECTED_SEX + FREQUENCY + (1 | ID), 
              data = my_data_m4, control = ctrl)

mod4_rds_path <- file.path(script_dir, "results_prereg_mod4.rds")

if (RUN_BOOTSTRAP) {
  # Test main effects in models without the respective interaction term
  mod_no_aro_int <- lmer(IPCC ~ AROUSAL + VALENCE*CONDITION + DIRECTED_SEX + FREQUENCY + (1 | ID), 
                         data = my_data_m4, control = ctrl)
  mod_no_val_int <- lmer(IPCC ~ AROUSAL*CONDITION + VALENCE + DIRECTED_SEX + FREQUENCY + (1 | ID), 
                         data = my_data_m4, control = ctrl)
  
  results_mod4 <- list(
    "AROUSAL"           = test_effect(mod_no_aro_int, "AROUSAL"),
    "VALENCE"           = test_effect(mod_no_val_int, "VALENCE"),
    "AROUSAL:CONDITION" = test_effect(mod_4, "AROUSAL:CONDITION"),
    "VALENCE:CONDITION" = test_effect(mod_4, "VALENCE:CONDITION"),
    "DIRECTED_SEX"      = test_effect(mod_4, "DIRECTED_SEX"),
    "FREQUENCY"         = test_effect(mod_4, "FREQUENCY")
  )
  saveRDS(results_mod4, mod4_rds_path)
} else {
  message("Loading saved Model 4 bootstrap results from: ", mod4_rds_path)
  results_mod4 <- readRDS(mod4_rds_path)
  for (term_name in names(results_mod4)) {
    message(sprintf("\n--- %s ---", term_name))
    print(summary(results_mod4[[term_name]]), digits = 4)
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
arousal_slopes <- summary(emtrends(mod_4, ~ CONDITION, var = "AROUSAL"))[, c("CONDITION", "AROUSAL.trend")]
print(arousal_slopes)
# =====================================================================
# TESTING SLOPES
# =====================================================================

# Creating conditional interaction variables to isolate the effects of 
# Arousal and Valence within each specific level of the CONDITION factor. 
# This dummy-coding approach allows us to test the significance of the 
# slopes for each condition independently by comparing full and reduced 
# models using the PBmodcomp function.

posthoc_rds_path <- file.path(script_dir, "results_posthoc_mod4.rds")

if (RUN_BOOTSTRAP) {
  # Interaction Effects Isolation
  my_data_m4$AROUSAL_PW <- my_data_m4$AROUSAL*(my_data_m4$CONDITION == "Paired_Watching")
  my_data_m4$VALENCE_PW <- my_data_m4$VALENCE*(my_data_m4$CONDITION == "Paired_Watching")
  my_data_m4$AROUSAL_O  <- my_data_m4$AROUSAL*(my_data_m4$CONDITION == "Observing")
  my_data_m4$VALENCE_O  <- my_data_m4$VALENCE*(my_data_m4$CONDITION == "Observing")
  my_data_m4$AROUSAL_S  <- my_data_m4$AROUSAL*(my_data_m4$CONDITION == "Sending")
  my_data_m4$VALENCE_S  <- my_data_m4$VALENCE*(my_data_m4$CONDITION == "Sending")
  
  # AROUSAL*PAIRED_WATCHING
  message("\n Testing Slope : AROUSAL*PAIRED WATCHING \n")
  m_f <- lme4::lmer(IPCC ~ CONDITION + AROUSAL + VALENCE + AROUSAL_O + AROUSAL_S + VALENCE_O + VALENCE_S + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m4, control = ctrl)
  m_r <- lme4::lmer(IPCC ~ CONDITION + VALENCE + AROUSAL_O + AROUSAL_S + VALENCE_O + VALENCE_S + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m4, control = ctrl)
  results_A_PW <- pbkrtest::PBmodcomp(m_f, m_r, nsim = N)
  print(summary(results_A_PW), digits = 4)
  
  # AROUSAL*OBSERVING
  message("\n Testing Slope : AROUSAL*OBSERVING \n")
  m_f <- lme4::lmer(IPCC ~ CONDITION + AROUSAL + VALENCE + AROUSAL_PW + AROUSAL_S + VALENCE_PW + VALENCE_S + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m4, control = ctrl)
  m_r <- lme4::lmer(IPCC ~ CONDITION + VALENCE + AROUSAL_PW + AROUSAL_S + VALENCE_PW + VALENCE_S + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m4, control = ctrl)
  results_A_O <- pbkrtest::PBmodcomp(m_f, m_r, nsim = N)
  print(summary(results_A_O), digits = 4)
  
  # AROUSAL*SENDING
  message("\n Testing Slope : AROUSAL*SENDING \n")
  m_f <- lme4::lmer(IPCC ~ CONDITION + AROUSAL + VALENCE + AROUSAL_O + AROUSAL_PW + VALENCE_O + VALENCE_PW + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m4, control = ctrl)
  m_r <- lme4::lmer(IPCC ~ CONDITION + VALENCE + AROUSAL_O + AROUSAL_PW + VALENCE_O + VALENCE_PW + DIRECTED_SEX + FREQUENCY + (1|ID), data = my_data_m4, control = ctrl)
  results_A_S <- pbkrtest::PBmodcomp(m_f, m_r, nsim = N)
  print(summary(results_A_S), digits = 4)
  
  results_posthoc_mod4 <- list(
    "AROUSAL_Paired_Watching" = results_A_PW,
    "AROUSAL_Observing"       = results_A_O,
    "AROUSAL_Sending"         = results_A_S
  )
  saveRDS(results_posthoc_mod4, posthoc_rds_path)
} else {
  message("Loading saved post-hoc slope results from: ", posthoc_rds_path)
  results_posthoc_mod4 <- readRDS(posthoc_rds_path)
  for (slope_name in names(results_posthoc_mod4)) {
    message(sprintf("\n--- %s ---", slope_name))
    print(summary(results_posthoc_mod4[[slope_name]]), digits = 4)
  }
}
# =====================================================================
# GRAPHS - AROUSAL
# =====================================================================
p_arousal <- interact_plot(
  mod_4,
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
  labs(title = "Variation of IPCC in HF-HRV with AROUSAL") +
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
print(p_arousal)
