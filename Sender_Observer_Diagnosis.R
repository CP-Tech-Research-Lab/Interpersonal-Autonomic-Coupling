# =====================================================================
# TIME-REVERSAL CONTROL & SIGNAL QUALITY EQUIVALENCE - EDA
# =====================================================================

cat("\014")
rm(list = ls())

# Load required packages
library(lmerTest)
library(lme4)
library(pbkrtest)
library(ggplot2)
library(emmeans)
library(TOSTER)

# Set working directory to script location (if running in RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# Reproducibility and execution settings
set.seed(42)
N_SIM <- 1000            # Number of parametric bootstrap iterations
RUN_BOOTSTRAP <- FALSE   # Set to TRUE to recompute PBmodcomp; FALSE loads cached .rds file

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
# 1. TIME-REVERSAL CONTROL MODEL (ORIGINAL VS. FLIPPED dIPCC)
# =====================================================================
message("\n=== TIME-REVERSAL CONTROL (dIPCC: OBSERVING - SENDING) ===\n")

# Import dataset (dIPCC = IPCC_Observing - IPCC_Sending)
my_data <- read.csv("FLIPPED_AND_ORIGINAL.csv", header = TRUE)

# Prepare variables and sum-to-zero contrasts
my_data$ID        <- as.factor(my_data$ID)
my_data$dIPCC     <- as.numeric(my_data$dIPCC)
my_data$FREQUENCY <- as.numeric(my_data$FREQUENCY) - mean(my_data$FREQUENCY, na.rm = TRUE)
my_data$FLIP      <- factor(my_data$FLIP, levels = c("ORIGINAL", "FLIPPED"))

contrasts(my_data$FLIP) <- contr.sum

# Fit Linear Mixed-Effects Model comparing Original vs. Time-Reversed (Flipped) signals
mod_tr <- lmer(dIPCC ~ FLIP + (1 | ID), data = my_data, control = ctrl)
summary(mod_tr)

# Estimated marginal means and pairwise comparison
emms_tr <- emmeans(mod_tr, ~ FLIP)
print(emms_tr)
print(pairs(emms_tr))
print(confint(pairs(emms_tr)))

res_tr <- test_effect(mod_tr, "FLIP")
print(summary(res_tr), digits = 4)

# Plot Original vs. Flipped dIPCC
p_tr <- ggplot(my_data, aes(x = FLIP, y = dIPCC)) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.15, linewidth = 1.2) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  coord_cartesian(ylim = c(-0.01, 0.01)) +
  scale_y_continuous(
    labels = function(x) ifelse(abs(x) < .Machine$double.eps^0.5, "0", sprintf("%.3f", x))
  ) +
  labs(
    title = "Original and Flipped dIPCC",
    x     = "FLIP",
    y     = "dIPCC"
  ) +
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
print(p_tr)

# =====================================================================
# 2. EQUIVALENCE TESTS (TOST): OBSERVER VS. SENDER EDA PROPERTIES
# =====================================================================
message("\n=== SIGNAL PROPERTIES EQUIVALENCE TESTS (WILCOXON TOST) ===\n")

# --- 2A. Signal-to-Noise Ratio (cvxEDA) ---
data_snr_cvx <- read.csv("SNR_cvxEDA.csv", header = TRUE)
res_snr_cvx <- wilcox_TOST(
  x      = as.numeric(data_snr_cvx$mean_SNR_Observer),
  y      = as.numeric(data_snr_cvx$mean_SNR_Sender),
  paired = TRUE,
  eqb    = 2.5,
  alpha  = 0.05
)
print(round(res_snr_cvx$TOST, 4))
print(res_snr_cvx)

# --- 2B. EDA Signal Variance ---
data_var <- read.csv("variance.csv", header = TRUE)
res_var <- wilcox_TOST(
  x      = as.numeric(data_var$mean_v_Observer),
  y      = as.numeric(data_var$mean_v_Sender),
  paired = TRUE,
  eqb    = 0.15,
  alpha  = 0.05
)
print(round(res_var$TOST, 4))
print(res_var)
