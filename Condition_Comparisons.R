# =====================================================================
# PAIRWISE COMPARISONS & MARGINAL MEANS - EDA (EDAsymp: 0.05 - 0.25 Hz)
# =====================================================================

cat("\014")
rm(list = ls())

# Load required packages
library(lmerTest)
library(lme4)
library(pbkrtest)
library(dplyr)
library(purrr)
library(emmeans)

# Set working directory to script location (if running in RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# Reproducibility and execution settings
set.seed(42)
N_SIM <- 1000            # Number of parametric bootstrap iterations
RUN_BOOTSTRAP <- FALSE   # Set to TRUE to recompute PBmodcomp; FALSE loads cached .rds file

ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# =====================================================================
# 1. DATA IMPORT AND PREPROCESSING
# =====================================================================

my_data <- read.csv("DATA_EDA.csv", header = TRUE)
my_data <- subset(my_data, FREQUENCY >= 0.05 & FREQUENCY <= 0.25)

# Prepare variables and sum-to-zero contrasts
my_data$ID        <- as.factor(my_data$ID)
my_data$IPCC      <- log(as.numeric(my_data$DC) + 1)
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
contrasts(my_data$SEX)       <- contr.sum

# Fit global model (Model 1)
mod_full <- lmer(IPCC ~ CONDITION + SEX + FREQUENCY + (1 | ID), data = my_data, control = ctrl)

# =====================================================================
# 2. FUNCTION FOR PAIRWISE COMPARISONS (PARAMETRIC BOOTSTRAP)
# =====================================================================
# Automates reduced model fitting by merging each pair of factor levels
run_pairwise_pb <- function(target_var, data_orig, full_model, nsim = N_SIM) {
  message(sprintf("\n>>> STARTING PAIRWISE COMPARISONS FOR: %s", target_var))
  
  full_model_lme4 <- as(full_model, "lmerMod")
  full_model_lme4@call[[1]] <- quote(lme4::lmer)
  
  if (isTRUE(full_model_lme4@devcomp$dims["REML"])) {
    full_model_lme4 <- update(full_model_lme4, REML = FALSE)
  }
  
  levels_list      <- levels(data_orig[[target_var]])
  pairs            <- combn(levels_list, 2, simplify = FALSE)
  base_formula_str <- as.character(formula(full_model))[3]
  
  test_single_pair <- function(pair) {
    lv1 <- pair[1]
    lv2 <- pair[2]
    message("Testing: ", lv1, " vs ", lv2)
    
    # Merge the two target levels into a single combined level
    dat <- data_orig
    dat$merged_var <- as.character(dat[[target_var]])
    dat$merged_var[dat$merged_var %in% c(lv1, lv2)] <- "merged_level"
    dat$merged_var <- factor(dat$merged_var)
    
    # Build and fit reduced ML model
    reduced_formula_str <- gsub(target_var, "merged_var", base_formula_str)
    reduced_formula     <- as.formula(paste("IPCC ~", reduced_formula_str))
    
    mod_reduced <- lme4::lmer(reduced_formula, data = dat, REML = FALSE, control = ctrl)
    
    # Run parametric bootstrap comparison
    pb <- PBmodcomp(full_model_lme4, mod_reduced, nsim = nsim)
    
    tibble(
      Comparison = paste(lv1, "vs", lv2),
      Pval_raw   = pb$test["PBtest", "p.value"],
      Stat       = pb$test["PBtest", "stat"],
      Df         = pb$LRTstat["df"]
    )
  }
  
  # Run across all pairs and apply FDR correction
  results <- map_df(pairs, test_single_pair) %>%
    mutate(Pval_FDR = p.adjust(Pval_raw, method = "fdr"))
  
  return(results)
}

# =====================================================================
# 3. EXECUTION: PAIRWISE COMPARISONS & MARGINAL MEANS
# =====================================================================

if (RUN_BOOTSTRAP || !file.exists("EDA_PAIRWISE_CONDITION.rds")) {
  results_cond <- run_pairwise_pb("CONDITION", my_data, mod_full)
  saveRDS(results_cond, file = "EDA_PAIRWISE_CONDITION.rds")
} else {
  results_cond <- readRDS("EDA_PAIRWISE_CONDITION.rds")
}
print(results_cond)

# Estimated marginal means (Kenward-Roger degrees of freedom)
emm <- emmeans(mod_full, ~ CONDITION,
               lmer.df = "kenward-roger",
               pbkrtest.limit = 6210)
print(summary(emm))

# Observed descriptive statistics (N, mean, SD) per condition
obs_stats <- aggregate(IPCC ~ CONDITION, data = my_data,
                       function(x) c(n = length(x), mean = mean(x), sd = sd(x)))
print(obs_stats)

# Unadjusted pairwise contrasts and 95% confidence intervals
pw <- pairs(emm, adjust = "none")
print(pw)

ci <- as.data.frame(confint(pw))
print(ci[, c("contrast", "estimate", "SE", "df", "lower.CL", "upper.CL")])