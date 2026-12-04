# =====================================================================
# PAIRWISE COMPARISONS (PARAMETRIC BOOTSTRAP) - HF-HRV
# =====================================================================
cat("\014")
rm(list = ls())

library(lmerTest)
library(lme4)
library(pbkrtest)
library(dplyr)
library(purrr)

set.seed(42)

# =====================================================================
# DATA IMPORT AND PREPROCESSING
# =====================================================================
script_dir <- dirname(rstudioapi::getSourceEditorContext()$path)
file_path <- file.path(script_dir, "DATA_HRV.csv")

my_data <- read.csv(file_path, header = TRUE) %>%
  filter(FREQUENCY >= 0.15 & FREQUENCY <= 0.40) %>% # Selecting HF band [0.15-0.40] Hz
  mutate(
    ID = as.factor(ID),
    IPCC = log(as.numeric(DC) + 1),
    # Centering Frequency
    FREQUENCY = as.numeric(FREQUENCY) - mean(as.numeric(FREQUENCY)),
    CONDITION = factor(
      CONDITION,
      levels = c("Single_Resting", "Paired_Resting", "Paired_Watching", "Observing", "Sending")
    ),
    DIRECTED_SEX = factor(
      DIRECTED_SEX,
      levels = c("F_to_M", "M_to_F", "Males", "Females"),
      labels = c("f-->m", "m-->f", "m-->m", "f-->f")
    )
  )

# Sum contrasts for ANOVA-like interpretation
contrasts(my_data$CONDITION) <- contr.sum
contrasts(my_data$DIRECTED_SEX) <- contr.sum
contrasts(my_data$ID) <- contr.sum

# Define Global Model
ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
mod_full <- lmer(IPCC ~ CONDITION + DIRECTED_SEX + FREQUENCY + (1 | ID), data = my_data, control = ctrl)

# =====================================================================
# FUNCTION FOR PAIRWISE COMPARISONS (Parametric Bootstrap)
# =====================================================================
run_pairwise_pb <- function(target_var, data_orig, full_model, nsim = 1000) {
  
  message(paste("\n>>> STARTING PAIRWISE COMPARISONS FOR:", target_var))
  
  levels_list <- levels(data_orig[[target_var]])
  pairs <- combn(levels_list, 2, simplify = FALSE)
  
  # Cast full model to pure lmerMod for pbkrtest compatibility
  full_model_lme4 <- as(full_model, "lmerMod")
  full_model_lme4@call[[1]] <- quote(lme4::lmer)
  
  test_single_pair <- function(pair) {
    lv1 <- pair[1]
    lv2 <- pair[2]
    message("Testing: ", lv1, " vs ", lv2)
    
    # Merge the two levels being compared into one category
    dat <- data_orig
    dat$merged_var <- as.character(dat[[target_var]])
    dat$merged_var[dat$merged_var %in% c(lv1, lv2)] <- "merged_level"
    dat$merged_var <- factor(dat$merged_var)
    contrasts(dat$merged_var) <- contr.sum
    
    # Update formula dynamically by replacing target_var with merged_var
    base_formula_str <- as.character(formula(full_model))[3]
    reduced_formula_str <- gsub(target_var, "merged_var", base_formula_str)
    reduced_formula <- as.formula(paste("IPCC ~", reduced_formula_str))
    
    tryCatch({
      mod_reduced <- lmer(reduced_formula, data = dat, control = ctrl)
      mod_reduced_lme4 <- as(mod_reduced, "lmerMod")
      mod_reduced_lme4@call[[1]] <- quote(lme4::lmer)
      
      pb <- pbkrtest::PBmodcomp(full_model_lme4, mod_reduced_lme4, nsim = nsim)
      
      tibble(
        Comparison = paste(lv1, "vs", lv2),
        Pval_raw   = pb$test["PBtest", "p.value"],
        Stat       = pb$test["PBtest", "stat"],
        Df         = pb$LRTstat["df"]
      )
    }, error = function(e) {
      warning("Error in comparison ", lv1, " vs ", lv2, ": ", e$message)
      return(tibble(Comparison = paste(lv1, "vs", lv2), Pval_raw = NA, Stat = NA, Df = NA))
    })
  }
  
  # Run all pairs and apply False Discovery Rate (FDR) correction
  results <- map_df(pairs, test_single_pair) %>%
    mutate(Pval_FDR = p.adjust(Pval_raw, method = "fdr"))
  
  return(results)
}

# =====================================================================
# EXECUTION: STATISTICAL ANALYSIS
# =====================================================================

# 1. Condition Comparisons
results_cond <- run_pairwise_pb("CONDITION", my_data, mod_full)
print(results_cond)

# 2. Directed Sex Comparisons
results_directed_sex <- run_pairwise_pb("DIRECTED_SEX", my_data, mod_full)
print(results_directed_sex)

# Save results
saveRDS(results_cond, file.path(script_dir, "results_HRV_condition.rds"))
saveRDS(results_directed_sex, file.path(script_dir, "results_HRV_directed_sex.rds"))
