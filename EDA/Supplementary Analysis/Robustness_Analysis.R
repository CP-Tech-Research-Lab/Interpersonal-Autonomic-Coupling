# =====================================================================
# ROBUSTNESS ANALYSIS OF LMER MODEL 1 (EDA) AND WITHIN-CONDITION AROUSAL SLOPES (TABLE S6)
# Reproduces Supplementary Tables S17-S18 and Table S6.
# Input: DATA_EDA.csv
# =====================================================================

cat("\014")
rm(list = ls())

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(emmeans)
})

# Set working directory to script location (if running in RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

set.seed(42)
ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# =====================================================================
# 1. DATA IMPORT AND PREPROCESSING
# =====================================================================

my_data <- read.csv("DATA_EDA.csv", header = TRUE)
my_data <- subset(my_data, FREQUENCY >= 0.05 & FREQUENCY <= 0.25)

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

# =====================================================================
# 2. MODELS SPECIFICATION
# =====================================================================

# Model 1 (main analysis): random intercept for dyad
mod_1 <- lmer(IPCC ~ CONDITION + SEX + FREQUENCY + (1 | ID), data = my_data, control = ctrl)

# Robustness model (i): by-dyad random slopes for Condition, unstructured covariance (maximal model, Model 1.2)
mod_un <- lmer(IPCC ~ CONDITION + SEX + FREQUENCY + (1 + CONDITION | ID), data = my_data, control = ctrl)

# Robustness model (ii): random intercept for each dyad-by-condition combination
mod_dc <- lmer(IPCC ~ CONDITION + SEX + FREQUENCY + (1 | ID) + (1 | ID:CONDITION), data = my_data, control = ctrl)

cc <- attr(VarCorr(mod_un)$ID, "correlation")
cat("Model (i): largest |correlation| among random effects =", round(max(abs(cc[upper.tri(cc)])), 2), "\n")

# =====================================================================
# 3. TABLE S17: EFFECT OF CONDITION (SATTERTHWAITE F-TESTS)
# =====================================================================

for (nm in c("mod_un", "mod_dc")) {
  a <- anova(get(nm), ddf = "Satterthwaite")["CONDITION", ]
  cat(sprintf("%s: F(%d, %.1f) = %.2f, p = %.6f\n", nm, a$NumDF, a$DenDF, a$`F value`, a$`Pr(>F)`))
}

# =====================================================================
# 4. TABLE S18: PAIRWISE COMPARISONS (SATTERTHWAITE T-TESTS, FDR)
# =====================================================================

pairs_tab <- c(
  "Paired_Resting vs Single_Resting",
  "Paired_Watching vs Single_Resting",
  "Observing vs Single_Resting",
  "Sending vs Single_Resting",
  "Paired_Watching vs Paired_Resting",
  "Observing vs Paired_Resting",
  "Sending vs Paired_Resting",
  "Paired_Watching vs Observing",
  "Paired_Watching vs Sending",
  "Observing vs Sending"
)

lev <- levels(my_data$CONDITION)
contr_list <- list()
for (nm in pairs_tab) {
  p <- strsplit(nm, " vs ")[[1]]
  v <- rep(0, 5)
  v[match(p[1], lev)] <- 1
  v[match(p[2], lev)] <- -1
  contr_list[[nm]] <- v
}

for (nm in c("mod_un", "mod_dc")) {
  em <- emmeans(get(nm), ~ CONDITION, lmer.df = "satterthwaite", lmerTest.limit = 7000)
  s <- summary(contrast(em, contr_list), infer = TRUE, adjust = "none")
  s$p_FDR <- p.adjust(s$p.value, method = "fdr")
  cat("\n", nm, "\n")
  print(s[, c("contrast", "estimate", "SE", "df", "lower.CL", "upper.CL", "t.ratio", "p_FDR")], digits = 4)
}
