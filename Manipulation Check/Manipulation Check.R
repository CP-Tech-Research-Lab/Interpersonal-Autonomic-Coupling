# =====================================================================
# LINEAR MIXED-EFFECTS MODELS - VALENCE & AROUSAL RATINGS
# =====================================================================

cat("\014")
rm(list = ls())

# Load required packages
library(lmerTest)
library(lme4)
library(ggplot2)
library(emmeans)
library(dplyr)
library(tidyr)

# Set working directory to script location (if running in RStudio)
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

# Reproducibility and optimizer settings
set.seed(42)
ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

# =====================================================================
# 1. DATA IMPORT AND PREPROCESSING
# =====================================================================

my_data <- read.csv("AV_table.csv", header = TRUE)

# Prepare variables and sum-to-zero contrasts
my_data$ID <- as.factor(my_data$ID)
my_data$V  <- as.numeric(my_data$V)
my_data$A  <- as.numeric(my_data$A)

my_data$Condition <- factor(
  my_data$Condition,
  levels = c("S", "PW"),
  labels = c("Sending", "Paired\nWatching")
)

my_data$Class_Valence <- factor(my_data$Class_Valence)

contrasts(my_data$Condition)     <- contr.sum
contrasts(my_data$Class_Valence) <- contr.sum

# =====================================================================
# 2. MODEL 7: VALENCE RATINGS ACROSS IMAGE CLASSES
# =====================================================================
message("\n=== MODEL 7 (VALENCE) ===\n")

mod_7 <- lmer(V ~ Class_Valence + (1 | ID), data = my_data, control = ctrl)
summary(mod_7)
print(anova(mod_7))

# Estimated marginal means and pairwise comparisons (FDR-adjusted)
emm_val <- emmeans(mod_7, ~ Class_Valence, lmer.df = "satterthwaite", lmerTest.limit = 5184)
print(emm_val)
print(pairs(emm_val, adjust = "FDR"))
print(confint(pairs(emm_val, adjust = "none")))

# =====================================================================
# 3. MODEL 8: AROUSAL RATINGS ACROSS IMAGE CLASSES
# =====================================================================
message("\n=== MODEL 8 (AROUSAL) ===\n")

mod_8 <- lmer(A ~ Class_Valence + (1 | ID), data = my_data, control = ctrl)
summary(mod_8)
print(anova(mod_8))

# Estimated marginal means and pairwise comparisons (FDR-adjusted)
emm_aro <- emmeans(mod_8, ~ Class_Valence, lmer.df = "satterthwaite", lmerTest.limit = 5184)
print(emm_aro)
print(pairs(emm_aro, adjust = "FDR"))
print(confint(pairs(emm_aro, adjust = "none")))

# =====================================================================
# 4. DESCRIPTIVE SUMMARY & PLOT (VALENCE AND AROUSAL)
# =====================================================================

# Reshape to long format
my_data_long <- my_data %>%
  pivot_longer(
    cols = c(V, A),
    names_to = "Dimension",
    values_to = "Score"
  ) %>%
  mutate(
    Dimension = recode(Dimension, "V" = "Valence", "A" = "Arousal"),
    Dimension = factor(Dimension, levels = c("Valence", "Arousal"))
  )

# Two-stage aggregation: participant-level means, then group-level mean and SE
plot_data_combined <- my_data_long %>%
  group_by(ID, Class_Valence, Dimension) %>%
  summarise(participant_mean = mean(Score, na.rm = TRUE), .groups = "drop") %>%
  group_by(Class_Valence, Dimension) %>%
  summarise(
    mean_score = mean(participant_mean, na.rm = TRUE),
    sd_score   = sd(participant_mean, na.rm = TRUE),
    n          = n(),
    se_score   = sd_score / sqrt(n),
    .groups    = "drop"
  )

print(plot_data_combined)

# Plot group means and SE across image classes
p_ratings <- ggplot(plot_data_combined, aes(x = Class_Valence, y = mean_score, color = Class_Valence)) +
  geom_errorbar(
    aes(ymin = mean_score - se_score, ymax = mean_score + se_score),
    width = 0.15, linewidth = 0.8
  ) +
  geom_point(size = 1) +
  scale_color_manual(values = c("#1E6BFF", "#00B050", "#FF2A2A")) +
  facet_wrap(~ Dimension, scales = "free_y", strip.position = "left") +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(
    x     = "Image Class",
    y     = NULL,
    title = "Valence and Arousal ratings across Image Classes"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position   = "none",
    strip.placement   = "outside",
    strip.text.y.left = element_text(face = "bold", size = 11),
    panel.spacing     = unit(1.5, "lines")
  )

print(p_ratings)