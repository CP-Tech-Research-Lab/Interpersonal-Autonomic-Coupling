# Interpersonal Autonomic Coupling Profiles Distinguish Social Transmission from Common-Input Synchrony

This repository contains the datasets and analysis scripts (R and MATLAB) required to reproduce the statistical analyses, robustness checks, surrogate tests, and manipulation checks reported in the manuscript:

> **Interpersonal autonomic coupling profiles distinguish social transmission from common-input synchrony**  
> Martina De Marinis, Andrea Gargano, Francesco Bossi, Sergio Frumento, Alejandro Callara, Enzo Pasquale Scilingo, Alberto Greco  
> *Department of Information Engineering, University of Pisa, Pisa, Italy*

The computed Directed Coherence (DC) metrics and minimal datasets are archived on Figshare (`https://doi.org/10.6084/m9.figshare.35160169`), and the experimental design and hypotheses were preregistered on OSF (`https://doi.org/10.17605/OSF.IO/5YNVJ`).

---

## Repository Structure

```text
├── EDA/
│   ├── DATA_EDA.csv
│   ├── LMER_EDA.R
│   ├── Condition_Comparisons.R
│   ├── EDA_PAIRWISE_CONDITION.rds
│   ├── results_mod1_fixed_effects.rds
│   ├── results_mod3_fixed_effects.rds
│   ├── results_mod5_fixed_effects.rds
│   └── Supplementary Analysis/
│       ├── DATA_EDA.csv
│       ├── FLIPPED_AND_ORIGINAL.csv
│       ├── SNR_cvxEDA.csv
│       ├── variance.csv
│       ├── Surrogate_Testing_EDA.csv
│       ├── Surrogate_Testing_EDA.m
│       ├── Pre_Registered_Mod3.R
│       ├── Robustness_Analysis.R
│       ├── Sender_Observer_Diagnosis.R
│       ├── EDA_PAIRWISE_CONDITION.rds
│       ├── results_prereg_mod3.rds
│       └── results_posthoc_mod3.rds
│
├── HRV/
│   ├── DATA_HRV.csv
│   ├── LMER_HRV.R
│   ├── results_mod2_fixed_effects.rds
│   ├── results_mod4_fixed_effects.rds
│   ├── results_mod6_fixed_effects.rds
│   └── Supplementary Analysis/
│       ├── DATA_HRV.csv
│       ├── SURROGATE_HF_HRV.csv
│       ├── Surrogate_Testing_HRV.m
│       ├── PostHoc_Mod2.R
│       ├── Pre_Registered_Mod2_Mod4.R
│       ├── results_HRV_condition.rds
│       ├── results_HRV_directed_sex.rds
│       ├── results_prereg_mod2.rds
│       ├── results_prereg_mod4.rds
│       └── results_posthoc_mod4.rds
│
└── Manipulation Check/
    ├── AV_table.csv
    └── Manipulation Check.R
```

  year    = {2026}
}
```
