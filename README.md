# Multilevel Meta-Analysis: Neuromuscular Training and Jump-Landing Biomechanics

A three-level multilevel meta-analysis pooling effect sizes from studies examining the impact of neuromuscular training (NMT) programmes on jump-landing biomechanics in youth female athletes.

## Background

Neuromuscular training is widely used to reduce ACL injury risk. This analysis pools standardised mean differences (SMDs) from 20 simulated studies measuring three biomechanical outcomes — knee flexion angle, knee abduction moment, and peak vertical ground reaction force — during jump-landing tasks.

A three-level model accounts for non-independence of effect sizes nested within studies (multiple outcomes per study), partitioning variance into within-study and between-study components.

> **Note:** Data are simulated based on published effect size distributions in the NMT literature. The analytical approach mirrors that used in peer-reviewed work; real participant data are confidential.

## Model Structure

| Level | Source of variance |
|---|---|
| Level 1 | Sampling error within each effect size |
| Level 2 | Between-effect-size variance within a study |
| Level 3 | Between-study variance |

```r
rma.mv(yi = yi, V = vi,
       random = list(~ 1 | study_id / outcome),
       data = dat, method = "REML")
```

## Contents

```
multilevel-meta-analysis/
├── meta_analysis.R       # Full analysis script
├── forest_plot.png       # Study-level pooled effects
└── funnel_plot.png       # Publication bias assessment
```

## Analysis Steps

1. Simulate effect size data (20 studies, 2–4 outcomes each, SMD scale)
2. Fit three-level multilevel model using `rma.mv()` (metafor)
3. Partition variance into within-study (I² L2) and between-study (I² L3) components
4. Moderator analysis: does training duration (weeks) moderate effects?
5. Outcome-specific pooled effects (standard `rma()` per outcome)
6. Forest plot of study-level pooled estimates
7. Funnel plot and Egger's test for publication bias

## Packages

```r
library(metafor)   # rma.mv(), rma(), funnel(), regtest()
library(dplyr)
library(ggplot2)
```

Install via:
```r
install.packages(c("metafor", "dplyr", "ggplot2"))
```

## Key Outputs

- Pooled SMD with 95% CI across all outcomes
- I² decomposed into within-study and between-study heterogeneity
- Moderator coefficient for training duration
- Forest plot and funnel plot (saved as PNG)

## Related Publication

Ramachandran AK et al. Influence of Neuromuscular Training Interventions on Jump-Landing Biomechanics and Implications for ACL Injuries in Youth Females. *Sports Medicine.* 2025.
