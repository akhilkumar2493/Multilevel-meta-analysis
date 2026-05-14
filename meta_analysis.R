# =============================================================================
# Multilevel Meta-Analysis: Neuromuscular Training and Jump-Landing Biomechanics
# =============================================================================
# Research context:
#   Neuromuscular training (NMT) programmes are widely used to reduce ACL injury
#   risk in youth female athletes. This analysis pools effect sizes across studies
#   measuring biomechanical outcomes during jump-landing tasks (knee flexion angle,
#   knee abduction moment, and peak vertical ground reaction force).
#
#   A multilevel (three-level) model is used to account for the non-independence
#   of effect sizes nested within studies (multiple outcomes per study). This
#   approach partitions variance into within-study (level 2) and between-study
#   (level 3) components.
#
# Packages: metafor, dplyr, ggplot2
# =============================================================================

library(metafor)
library(dplyr)
library(ggplot2)

set.seed(123)


# -----------------------------------------------------------------------------
# 1. SIMULATE STUDY DATA
# -----------------------------------------------------------------------------
# Parameters based on published effect size distributions for NMT interventions
# on biomechanical outcomes (SMD scale):
#   - Knee flexion angle:         mean ES ~ 0.55, SD ~ 0.25
#   - Knee abduction moment:      mean ES ~ 0.48, SD ~ 0.30
#   - Peak vGRF:                  mean ES ~ 0.38, SD ~ 0.22
# Between-study SD (tau):         ~ 0.20
# Within-study residual SD:       ~ 0.15

n_studies <- 20

study_data <- lapply(1:n_studies, function(i) {

  n_outcomes <- sample(2:4, 1)
  n_per_arm  <- round(runif(1, 12, 45))
  study_tau  <- rnorm(1, 0, 0.20)

  outcome_labels <- sample(
    c("Knee Flexion Angle", "Knee Abduction Moment", "Peak vGRF",
      "Hip Flexion Angle", "Ankle Dorsiflexion"),
    n_outcomes, replace = FALSE
  )

  base_es <- c(
    "Knee Flexion Angle"    = 0.55,
    "Knee Abduction Moment" = 0.48,
    "Peak vGRF"             = 0.38,
    "Hip Flexion Angle"     = 0.42,
    "Ankle Dorsiflexion"    = 0.33
  )

  data.frame(
    study_id      = i,
    study_label   = paste0("Study ", sprintf("%02d", i),
                           " (n=", n_per_arm, " per arm)"),
    outcome       = outcome_labels,
    n_intervention = n_per_arm,
    n_control     = n_per_arm,
    yi            = base_es[outcome_labels] + study_tau +
                    rnorm(n_outcomes, 0, 0.15),
    vi            = (2 / n_per_arm) + (1 / (2 * n_per_arm)),
    training_weeks = sample(c(6, 8, 10, 12, 16), 1),
    age_group     = sample(c("U14", "U16", "U18"), 1),
    stringsAsFactors = FALSE
  )
})

dat <- bind_rows(study_data)
dat$sei <- sqrt(dat$vi)

cat("Dataset: ", nrow(dat), "effect sizes from", n_distinct(dat$study_id),
    "studies\n")
cat("Outcomes per study (range):",
    min(table(dat$study_id)), "to", max(table(dat$study_id)), "\n\n")


# -----------------------------------------------------------------------------
# 2. FIT THREE-LEVEL MULTILEVEL MODEL
# -----------------------------------------------------------------------------
# Level 1: Sampling error within each effect size
# Level 2: Variance between effect sizes within a study (~ shared method)
# Level 3: Variance between studies

model_3level <- rma.mv(
  yi     = yi,
  V      = vi,
  random = list(~ 1 | study_id / outcome),
  data   = dat,
  method = "REML"
)

summary(model_3level)


# -----------------------------------------------------------------------------
# 3. VARIANCE PARTITIONING
# -----------------------------------------------------------------------------
# I² decomposed into within-study and between-study components

W       <- diag(1 / dat$vi)
X       <- model.matrix(model_3level)
P       <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
I2_lvl2 <- 100 * model_3level$sigma2[2] /
           (model_3level$sigma2[1] + model_3level$sigma2[2] + (sum(diag(P)) / nrow(dat)))
I2_lvl3 <- 100 * model_3level$sigma2[1] /
           (model_3level$sigma2[1] + model_3level$sigma2[2] + (sum(diag(P)) / nrow(dat)))

cat(sprintf(
  "Variance partitioning:\n  Between-study (I² level 3): %.1f%%\n  Within-study  (I² level 2): %.1f%%\n\n",
  I2_lvl3, I2_lvl2
))


# -----------------------------------------------------------------------------
# 4. MODERATOR ANALYSIS: TRAINING DURATION
# -----------------------------------------------------------------------------
# Does number of training weeks moderate the effect?

model_moderator <- rma.mv(
  yi     = yi,
  V      = vi,
  mods   = ~ training_weeks,
  random = list(~ 1 | study_id / outcome),
  data   = dat,
  method = "REML"
)

cat("Moderator analysis — training weeks:\n")
print(summary(model_moderator))


# -----------------------------------------------------------------------------
# 5. OUTCOME-SPECIFIC POOLED EFFECTS
# -----------------------------------------------------------------------------

outcomes <- unique(dat$outcome)

outcome_results <- lapply(outcomes, function(o) {
  sub_dat <- filter(dat, outcome == o)
  if (nrow(sub_dat) < 3) return(NULL)
  m <- rma(yi = yi, vi = vi, data = sub_dat, method = "REML")
  data.frame(
    outcome  = o,
    k        = nrow(sub_dat),
    estimate = round(m$beta[1], 3),
    ci_lb    = round(m$ci.lb, 3),
    ci_ub    = round(m$ci.ub, 3),
    I2       = round(m$I2, 1)
  )
}) |> bind_rows()

cat("\nOutcome-specific pooled effects:\n")
print(outcome_results)


# -----------------------------------------------------------------------------
# 6. FOREST PLOT (study-level pooled effects)
# -----------------------------------------------------------------------------

study_pools <- dat |>
  group_by(study_id, study_label) |>
  summarise(
    yi_pool = mean(yi),
    vi_pool = mean(vi) / n(),
    .groups = "drop"
  ) |>
  mutate(
    sei_pool = sqrt(vi_pool),
    ci_lb    = yi_pool - 1.96 * sei_pool,
    ci_ub    = yi_pool + 1.96 * sei_pool,
    study_label = factor(study_label, levels = rev(study_label))
  )

overall_es <- as.numeric(model_3level$beta)
overall_lb <- model_3level$ci.lb
overall_ub <- model_3level$ci.ub

forest_plot <- ggplot(study_pools, aes(x = yi_pool, y = study_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = overall_es, colour = "#2C5F8A", linetype = "solid", linewidth = 0.7) +
  annotate("rect",
           xmin = overall_lb, xmax = overall_ub,
           ymin = -Inf, ymax = Inf,
           fill = "#2C5F8A", alpha = 0.08) +
  geom_errorbar(aes(xmin = ci_lb, xmax = ci_ub),
                width = 0.3, colour = "grey40", linewidth = 0.5,
                orientation = "y") +
  geom_point(aes(size = 1 / vi_pool), shape = 15, colour = "#2C5F8A") +
  scale_size_continuous(range = c(2, 6), guide = "none") +
  labs(
    title    = "Forest Plot: Effect of Neuromuscular Training on Jump-Landing Biomechanics",
    subtitle = sprintf("Pooled SMD = %.2f [%.2f, %.2f]; k = %d studies",
                       overall_es, overall_lb, overall_ub, n_studies),
    x        = "Standardised Mean Difference (SMD)",
    y        = NULL,
    caption  = "Note: Simulated data based on published effect size distributions. Three-level multilevel model (REML)."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title    = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(colour = "grey30"),
    panel.grid.minor = element_blank()
  )

print(forest_plot)
ggsave("forest_plot.png", forest_plot, width = 10, height = 8, dpi = 150)
cat("\nForest plot saved to forest_plot.png\n")


# -----------------------------------------------------------------------------
# 7. FUNNEL PLOT (publication bias assessment)
# -----------------------------------------------------------------------------

png("funnel_plot.png", width = 700, height = 600, res = 120)
funnel(model_3level,
       main  = "Funnel Plot — Publication Bias Assessment",
       xlab  = "Standardised Mean Difference",
       shade = "white")
dev.off()
cat("Funnel plot saved to funnel_plot.png\n")


# -----------------------------------------------------------------------------
# 8. EGGER'S TEST (small-study effects)
# -----------------------------------------------------------------------------

egger <- regtest(
  rma(yi = yi, vi = vi, data = dat, method = "REML")
)
cat("\nEgger's test for small-study effects:\n")
print(egger)
