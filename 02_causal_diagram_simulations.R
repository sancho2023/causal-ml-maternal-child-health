# =============================================================================
# Causal diagrams: simulations for Chapter 6, Section 6.5
#
# Part 1. The three basic structures (chain, fork and collider)
# Part 2. What to adjust for: effect of smoking on birth weight under
#         different adjustment sets
# Part 3. Intervention in a structural causal model: do(A = 1) and do(A = 0)
# Part 4. The birth weight paradox (collider bias)
# Part 5. (optional) dagitty: adjustment sets and testable implications
# Part 6. (optional) Expanded DAG: anemia in pregnancy and low birth weight
#
# All data are simulated. Parameters were chosen only to illustrate the
# concepts and do not represent real estimates.
#
# Run from the repository root:  source("R/02_causal_diagram_simulations.R")
# Required packages: ggplot2. Optional: dagitty (Parts 5 and 6)
# =============================================================================

library(ggplot2)
dir.create("figures", showWarnings = FALSE)

theme_book <- theme_classic(base_size = 9, base_family = "sans") +
  theme(axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text = element_text(colour = "black"),
        plot.margin = margin(6, 10, 6, 6))


# =============================================================================
# PART 1. The three basic structures
# For each structure, compare the association between the two end variables
# without conditioning and conditioning on the middle variable.
# =============================================================================
set.seed(2026)
n <- 50000

# (a) Chain: smoking -> placental insufficiency -> birth weight
chain <- within(data.frame(A = rbinom(n, 1, 0.20)), {
  M <- rbinom(n, 1, 0.10 + 0.25 * A)
  Y <- 3300 - 300 * M + rnorm(n, 0, 400)       # A affects Y only through M
})

# (b) Fork: poverty -> smoking; poverty -> birth weight
fork <- within(data.frame(L = rbinom(n, 1, 0.40)), {
  A <- rbinom(n, 1, 0.10 + 0.20 * L)
  Y <- 3300 - 150 * L + rnorm(n, 0, 400)       # A does NOT affect Y
})

# (c) Collider: smoking -> low birth weight <- congenital malformation
collider <- within(data.frame(A = rbinom(n, 1, 0.20), U = rbinom(n, 1, 0.05)), {
  C <- rbinom(n, 1, 0.05 + 0.10 * A + 0.50 * U)  # A and U are independent
})

coef_A <- function(f, d) unname(coef(lm(f, data = d))["A"])

structures <- data.frame(
  structure = c("Chain", "Chain", "Fork", "Fork", "Collider", "Collider"),
  analysis  = rep(c("not conditioning", "conditioning on the middle variable"), 3),
  estimate  = c(
    coef_A(Y ~ A, chain),        coef_A(Y ~ A + M, chain),
    coef_A(Y ~ A, fork),         coef_A(Y ~ A + L, fork),
    # for the collider, the "association" is between A and U
    # (difference in the proportion with U = 1)
    coef_A(U ~ A, collider),     coef_A(U ~ A, subset(collider, C == 1))
  )
)
print(structures, digits = 3)
# Expected:
#   chain   : about -75 g without conditioning; about 0 when conditioning on M
#   fork    : about -50 g without conditioning (spurious); about 0 when conditioning on L
#   collider: about 0 without conditioning; negative among low-birth-weight newborns


# =============================================================================
# PART 2. What to adjust for
# L = poverty (confounder); A = smoking; M = placental insufficiency (mediator);
# U = unmeasured severe condition; H = hospital admission during pregnancy
# (collider between A and U); Y = birth weight (g).
# True total effect of A on Y: -100 + (-300 x 0.25) = -175 g
# True direct effect (not mediated by M): -100 g
# =============================================================================
set.seed(2027)
n <- 20000
d2 <- data.frame(L = rbinom(n, 1, 0.40))
d2$A <- rbinom(n, 1, 0.10 + 0.20 * d2$L)
d2$M <- rbinom(n, 1, 0.10 + 0.25 * d2$A)
d2$U <- rbinom(n, 1, 0.05)
d2$H <- rbinom(n, 1, 0.05 + 0.30 * d2$A + 0.50 * d2$U)
d2$Y <- 3300 - 150 * d2$L - 100 * d2$A - 300 * d2$M - 600 * d2$U + rnorm(n, 0, 400)

total_effect  <- -100 - 300 * 0.25
direct_effect <- -100

models <- list(
  "Unadjusted"                         = Y ~ A,
  "Poverty"                            = Y ~ A + L,
  "Poverty + placental insufficiency"  = Y ~ A + L + M,
  "Poverty + hospital admission"       = Y ~ A + L + H
)

res_adj <- do.call(rbind, lapply(names(models), function(nm) {
  fit <- lm(models[[nm]], data = d2)
  ci  <- confint(fit)["A", ]
  data.frame(adjustment = nm, est = coef(fit)["A"], lo = ci[1], hi = ci[2])
}))
res_adj$adjustment <- factor(res_adj$adjustment, levels = rev(names(models)))
print(res_adj, digits = 4, row.names = FALSE)
# Expected:
#   Unadjusted                         about -220 g (confounded by poverty)
#   Poverty                            about -175 g (total effect)
#   Poverty + placental insufficiency  about -100 g (direct effect only)
#   Poverty + hospital admission       about -130 g (collider bias)

g_adj <- ggplot(res_adj, aes(x = est, y = adjustment)) +
  geom_vline(xintercept = total_effect, colour = "black", linewidth = 0.4) +
  geom_vline(xintercept = direct_effect, colour = "grey60", linewidth = 0.4,
             linetype = "dashed") +
  annotate("text", x = total_effect, y = 4.55, label = "total effect", size = 2.6) +
  annotate("text", x = direct_effect, y = 4.55, label = "direct effect", size = 2.6,
           colour = "grey30") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.5, orientation = "y") +
  geom_point(shape = 15, size = 2.2) +
  scale_x_continuous(limits = c(-280, -40)) +
  coord_cartesian(ylim = c(1, 4.6), clip = "off") +
  labs(x = "Difference in birth weight (g), smoking vs. no smoking", y = NULL) +
  theme_book
print(g_adj)
ggsave(file.path("figures", "adjustment_sets.png"), g_adj, width = 5.4, height = 2.4,
       dpi = 300, bg = "white")


# =============================================================================
# PART 3. Intervention in a structural causal model
# do(A = a): replace the equation for A with the constant a and keep the rest.
# The difference between the two simulated worlds is the true causal effect.
# =============================================================================
simulate_world <- function(n, a = NULL, seed = 1) {
  set.seed(seed)                     # same seed: same U terms in every world
  L  <- rbinom(n, 1, 0.40)
  uA <- runif(n); uM <- runif(n); uY <- rnorm(n, 0, 400)
  U  <- rbinom(n, 1, 0.05)
  A  <- if (is.null(a)) as.integer(uA < 0.10 + 0.20 * L) else rep(a, n)
  M  <- as.integer(uM < 0.10 + 0.25 * A)
  Y  <- 3300 - 150 * L - 100 * A - 300 * M - 600 * U + uY
  data.frame(L, A, M, U, Y)
}

world_1  <- simulate_world(200000, a = 1)   # everyone smokes
world_0  <- simulate_world(200000, a = 0)   # nobody smokes
observed <- simulate_world(200000)          # real world (A follows its equation)

cat("\nAverage causal effect, E[Y^{a=1}] - E[Y^{a=0}]:",
    round(mean(world_1$Y) - mean(world_0$Y)), "g\n")
cat("Observed difference, E[Y | A = 1] - E[Y | A = 0]:",
    round(mean(observed$Y[observed$A == 1]) - mean(observed$Y[observed$A == 0])), "g\n")

# Individual counterfactual (third rung of the ladder): for each smoker in the
# observed world, Y - Y^{a=0} is the change in her own newborn's weight had she
# not smoked (same L, U and individual terms). This is possible here only
# because the model is known; with real data this value is never observed.
smk <- observed$A == 1
cat("Effect among the exposed, mean of Y^{a=1} - Y^{a=0} among smokers:",
    round(mean(observed$Y[smk] - world_0$Y[smk])), "g\n")


# =============================================================================
# PART 4. The birth weight paradox
# A = smoking; U = unmeasured severe causes (malformations, severe malnutrition,
# infections); B = low birth weight (collider); D = infant death.
# Smoking has NO direct effect on death: it acts only through low birth weight.
# =============================================================================
set.seed(2026)
n <- 100000
par <- data.frame(A = rbinom(n, 1, 0.25), U = rbinom(n, 1, 0.05))
par$B <- rbinom(n, 1, 0.04 + 0.12 * par$A + 0.45 * par$U)
par$D <- rbinom(n, 1, 0.004 + 0.025 * par$B + 0.10 * par$U)

rr_ci <- function(d) {
  d1 <- sum(d$D[d$A == 1]); n1 <- sum(d$A == 1)
  d0 <- sum(d$D[d$A == 0]); n0 <- sum(d$A == 0)
  rr <- (d1 / n1) / (d0 / n0)
  se <- sqrt(1 / d1 - 1 / n1 + 1 / d0 - 1 / n0)
  c(rr = rr, lo = rr * exp(-1.96 * se), hi = rr * exp(1.96 * se))
}

groups <- c("All births", "Low birth weight", "Normal birth weight")
res_par <- data.frame(
  group = factor(groups, levels = rev(groups)),
  rbind(rr_ci(par), rr_ci(subset(par, B == 1)), rr_ci(subset(par, B == 0)))
)
print(res_par, digits = 3, row.names = FALSE)
# Expected: RR > 1 in all births, but RR < 1 among low-birth-weight newborns.

# Why it happens: among low-birth-weight newborns, the proportion with severe
# causes (U = 1) is much higher among children of non-smokers.
with(subset(par, B == 1), print(tapply(U, A, mean)))

g_par <- ggplot(res_par, aes(x = rr, y = group)) +
  geom_vline(xintercept = 1, colour = "grey60", linetype = "dashed", linewidth = 0.4) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.5, orientation = "y") +
  geom_point(shape = 15, size = 2.2) +
  geom_text(aes(x = hi * 1.06, label = sprintf("%.2f", rr)), hjust = 0, size = 2.6,
            colour = "grey30") +
  scale_x_log10(breaks = c(0.5, 1, 2), limits = c(0.4, 2.2)) +
  labs(x = "Relative risk of infant death\n(smoking vs. no smoking)", y = NULL) +
  theme_book
print(g_par)
ggsave(file.path("figures", "birth_weight_paradox.png"), g_par, width = 3.6, height = 2.2,
       dpi = 300, bg = "white")


# =============================================================================
# PART 5. (optional) dagitty
# Identifies adjustment sets by the backdoor criterion and lists the conditional
# independencies implied by the DAG, which can be tested in the data.
# =============================================================================
if (requireNamespace("dagitty", quietly = TRUE)) {
  library(dagitty)
  g <- dagitty("dag {
    Poverty -> Smoking
    Poverty -> BirthWeight
    Smoking -> Placenta -> BirthWeight
    Smoking -> BirthWeight
    Smoking -> Admission
    SevereCondition -> Admission
    SevereCondition -> BirthWeight
    SevereCondition [latent]
  }")
  cat("\nMinimal adjustment sets (total effect):\n")
  print(adjustmentSets(g, exposure = "Smoking", outcome = "BirthWeight", effect = "total"))
  cat("\nConditional independencies implied by the DAG:\n")
  print(impliedConditionalIndependencies(g))

  # Test the implied independencies with the simulated data from Part 2
  # (SevereCondition is latent, so it is left out of the test)
  d5 <- with(d2, data.frame(Poverty = L, Smoking = A, Placenta = M,
                            Admission = H, BirthWeight = Y))
  g_obs <- dagitty("dag {
    Poverty -> Smoking
    Poverty -> BirthWeight
    Smoking -> Placenta -> BirthWeight
    Smoking -> BirthWeight
    Smoking -> Admission
  }")
  print(localTests(g_obs, data = d5, type = "cis"))
  # Note: tests involving Admission and BirthWeight should fail (interval far
  # from zero) because g_obs omits the unmeasured common cause (SevereCondition).
  # This shows how data can contradict an incomplete DAG.
} else {
  message("Package 'dagitty' not installed; Part 5 skipped. install.packages('dagitty')")
}


# =============================================================================
# PART 6. (optional) Expanded DAG: anemia in pregnancy and low birth weight
# Expected minimal adjustment sets (total effect of anemia):
#   { Malaria, NutritionalStatus, Parity, SocioeconomicPosition }
#   { AntenatalCare, Malaria, NutritionalStatus, Parity }
#   { Malaria, MaternalAge, NutritionalStatus, Parity }
# GestationalAge never enters: it is a mediator (a descendant of anemia).
# =============================================================================
if (requireNamespace("dagitty", quietly = TRUE)) {
  library(dagitty)
  dag_anemia <- dagitty("dag {
    RuralResidence -> SocioeconomicPosition
    RuralResidence -> Malaria
    RuralResidence -> AntenatalCare
    SocioeconomicPosition -> NutritionalStatus
    SocioeconomicPosition -> AntenatalCare
    SocioeconomicPosition -> MaternalAge
    MaternalAge -> Parity
    MaternalAge -> LowBirthWeight
    Parity -> Anemia
    Parity -> LowBirthWeight
    NutritionalStatus -> Anemia
    NutritionalStatus -> LowBirthWeight
    Malaria -> Anemia
    Malaria -> LowBirthWeight
    Malaria -> GestationalAge
    AntenatalCare -> Anemia
    AntenatalCare -> Malaria
    Anemia -> GestationalAge
    Anemia -> LowBirthWeight
    GestationalAge -> LowBirthWeight
    Anemia [exposure]
    LowBirthWeight [outcome]
  }")
  cat("\nExpanded DAG - minimal adjustment sets (total effect):\n")
  print(adjustmentSets(dag_anemia, effect = "total"))
  cat("\nExpanded DAG - adjustment sets for the direct effect (not via gestational age):\n")
  print(adjustmentSets(dag_anemia, effect = "direct"))
  cat("\nExpanded DAG - implied independencies (testable with real data):\n")
  print(impliedConditionalIndependencies(dag_anemia))
  plot(graphLayout(dag_anemia))
}
