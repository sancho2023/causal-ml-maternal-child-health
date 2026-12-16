

# =============================================================================
# Integrated example: effect of smoking during pregnancy on low birth weight
# Chapter 6 (Causality and machine learning), Section 6.10
#
# Data: data/simulated_smoking_lbw.csv (n = 12,000 simulated pregnant women)
#   rural            rural residence (0/1)
#   wealth           standardized wealth index
#   education        years of schooling
#   age              maternal age (years)
#   parity           number of previous births
#   bmi              pre-pregnancy body mass index (kg/m2)
#   alcohol          alcohol use during pregnancy (0/1)
#   smoking          smoking during pregnancy (0/1)   <- exposure
#   gestational_age  gestational age at birth (weeks) <- mediator
#   lbw              low birth weight, < 2,500 g (0/1) <- outcome
#
# Because the data were simulated from a known model, the true effects are known:
#   average causal effect: risk difference = 12.1 percentage points, risk ratio = 1.85
#   effect among the exposed (ATT): 14.7 percentage points
#
# Steps
#   1. Question       average causal effect of smoking vs. no smoking on LBW
#   2. DAG            adjustment sets by the backdoor criterion (dagitty)
#   3. Estimation     (a) unadjusted, (b) logistic regression + standardization
#                     (g-formula), (c) AIPW with machine learning and cross-fitting,
#                     (d) adjusting for the mediator (wrong on purpose),
#                     (e) optional TMLE with Super Learner
#   4. Sensitivity    E-value for unmeasured confounding
#   5. Outputs        results/ and figures/
#
# Run from the repository root:  source("R/01_integrated_example.R")
# Required packages: ranger, ggplot2
# Optional packages: dagitty, tmle, SuperLearner
# =============================================================================

set.seed(612)
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

setwd("~/Paper 2026/Audencio/livro")
list.files()
list.files("data")

setwd("~/Paper 2026/Audencio/livro")
dir.create("data", showWarnings = FALSE)
file.copy("simulated_smoking_lbw.csv", "data/simulated_smoking_lbw.csv")
source("01_integrated_example.R")

data_file <- file.path("data", "simulated_smoking_lbw.csv")
if (!file.exists(data_file)) {
  stop("Data file not found. Set the working directory to the repository root.")
}
dat <- read.csv(data_file)

# All pre-exposure covariates (a sufficient adjustment set; see Step 2)
L <- c("rural", "wealth", "education", "age", "parity", "bmi", "alcohol")

TRUE_RD  <- 0.121   # true average causal effect (risk difference)
TRUE_RR  <- 1.85    # true causal risk ratio
TRUE_ATT <- 0.147   # true effect among the exposed (risk difference)

# -----------------------------------------------------------------------------
# Step 0. Descriptive statistics
# -----------------------------------------------------------------------------
cat("\nSample size:", nrow(dat), "\n")
cat("Prevalence of smoking:", sprintf("%.1f%%", 100 * mean(dat$smoking)), "\n")
cat("Prevalence of low birth weight:", sprintf("%.1f%%", 100 * mean(dat$lbw)), "\n")

# Standardized mean difference (pooled SD of the unweighted groups)
smd <- function(x, a, w = rep(1, length(x))) {
  m1 <- weighted.mean(x[a == 1], w[a == 1])
  m0 <- weighted.mean(x[a == 0], w[a == 0])
  (m1 - m0) / sqrt((var(x[a == 1]) + var(x[a == 0])) / 2)
}

continuous <- c("wealth", "education", "age", "parity", "bmi", "gestational_age")
binary     <- c("rural", "alcohol", "lbw")
labels <- c(wealth = "Wealth index, mean (SD)", education = "Education, years, mean (SD)",
            age = "Maternal age, years, mean (SD)", parity = "Parity, mean (SD)",
            bmi = "Pre-pregnancy BMI, kg/m2, mean (SD)",
            gestational_age = "Gestational age, weeks, mean (SD)",
            rural = "Rural residence, n (%)", alcohol = "Alcohol use, n (%)",
            lbw = "Low birth weight, n (%)")

describe <- function(v) {
  x <- dat[[v]]; a <- dat$smoking
  fmt <- if (v %in% continuous) {
    function(z) sprintf("%.1f (%.1f)", mean(z), sd(z))
  } else {
    function(z) sprintf("%.0f (%.1f)", sum(z), 100 * mean(z))
  }
  data.frame(variable = labels[[v]],
             overall = fmt(x),
             non_smokers = fmt(x[a == 0]),
             smokers = fmt(x[a == 1]),
             smd = round(smd(x, a), 2))
}
table1 <- do.call(rbind, lapply(c(continuous[continuous != "gestational_age"], binary[1:2],
                                  "gestational_age", "lbw"), describe))
names(table1) <- c("Variable",
                   sprintf("Overall (n = %d)", nrow(dat)),
                   sprintf("Non-smokers (n = %d)", sum(dat$smoking == 0)),
                   sprintf("Smokers (n = %d)", sum(dat$smoking == 1)),
                   "SMD")
cat("\nTable 1. Characteristics by smoking status\n")
print(table1, row.names = FALSE)
write.csv(table1, file.path("results", "table1_descriptives.csv"), row.names = FALSE)
# SMD: standardized mean difference. Values above 0.1 indicate imbalance
# between groups. Gestational age (mediator) and LBW (outcome) are shown for
# description only; they are not used for adjustment.

# Crude risk of low birth weight by smoking status
risk_tab <- data.frame(
  group = c("Non-smokers", "Smokers"),
  n = as.vector(table(dat$smoking)),
  lbw_cases = as.vector(tapply(dat$lbw, dat$smoking, sum)),
  lbw_risk_pct = round(100 * as.vector(tapply(dat$lbw, dat$smoking, mean)), 1))
cat("\nRisk of low birth weight by smoking status:\n")
print(risk_tab, row.names = FALSE)
write.csv(risk_tab, file.path("results", "lbw_risk_by_smoking.csv"), row.names = FALSE)

# Smoking prevalence across key covariates (non-linear patterns)
dat$age_group <- cut(dat$age, c(13, 17, 19, 34, 37, 45),
                     labels = c("14-17", "18-19", "20-34", "35-37", "38-45"))
dat$education_group <- cut(dat$education, c(-1, 4, 8, 11, 16),
                           labels = c("0-4", "5-8", "9-11", "12-16"))
cat("\nSmoking prevalence (%) by maternal age group:\n")
print(round(100 * tapply(dat$smoking, dat$age_group, mean), 1))
cat("\nSmoking prevalence (%) by years of education:\n")
print(round(100 * tapply(dat$smoking, dat$education_group, mean), 1))
dat$age_group <- NULL; dat$education_group <- NULL

# -----------------------------------------------------------------------------
# Step 2. DAG and adjustment sets
# -----------------------------------------------------------------------------
if (requireNamespace("dagitty", quietly = TRUE)) {
  library(dagitty)
  dag <- dagitty("dag {
    rural -> wealth ; wealth -> education ; wealth -> bmi
    education -> parity ; age -> parity
    education -> alcohol ; rural -> alcohol
    age -> smoking ; education -> smoking ; alcohol -> smoking
    wealth -> smoking ; bmi -> smoking
    age -> lbw ; bmi -> lbw ; parity -> lbw
    alcohol -> lbw ; wealth -> lbw ; rural -> lbw
    smoking -> gestational_age ; age -> gestational_age
    bmi -> gestational_age ; gestational_age -> lbw
    smoking -> lbw
    smoking [exposure] ; lbw [outcome]
  }")
  cat("\nMinimal sufficient adjustment sets (total effect):\n")
  print(adjustmentSets(dag, effect = "total"))
  # Expected:
  #   { alcohol, age, bmi, parity, rural, wealth }
  #   { alcohol, age, bmi, education, wealth }
  # The full set L (all pre-exposure covariates) is also sufficient.
  # gestational_age must not be included: it is a mediator (a descendant of smoking).
}

# DAG figure (drawn with ggplot2 only, so no extra package is needed)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  nodes <- data.frame(
    name  = c("rural", "age", "wealth", "education", "bmi", "parity", "alcohol",
              "smoking", "gestational_age", "lbw"),
    label = c("Rural\nresidence", "Maternal\nage", "Wealth", "Education",
              "Pre-pregnancy\nBMI", "Parity", "Alcohol", "Smoking",
              "Gestational\nage", "Low birth\nweight"),
    x = c(0, 0, 1.6, 3.2, 1.5, 2.8, 5.0, 5.0, 6.4, 7.8),
    y = c(4.6, 0.3, 5.6, 5.6, 2.2, 0.3, 5.3, 3.0, 4.8, 3.0),
    role = c(rep("Covariate", 7), "Exposure", "Mediator", "Outcome"))
  edges <- data.frame(
    from = c("rural", "wealth", "wealth", "education", "age", "education", "rural",
             "age", "education", "alcohol", "wealth", "bmi",
             "age", "bmi", "parity", "alcohol", "wealth", "rural",
             "smoking", "age", "bmi", "gestational_age", "smoking"),
    to   = c("wealth", "education", "bmi", "parity", "parity", "alcohol", "alcohol",
             "smoking", "smoking", "smoking", "smoking", "smoking",
             "lbw", "lbw", "lbw", "lbw", "lbw", "lbw",
             "gestational_age", "gestational_age", "gestational_age", "lbw", "lbw"))
  edges$x    <- nodes$x[match(edges$from, nodes$name)]
  edges$y    <- nodes$y[match(edges$from, nodes$name)]
  edges$xend <- nodes$x[match(edges$to, nodes$name)]
  edges$yend <- nodes$y[match(edges$to, nodes$name)]
  # shorten arrows so they stop at the edge of the labels
  shrink <- function(x0, y0, x1, y1, r = 0.45) {
    d <- sqrt((x1 - x0)^2 + (y1 - y0)^2)
    cbind(x0 + (x1 - x0) * r / d, y0 + (y1 - y0) * r / d,
          x1 - (x1 - x0) * r / d, y1 - (y1 - y0) * r / d)
  }
  s <- shrink(edges$x, edges$y, edges$xend, edges$yend)
  edges[, c("x", "y", "xend", "yend")] <- s
  edges$main <- edges$from %in% c("smoking", "gestational_age") & edges$to %in%
    c("gestational_age", "lbw")
  
  g_dag <- ggplot() +
    geom_segment(data = edges,
                 aes(x = x, y = y, xend = xend, yend = yend, colour = main),
                 arrow = arrow(length = unit(1.6, "mm"), type = "closed"),
                 linewidth = 0.35, show.legend = FALSE) +
    scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = "black")) +
    geom_label(data = nodes, aes(x = x, y = y, label = label, fontface = ifelse(
      role %in% c("Exposure", "Outcome"), "bold", "plain")),
      size = 2.6, label.size = 0, fill = "white", lineheight = 0.9) +
    coord_cartesian(xlim = c(-0.6, 8.4), ylim = c(-0.3, 6.1)) +
    theme_void()
  print(g_dag)
  ggsave(file.path("figures", "dag_integrated_example.png"), g_dag,
         width = 7, height = 3.6, dpi = 300, bg = "white")
}

# -----------------------------------------------------------------------------
# Step 3a. Unadjusted estimate
# -----------------------------------------------------------------------------
crude <- function(d) {
  r1 <- mean(d$lbw[d$smoking == 1])
  r0 <- mean(d$lbw[d$smoking == 0])
  c(rd = r1 - r0, rr = r1 / r0)
}

# -----------------------------------------------------------------------------
# Step 3b. Logistic regression + standardization (parametric g-formula)
# Fit one outcome model, predict every woman's risk with and without smoking,
# and average the predictions.
# -----------------------------------------------------------------------------
gformula <- function(d, covs) {
  f <- reformulate(c("smoking", covs), response = "lbw")
  m <- glm(f, data = d, family = binomial)
  d1 <- d; d1$smoking <- 1
  d0 <- d; d0$smoking <- 0
  r1 <- mean(predict(m, d1, type = "response"))
  r0 <- mean(predict(m, d0, type = "response"))
  c(rd = r1 - r0, rr = r1 / r0)
}

# Nonparametric bootstrap (percentile 95% confidence intervals)
boot_ci <- function(fun, ..., B = 500) {
  args <- list(...)
  est <- do.call(fun, c(list(dat), args))
  bs <- sapply(seq_len(B), function(b) {
    d_b <- dat[sample(nrow(dat), replace = TRUE), ]
    do.call(fun, c(list(d_b), args))
  })
  rbind(est = est,
        lo  = apply(bs, 1, quantile, 0.025),
        hi  = apply(bs, 1, quantile, 0.975))
}

res_crude <- boot_ci(crude)
res_logit <- boot_ci(gformula, covs = L)
res_med   <- boot_ci(gformula, covs = c(L, "gestational_age"))  # WRONG on purpose

# -----------------------------------------------------------------------------
# Step 3c. AIPW (augmented inverse probability weighting) with machine learning
# Outcome model E[Y | A, L] and propensity score P(A = 1 | L) are estimated with
# random forests (ranger) using 5-fold cross-fitting.
# -----------------------------------------------------------------------------
aipw_cf <- function(d, covs, K = 5) {
  library(ranger)
  n <- nrow(d); a <- d$smoking; y <- d$lbw
  folds <- sample(rep(1:K, length.out = n))
  mu1 <- mu0 <- e <- numeric(n)
  for (k in 1:K) {
    tr <- folds != k; te <- folds == k
    # outcome model
    dy <- d[tr, c("lbw", "smoking", covs)]
    dy$lbw <- factor(dy$lbw)
    om <- ranger(lbw ~ ., data = dy, probability = TRUE, num.trees = 500,
                 min.node.size = 20)
    n1 <- d[te, c("smoking", covs)]; n1$smoking <- 1
    n0 <- d[te, c("smoking", covs)]; n0$smoking <- 0
    mu1[te] <- predict(om, n1)$predictions[, "1"]
    mu0[te] <- predict(om, n0)$predictions[, "1"]
    # propensity score model
    da <- d[tr, c("smoking", covs)]
    da$smoking <- factor(da$smoking)
    pm <- ranger(smoking ~ ., data = da, probability = TRUE, num.trees = 500,
                 min.node.size = 20)
    e[te] <- predict(pm, d[te, covs])$predictions[, "1"]
  }
  e <- pmin(pmax(e, 0.01), 0.99)                     # truncate propensity scores
  if1 <- mu1 + a * (y - mu1) / e
  if0 <- mu0 + (1 - a) * (y - mu0) / (1 - e)
  r1 <- mean(if1); r0 <- mean(if0)
  se_rd  <- sd(if1 - if0) / sqrt(n)                  # influence-function SE
  se_lrr <- sd(if1 / r1 - if0 / r0) / sqrt(n)        # delta method for log(RR)
  list(rd = c(est = r1 - r0, lo = r1 - r0 - 1.96 * se_rd, hi = r1 - r0 + 1.96 * se_rd),
       rr = setNames((r1 / r0) * exp(c(0, -1.96, 1.96) * se_lrr), c("est", "lo", "hi")),
       ps = e)
}
res_aipw <- aipw_cf(dat, L)

# Positivity diagnostic: propensity score distribution by exposure group
ps_summary <- do.call(rbind, tapply(res_aipw$ps, dat$smoking, summary))
rownames(ps_summary) <- c("non-smokers", "smokers")
cat("\nPropensity score by exposure group:\n")
print(round(ps_summary, 3))
write.csv(round(ps_summary, 4), file.path("results", "propensity_score_summary.csv"))

# Covariate balance before and after inverse probability weighting (ATE weights)
ipw <- ifelse(dat$smoking == 1, 1 / res_aipw$ps, 1 / (1 - res_aipw$ps))
balance <- data.frame(
  covariate = L,
  smd_unweighted = sapply(L, function(v) smd(dat[[v]], dat$smoking)),
  smd_weighted   = sapply(L, function(v) smd(dat[[v]], dat$smoking, ipw)))
balance[, 2:3] <- round(balance[, 2:3], 3)
cat("\nCovariate balance (standardized mean differences):\n")
print(balance, row.names = FALSE)
cat("Largest weight:", round(max(ipw), 1), "\n")
write.csv(balance, file.path("results", "covariate_balance.csv"), row.names = FALSE)
# After weighting, all |SMD| should be close to zero (commonly < 0.1).

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  # Propensity score overlap
  ps_df <- data.frame(ps = res_aipw$ps,
                      group = factor(dat$smoking, labels = c("Non-smokers", "Smokers")))
  g_ps <- ggplot(ps_df, aes(x = ps, linetype = group)) +
    geom_density(linewidth = 0.5, colour = "black") +
    labs(x = "Estimated propensity score, P(smoking | covariates)", y = "Density",
         linetype = NULL) +
    theme_classic(base_size = 9) +
    theme(legend.position = "top", axis.text = element_text(colour = "black"))
  print(g_ps)
  ggsave(file.path("figures", "propensity_score_overlap.png"), g_ps,
         width = 5, height = 3, dpi = 300, bg = "white")
  
  # Love plot
  bal_long <- rbind(
    data.frame(covariate = balance$covariate, smd = abs(balance$smd_unweighted),
               sample = "Unweighted"),
    data.frame(covariate = balance$covariate, smd = abs(balance$smd_weighted),
               sample = "Weighted"))
  bal_long$covariate <- factor(bal_long$covariate,
                               levels = balance$covariate[order(abs(balance$smd_unweighted))])
  g_bal <- ggplot(bal_long, aes(x = smd, y = covariate, shape = sample)) +
    geom_vline(xintercept = 0.1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    geom_point(size = 2) +
    scale_shape_manual(values = c(Unweighted = 1, Weighted = 16)) +
    labs(x = "Absolute standardized mean difference", y = NULL, shape = NULL) +
    theme_classic(base_size = 9) +
    theme(legend.position = "top", axis.text = element_text(colour = "black"))
  print(g_bal)
  ggsave(file.path("figures", "covariate_balance.png"), g_bal,
         width = 4.5, height = 3, dpi = 300, bg = "white")
}

# -----------------------------------------------------------------------------
# Step 3e. (optional) TMLE with Super Learner
# -----------------------------------------------------------------------------
res_tmle <- NULL
if (requireNamespace("tmle", quietly = TRUE) &&
    requireNamespace("SuperLearner", quietly = TRUE)) {
  library(tmle)
  sl <- c("SL.glm", "SL.ranger", "SL.mean")
  fit_tmle <- tmle(Y = dat$lbw, A = dat$smoking, W = dat[, L],
                   family = "binomial", Q.SL.library = sl, g.SL.library = sl)
  # Only the average treatment effect (ATE) and risk ratio are reported.
  res_tmle <- list(
    rd = c(est = fit_tmle$estimates$ATE$psi, lo = fit_tmle$estimates$ATE$CI[1],
           hi = fit_tmle$estimates$ATE$CI[2]),
    rr = c(est = fit_tmle$estimates$RR$psi, lo = fit_tmle$estimates$RR$CI[1],
           hi = fit_tmle$estimates$RR$CI[2]))
}

# -----------------------------------------------------------------------------
# Summary of estimates
# -----------------------------------------------------------------------------
row <- function(method, rd, rr) {
  data.frame(method = method,
             rd_pp = round(100 * rd[["est"]], 1),
             rd_lo = round(100 * rd[["lo"]], 1),
             rd_hi = round(100 * rd[["hi"]], 1),
             rr = round(rr[["est"]], 2),
             rr_lo = if (!is.null(rr[["lo"]])) round(rr[["lo"]], 2) else NA,
             rr_hi = if (!is.null(rr[["hi"]])) round(rr[["hi"]], 2) else NA)
}
pick <- function(res, k) c(est = res["est", k], lo = res["lo", k], hi = res["hi", k])

tab <- rbind(
  row("Unadjusted", pick(res_crude, "rd"), pick(res_crude, "rr")),
  row("Logistic regression + standardization", pick(res_logit, "rd"), pick(res_logit, "rr")),
  row("AIPW with machine learning (ranger)", res_aipw$rd, res_aipw$rr),
  row("Adjusting for gestational age (mediator)", pick(res_med, "rd"), pick(res_med, "rr"))
)
if (!is.null(res_tmle)) {
  tab <- rbind(tab, row("TMLE with Super Learner", res_tmle$rd, res_tmle$rr))
}
cat("\nEstimates (risk difference in percentage points, 95% CI):\n")
print(tab, row.names = FALSE)
cat(sprintf("True effect: risk difference = %.1f pp; risk ratio = %.2f\n",
            100 * TRUE_RD, TRUE_RR))
write.csv(tab, file.path("results", "estimates.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Step 4. Sensitivity analysis: E-value (VanderWeele & Ding, 2017)
# Minimum strength of association, on the risk ratio scale, that an unmeasured
# confounder would need with both smoking and LBW, beyond the measured
# covariates, to fully explain away the estimate.
# -----------------------------------------------------------------------------
e_value <- function(rr) ifelse(rr >= 1, rr + sqrt(rr * (rr - 1)), NA)
ev <- data.frame(
  quantity = c("AIPW point estimate", "AIPW lower 95% confidence limit"),
  risk_ratio = round(c(res_aipw$rr[["est"]], res_aipw$rr[["lo"]]), 2),
  e_value = round(e_value(c(res_aipw$rr[["est"]], res_aipw$rr[["lo"]])), 2))
cat("\nE-values:\n")
print(ev, row.names = FALSE)
write.csv(ev, file.path("results", "e_values.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Step 5. Figure: estimates by method
# -----------------------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  tab$method <- factor(tab$method, levels = rev(tab$method))
  g <- ggplot(tab, aes(x = rd_pp, y = method)) +
    geom_vline(xintercept = 100 * TRUE_RD, colour = "grey60", linetype = "dashed",
               linewidth = 0.4) +
    geom_errorbar(aes(xmin = rd_lo, xmax = rd_hi), width = 0, linewidth = 0.5,
                  orientation = "y") +
    geom_point(shape = 15, size = 2.2) +
    labs(x = "Risk difference for low birth weight (percentage points)", y = NULL) +
    theme_classic(base_size = 9) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text = element_text(colour = "black"))
  print(g)
  ggsave(file.path("figures", "integrated_example_estimates.png"), g,
         width = 6, height = 2.6, dpi = 300, bg = "white")
  ggsave(file.path("figures", "integrated_example_estimates.tiff"), g,
         width = 6, height = 2.6, dpi = 600, compression = "lzw", bg = "white")
}

writeLines(capture.output(sessionInfo()), file.path("results", "sessionInfo.txt"))