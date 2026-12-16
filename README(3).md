# Causality and Machine Learning in Maternal and Child Health

Code, simulated data, results and figures accompanying **Chapter 6 – Causality and Machine Learning** of a book on the prediction of preterm birth and low birth weight in low- and middle-income countries (LMICs).

The chapter explains why prediction models cannot, by themselves, tell us what would happen if we intervened, and shows how causal reasoning (potential outcomes, directed acyclic graphs, target trial emulation) and machine learning can be combined to estimate causal effects. This repository lets readers reproduce every analysis in the chapter and explore the methods with data in which the true causal effect is known.

---

## Repository structure

```
.
├── data/
│   └── simulated_smoking_lbw.csv          Simulated cohort (n = 12,000)
├── simulation/
│   └── simulate_data.py                   Generates the cohort and the true effects
├── R/
│   ├── 01_integrated_example.R            Integrated example (Section 6.10)
│   └── 02_causal_diagram_simulations.R    Simulations for causal diagrams (Section 6.5)
├── results/
│   ├── estimates_from_R_run.csv           Effect estimates obtained in R
│   ├── propensity_score_from_R_run.csv    Positivity diagnostics
│   └── e_values_from_R_run.csv            Sensitivity analysis
├── figures/
│   ├── dag_integrated_example.png         Causal diagram of the integrated example
│   ├── integrated_example_estimates.png   Main result of the integrated example
│   └── chapter/                           English versions of the chapter figures
├── LICENSE
└── README.md
```

---

## Quick start

1. Clone or download the repository and open R with the repository root as the working directory.
2. Install the packages:

```r
install.packages(c("ranger", "ggplot2"))                    # required
install.packages(c("dagitty", "tmle", "SuperLearner"))      # optional
```

3. Run the scripts:

```r
source("R/01_integrated_example.R")          # integrated example
source("R/02_causal_diagram_simulations.R")  # causal diagram simulations
```

The integrated example takes about one to two minutes (500 bootstrap replicates plus cross-fitted random forests). Outputs are written to `results/` and `figures/`:

| Output | Content |
|---|---|
| `results/table1_descriptives.csv` | Characteristics by smoking status, with standardized mean differences |
| `results/lbw_risk_by_smoking.csv` | Crude risk of low birth weight by smoking status |
| `results/estimates.csv` | Effect estimates from all methods |
| `results/propensity_score_summary.csv` | Propensity score distribution by group |
| `results/covariate_balance.csv` | Balance before and after weighting |
| `results/e_values.csv` | Sensitivity analysis |
| `results/sessionInfo.txt` | R and package versions |
| `figures/dag_integrated_example.png` | Causal diagram |
| `figures/propensity_score_overlap.png` | Propensity score overlap |
| `figures/covariate_balance.png` | Love plot |
| `figures/integrated_example_estimates.png` | Estimates by method |

To regenerate the data set (optional; requires Python with `numpy` and `pandas`):

```bash
python simulation/simulate_data.py
```

The script reproduces `data/simulated_smoking_lbw.csv` exactly (seed 612).

---

## The simulated data

The data mimic a cohort of pregnant women in an LMIC setting. The question is the effect of **smoking during pregnancy** on **low birth weight (LBW, < 2,500 g)**. Smoking depends non-linearly on the covariates (it is more common among adolescents, women with little schooling and women who drink alcohol), and gestational age lies on the causal path between smoking and LBW.

| Variable | Description | Role |
|---|---|---|
| `rural` | Rural residence (0/1) | Covariate |
| `wealth` | Standardized household wealth index | Covariate |
| `education` | Years of schooling | Covariate |
| `age` | Maternal age (years) | Covariate |
| `parity` | Number of previous births | Covariate |
| `bmi` | Pre-pregnancy body mass index (kg/m²) | Covariate |
| `alcohol` | Alcohol use during pregnancy (0/1) | Covariate |
| `smoking` | Smoking during pregnancy (0/1) | **Exposure** |
| `gestational_age` | Gestational age at birth (weeks) | **Mediator** |
| `lbw` | Low birth weight (0/1) | **Outcome** |

Prevalence of smoking: 13.4%. Prevalence of LBW: 16.6%.

Because both potential outcomes were simulated for every woman, the **true effects are known**:

| Effect | Risk difference | Risk ratio |
|---|---|---|
| Average causal effect, E[Y^(a=1)] - E[Y^(a=0)] | 12.1 percentage points | 1.85 |
| Effect among the exposed (smokers) | 14.7 percentage points | – |

In real studies these values are never known. Here they serve as a benchmark to see how each analytic decision moves the estimate towards or away from the truth.

---

## Integrated example (Section 6.10)

### Descriptive statistics

**Table 1.** Characteristics of the simulated cohort by smoking status.

| Variable | Overall (n = 12,000) | Non-smokers (n = 10,390) | Smokers (n = 1,610) | SMD |
|---|---|---|---|---|
| Wealth index, mean (SD) | -0.3 (1.0) | -0.2 (1.0) | -0.8 (1.0) | -0.60 |
| Education, years, mean (SD) | 6.3 (3.3) | 6.6 (3.3) | 4.9 (3.2) | -0.51 |
| Maternal age, years, mean (SD) | 25.0 (5.8) | 25.3 (5.7) | 22.9 (6.2) | -0.40 |
| Parity, mean (SD) | 1.6 (1.6) | 1.7 (1.5) | 1.6 (1.6) | -0.04 |
| Pre-pregnancy BMI, kg/m², mean (SD) | 22.1 (3.3) | 22.3 (3.3) | 21.0 (3.4) | -0.40 |
| Rural residence, n (%) | 6,166 (51.4) | 5,248 (50.5) | 918 (57.0) | 0.13 |
| Alcohol use, n (%) | 1,400 (11.7) | 990 (9.5) | 410 (25.5) | 0.43 |
| Gestational age, weeks, mean (SD)* | 39.1 (1.6) | 39.2 (1.6) | 38.4 (1.6) | -0.56 |
| Low birth weight, n (%)* | 1,993 (16.6) | 1,419 (13.7) | 574 (35.7) | 0.53 |

SD: standard deviation. SMD: standardized mean difference; absolute values above 0.1 indicate imbalance between groups. \*Mediator and outcome, shown for description only.

Smokers are poorer, less educated, younger, thinner and more likely to drink alcohol than non-smokers. All these imbalances point to confounding: several of these characteristics also raise the risk of low birth weight. The crude risk of LBW was 35.7% among smokers and 13.7% among non-smokers.

The relation between smoking and the covariates is non-linear, which is one reason to consider flexible estimation methods:

| Maternal age (years) | 14-17 | 18-19 | 20-34 | 35-37 | 38-45 |
|---|---|---|---|---|---|
| Smoking prevalence (%) | 26.6 | 29.3 | 10.3 | 8.1 | 10.6 |

| Education (years) | 0-4 | 5-8 | 9-11 | 12-16 |
|---|---|---|---|---|
| Smoking prevalence (%) | 22.6 | 10.7 | 8.2 | 5.5 |

### Step 1. The question

What would be the difference in the risk of LBW if every pregnant woman in this population smoked, compared with no woman smoking? The target is the average causal effect, expressed as a risk difference and a risk ratio.

Writing the question this way makes an assumption explicit: "not smoking" could result from different interventions (campaigns, antenatal counselling, tobacco taxes) that may have different effects. The consistency condition requires a reasonably well-defined intervention.

### Step 2. The DAG and the adjustment set

The DAG includes all pre-exposure covariates and gestational age as a mediator. The paths from smoking to low birth weight, directly and through gestational age, are shown in black.

![DAG for the integrated example](figures/dag_integrated_example.png)

By the backdoor criterion (computed with `dagitty`), there are two minimal sufficient adjustment sets:

- { alcohol, age, bmi, education, wealth }
- { alcohol, age, bmi, parity, rural, wealth }

The analysis adjusts for all pre-exposure covariates, which is also a sufficient set. **Gestational age is not adjusted for**, because it is a mediator: conditioning on it removes part of the effect we want to estimate.

### Step 3. Estimation

| Method | Risk difference, pp (95% CI) | Risk ratio (95% CI) |
|---|---|---|
| Unadjusted | 22.0 (19.7 to 24.4) | 2.61 |
| Logistic regression + standardization (g-formula) | 13.0 (10.9 to 15.3) | 1.90 |
| AIPW with machine learning (random forests, 5-fold cross-fitting) | 11.1 (8.0 to 14.1) | 1.75 (1.54 to 1.98) |
| TMLE with Super Learner (GLM, random forest, mean) | 12.5 (11.3 to 13.7) | 1.85 (1.75 to 1.96) |
| Adjusting for gestational age (wrong on purpose) | 7.0 (5.1 to 9.1) | 1.46 |
| **True effect** | **12.1** | **1.85** |

pp: percentage points. Confidence intervals for the unadjusted and logistic regression estimates come from 500 bootstrap replicates; for AIPW, from the influence function; for TMLE, from the `tmle` package.

![Estimates by method](figures/integrated_example_estimates.png)

**Interpretation**

- **Unadjusted.** The crude risk difference (22.0 pp) is almost twice the true effect. This is confounding: women who smoke are, on average, younger, less educated and more likely to drink alcohol, and these characteristics also raise the risk of LBW.
- **Logistic regression with standardization.** Adjusting for the sufficient set brings the estimate close to the truth (13.0 pp). It works reasonably well here because the non-linear relations in the simulation are moderate; a main-effects logistic model captures most of the confounding structure.
- **AIPW with machine learning.** The doubly robust estimator does not rely on the analyst getting the functional form right. Its confidence interval (8.0 to 14.1) is wider, which honestly reflects the uncertainty of an estimator that makes fewer assumptions. The interval contains the true effect.
- **TMLE with Super Learner.** The estimate (12.5 pp; risk ratio 1.85) is the closest to the truth. The Super Learner gave about 54% of the weight to the logistic model and 46% to the random forest in the outcome model, combining the strengths of both.
- **Adjusting for gestational age.** The estimate drops to 7.0 pp. This is not a precision problem: the analysis answers a different question. Conditioning on the mediator removes the part of the effect that operates through shorter gestation, so the estimate no longer represents the total effect of smoking.

The advantage of machine learning methods lies in **robustness**, not necessarily in a different point estimate. Their value grows when there are many covariates, interactions and unknown functional forms.

**Positivity.** Before interpreting the estimates, the propensity score distribution was checked by exposure group:

| Group | Min | Q1 | Median | Mean | Q3 | Max |
|---|---|---|---|---|---|---|
| Non-smokers | 0.010 | 0.046 | 0.084 | 0.121 | 0.160 | 0.829 |
| Smokers | 0.010 | 0.104 | 0.205 | 0.246 | 0.358 | 0.778 |

The distributions overlap across almost the whole range, so there is no structural violation of positivity. Scores were truncated at 0.01 and 0.99 to avoid extreme weights. The script also plots the two distributions (`figures/propensity_score_overlap.png`) and checks covariate balance before and after inverse probability weighting (`results/covariate_balance.csv` and the love plot `figures/covariate_balance.png`). After weighting, the absolute standardized mean differences should be close to zero, commonly below 0.1.

### Step 4. Sensitivity analysis

All adjusted estimates assume no unmeasured confounding, which cannot be verified from the data. The **E-value** (VanderWeele & Ding, 2017) quantifies how strong an unmeasured confounder would need to be to explain away the result.

| Quantity | Risk ratio | E-value |
|---|---|---|
| AIPW point estimate | 1.75 | 2.89 |
| AIPW lower 95% confidence limit | 1.54 | 2.46 |

An unmeasured confounder would need to be associated with both smoking and LBW by a risk ratio of at least 2.89 each, above and beyond the measured covariates, to fully explain away the point estimate, and of at least 2.46 to move the confidence interval to include the null. These values should be compared with the strength of association of the measured confounders to judge whether such a confounder is plausible.

Other useful sensitivity analyses include repeating the estimation with the other minimal adjustment set, changing the machine learning algorithm and varying the propensity score truncation threshold.

### Step 5. Interpretation

Under the assumptions of conditional exchangeability, positivity and consistency, and assuming the DAG is correct, the risk of LBW in this population would be about 11 to 13 percentage points higher if all pregnant women smoked than if none did, which corresponds to roughly 75% to 85% higher risk in relative terms.

For a smoking cessation policy, the more relevant question is the effect among women who actually smoke (the effect among the exposed, true value 14.7 pp), which can be estimated with the same methods by changing the target parameter.

In a real study, this conclusion would also require discussing self-reported smoking (prone to under-reporting), residual confounding, the definition of the intervention and the transportability of the results to other populations.

---

## Causal diagram simulations (Section 6.5)

`R/02_causal_diagram_simulations.R` reproduces the examples used to explain causal diagrams.

1. **The three basic structures.** In a chain (smoking → placental insufficiency → birth weight), conditioning on the mediator removes the association. In a fork (poverty → smoking and poverty → birth weight), conditioning on the confounder removes a spurious association. In a collider (smoking → low birth weight ← congenital malformation), conditioning on the collider *creates* an association that did not exist.
2. **What to adjust for.** With a true total effect of -175 g and a direct effect of -100 g, the estimates are about -220 g unadjusted (confounding), -175 g adjusting for poverty (correct), -100 g adding the mediator (direct effect only) and about -130 g adding hospital admission (collider bias).
3. **Intervention in a structural causal model.** Replacing the equation for smoking with a constant simulates the worlds in which everyone or no one smokes, giving the true average causal effect and the effect among the exposed.
4. **The birth weight paradox.** Smoking has no direct effect on infant death in the simulation, yet the relative risk is above 1 in all births and below 1 among low-birth-weight newborns. Among low-birth-weight infants, those born to non-smokers are more likely to have severe unmeasured causes (malformations, severe malnutrition, infections), which also raise mortality.
5. **dagitty.** Finds adjustment sets and tests the conditional independencies implied by a DAG. One test fails on purpose, because the DAG tested omits an unmeasured common cause, illustrating how data can contradict an incomplete DAG.
6. **Expanded DAG for anemia and low birth weight.** A larger, more realistic DAG for LMIC settings with three minimal adjustment sets.

---

## Figures from the chapter

English versions of the chapter figures are in `figures/chapter/`:

| File | Content |
|---|---|
| `regularity.png` | Regularity as the starting point of causal thinking |
| `timeline_causal_thinking.png` | Milestones in causal thinking, from Hume to causal machine learning |
| `sufficient_component_causes.png` | Rothman's sufficient-component cause model applied to low birth weight |
| `potential_outcomes.png` | Potential outcomes and the fundamental problem of causal inference |
| `positivity.png` | Positivity: a region with no supplemented women carries no information on the effect |
| `three_basic_structures.png` | Chain, fork and collider |
| `expanded_dag_anemia_lbw.png` | Expanded DAG for anemia in pregnancy and low birth weight |
| `birth_weight_paradox.png` | The birth weight paradox as collider bias |
| `adjustment_sets.png` | Estimates under different adjustment sets |
| `structural_causal_model.png` | Structural causal model: model, intervention and counterfactual |

---

## Notes on reproducibility

- Results were obtained with R 4.6 and the package versions listed in `results/sessionInfo.txt` (created when the script is run).
- Estimates that involve random numbers (bootstrap intervals, cross-fitting folds, random forests, Super Learner) may vary slightly between runs and machines. The unadjusted and logistic regression point estimates are deterministic.
- The values printed in the book were obtained in a parallel analysis in Python with gradient boosting instead of random forests; AIPW estimates may therefore differ slightly from those in this repository. The substantive conclusions are the same.
- The `tmle` package also reports effects among the treated and among the controls. These are not reported here: with propensity scores close to zero for some women, those estimates were unstable in this data set. The average treatment effect and risk ratio are stable and agree with the other estimators.

---

## Limitations

The data are simulated and were designed for teaching. The parameters do not represent real effect sizes, and the simulation satisfies by construction assumptions that real data rarely meet: there is no unmeasured confounding, no measurement error, no missing data and no selection. In real LMIC data, such as Demographic and Health Surveys, the cross-sectional design, recall of past pregnancies, complex survey sampling (clusters, strata and weights) and missing data require additional care that no algorithm can replace.

---

## References

- Chernozhukov V, Chetverikov D, Demirer M, et al. Double/debiased machine learning for treatment and structural parameters. *Econometrics Journal*. 2018;21(1):C1-C68.
- Greenland S, Pearl J, Robins JM. Causal diagrams for epidemiologic research. *Epidemiology*. 1999;10(1):37-48.
- Hernán MA, Robins JM. *Causal Inference: What If*. Boca Raton: Chapman & Hall/CRC; 2020.
- Hernández-Díaz S, Schisterman EF, Hernán MA. The birth weight "paradox" uncovered? *American Journal of Epidemiology*. 2006;164(11):1115-1120.
- Pearl J. *Causality: Models, Reasoning, and Inference*. 2nd ed. Cambridge: Cambridge University Press; 2009.
- Schuler MS, Rose S. Targeted maximum likelihood estimation for causal inference in observational studies. *American Journal of Epidemiology*. 2017;185(1):65-73.
- Snowden JM, Rose S, Mortimer KM. Implementation of G-computation on a simulated data set. *American Journal of Epidemiology*. 2011;173(7):731-738.
- Textor J, van der Zander B, Gilthorpe MS, Liśkiewicz M, Ellison GTH. Robust causal inference using directed acyclic graphs: the R package 'dagitty'. *International Journal of Epidemiology*. 2016;45(6):1887-1894.
- VanderWeele TJ, Ding P. Sensitivity analysis in observational research: introducing the E-value. *Annals of Internal Medicine*. 2017;167(4):268-274.
- van der Laan MJ, Polley EC, Hubbard AE. Super learner. *Statistical Applications in Genetics and Molecular Biology*. 2007;6(1):Article 25.

---

## Citation

If you use this material, please cite the book chapter and this repository:

> Xavier SP. Causality and machine learning in maternal and child health: code and data for Chapter 6 [software]. GitHub; 2026. Available from: https://github.com/sancho2023/causal-ml-maternal-child-health

## License

Code is released under the MIT License (see `LICENSE`). The simulated data and figures may be reused with attribution.

## Contact

Sancho Pedro Xavier – ORCID [0000-0001-9493-4098](https://orcid.org/0000-0001-9493-4098)
