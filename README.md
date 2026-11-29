## Overview

This project develops a classification framework for evaluating replication-success metrics in multi-lab direct replications, where several laboratories replicate the same original study. The framework classifies agreement and disagreement between the original result and the combined replication evidence relative to the known underlying effect. A Monte Carlo simulation demonstrates the framework by comparing three meta-analytic Bayes factor methods with fixed-effect and random-effects meta-analysis.

The repository contains the R scripts for data generation, evidence synthesis, performance evaluation, and visualization. Two companion Shiny apps illustrate the framework and its probability model.

[PsyArXiv preprint](https://osf.io/preprints/psyarxiv/a42c6_v2) · [Replication-success framework app](https://quantpsych.shinyapps.io/AnatomyofReplicationSuccess/) · [Probability model app](https://quantpsych.shinyapps.io/RepSuccessModel/)

## Background and research questions

Multi-lab replication projects often use agreement between the original study and the combined replication results as a criterion for replication success. Agreement can arise when both detect a genuine effect, when both miss a small effect, or when both yield a false positive. Disagreement also has different interpretations. For example, a replication can correctly challenge a spurious original finding or fail to detect a genuine effect.

The study addresses three questions.

1. How accurately do meta-analytic Bayes factors distinguish null from non-null effects across replication designs when original studies vary in sample size, *p*-hacking, and publication bias?
2. How do the Bayes factor methods compare with fixed-effect and random-effects meta-analysis across decision thresholds?
3. When the original and combined replication results agree, how often do both reflect the underlying effect? When they disagree, which result more often reflects the underlying effect?

## Simulation design

Each simulated study used a two-group design, with the standardized mean difference estimated as Hedges’ *g*. The original-study phase generated 500 published studies per condition after applying the designated *p*-hacking and publication-selection rules. The replication phase generated 500 sets of direct replications for each original-study effect under each replication design. Replications of a given original study shared its study-level true effect. The simulation allowed these effects to vary across original studies.

| Design factor | Levels |
| --- | --- |
| Mean underlying effect | 0, 0.2, 0.5 |
| Original sample size per group | 20, 50, 200 |
| Original-study significance threshold used in classification | .01, .05 |
| Original-study bias | Low, medium, high |
| Number of replications | 2, 5, 10 |
| Replication sample size per group | 40, 100, 400 |
| Tests of combined replication evidence | One-sided and two-sided |

The original-study bias conditions combined selective publication with different rates of *p*-hacking. The simulated practices included selective outcome reporting, optional stopping, and optional outlier exclusion. Publication probabilities depended on the original study’s *p*-value and effect direction. The replication phase assumed no *p*-hacking or publication bias.

### Evidence synthesis methods

| Method | Implementation in this study |
| --- | --- |
| Fixed-effect meta-analytic Bayes factor (FEMABF) | Combines replication *t* statistics under a common-effect model. |
| Inclusion Bayes factor (iBF) | Uses the fixed-effect version of a method derived from Bayesian model-averaged meta-analysis. The implementation assigns a prior to the overall effect and assumes a common effect across replications. |
| Evidence updating Bayes factor (EUBF) | Pools the replication results before computing a single Bayes factor. |
| Fixed-effect meta-analysis (FEMA) | Combines replication effect estimates under a common-effect model. |
| Random-effects meta-analysis (REMA) | Allows for differences in true effects and estimates the between-study variance using the DerSimonian–Laird method. |

## Outcomes and statistical analysis

The study compares **true positive rates** and **false positive rates** across thresholds to assess how well the combined replication evidence distinguishes positive mean effects from null mean effects. The replication-success framework adds the original-study decision to show how agreement and disagreement arise.

| Classification | Original and combined replication results |
| --- | --- |
| True success | Both results agree and correctly reflect the underlying effect condition. |
| False success | Both results agree and incorrectly reflect the underlying effect condition. |
| True failure | The results disagree and the original result correctly reflects the underlying effect condition. |
| False failure | The results disagree and the combined replication result correctly reflects the underlying effect condition. |

For example, when the population mean effect is null, a positive original finding followed by replication evidence favoring the null is a false failure. The studies disagree, and the replication evidence correctly challenges the original finding.

The **true success rate (TSR₁)** is the proportion of observed successes that are true successes when the population mean effect is non-null. The **false success rate (FSR₂)** is the proportion of observed successes that are false successes when the population mean effect is null. The study applied these classifications to one-sided replication analyses and recorded Bayes factors between the lower and upper evidence thresholds as inconclusive.

## Main findings

- **Small effects were harder to detect.** The Bayes factor methods generally kept false positive rates low, but their true positive rates were limited when the effect and replication samples were small. Increasing the per-group sample size improved detection across the simulated replication designs.
- **The synthesis methods differed in their trade-offs.** FEMABF and the fixed-effect iBF implementation performed nearly identically and generally achieved a favorable balance between true and false positive rates in larger designs. EUBF generally had the lowest false positive rates and lower true positive rates. Fixed-effect meta-analysis often achieved higher true positive rates in smaller designs and showed elevated false positive rates in some larger designs.
- **Original-study bias increased false successes under the null.** Stronger bias and a more lenient original-study significance threshold increased the share of apparent successes that were false, especially when fixed-effect meta-analysis was used to combine the replications.

## Interactive Shiny apps

### Replication-success framework

Explore how bias, sample sizes, the original-study significance threshold, and the number of replications affect the composition of replication outcomes under null and non-null scenarios. [Open the framework app](https://quantpsych.shinyapps.io/AnatomyofReplicationSuccess/)

![Framework app diagram showing how original-study and combined replication decisions form four replication-success categories under a non-null effect](images/RepSuccess_StackBar_nonnull.png)

*The non-null view shows how the original-study and combined replication decisions yield true and false successes and failures.*

### Probability model

Vary the underlying effect, original-study design, or bias level and examine the four classification probabilities as curves. Select a point on a curve to display its outcome composition in a stacked bar. [Open the probability model app](https://quantpsych.shinyapps.io/RepSuccessModel/)

![Shiny app showing replication-success classification curves and a stacked bar for the selected condition](images/RepSuccess_Curves.png)

*The curves show how the four classification probabilities change with the underlying effect size. The stacked bar shows the probabilities at the selected effect size of 0.20.*

## Repository guide

### R simulation and analysis workflow

| R Script | What they do |
| --- | --- |
| Step 1.0–1.2 · Generate and synthesize data | Generate original-study results, simulate sets of direct replications, and combine the replication evidence using the Bayes factor methods and the meta-analysis benchmarks. |
| Step 2.0–2.1 · Prepare analysis datasets | Combine simulation outputs by method. Step 2.1 uses the estimated effect direction to convert two-sided meta-analysis *p*-values to one-sided *p*-values. |
| Step 3.0–3.5 · Evaluate performance | Summarize the original-study results and calculate true and false positive rates, true and false success rates, and the proportions of replication outcome categories. |
| Step 4.0–6.0 · Visualize and summarize results | Produce ROC curves, stacked bar charts, and other figures. Calculate the area under the ROC curve and illustrate the framework with interactive Shiny displays. |

### Where to find the code

| Location | Contents |
| --- | --- |
| [One-sided analyses](simulation%20code/one-sided%20test/) | Original-study and replication data generation, evidence synthesis, performance analyses, figures, and Shiny scripts. |
| [Two-sided analyses](simulation%20code/two-sided%20test/) | Scripts for two-sided evidence synthesis, performance comparisons, and visualizations. |
| [Shiny framework](simulation%20code/one-sided%20test/Step6.0_Shiny_Framework.R) and [probability model](simulation%20code/one-sided%20test/Step6.0_Shiny_Framework_Curves.R) | Source scripts for the two interactive applications. |

The simulations used R 4.3.1 or later, with computational work on Texas A&M’s Terra and Grace clusters and in Google Colab. Several scripts expect the original project’s `Rfiles/` and `RDS/` paths and use Slurm array indices. The repository uses `FEMA2` for fixed-effect meta-analysis and `FEMA` for random-effects meta-analysis in some filenames.

## Citation

Wang, N. (2026). *Seeing beyond replication success: A framework for evaluating multi-lab replication outcomes using meta-analytic Bayes factors* [Preprint, version 2]. PsyArXiv. [https://doi.org/10.31234/osf.io/a42c6_v2](https://doi.org/10.31234/osf.io/a42c6_v2)
