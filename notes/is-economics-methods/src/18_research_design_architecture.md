---
title: "From an Economic Question to a Research Design"
subtitle: "Units, Treatments, Estimands, and Assignment Mechanisms"
seriesline: "Foundations of Information Systems Economics · Chapter 18"
series: "Foundations of Information Systems Economics: Empirical Methods for Information Systems Economics"
sidebartitle: "Foundations of Information Systems Economics"
sidebarsub: "Empirical Methods for Information Systems Economics"
chapterlabel: "Chapter 18 · From an Economic Question to a Research Design"
---

## Introduction

Aurora randomly opens a recommendation tool early to a batch of merchants. The simplest experimental comparison shows sales rising. The researcher, uneasy, then adds post-adoption engagement to the regression to "control more thoroughly," and the coefficient flips to negative. Randomization did not break, and the software did not miscompute. What broke was the question: engagement is a variable realized after treatment, and once engagement is controlled for, the regression no longer compares a world in which every merchant has the tool with a world in which no merchant has it.

Accidents like this rarely surface in the last row of a results table. They are usually planted long before the first line of code. What does "using AI" even mean: gaining access, clicking once, sustained adoption, or being genuinely influenced by the algorithm? Is the outcome sales in the current week, long-run merchant retention, or total platform volume? Is the unit of study the merchant, the consumer, the order, or the market? Once these choices are left vague, a smaller standard error may mean only that the researcher is answering, ever more precisely, a question no one actually asked.

For this reason, this chapter does not rush to pick a regression. It first breaks the research question down into unit, treatment, version, timing, exposure, outcome, population, and assignment mechanism, and only then writes down the estimand. Potential outcomes state which two counterfactuals are to be compared; a DAG (directed acyclic graph) records which paths may be closed and which should not be. Neither potential outcomes nor a DAG identifies a causal effect automatically on the researcher's behalf.

The backbone of the chapter is "design before analysis." A study passes through four stages in turn: conceptual, design, analysis, and summary. First write the study as a hypothetical randomized experiment; then, without looking at outcomes, reconstruct the assignment mechanism, check comparability, and fix the analysis plan; only then open the outcomes; and finally check the magnitude of the answer and the range to which it applies. Section 6 walks this path twice in the same Aurora world. One walk is the randomized experiment, in which "more thorough controls" rewrite a positive effect of 0.149 into −0.099. The other walk uses observational data in which account managers pick the merchants: the naive comparison reports USD 4,723.40, about 3.75 times the true average effect of USD 1,260.34 on the merchants picked, while the plan fixed in advance gives USD 1,215.19. The real test is always the same: does the estimator in front of you still answer the decision problem you started with?

## 1 An Experimental Effect That Turns from Positive to Negative

The Aurora platform opens a new recommendation tool early to a random half of its merchants. Before launch, the project plan states the question clearly: if the tool were opened to all merchants, how would sales change in the next period? In the data, the early-access group and the control group differ in mean log sales by $0.149$, with a standard error of $0.017$. Because assignment is random, this difference targets the intention-to-treat (ITT) effect directly, the effect of being given access whether or not the tool is then used, and it is close to the total effect of $0.140$ (Section 2.2), which is known because the data are simulated from the data-generating process (DGP) of Section 6.1.

The analyst then adds baseline quality and region fixed effects, and the estimate becomes $0.157$, with the standard error shrinking to $0.015$. Adding these two variables is still reasonable: both are determined before treatment, and adjusting for baseline quality and region absorbs chance imbalance and outcome noise without changing what the treatment means.

Next, the analyst controls for post-launch engagement, on the grounds that "active merchants sell more anyway." The treatment coefficient immediately turns to $-0.099$, and it is highly significant. Does the new tool help sales or hurt them? The randomized experiment has not changed. What changed is the variable the researcher conditioned on and the estimand that goes with it.

::: {.warning}
Adding a control is not an operation that monotonically increases credibility. Whether a variable is realized before or after treatment, whether it is a common cause or a mediator, and whether it is jointly determined by unobservables, matters more than the variable's correlation with the outcome. The regression software will not warn you that you have swapped the question.
:::

If the early-access list were not decided by a coin flip but picked by account managers, there would be one more layer of trouble: even the simplest comparison between the groups would no longer be credible. The second half of Section 6 adds this observational arm.

## 2 From the Question to the Estimand

Before a regression equation is written, a study passes through four stages in turn. The conceptual stage writes the study as a hypothetical randomized experiment: who is assigned, when, with what probability, and to which target population the conclusion is meant to generalize; when planning an observational study, first ask how the study would be done if it could be run as a controlled experiment (see Cochran 1965, p. 236, who took the question from earlier work). The design stage uses only pre-treatment information: it reconstructs the assignment mechanism, estimates the propensity score, checks overlap and balance (Sections 3.7, 3.5, and 4.6 of Chapter 17), and fixes the primary analysis plan. "Design" here means all the conceptualizing, collecting, organizing, and analyzing done before any outcome data are seen, and the specification of the primary analysis plan is part of it; no analysis that needs the outcome data belongs to design (see Rubin 2008, pp. 810-811). The analysis stage opens the outcomes and estimates according to the plan, and every analysis outside the plan is labeled as such. The summary stage returns to the question of the conceptual stage: for which population, which version, and which horizon the estimate holds, which assumptions remain untestable, and whether the magnitude of the implied individual effect is plausible. This section covers the tools of the conceptual stage, Section 3 covers identification, Sections 4.7 and 4.8 cover the discipline of the design stage, Section 6 walks through all four stages on Aurora data (the observational arm is in Sections 6.4 and 6.5), and Section 7 closes with the checks of the summary stage.

### 2.1 First Write Down Eight Design Objects

Before writing a regression equation, fill in the following eight items.

| Design object | Definition in Aurora | What happens if the definition is vague |
|---|---|---|
| Unit | Merchant | User, merchant, and market effects get mixed together |
| Treatment | Early access to the new tool | Confounded with actual use or recommendation exposure |
| Version | Same interface, same ranking model | Different model versions treated as one treatment |
| Timing | Assignment in period 1, measurement in period 2 | Anticipation and lagged effects cannot be separated |
| Exposure | Whether the algorithm actually shows recommendations to the merchant | Access or use mistaken for exposure |
| Outcome | Next-period log sales | Short-run GMV (gross merchandise value) conflated with long-run retention |
| Population | Eligible merchants in the pilot | No basis for extrapolating to non-participating merchants |
| Assignment | Random early opening within region | Cannot say where the counterfactual comes from |

This table is not administrative paperwork. Change any one cell, and the potential outcomes may change. For example, $Y_i(d)$ can denote merchant $i$'s sales under whether it received access, or its sales under whether it actually used the tool. Under the first definition, random assignment identifies the ITT; under the second definition, if noncompliance is present, that is, if the actual use of some merchants differs from their assignment, the logic of instrumental variables (IV) and the local average treatment effect (LATE) in Chapter 20 is required. The two definitions cannot be collapsed into one estimand just because both use a single binary variable.

Beyond the eight design objects, the level of analysis must also be stated. Estimates for the same technology at the firm level and at the regional level answer two different questions. The firm level compares adopters with non-adopters in the same industry: the productivity and employment of adopting firms may rise, while the productivity and employment of non-adopting firms in the same industry may fall as they become less competitive, so a firm-level effect may contain share taken from competitors (business stealing), and the aggregate conclusion at the industry or regional level can differ sharply from the firm-level one (see Dixon, Hong and Wu 2021, p. 5589). A regional estimate answers another question: how hard a local labor market as a whole is hit, including both direct effects and indirect effects that come from lower local demand (see Acemoglu and Restrepo 2020, p. 2191). For Aurora, if a merchant-level sales gain comes from orders diverted from other merchants in the same category, total platform volume need not rise. Neither the firm level nor the market level is superior to the other; what matters is that the estimand lines up with the decision maker's question. How the difference between the firm-level effect $\tau^{\mathrm{firm}}$ and the market-level effect $\tau^{\mathrm{mkt}}$ is expressed under partial interference is left to Chapter 28.

### 2.2 Total Effect and Direct Effect

Let $D_i$ denote early access, $M_i(d)$ engagement under treatment status $d$, $Y_i(d,m)$ the outcome when access and engagement are both set, and $Y_i(d)=Y_i(d,M_i(d))$ the outcome when only access is set and engagement responds naturally. The platform's original question corresponds to the total effect:

$$\tau^{\mathrm{total}} = \mathbb{E}\big[Y_i(1,M_i(1)) - Y_i(0,M_i(0))\big].$$

The total effect lets the tool work through engagement. If engagement is held at a single level, the question becomes the controlled direct effect:

$$\tau^{\mathrm{direct}}(m) = \mathbb{E}\big[Y_i(1,m) - Y_i(0,m)\big].$$

The total effect and the controlled direct effect can both be meaningful scientific questions, but they are not the same question. Aurora's structural direct effect is $0.080$, the tool raises engagement by $0.50$ on average, and the marginal effect of engagement on sales is $0.12$, so the total effect is $0.08 + 0.50\times0.12 = 0.140$. Controlling for the mediator is not "estimating the total effect more precisely"; it is an attempt to cut one of the channels through which the effect operates.

::: {.intuition}
First ask through which channels the policy will work, then decide whether to control for the channel variables. If the platform cares about the total consequences of a full rollout, the engagement change induced by treatment is part of the effect, not noise to be scrubbed out.
:::

### 2.3 A Six-Step Blueprint: From the Target Parameter to Robustness

Once the eight design objects are fixed, a study can be written as a six-step blueprint, whose order is to fix the target parameter first and only then to take up identification and estimation (see Baker et al. 2026).

Step one is the target parameter: the quantity the decision maker wants to know, written in potential outcomes, for example "how much next-period log sales change on average if the tool is opened to all eligible merchants," that is, $\tau^{\mathrm{total}}$. Step two is the identifying variation: which part of the variation in treatment in the data is used to answer the question; Aurora uses random early opening within regions; other studies use the variation in treatment that an instrument creates (Section 4.7 of Chapter 20 discusses where instruments come from). Step three is the identifying assumptions: under what conditions the comparison delivered by this variation equals the target parameter, for example A1 and A2 of Section 3.1. Step four is the estimand: when the identifying assumptions hold, which function of the observable distribution the target parameter equals, for example the stratum-weighted difference in means of Theorem 1. Step five is the estimator: the rule mapping a sample to a number, for example the treated-control mean difference. Step six is robustness: which departures from the assumptions would change the conclusion, and by how much.

The familiar three-way split of estimand, estimator, and estimate sits inside steps four and five: the estimate is the number the estimator hands over on this sample, for example $0.149$. The three words must be kept apart. Swapping a regression specification may only swap the estimator, or it may quietly swap the estimand. The first discipline of research design is to ask, each time the specification changes: is the new specification still aiming at the same target parameter? The $-0.099$ of Section 1 is exactly what walking the six steps backwards produces: first an estimator that "controls more thoroughly" is picked, then one goes back to explain what this estimator estimates, and by then the target parameter has been swapped from the total effect to a conditional comparison no one asked about.

### 2.4 The Hypothetical Randomized Experiment and the Assignment Mechanism

The central product of the conceptual stage is a hypothetical randomized experiment with its assignment mechanism written out. Write the sample's assignment vector as $\mathbf{D} = (D_1, \ldots, D_N)'$, with value $\mathbf{d}$; $\mathbf{X}$ is the sample's covariate matrix, and $\mathbf{Y}(0)$ and $\mathbf{Y}(1)$ are the vectors of potential outcomes under the two treatments. The assignment mechanism is the probability with which each assignment occurs given these quantities:

$$\Pr\big(\mathbf{D} = \mathbf{d} \mid \mathbf{X}, \mathbf{Y}(0), \mathbf{Y}(1)\big).$$

The assignment mechanism of a classical randomized experiment (excluding sequential experiments that adjust assignment according to observed outcomes) has two special properties: the assignment probabilities do not depend on the potential outcomes and depend at most on the covariates used for stratification; and every unit's probability of receiving treatment lies strictly between 0 and 1 (see Rubin 2005, p. 325). Aurora's experimental assignment mechanism can be written out in full: within each region half of the merchants (rounded up when their number is odd) receive access, every assignment vector that satisfies this condition occurs with equal probability, and all other assignment vectors have probability zero; the assignment probabilities depend only on the merchant's region and not on $\mathbf{Y}(0)$ or $\mathbf{Y}(1)$, and each merchant's probability of receiving access is about one half. In an observational study the assignment mechanism is unknown; the task is to imagine a randomized experiment that could have produced these data and then to ask who made the assignment decisions, which variables they could see when deciding, and whether the different decision makers used the same rule (see Rubin 2008, pp. 815-817).

The experimental version of Aurora gives clean answers to the four questions of the conceptual stage (who is assigned, when, with what probability, and for which target population): the platform assigns in period 1, the unit is the merchant, about half of the merchants in each region receive early access with probabilities set by the randomization code, and the target population is the eligible merchants in the pilot. If account managers picked the merchants instead, the same four questions would become assumptions that need arguing: which variables the account managers looked at when picking, whether all of these variables are recorded, and whether merchants alike in these variables have a probability of being picked strictly between 0 and 1. The observational arm of Section 6 is exactly such a hypothetical experiment: the account managers look only at five pre-treatment variables, and the probability of being picked varies with these five variables. How a mechanism by which units enter treatment over time can be compatible with parallel trends is the same question in a DiD design, discussed in Chapter 21.

To summarize this section: a study first passes through the conceptual stage, whose product is a hypothetical randomized experiment with its assignment mechanism written out; an empirical question must first fix the unit, treatment, version, timing, exposure, outcome, population, and assignment, and state the level of analysis; total and direct effects are different targets; and the six-step blueprint puts the target parameter before the estimator, while estimand, estimator, and estimate are not interchangeable.

## 3 Identification: Where Does the Counterfactual Actually Come From

### 3.1 The Assignment Mechanism Is the Engine of the Design

Causal identification does not begin with an outcome regression; it begins with how the treatment was assigned. Let $D_i$ be "assigned early access," $B_i \in \{1, \ldots, N_{\mathrm{B}}\}$ the stratum the unit belongs to (a stratified-block indicator), $N_{\mathrm{B}}$ the number of strata, and $\pi_j \equiv \Pr(D_i = 1 \mid B_i = j)$ the treatment probability in stratum $j$. Identification in a stratified randomized experiment rests on two assumptions; the second, the stable unit treatment value assumption (SUTVA), is explained in Section 2.3 of Chapter 17.

::: {.assumption}
**A1 (design-based exchangeability)** Within the actual randomization level and strata, assignment is independent of all potential outcomes:

$$\{Y_i(1),Y_i(0)\}\perp D_i\mid B_i.$$

Moreover, every stratum contains both treated and control units: $0 < \pi_j < 1$, $j = 1, \ldots, N_{\mathrm{B}}$. The analysis must preserve the level, probabilities, and cluster structure used in the randomization.
:::

::: {.assumption}
**A2 (SUTVA)** Each unit's observed outcome depends only on its own assignment, and the treatment has only one version: $Y_i = D_i Y_i(1) + (1 - D_i) Y_i(0)$.
:::

::: {.theorem}
**Theorem 1 (identification of the ITT under stratified randomization)** Under A1 and A2:

(i) the within-stratum differences in means, weighted by the strata's population shares, equal the ITT:

$$\begin{aligned}
\text{ITT} &\equiv \mathbb{E}\big[Y_i(1) - Y_i(0)\big] \\
&= \sum_{j=1}^{N_{\mathrm{B}}} \Pr(B_i = j)\,\Big(\mathbb{E}[Y_i \mid D_i = 1, B_i = j] \\
&\qquad - \mathbb{E}[Y_i \mid D_i = 0, B_i = j]\Big);
\end{aligned}$$

(ii) if the strata have the same treatment probability, that is, $\pi_j = \pi$ for all $j$, then the unstratified difference in means also equals the ITT: $\text{ITT} = \mathbb{E}[Y_i \mid D_i = 1] - \mathbb{E}[Y_i \mid D_i = 0]$.
:::

The proof sketch has two steps. (i): by A2, $\mathbb{E}[Y_i \mid D_i = 1, B_i = j] = \mathbb{E}[Y_i(1) \mid D_i = 1, B_i = j]$; by A1, the latter equals $\mathbb{E}[Y_i(1) \mid B_i = j]$, and likewise the control group gives $\mathbb{E}[Y_i(0) \mid B_i = j]$; $0 < \pi_j < 1$ guarantees that both conditional expectations are defined. The difference in means within each stratum is therefore that stratum's average effect, and summing with weights $\Pr(B_i = j)$ gives $\mathbb{E}[Y_i(1) - Y_i(0)]$ by iterated expectations. (ii): when $\pi_j$ does not vary with $j$, $D_i$ is independent of $B_i$, so $\Pr(B_i = j \mid D_i = d) = \Pr(B_i = j)$; the unstratified group mean $\mathbb{E}[Y_i \mid D_i = d] = \sum_j \Pr(B_i = j \mid D_i = d)\,\mathbb{E}[Y_i \mid D_i = d, B_i = j]$ therefore uses the same weights as (i), and the two expressions coincide. Theorem 1 is derived in this chapter; it is the stratified version of identification by randomization in Section 3.3 of Chapter 17.

In words: a stratified randomized experiment identifies the ITT through the assignment protocol, not through an outcome model. When the strata have different probabilities, the unstratified difference in means ends up comparing the treated units of high-probability strata with the control units of low-probability strata, and the differences in outcomes between strata leak into the estimate; the right approach is to compare within strata and then weight by the strata's shares, or to weight by the inverse of the known probabilities. Aurora puts about half of the merchants in each region into the treatment group, so $\pi_j$ is almost the same everywhere, and the difference in means of Section 6.2 and the stratified comparison of (i) therefore target the same ITT. How stratification, pairing, and rerandomization each affect precision and inference is developed in Chapter 27.

Aurora opens access early at random within regions, so a region-stratified comparison is supported by the experimental design. Adding baseline quality can improve precision, but identification does not depend on getting a sales regression right. If account managers instead picked "the most promising merchants" for early access, the assignment mechanism would be different, and adjustment for observed confounders, IV, regression discontinuity design (RDD, Chapter 23), DiD, or some other design would be needed to supply the missing counterfactual.

A1 constrains treatment assignment; it does not require the outcome to be linear. A1 is backed by the implementation protocol and can be checked against balance and an assignment audit to see whether execution drifted, but it cannot be proven from the goodness of fit of an outcome regression alone.

### 3.2 Lord's Paradox: One Dataset, Two Answers

The assignment mechanism decides which comparison is causal, and a classic paradox pushes this point to the extreme. Aurora has two tiers of merchants, Gold (with a dedicated account manager) and Standard, and the tiers were set well before the study began; in month 2, the platform changes the fee for all merchants. Let $Y_i^{\mathrm{pre}}$ be sales in month 1, $Y_i$ sales in month 2, and $\Delta Y_i = Y_i - Y_i^{\mathrm{pre}}$; in this section's example, $D_i = 1$ marks a Gold merchant. Two analysts receive the same data. The first compares the change in sales between the two tiers (the gain score):

$$\mathbb{E}[\Delta Y_i \mid D_i = 1] - \mathbb{E}[\Delta Y_i \mid D_i = 0].$$

The second compares, between the two tiers, the month-2 sales of merchants that had the same month-1 sales (covariance adjustment):

$$\mathbb{E}[Y_i \mid D_i = 1, Y_i^{\mathrm{pre}} = s] - \mathbb{E}[Y_i \mid D_i = 0, Y_i^{\mathrm{pre}} = s].$$

Here $s$ is the month-1 sales level shared by the merchants of the two tiers being compared. In the simulation of Section 6.6, the average sales of the two tiers barely move between the two months. The first analysis gives USD −17.38, indistinguishable from zero; the second gives USD 3,058.80, with a t value of 10.88.

Neither number is miscomputed; the two analyses answer two questions. The first analysis asks whether the gap between Gold and Standard has changed; the second asks whether, among merchants with the same month-1 sales, the Gold merchants sell more in month 2. The answer to the second question is positive, but not because the Gold tier did anything in month 2. Each merchant's sales are a stable level plus monthly noise. Take a month-1 sales level between the two tier means. At that level, the Gold merchants most likely had an unusually low month by chance and in month 2 regress toward the higher Gold tier mean; the Standard merchants with the same sales most likely had an unusually high month by chance and in month 2 regress toward the lower Standard tier mean. Let $\mu_{\mathrm{G}}$ and $\mu_{\mathrm{S}}$ be the means of the stable levels in the two tiers, and $r$ the ratio, within a tier, of the variance of the stable level to the variance of single-month sales (the reliability ratio of Section 2.3 of Chapter 19); when the stable level and the monthly noise are both normally distributed, within a tier $\mathbb{E}[Y_i \mid Y_i^{\mathrm{pre}}] = \mu + r\,(Y_i^{\mathrm{pre}} - \mu)$ (with $\mu$ the mean of the merchant's own tier), so the target of the second analysis is $(1 - r)(\mu_{\mathrm{G}} - \mu_{\mathrm{S}})$, which has nothing to do with the fee.

Which comparison is causal depends on the hypothetical assignment mechanism. If the Gold tier was assigned to whole types of merchants, and without the fee change the gap between the two tiers would have stayed the same, then whether the fee change treated the two tiers differently is answered by the first analysis. If the Gold tier was assigned at random after month 1 among merchants with the same month-1 sales, then only merchants with the same month-1 sales are comparable, and only then does the second analysis give the causal effect of the Gold tier. The data themselves do not tell the researcher which assignment mechanism is true: the same data correspond to two different causal conclusions under the two assignment mechanisms. This phenomenon is commonly called Lord's paradox; the original statement is in Lord (1967) and the causal reading in Holland and Rubin (1983), and both papers are listed in the further reading of Section 8. Lord's paradox also shows that "controlling for the pre-treatment outcome" is not always the safer choice: whether to control for a variable depends on how the assignment mechanism uses that variable.

### 3.3 Confounder, Mediator, and Collider

Potential outcomes are good at fixing the intervention and the estimand; DAGs are good at displaying the conditional-independence structure among variables, and the two languages are not in competition. For Aurora, you can draw $D\rightarrow M\rightarrow Y$, $D\rightarrow Y$, $U\rightarrow M$, and $U\rightarrow Y$, where $U$ is the unobserved latent service capability. This graph reminds us at once that $M$ comes after treatment and is a common effect of $D$ and $U$.

![Aurora's assignment graph. Early access affects sales directly and also through post-treatment engagement; latent service capability affects both engagement and sales. Controlling for engagement cuts the mediating path and opens a conditional association between early access and latent capability.](assets/fig/fig_18_assignment_dag.svg)

A DAG cannot substitute for economic content. The arrows come from claims about platform institutions, user behavior, and temporal order; they are not facts learned automatically from a correlation matrix. Different plausible DAGs may imply different adjustment sets (sets of variables to control for), and the honest practice is to show the key alternative graphs and state which arrows the conclusion is sensitive to.

A baseline confounder jointly affects $D$ and $Y$ before treatment, and controlling for it appropriately can restore conditional exchangeability (the CIA of Chapter 17). A mediator sits on the path from $D$ to $Y$, and controlling for a mediator takes away part of the total effect. A collider is a variable into which two arrows point, and conditioning on it creates an association between its causes. A path is a chain of arrows that links two variables, whichever way the arrows point. A path without a collider is open, that is, it transmits an association between its two ends, and conditioning on a variable in its middle closes the path; a path with a collider is closed, and conditioning on the collider can open the path.

In Aurora, engagement is affected by both $D$ and latent service capability $U$, so on the path $D\rightarrow M\leftarrow U\rightarrow Y$ it is a collider. Randomization originally guarantees that $D$ and $U$ are unrelated; conditional on $M$, treated merchants with the same engagement tend to require a lower $U$, so $D$ and $U$ become negatively correlated in the conditioned sample. The result is that the treatment coefficient not only loses the mediated effect but also absorbs collider bias, and it flips from positive to $-0.099$.

Stating this consequence as a theorem requires a randomization assumption slightly stronger than A1. Write the observed engagement as $M_i = M_i(D_i)$ and the observed outcome as $Y_i = Y_i(D_i, M_i(D_i))$.

::: {.assumption}
**A1' (exchangeability with respect to the mediator)** Assignment is independent of all potential values of the mediator and all potential values of the outcome: $D_i \perp \{M_i(0), M_i(1), Y_i(d, m) : d \in \{0, 1\}, m\}$. Complete random assignment satisfies A1'; under stratified randomization, conditioning on $B_i$ is added to A1'.
:::

::: {.theorem}
**Theorem 2 (bad-control principle)** Under A1' and A2, for any mediator value $m$ that both the treated and the control group can take (when $M_i$ is continuous, this means that the conditional densities of $M_i$ in both groups are positive at $m$),

$$\begin{aligned}
&\mathbb{E}[Y_i \mid D_i = 1, M_i = m] - \mathbb{E}[Y_i \mid D_i = 0, M_i = m] \\
&\quad = \mathbb{E}\big[Y_i(1, m) - Y_i(0, m) \mid M_i(1) = m\big] \\
&\qquad + \Big(\mathbb{E}\big[Y_i(0, m) \mid M_i(1) = m\big] \\
&\qquad\quad - \mathbb{E}\big[Y_i(0, m) \mid M_i(0) = m\big]\Big).
\end{aligned}$$

The first term on the right is the controlled direct effect for the units with $M_i(1) = m$, and the second term is selection bias. (i) If the treatment does not affect the variable, that is, $M_i(1) = M_i(0)$ for all units, the second term is zero and the variable behaves like a pre-treatment covariate. (ii) If the treatment changes the variable, the left side holds $m$ fixed and excludes the part of the effect that runs through $M_i$, so it generally does not equal $\tau^{\mathrm{total}}$; the second term is generally not zero either, so the left side generally does not equal the controlled direct effect.
:::

The proof sketch has three steps. Step one (A2): when $D_i = 1$, $M_i = M_i(1)$ and $Y_i = Y_i(1, M_i(1))$, so $\mathbb{E}[Y_i \mid D_i = 1, M_i = m] = \mathbb{E}[Y_i(1, m) \mid D_i = 1, M_i(1) = m]$. Step two (A1'): $D_i$ is independent of $(Y_i(1, m), M_i(1))$, so the $D_i = 1$ in the conditioning can be dropped, which gives $\mathbb{E}[Y_i(1, m) \mid M_i(1) = m]$; likewise the control group gives $\mathbb{E}[Y_i(0, m) \mid M_i(0) = m]$. Step three: subtract the two expressions, then add and subtract $\mathbb{E}[Y_i(0, m) \mid M_i(1) = m]$, and the decomposition follows. When $M_i(1) = M_i(0)$, the two conditioning events are the same and the second term is zero, which is (i); when the treatment changes the mediator, $\{M_i(1) = m\}$ and $\{M_i(0) = m\}$ are two different groups of units, and the mean of $Y_i(0, m)$ generally differs between the two groups, which is (ii). The decomposition is derived in this chapter.

In words: randomization guarantees that assignment is unrelated to everything that precedes treatment; it does not guarantee that the two groups remain comparable once we condition on a post-treatment variable. Conditional on $M_i = m$, the treated group consists of the merchants with $M_i(1) = m$ and the control group of the merchants with $M_i(0) = m$, so the comparison is already between two different groups of merchants. In Aurora, engagement is pushed up jointly by early access and latent service capability; at the same engagement, treated merchants have lower service capability, and merchants with low service capability sell less anyway, so the second term is negative. Together with the mediated path lost by controlling for engagement, the treatment coefficient of Section 6.2 therefore falls 0.239 below the total effect. Conditioning on the observed value of a post-treatment variable turns an ignorable assignment mechanism (one that satisfies the CIA of Section 3.4 of Chapter 17) into a nonignorable one; in a more extreme example, the treatment has no effect at all on the main outcome, yet a covariance analysis conditional on a post-treatment variable concludes that the treatment is harmful (see Rubin 2005, pp. 328-329). One use of conditioning on a post-treatment variable is supported by an explicitly stated assumption: Section 3.10 of Chapter 28 lets short-run outcomes stand in for a long-run outcome that has not been observed yet, on the basis of surrogacy, that is, given the short-run outcomes and the pre-treatment covariates, the mean of the long-run outcome does not depend on the treatment.

### 3.4 Pre-treatment Does Not Mean It Should Be Controlled

"Control only for pre-treatment variables" is a necessary safety screen, but not a sufficient rule. A pre-treatment collider should still not be controlled for: if one unobserved factor affects both the treatment and the collider, and another affects both the collider and the outcome, conditioning on the collider links the two factors and biases a comparison that was unbiased without the control. A pre-treatment variable that strongly predicts the treatment but is unrelated to the outcome absorbs variation in the treatment and inflates the standard error of the treatment coefficient; when the identifying assumption holds, what such a variable costs is precision, not identification. In an IV design, the instrument cannot also enter the outcome regression as a control: otherwise the instrument is no longer excluded, the exogenous variation used for identification is absorbed, and the IV estimand is no longer identified. The choice of controls should be justified by the assignment and the causal structure, not by stepwise regression, significance, or "throw in everything you can find." Lord's paradox in Section 3.2 is the other side of the same rule: whether to condition on a pre-treatment outcome is also decided by the assignment mechanism.

### 3.5 Mechanism Evidence Does Not Mean Mechanism Identification

If the treatment raises engagement and engagement is positively correlated with sales, this is consistent with an engagement channel, but it does not identify the mediated effect. Formal mediation must handle mediator-outcome confounding (a factor affects both the mediator and the outcome), post-treatment confounding (the treatment itself changes such a factor), and a well-defined mediator intervention (what it means to set the mediator to a given value). A mechanism prediction being supported by the data says only that the model has not yet been rejected by that prediction; support for a mechanism prediction does not mean that the mechanism has been uniquely identified against alternative explanations.

### 3.6 Timing, Anticipation, and Treatment Versions

Platform policies often change behavior after the announcement but before the formal launch. If merchants prepare in advance, $Y_i(0)$ is already affected by future assignment in the so-called pre-period, and the no-anticipation assumption (Section 3.3 of Chapter 21) fails. Algorithms also keep iterating, and an "AI assistant" of the same name may correspond to different model versions in different weeks. The researcher should record versions, deployment times, and exposure logs, and make clear whether the estimand is the short-run effect of one version or the policy effect of a family of versions.

### 3.7 Conditions for a Good Shock

Observational studies often borrow an external shock (a policy change, a system outage, a regulatory threshold) to create variation in treatment. Whether a shock is good enough to approximate a randomized experiment can be checked against four conditions, one at a time (see Atanasov and Black 2021, pp. 1272-1273). The first is strength: after covariate balance and common support (the overlap of Section 3.5 of Chapter 17) are imposed, the shock still changes firms' behavior or incentives significantly. The second is exogeneity: the shock comes from outside the system under study, those hit by it can neither choose whether to be hit nor adjust their behavior in advance to respond to it, and there is no reason to think that the potential outcomes, or who is hit, depend on unobserved characteristics. The exogeneity condition in the paper also requires that the shock be expected to be permanent; the temporary outage in the example below does not meet that requirement, so the outage can speak only to the effect of a short interruption. The third is only-through: the shock affects the outcome only through the channel the researcher claims, and no other contemporaneous shock treats the treated and control groups differently; the exclusion restriction of an IV analysis is this condition. The fourth is pre-treatment balance: the way the shock divides units into treated and control groups looks close to random (as-if random), and the two groups have common support on the relevant covariates and outcomes, similar pre-treatment values, and parallel pre-treatment trends.

Take Aurora as an example. Suppose that in one week a data-center failure disables the recommendation tool for three days in some regions, and the researcher wants to use this outage to estimate the tool's effect on sales. The four conditions become four questions: whether a three-day outage is enough to change merchants' exposure to recommendations (strength); whether which regions failed was determined by the layout of data centers, which is unrelated to sales, and whether merchants could have known in advance (exogeneity); whether the outage also slowed payments or logistics (only-through); and whether the failed regions and the other regions had similar sales levels and trends before the outage (pre-treatment balance).

The first three conditions are often treated as the whole argument, yet the fourth is a precondition for exogeneity and only-through to be credible: when the two groups are already unbalanced before treatment, it is hard to believe that the shock fell at random from outside the system. Strength and pre-treatment balance can be checked with the treatment variable and pre-treatment data alone, without looking at the final outcomes, so they belong to the design stage; pre-treatment balance is checked in the same way as in the balance diagnostics of Section 4.6 of Chapter 17. What makes a good threshold in a regression discontinuity design is the version of the same conditions on the running variable (the variable whose cutoff decides who is treated), discussed in Chapter 23.

### 3.8 Attrition, Truncation, and "Who Is Still in the Sample"

Platform outcomes often become unobservable only after treatment. A merchant that exits has no sales, a user that uninstalls has no engagement, and an item that the algorithm declines to show has no click. If we define $R_i(d)$ as whether the outcome is recorded under treatment status $d$, and write $R_i = R_i(D_i)$, what we actually observe is $R_i(D_i)Y_i(D_i)$. Even if $D$ is random, a complete-case comparison compares only populations that the treatment itself has selected.

First distinguish three objects. A missing outcome is a unit still in the target population with $Y$ unrecorded; truncation by death is treatment changing whether the unit exists or has a well-defined outcome at all; a sample restriction is the researcher deleting the sample after the fact according to observed behavior. Inverse probability weighting (IPW, Section 4.4 of Chapter 17) or imputation (filling in the missing values) requires the corresponding missing-at-random condition and cannot automatically handle the case where $R$ depends on the unobserved $Y$. The definitions of the missing-data mechanisms are in Section 3.11, and the handling of covariates with missing values is in Section 4.10. The Lee bounds of Chapter 25 provide weaker conclusions under monotone selection. The recording rate is a quantity to check already at the design stage: comparing $\Pr(R_i = 1 \mid D_i = d)$ between the treated and control groups uses only "whether the outcome was recorded," not the values of the outcome; when the two groups' recording rates clearly differ, the problem with the complete-case comparison is exposed before the outcomes are opened.

### 3.9 Internal Validity, External Validity, and Policy Transport

An experiment's effect on the pilot population can be internally valid without representing a national rollout. Let $S_i=1$ denote entering the study sample, $X_i$ the effect modifiers determined before treatment (characteristics with which the treatment effect varies), $\tau(x) = \mathbb{E}[Y_i(1) - Y_i(0) \mid X_i = x]$ the conditional average effect, and $e_S(x) \equiv \Pr(S_i = 1 \mid X_i = x)$ the sampling score, that is, the propensity score for entering the sample, of the same family as the $e(X)$ of Chapter 17. The target population is the study sample together with all units outside it, and the estimand is $\tau^{\mathrm{tgt}} \equiv \mathbb{E}[Y_i(1) - Y_i(0)]$; the average effect within the study sample is $\tau^{\mathrm{smp}} \equiv \mathbb{E}[Y_i(1) - Y_i(0) \mid S_i = 1]$. Within the study sample, treatment is assigned by design, and the assignment probability $e(x) \equiv \Pr(D_i = 1 \mid X_i = x, S_i = 1)$ is known. Transporting the response of $S=1$ to the target population requires three assumptions (see Stuart et al. 2011, p. 374).

::: {.assumption}
**A3 (random assignment within the sample)** $D_i \perp \{Y_i(0), Y_i(1)\} \mid X_i, S_i = 1$, and $0 < e(x) < 1$.
:::

::: {.assumption}
**A4 (unconfounded sample selection)** Given $X_i$, entering the sample is independent of the potential outcomes: $S_i \perp \{Y_i(0), Y_i(1)\} \mid X_i$.
:::

::: {.assumption}
**A5 (overlap in sample selection)** For $X_i$ in the target population, every possible value $x$ satisfies $e_S(x) > 0$.
:::

::: {.theorem}
**Theorem 3 (transport formula)** Under A2 through A5,

$$\begin{aligned}
\tau^{\mathrm{tgt}} &= \mathbb{E}\big[\omega_S(X_i)\,\tau(X_i) \mid S_i = 1\big], \\
\omega_S(x) &= \frac{\Pr(S_i = 1)}{e_S(x)},
\end{aligned}$$

where $\tau(x) = \mathbb{E}[Y_i \mid D_i = 1, X_i = x, S_i = 1] - \mathbb{E}[Y_i \mid D_i = 0, X_i = x, S_i = 1]$ can be identified from the study sample alone. The equivalent weighting form is

$$\begin{aligned}
\tau^{\mathrm{tgt}} &= \mathbb{E}\Big[\frac{S_i D_i Y_i}{e_S(X_i)\,e(X_i)}\Big] \\
&\quad - \mathbb{E}\Big[\frac{S_i (1 - D_i)\, Y_i}{e_S(X_i)\,\{1 - e(X_i)\}}\Big].
\end{aligned}$$
:::

The proof sketch has three steps. Step one (A2 and A3): within the study sample, $\mathbb{E}[Y_i \mid D_i = 1, X_i = x, S_i = 1] = \mathbb{E}[Y_i(1) \mid X_i = x, S_i = 1]$, and likewise for the control group, so the conditional difference in means within the sample is $\mathbb{E}[Y_i(1) - Y_i(0) \mid X_i = x, S_i = 1]$. Step two (A4): entering the sample is conditionally independent of the potential outcomes, so this expression equals $\tau(x)$. Step three (A5): by Bayes' rule, the distribution of $X_i$ in the study sample equals the population distribution multiplied by $e_S(x)/\Pr(S_i = 1)$, and when $e_S(x) > 0$ this relation can be inverted, so for any function $g$, $\mathbb{E}[g(X_i)] = \mathbb{E}[g(X_i)\,\omega_S(X_i) \mid S_i = 1]$; take $g = \tau$, and by iterated expectations $\mathbb{E}[\tau(X_i)] = \tau^{\mathrm{tgt}}$. For the weighting form, take conditional expectations term by term: $\mathbb{E}[S_i D_i Y_i \mid X_i] = e_S(X_i)\,e(X_i)\,\mathbb{E}[Y_i(1) \mid X_i]$, and dividing by $e_S(X_i)\,e(X_i)$ and taking expectations gives $\mathbb{E}[Y_i(1)]$; the control term likewise gives $\mathbb{E}[Y_i(0)]$, and the derivation of this step for the control term is in Stuart et al. (2011, p. 376). A3 through A5 are adapted from three assumptions of one paper, and A5 keeps only the lower bound of the original condition $0 < e_S(x) < 1$, because the target population here includes the study sample (see Stuart et al. 2011, p. 374); the form weighted by conditional effects and the treated term are derived in this chapter.

In words: $\tau^{\mathrm{smp}}$ is $\tau(x)$ weighted by the distribution of $X$ in the study sample, and $\tau^{\mathrm{tgt}}$ is $\tau(x)$ weighted by the distribution of $X$ in the target population; when $\tau(x)$ does not vary with $x$, or when the study sample and the target population have the same distribution of $X$, $\tau^{\mathrm{smp}}$ and $\tau^{\mathrm{tgt}}$ are necessarily equal, and otherwise they generally differ. The weight $\omega_S(x)$ magnifies the types that are rare in the sample; a type absent from the sample altogether ($e_S(x) = 0$) cannot be extrapolated to, and this is exactly the case A5 rules out; a very small $e_S(x)$ makes the weights blow up, which is the same problem as the extreme weights of IPW in Chapter 17. The observational arm of Section 6.4 offers a ready number: among the same 5,000 merchants, the average effect on those picked is USD 1,260.34, and the average effect on all of them is USD 1,143.47; the rule for individual effects is exactly the same for both groups, and the difference comes almost entirely from the different distributions of prior sales and growth in the two groups, with the random term in the individual effects, which is unrelated to the picking, contributing only a small remainder. Replace "picked" by "entering the study sample," and this is where the difference between $\tau^{\mathrm{smp}}$ and $\tau^{\mathrm{tgt}}$ comes from. A4 requires all effect modifiers to be observed and, like the CIA, it is untestable: if the merchants willing to join the pilot differ in unobserved operating ability, and operating ability changes the effect, no amount of refined weighting can make up for it, and the only option then is to put bounds on the unobserved heterogeneity.

Platform studies especially need to record the eligibility rule, invitation, consent, actual exposure, and analysis inclusion. The study sample is often active users, trackable devices, or firms willing to try AI, precisely the population least suited to unconditional extrapolation. A high-standard conclusion should be written as "valid for which units, which version, which horizon, and which rollout saturation (the share of units that are treated)," rather than merely stating in a limitations paragraph that external validity is limited.

### 3.10 Interaction Terms: Effect Modification and Interaction

For which merchants is a tool more useful? In the Aurora experiment of Section 6.8, a tool is given at random to half of the merchants, and its true effect first rises and then falls with time on the platform: merchants with 20 months on the platform sell USD 1,500 more per month, while merchants with 60 months sell USD 900 less. The usual regression adds the product of the treatment and months on the platform, and the coefficient on the product term is −31.02 (standard error 3.18), highly significant. The fitted line puts the effect at USD 1,897.68 at 0 months and at USD 36.72 at 60 months. The conclusion read from the line is that the newest merchants benefit most and that merchants with 60 months lose nothing, and both parts are wrong. Two questions come before the use of a product term: what role the moderator (the characteristic multiplied by the treatment) plays in the design, and what a linear product term assumes.

First distinguish two objects (see VanderWeele 2009). Effect modification means that the effect of the treatment varies with a pre-treatment characteristic that nobody has assigned. Interaction means that the joint effect of two interventions differs from the sum of their separate effects, and each of the two interventions needs its own counterfactual. Let $X_i$ be a scalar characteristic determined before treatment, and let $\tau(x)$ again be the conditional average effect of Section 3.9; effect modification says that $\tau(x)$ varies with $x$. To speak of interaction, one must imagine that the characteristic can be set as well: write $Y_i(d, x)$ for the outcome when treatment and characteristic are both set, $Y_i(d) = Y_i(d, X_i)$, and $\tau_i(x) \equiv Y_i(1, x) - Y_i(0, x)$ for the individual effect of the treatment when the characteristic is set to $x$. When $X_i$ takes only the values 0 and 1, the interaction is $\tau^{\mathrm{int}} \equiv \mathbb{E}[\tau_i(1) - \tau_i(0)]$.

::: {.theorem}
**Theorem 4 (effect modification and interaction)** Suppose that A2 holds and that treatment is randomly assigned within each value of $X_i$: $D_i \perp \{Y_i(0), Y_i(1)\} \mid X_i$, and for $X_i$ at each of its values $x$, $0 < \Pr(D_i = 1 \mid X_i = x) < 1$. (i) $\tau(x) = \mathbb{E}[Y_i \mid D_i = 1, X_i = x] - \mathbb{E}[Y_i \mid D_i = 0, X_i = x]$. (ii) When $X_i$ takes only the values 0 and 1,

$$\begin{aligned}
\tau(1) - \tau(0) &= \tau^{\mathrm{int}} \\
&\quad + \big(\mathbb{E}[\tau_i(1) \mid X_i = 1] - \mathbb{E}[\tau_i(1)]\big) \\
&\quad - \big(\mathbb{E}[\tau_i(0) \mid X_i = 0] - \mathbb{E}[\tau_i(0)]\big).
\end{aligned}$$

If $X_i$ is independent of $\{\tau_i(0), \tau_i(1)\}$, for example because $X_i$ is itself randomly assigned, both brackets are zero.
:::

The proof sketch has two steps. (i) is the first step of Theorem 1 with the stratum $B_i$ replaced by the value of $X_i$. (ii): because $Y_i(d) = Y_i(d, X_i)$, $\tau(x) = \mathbb{E}[Y_i(1, x) - Y_i(0, x) \mid X_i = x] = \mathbb{E}[\tau_i(x) \mid X_i = x]$; write this once for $x = 1$ and once for $x = 0$, subtract, and then add and subtract $\mathbb{E}[\tau_i(1)]$ and $\mathbb{E}[\tau_i(0)]$, and the decomposition follows. The decomposition is derived in this chapter.

In words: randomizing the treatment identifies the effect for each type of merchant, and therefore also the difference between the effects for two types of merchants; whether turning a merchant from one type into the other would change the effect of the tool is another question, and identification has to be argued separately for $X_i$. Merchants with a long time on the platform may have smaller effects because they are larger, sell other categories, or have more experienced owners, and time on the platform itself need not do anything. To decide who gets the tool, knowing $\tau(x)$ is enough; to judge whether changing $X_i$ would change the effect of the tool, what is needed is $\tau^{\mathrm{int}}$. The moderator must also be measured before treatment. If merchants are grouped by engagement after launch, the treated-control difference within each group is the left side of Theorem 2, which contains selection bias.

Now the product term. The common linear interaction model is

$$Y_i = \beta_0 + \beta_1 D_i + \beta_2 X_i + \beta_3 D_iX_i + \varepsilon_i,$$

where $X_i$ may be continuous. Under this model, the effect of the treatment at $x$ is $\beta_1 + \beta_3 x$, commonly called the marginal effect. Three rules for reading the model can all be derived directly (see Brambor, Clark and Golder 2006). First, $\beta_1$ is the effect at $x = 0$, not the average effect; when the sample has no units with $X_i$ near zero, $\beta_1$ is only an extrapolation. Second, centering changes only the meaning of the coefficient on $D_i$. Replace $X_i$ by $X_i - c$, and the same model reads

$$\begin{aligned}
Y_i &= (\beta_0 + \beta_2 c) + (\beta_1 + \beta_3 c)\,D_i \\
&\quad + \beta_2 (X_i - c) + \beta_3 D_i (X_i - c) + \varepsilon_i,
\end{aligned}$$

so the coefficient on $D_i$ becomes the effect at $x = c$, $\beta_3$ does not change, and the effect at $x$, $(\beta_1 + \beta_3 c) + \beta_3 (x - c)$, still equals $\beta_1 + \beta_3 x$. The two sets of regressors span the same space, so the fitted values, the residuals, and the standard error of the effect at every $x$ do not change either; centering therefore adds no information and does not cure collinearity. Third, the separate terms $D_i$ and $X_i$ must both stay in the model. If $X_i$ is left out, the fitted line of the control group is forced to be flat, while the slope of the treated group is unrestricted and remains $\beta_2 + \beta_3$; the coefficient on the product term then converges to $\beta_2 + \beta_3$ and counts the relation between $X_i$ itself and the outcome as effect modification: in Section 6.8, leaving out months on the platform turns the coefficient on the product term from −31.02 into 29.24. If $D_i$ is left out, the effect at $x = 0$ is forced to be zero.

::: {.theorem}
**Theorem 5 (what the linear interaction model estimates)** Under the assumptions of Theorem 4, write $\mu_d(x) = \mathbb{E}[Y_i(d) \mid X_i = x]$, so that $\tau(x) = \mu_1(x) - \mu_0(x)$; suppose that the variance of $X_i$ is positive in both groups and that the second moments involved are finite. The OLS coefficients of the linear interaction model converge to limits, still written $\beta_0, \ldots, \beta_3$, with

$$\begin{aligned}
\beta_3 &= b_1 - b_0, \\
b_d &= \frac{\mathrm{Cov}(X_i, \mu_d(X_i) \mid D_i = d)}{\mathrm{Var}(X_i \mid D_i = d)}.
\end{aligned}$$

(i) If the assignment probability does not vary with $X_i$, then $\beta_1 + \beta_3 x$ is the linear approximation to $\tau(x)$ with the smallest mean squared error under the distribution of $X_i$, $\beta_3 = \mathrm{Cov}(X_i, \tau(X_i))/\mathrm{Var}(X_i)$, and $\beta_1 + \beta_3\,\mathbb{E}[X_i] = \mathbb{E}[\tau(X_i)]$. (ii) If the distribution of $X_i$ differs between the two groups and $\mu_0(x)$ is not linear, then even when $\tau(x)$ is constant, $\beta_3$ is generally not zero.
:::

The proof sketch has three steps. Step one: the model contains $D_i$ and $D_iX_i$, so each group has its own intercept and slope, and OLS is the same as regressing $Y_i$ on $X_i$ separately in the two groups; in group $d$, $\mathbb{E}[Y_i \mid D_i = d, X_i] = \mu_d(X_i)$ (the assumptions of Theorem 4), so the slope converges to $b_d$. Step two: when the assignment probability does not vary with $X_i$, the two groups have the same distribution of $X_i$, and the two lines are the linear projections of $\mu_1$ and $\mu_0$ under one distribution; the difference of the two projections is the linear projection of $\mu_1 - \mu_0 = \tau$, and a linear projection is the linear approximation with the smallest mean squared error and equals the mean at $\mathbb{E}[X_i]$, which gives (i). Step three: when $\tau(x)$ is constant, $b_1$ and $b_0$ are the slopes of one curve, $\mu_0$, under two distributions. For example, let $\mu_0(x) = x^2$, and let $X_i$ follow $\mathcal{N}(0, 1)$ in the treated group and $\mathcal{N}(1, 1)$ in the control group; when a distribution is symmetric about its mean, $\mathrm{Cov}(X_i, X_i^2)$ equals twice the mean times the variance, so the slopes of the two groups are 0 and 2 and $\beta_3 = -2$, which gives (ii). The theorem is derived in this chapter.

In words: randomization lets the line capture the average effect and the overall trend of the effect; it does not guarantee the effect at any particular $x$, and when the effect first rises and then falls, the line can be wrong at both ends. When the assignment probability varies with $X_i$ (as in most observational data), the product term also counts the curvature of $\mu_0$ as effect modification, so $X_i$ itself has to enter the model in a sufficiently flexible form first. The linear interaction model has one more implicit premise, common support: to estimate the effect at $x$, both groups must have units near $x$. Where a stretch has no treated units, the line still delivers a number and a confidence band, and the number and the band are only an extrapolation. Linearity and common support can both be checked (see Hainmueller, Mummolo and Xu 2019), and Section 4.9 shows how.

Whether there is an interaction also depends on the scale. Suppose that without a tool two types of merchants have conversion rates of 4% and 20%, and with the tool 6% and 26%. In percentage points, the effect is larger for the second type (6 against 2); as a ratio, the effect is larger for the first type (1.5 times against 1.3 times). The interaction is positive on the additive scale and negative on the multiplicative scale. In general, if both types have the same ratio $r \neq 1$, the difference between their effects in percentage points is $(r - 1)$ times the difference between their baselines; when the treatment works and the baselines differ, the interaction cannot be absent on both scales at once. A report of effect modification must therefore state the scale, and the decision problem selects it: USD when total sales matter, logs when growth rates matter. In probit and logit models, the coefficient on the product term acts only on the index; the interaction in probabilities is the cross-partial effect, whose sign can be opposite to the sign of the coefficient; see Section 3.3 of Chapter 14 (Ai and Norton 2003).

When there are many candidate moderators, testing the product terms one by one is multiple testing (Section 3.4 of Chapter 27). The moderators and the scale therefore go into the plan of Section 4.7, and differences found outside the plan count only as hypotheses (Section 4.5). If the goal from the start is to search many characteristics for differences in the effect, the methods of Sections 3.4 and 3.5 of Chapter 26 are the right ones, because they discipline the search with sample splitting and calibration tests.

### 3.11 Missing Data: Whose Values Are Not Recorded

The missing values of Section 3.8 are missing outcomes, and the treatment causes them. Covariates go missing too. In the Aurora data of Section 6.9, account managers use operating capability to pick merchants for the hands-on onboarding for the recommendation tool (Section 6.4); the capability score comes from a questionnaire, and only about six in ten merchants answer it. When the score is left out of the regression, the estimated effect of the onboarding on next-month sales converges in large samples to 2.60 thousand USD, while the truth is 1.00 thousand USD. When only the merchants that answered are used, whether the answer is right depends on who did not answer; when the merchants that did not answer are filled in, whether the answer is right depends on how they are filled in.

Suppose that the outcome $Y_i$ and the treatment $D_i$ are recorded for every merchant, while the covariate $X_i$ has missing values. This subsection applies the $R_i$ of Section 3.8 to all variables of the analysis: $R_i = 1$ when every variable the analysis needs is recorded, and such a unit is called a complete case. Missing-data mechanisms fall into three classes according to what $R_i$ is related to (see Rubin 1976). Missing completely at random (MCAR) means that $R_i$ is independent of $(Y_i, D_i, X_i)$. Missing at random (MAR) means that, given the recorded variables, $R_i$ is independent of the values that were not recorded, which here is $R_i \perp X_i \mid (Y_i, D_i)$; the probability of answering may vary with $Y_i$ and $D_i$. Everything else is missing not at random (MNAR): among merchants with the same sales and the same onboarding status, whether a merchant answers is still related to its score.

::: {.assumption}
**A6 (missing at random with positive recording probability)** $R_i \perp X_i \mid (Y_i, D_i)$, and for $(Y_i, D_i)$ at every possible value $(y, d)$, the recording probability satisfies $e_R(y, d) \equiv \Pr(R_i = 1 \mid Y_i = y, D_i = d) > 0$.
:::

MCAR has a testable side: $Y_i$ and $D_i$ should have the same distribution among merchants that answered and merchants that did not. MAR cannot be tested, because the $X_i$ of the merchants that did not answer are not recorded, and any dataset is compatible with the statement "given $(Y_i, D_i)$, $X_i$ has the same distribution among merchants that did not answer as among those that did." Like the CIA, A6 therefore has to be argued: what determines whether a merchant answers, and are all of these factors recorded?

::: {.theorem}
**Theorem 6 (complete-case regression)** Suppose that $\mathbb{E}[Y_i \mid D_i, X_i] = \beta_0 + \beta_1D_i + \beta_2X_i$, with error $\varepsilon_i = Y_i - \beta_0 - \beta_1D_i - \beta_2X_i$; write $W_i = (1, D_i, X_i)'$ and $\beta = (\beta_0, \beta_1, \beta_2)'$, and suppose that $\mathbb{E}[R_iW_iW_i']$ is invertible. OLS on the units with $R_i = 1$ converges to

$$\beta + \big(\mathbb{E}[R_iW_iW_i']\big)^{-1}\,\mathbb{E}[R_iW_i\varepsilon_i].$$

(i) If missingness depends only on the regressors, that is, $R_i \perp Y_i \mid (D_i, X_i)$, the second term is zero and the complete-case regression is consistent; what $R_i$ depends on may be the very values of $X_i$ that were not recorded. (ii) If $R_i$ still depends on $Y_i$ given the regressors, the second term is generally not zero; whether $Y_i$ itself has missing values does not matter.
:::

The proof sketch has two steps. Step one: the normal equations on the complete cases converge to $\mathbb{E}[R_iW_iW_i']\,b = \mathbb{E}[R_iW_iY_i]$, and substituting $Y_i = W_i'\beta + \varepsilon_i$ gives the limit. Step two: under the condition of (i), $\mathbb{E}[R_i\varepsilon_i \mid D_i, X_i] = \Pr(R_i = 1 \mid D_i, X_i)\,\mathbb{E}[\varepsilon_i \mid D_i, X_i] = 0$, and taking expectations over $(D_i, X_i)$ makes the second term zero; under the condition of (ii), $\mathbb{E}[R_i\varepsilon_i \mid D_i, X_i]$ is the conditional covariance of $R_i$ and $Y_i$, which is generally not zero. The derivation uses only $R_i$, so it does not matter which variable is missing. The theorem is derived in this chapter.

In words: whether the complete cases can be used is a question about whether missingness is still related to the outcome once the regressors are given, not about whether values are missing at random. When answering depends only on the score, MAR fails and yet the complete cases are consistent; when answering depends only on sales, MAR holds and yet the complete cases are biased. The second bias arises as follows. Merchants with high sales are more willing to answer, so merchants that took part and have high scores mostly answer, while merchants that did not take part and have low scores answer mainly when their error is high; the errors of the merchants that answered are therefore negatively correlated with $D_i$ and $X_i$, and in the design of Section 6.9 both coefficients are biased toward zero. Attrition in panel data follows the same logic; see Section 3.9 of Chapter 12. Part (i) also requires the conditional mean to be correctly specified. When the effect varies with $X_i$ and the model does not say so, the complete cases give an average weighted by the distribution of the merchants that answered, and generalizing it to all merchants requires the approach of Section 3.9.

Researchers who do not want to drop the merchants that did not answer commonly fill the gaps in one of three ways: replace the missing scores by the average score of the merchants that answered (mean imputation); add a missing-data indicator $1 - R_i$ on top of mean imputation (the missing-indicator method); or draw a value from the conditional distribution of $X_i$ given $D_i$, without using $Y_i$. When the covariate is a confounder, all three are biased already under MCAR, the most harmless mechanism.

::: {.theorem}
**Theorem 7 (the bias of three repairs)** Suppose that the model of Theorem 6 holds, $D_i$ is binary, and values are missing completely at random, with $q = \Pr(R_i = 1)$. Write $\gamma = \mathbb{E}[X_i \mid D_i = 1] - \mathbb{E}[X_i \mid D_i = 0]$ and let $\rho$ be the correlation of $D_i$ and $X_i$, $|\rho| < 1$; in the regression without $X_i$, the coefficient on $D_i$ converges to $\beta_1 + \beta_2\gamma$. (i) In the regressions with mean imputation, with or without the missing-data indicator, the coefficient on $D_i$ converges to

$$\beta_1 + \beta_2\gamma\,\frac{1 - q}{1 - q\rho^2}.$$

(ii) When the missing values are drawn from the conditional distribution of $X_i$ given $D_i$, the coefficient on $D_i$ converges to $\beta_1 + \beta_2\gamma(1 - q)$ and the coefficient on $X_i$ converges to $q\beta_2$.
:::

The proof sketch has two steps. (i): subtract the mean from $X_i$, which leaves the coefficient on $D_i$ unchanged. The regressor after imputation is then $R_iX_i$, and $Y_i$ equals a constant plus $\beta_1D_i + \beta_2R_iX_i + \beta_2(1 - R_i)X_i + \varepsilon_i$, so the regression omits $\beta_2(1 - R_i)X_i$. Under MCAR, $(1 - R_i)X_i$ is uncorrelated with $R_iX_i$, and its covariance with $D_i$ is $(1 - q)\mathrm{Cov}(D_i, X_i)$; moreover, $\mathrm{Var}(R_iX_i) = q\,\mathrm{Var}(X_i)$ and $\mathrm{Cov}(D_i, R_iX_i) = q\,\mathrm{Cov}(D_i, X_i)$. In the projection of $(1 - R_i)X_i$ on $D_i$ and $R_iX_i$, the coefficient on $D_i$ is therefore $\gamma(1 - q)/(1 - q\rho^2)$, and multiplying by $\beta_2$ gives the bias. The indicator $1 - R_i$ is uncorrelated with $D_i$, $R_iX_i$, and $(1 - R_i)X_i$, so adding it to the regression changes nothing. (ii): write $X_i^{*}$ for the variable after imputation. $(D_i, X_i^{*})$ has the same distribution as $(D_i, X_i)$, so the left side of the normal equations does not change; on the right side only $\mathbb{E}[X_i^{*}Y_i]$ changes, because, given $D_i$, an imputed value is unrelated to $Y_i$, and the expectation falls by $(1 - q)\beta_2 s^2$ with $s^2 = \mathbb{E}[\mathrm{Var}(X_i \mid D_i)]$. By the partitioned inverse, in the column of $(\mathbb{E}[W_iW_i'])^{-1}$ that belongs to $X_i$, the rows of $D_i$ and $X_i$ are $-\gamma/s^2$ and $1/s^2$, so the coefficient on $D_i$ rises by $(1 - q)\beta_2\gamma$ and the coefficient on $X_i$ falls by $(1 - q)\beta_2$. The derivations are given by this chapter; on the bias of the missing-indicator method, see Jones (1996).

In words: $X_i$ enters the regression in order to remove the confounding bias $\beta_2\gamma$, and the three repairs put at least a share $1 - q$ of this bias, the share of missing values, back in. The reason is the same each time: the values filled in do not carry the relation between $X_i$ and $Y_i$. There is one exception: the treatment is randomly assigned, and missingness is settled before assignment. $R_iX_i$ and $1 - R_i$ are then both pre-treatment variables, adding them to the regression is only the baseline adjustment of Section 4.2, and the identification of the treatment effect is not affected.

Section 4.10 gives two approaches that are correct under A6. When A6 fails, neither approach has a guarantee, and the data give no warning. If missingness depends only on the regressors, the complete cases remain usable (Theorem 6 (i)); if missingness depends both on the values that were not recorded and on the outcome, further assumptions have to be paid for: either write a model of the missingness process, such as the selection model of Section 3.10 of Chapter 8 for missing outcomes, whose credibility comes from an excluded variable, or give up point identification and bound the answer, as Section 3.5 of Chapter 25 does for missing outcomes. Missing outcomes caused by the treatment itself are treated in Section 3.8.

The key points of this section can be summarized as follows: identification comes from the assignment mechanism, and under stratified randomization the ITT is identified by the stratified comparison (Theorem 1); the same data correspond to different causal conclusions under different assignment mechanisms (Lord's paradox); potential outcomes fix the question and DAGs display the conditional structure; post-treatment controls can simultaneously change the estimand and open a collider path (Theorem 2); a good shock must satisfy strength, exogeneity, only-through, and pre-treatment balance; timing, versions, attrition, and implementation drift all need to enter the design audit; and transport from a pilot sample to a policy population is another set of assumptions (Theorem 3) that cannot be inferred automatically from internal validity. A product term estimates a linear approximation to the conditional effect, and randomizing the treatment does not identify what the moderator itself does (Theorems 4 and 5); whether the complete cases can be used depends on whether missingness is related to the outcome given the regressors, and when a confounder has missing values, three common repairs are biased even if the values are missing completely at random (Theorems 6 and 7).

## 4 Estimation: Choose the Estimator Only After the Design Is Fixed

### 4.1 Difference in Means

In an executed simple randomized experiment, the most transparent estimator is

$$\hat\tau = \bar Y_1-\bar Y_0,$$

where $\bar Y_1$ and $\bar Y_0$ are the sample means of the treated and control groups. The difference in means maps directly to the assignment. Aurora's estimate is $0.149$. If randomization is stratified within region, the analysis should compare within strata as in Theorem 1 (i) and weight by the strata's sample shares, or weight by the inverse of the known assignment probability or add strata fixed effects, and compute standard errors at the actual randomization level. The coefficient of a regression with strata fixed effects is a weighted average of the stratum effects, in which the weight of stratum $j$ is proportional to $\Pr(B_i = j)\,\pi_j(1 - \pi_j)$, the stratum's share times the variance of treatment status within the stratum (Section 4.2 of Chapter 17); when all strata have the same probability or the same effect, this weighted average equals the ITT.

### 4.2 Baseline Adjustment

Covariates measured in advance that strongly predict the outcome can improve precision. After adding baseline quality and region fixed effects, Aurora obtains $0.157$, with the SE falling from $0.017$ to $0.015$. Randomization guarantees the unadjusted estimator is unbiased; the role of adjustment is mainly precision and finite-sample balance, and it should not be described as "removing endogeneity."

### 4.3 ITT, LATE, and the Exposure Effect

If having access is not the same as using it, then assignment $Z_i$, actual adoption $D_i$, and algorithmic exposure $E_i$ (whether the algorithm actually shows recommendations to the merchant, a different concept from the exposure mapping of Chapter 28) must be kept apart. This subsection switches to the notation of the IV design in Chapter 20: $Z_i$ is the randomly assigned early access, called $D_i$ above, and $D_i$ is actual adoption. The ITT of $Z_i$ on $Y_i$ is identified by randomization (Theorem 1); using $Z_i$ as an instrument for $D_i$ identifies the LATE, the average effect on the compliers (merchants that adopt only when assigned access; Section 3.4 of Chapter 20), provided that $Z_i$ actually shifts the adoption rate, that $Z_i$ affects the outcome only through adoption (exclusion), and that no merchant adopts only when not assigned access (monotonicity) (the independence of $Z_i$ is guaranteed by random assignment); directly comparing $D_i=1$ with $D_i=0$, by contrast, often reintroduces selection. If only those assigned can adopt, and assignment affects the outcome only through adoption, the ITT equals the share of adopters among those assigned times the adopters' average effect, so the ITT divided by that share is the adopters' average effect; the magnitude check of Section 7 uses exactly this ratio. Exposure is also a variable realized after treatment: whom the algorithm shows recommendations to depends on whether the merchant opens the tool, on store quality, and on traffic, so directly comparing merchants with $E_i=1$ and $E_i=0$ brings back the selection bias of a naive comparison (Section 3.1 of Chapter 17), and in the comparison by $Z_i$, adding $E_i$ as a control introduces the selection bias of Theorem 2. Three binary columns in a data table do not mean that the same experiment identifies all three causal effects.

### 4.4 A Specification Curve Cannot Substitute for Design

A specification curve, which shows several plausible specifications side by side, helps clarify whether the limited modeling choices matter, but running hundreds of control combinations does not create exogenous variation. If all specifications rely on the same untrustworthy assignment assumption, the joint stability of these specifications does not amount to identification. Chapter 25 will parameterize deviations from the core assumption directly, rather than treating "swap a few controls" as a complete sensitivity analysis.

### 4.5 Deriving Distinguishable Empirical Predictions from Economic Mechanisms

Research design cannot stop at "does the treatment work." For questions in information systems (IS) and operations management (OM), a more valuable approach is to first write out competing mechanisms, then look for the margin that separates them. Suppose an AI copilot raises customer-service performance; there are at least three explanations: the AI copilot lowers the handling cost of a single task; the AI copilot supplies knowledge to low-experience workers; and the AI copilot changes task allocation, so that easier tasks flow more toward treated workers. All three mechanisms can raise the average handling volume, yet they give different predictions about quality, heterogeneity, and task composition.

| Mechanism | First-order prediction | Distinguishing additional prediction | Main threat |
|---|---|---|---|
| Cost reduction | Volume completed per unit time rises | Roughly proportional improvement across experience groups | Contemporaneous demand shifts |
| Knowledge supplement | Larger improvement for low-experience workers | Escalation (cases passed on to senior workers) falls; learning curve flattens, because new workers start at a higher level | Regression to the mean |
| Task reallocation | Treated throughput rises | Untreated task difficulty rises | Interference and selective logging |

The discipline here is that heterogeneity constitutes mechanism evidence only when it is defined before treatment, derived from the mechanism, and paired with the corresponding measurement. Searching for significant results across dozens of subgroups after the fact can only generate hypotheses. Mechanism tests should also avoid controlling for post-treatment variables; if the task mix is itself affected by treatment, putting the task mix into the outcome regression replaces the total effect with a conditional comparison that mixes a direct effect with selection bias (Theorem 2).

### 4.6 Temporal Structure, Dynamic Paths, and Cumulative Effects

Technology adoption often contains installation, training, active use, and workflow redesign at once. Compressing these dates into a single treatment date conflates the different stages. The research design should distinguish at least three estimands: the short-run disruption right after deployment, the flow effect once use stabilizes, and the cumulative effect that includes the up-front investment cost. If $\tau_k$ denotes the effect in period $k$ after adoption, the cumulative policy value is not whichever $\tau_k$ is most significant, but

$$V_H=\sum_{k=0}^{H}\delta^k\tau_k-C_0,$$

where $\delta$ is the per-period discount factor, $H$ is the evaluation horizon, each $\tau_k$ is first converted into a value in USD, the same unit as $C_0$, and $C_0$ includes migration, training, and organizational-adjustment costs. The empirical meaning of the productivity J-curve (Chapter 36 §2.3 gives the J-curve's source and mechanism) is exactly this: early $\tau_k$ can be negative and later ones positive, and whether $V_H$ is positive depends on the evaluation horizon. The researcher should state in advance whether event time is defined by access, first use, or stable use, and report the adoption rate as well; otherwise the estimated rollout effect will conflate technological capability with adoption behavior.

### 4.7 The Design Stage Does Not See Outcomes, and the Analysis Plan Is Fixed in Advance

The design stage has two disciplines. The first: do not open the outcome data before the design is complete. A randomized experiment achieves this naturally, because assignment is fixed before the outcomes exist, and when the protocol is followed there is no way to bias the answer systematically toward treatment or control (see Rubin 2008, p. 809). An observational study has to achieve it by procedure: after confirming that the sample is large enough, strip the final outcomes from the data first, and keep them out until the design stage is over (see Rubin 2008, p. 816). Until then, the researcher may revise the propensity model, the weighting or matching method, and the trimming rule (dropping units with extreme propensity scores; Section 7 of Chapter 17) again and again, until the treated and control groups are balanced on the key covariates, and no revision is led by the results. How to check balance is covered in Section 4.6 of Chapter 17, and how to check overlap in Sections 3.5 and 6.4 of Chapter 17; if imbalance remains after weighting, one can switch to the methods of Section 4.7 of Chapter 17 that target balance directly, or subclassify on the propensity score as in Section 3.10 of Chapter 17 and analyze the data as a stratified randomized experiment.

The second: the primary analysis plan is fixed before the outcomes are opened, and it is written in enough detail for a machine to execute it, including the estimand, the treatment and outcome variables, the propensity model and the outcome model, the method for the standard errors, the confidence level, and the trimming rule; specifying the primary analysis plan is itself part of design (see Rubin 2008, p. 811). Once the plan is fixed, the analysis stage does only two things: it estimates according to the plan, and it labels every comparison outside the plan as "outside the plan." Sections 6.4 and 6.5 put the two disciplines into code: the design-stage code block never opens the outcome file, and the analysis-stage code block first reads the plan, rebuilds the weights according to the plan, and only then reads in the outcomes. Separation at the level of code is a procedural constraint, not a physical impossibility: the outcome file sits on the disk, and the researcher can look at it at any time. The value of the procedural constraint is that "changing the design after seeing the results" becomes something that can be done only by actively breaking a rule.

What if the plan turns out to be wrong after it has been fixed? It can be changed, but the change itself must become part of the report: state the original plan, what was found, and why it was changed, and report the estimate from the original plan as well. Readers can then tell "numbers obtained by the plan fixed in advance" from "numbers obtained after seeing the data"; the standard errors and confidence intervals of the latter no longer have their literal meaning, because the same data have already been used to choose the specification.

### 4.8 A One-Page Design Plan

Stringing Sections 2 through 4 together, one can write a one-page design plan before starting to estimate. In the table below, the middle column says what to write down for each item, and the right column shows how the Aurora observational arm of Section 6.4 fills it in.

| Item | What to write down | Aurora observational arm |
|---|---|---|
| Target parameter | Which effect, for which units, which version, and which horizon | Average effect of the onboarding on next-month sales, for the merchants picked by account managers (ATT, USD) |
| Hypothetical randomized experiment | Who assigns, when, with what probability, and the target population | Account managers pick before the onboarding begins, based on five pre-treatment variables; the probability of being picked varies with these five variables and lies strictly between 0 and 1; the target population is the part of the pilot merchants that is picked |
| Identifying variation | Which part of the variation in treatment is used for the comparison | Among merchants with the same pre-treatment variables, some are picked and some are not |
| Identifying assumptions | The testable part and the untestable part | Checkable: overlap, balance, the record of the picking rule; not checkable: that account managers used no information beyond the records |
| Estimand | The observable quantity that equals the target parameter under the identifying assumptions | The difference in outcomes between the two groups after propensity-score weighting |
| Estimator | Model, covariates, standard errors, confidence level, and trimming, written to be executable | Logit propensity with ATT weights, then a weighted regression; M-estimation standard errors, which account for the estimation of the propensity score; 95% Wald interval; trimming interval [0.02, 0.98] |
| Design-stage diagnostics | Checks that can be done without seeing outcomes | Distribution of the propensity score by group; standardized differences before and after weighting |
| Implementation and measurement | Whether access equals use; whether the metric matches the construct; whether there is attrition or manual exceptions | Whether the onboarding actually took place; whether next-month sales are fully recorded |
| Robustness and falsification | What happens if an assumption fails; placebos and a second control group | Every comparison outside the plan is labeled; sensitivity to unobserved selection is in Chapter 25 |
| Extrapolation and interference | Whether the sample generalizes to the policy population; whether units affect one another | The conclusion holds only for the merchants picked; generalizing to all merchants requires the assumptions of Section 3.9 |

The point of this plan is not to claim that all assumptions can be tested, but to separate design facts, diagnostic evidence, and untestable assumptions. Randomization probabilities, stratification rules, sample exclusions, treatment crossover (units that receive the treatment of the other group), and logging completeness can be audited; the independence of unobserved potential outcomes cannot be fully verified from outcome data. Balance checks are an execution diagnostic, not an item-by-item significance exam. More valuable is reconstructing the assignment code, reconciling exposure timestamps, checking whether attrition is affected by treatment, and locking in the primary estimand while still blind to the outcome. Rigor comes from exposing the untestable part and stating within what range of deviation the conclusion still holds.

### 4.9 Confidence Bands for the Marginal Effect and the Binning Estimator

The estimated effect of the linear interaction model at $x$, $\hat\beta_1 + \hat\beta_3 x$, is a linear combination of two coefficients, and its variance estimate follows from the variance formula for a linear combination:

$$\widehat{\mathrm{Var}}(\hat\beta_1 + \hat\beta_3 x) = \hat V_{11} + x^2\,\hat V_{33} + 2x\,\hat V_{13},$$

where $\hat V_{11}$ and $\hat V_{33}$ are the robust variance estimates of $\hat\beta_1$ and $\hat\beta_3$, and $\hat V_{13}$ is the estimate of their covariance. A regression table usually does not print the covariance, and piecing the variance together from the two standard errors alone goes wrong: in Section 6.8, the standard error of the effect at 30 months on the platform is USD 54.81, and leaving out the covariance turns it into USD 145.82. The effect at $x$ is the difference between the fitted lines of the two groups; when the error variance does not vary with $X_i$, a fitted line becomes less precise with the distance from the mean of $X_i$ in its own group. In a randomized experiment the two groups have similar means of $X_i$, so the confidence band is narrowest near the mean and widens toward both ends.

What should be reported is the whole marginal-effect curve with its confidence band, drawn over the range where $X_i$ has data and accompanied by the distribution of $X_i$ in the two groups, rather than the significance of the product term alone (see Brambor, Clark and Golder 2006). When the product term is not significant, the effect at some $x$ can still be significant; when the product term is significant, one still has to see over which range the effect is positive and over which it is negative. A pointwise 95% interval has its 95% meaning only for one $x$ specified in advance and does not guarantee that the whole curve lies inside the band at once.

The binning estimator checks linearity and common support (see Hainmueller, Mummolo and Xu 2019). Divide the range of $X_i$ into $J$ bins in advance, give bin $j$ a center $c_j$, and, using only the units in that bin, estimate the linear interaction model after centering $X_i$ at $c_j$. By the centering of Section 3.10, the coefficient on $D_i$ is the effect at $c_j$. The bins do not constrain one another: if the estimates all fall near the line, the linear approximation is usable; if they clearly depart from it, report the results by bin or switch to a more flexible model. The formal test gives the control group its own line in each bin and then asks whether the effects of the bins lie on a single line. With $J$ bins the effect has $2J$ parameters and a single line has only two, so there are $2(J - 1)$ restrictions, tested with a Wald test based on the robust covariance matrix. Common support is visible at a glance: when a bin has no treated units or no control units, the effect in that bin has no estimate. The binning estimator has an approximation error too, because a line is still used within the bin (Theorem 5 applied inside one bin); the narrower the bin, the smaller the approximation error and the larger the variance. The boundaries of the bins belong to the design and are fixed before the outcomes are opened.

### 4.10 Covariates with Missing Values: Weighting, Multiple Imputation, and the Combining Rules

The notation is that of Section 3.11. Weighting uses only the complete cases and gives each unit the weight $1/e_R(Y_i, D_i)$ (see Wooldridge 2007; Seaman and White 2013). A6 says that $\mathbb{E}[R_i \mid Y_i, D_i, X_i] = e_R(Y_i, D_i)$, and $W_i\varepsilon_i$ is a function of $(Y_i, D_i, X_i)$, so by iterated expectations

$$\begin{aligned}
\mathbb{E}\Big[\frac{R_i}{e_R(Y_i, D_i)}\,W_i\varepsilon_i\Big]
&= \mathbb{E}\Big[\frac{\mathbb{E}[R_i \mid Y_i, D_i, X_i]}{e_R(Y_i, D_i)}\,W_i\varepsilon_i\Big] \\
&= \mathbb{E}[W_i\varepsilon_i] = 0,
\end{aligned}$$

and the solution of the weighted normal equations converges to $\beta$. The derivation is the same as for the IPW of Section 4.4 of Chapter 17 and for the weighting form of Theorem 3 in this chapter, with the probability replaced by the probability of being recorded. One point is the opposite of the propensity score: the propensity score of a treatment may not use the outcome, whereas the model for $e_R$ must include $Y_i$ whenever answering may be related to sales, or weighting does not remove the bias of Theorem 6 (ii). When $e_R$ is estimated by a logit, the standard error has to account for the estimation error. Write the contribution of unit $i$ to the weighted normal equations as $g_i = \{R_i/e_R(Y_i, D_i)\}W_i\varepsilon_i$, the regressors of the logit as $Q_i = (1, Y_i, D_i)'$ and its coefficients as $\gamma_R$, and the score of the logit as $s_i = \{R_i - e_R(Y_i, D_i)\}Q_i$, here the gradient of the log-likelihood, that is, minus the score as defined in Section 3.3 of Chapter 8. Because $\partial\{1/e_R(Y_i, D_i)\}/\partial\gamma_R = -\{1/e_R(Y_i, D_i) - 1\}Q_i$ and $R_i^2 = R_i$, differentiating with respect to $\gamma_R$ gives $\mathbb{E}[\partial g_i/\partial\gamma_R'] = -\mathbb{E}[g_is_i']$, and $\hat\gamma_R - \gamma_R$ is approximately $(\mathbb{E}[s_is_i'])^{-1}$ times the sample mean of $s_i$; putting the two together replaces $g_i$ by the residual from the regression of $g_i$ on $s_i$, which then enters the sandwich formula. The variance of the residual is no larger than the variance of $g_i$ itself, so when the model for $e_R$ is correct, treating the estimated weights as known can, in large samples, make the standard error only too large, never too small.

Multiple imputation (see Rubin 1987) keeps all units and has three steps. Step one: on the complete cases, fit a predictive model for $X_i$ given $(D_i, Y_i)$; A6 guarantees that the model holds for the units with missing values as well. Step two: first draw a set of parameters from the posterior distribution of the parameters of the predictive model, then draw a value from the predictive distribution for each missing $X_i$, which gives one completed dataset; repeat independently $L$ times. Step three: run the analysis as usual on completed dataset $l$ to obtain $\hat\beta_1^{(l)}$ and the variance estimate $\hat V^{(l)}$, and then combine.

::: {.theorem}
**Theorem 8 (combining rules)** Write $\mathcal{O}$ for all recorded data. Suppose that the draws used for completion come from the conditional distribution of the missing values given $\mathcal{O}$ and are independent of one another, and that, without missing values, the posterior mean and variance of $\beta_1$ are $\hat\beta_1$ and $\hat V$ (approximately given by OLS in large samples). Define

$$\begin{aligned}
\bar\beta_1 &= \frac{1}{L}\sum_{l=1}^{L}\hat\beta_1^{(l)}, \qquad
\bar V_{\mathrm{w}} = \frac{1}{L}\sum_{l=1}^{L}\hat V^{(l)}, \\
V_{\mathrm{b}} &= \frac{1}{L - 1}\sum_{l=1}^{L}\big(\hat\beta_1^{(l)} - \bar\beta_1\big)^2.
\end{aligned}$$

As $L \to \infty$, $\bar\beta_1 \to \mathbb{E}[\beta_1 \mid \mathcal{O}]$ and $\bar V_{\mathrm{w}} + V_{\mathrm{b}} \to \mathrm{Var}(\beta_1 \mid \mathcal{O})$; for finite $L$, the total variance used is $V_{\mathrm{tot}} = \bar V_{\mathrm{w}} + (1 + 1/L)\,V_{\mathrm{b}}$.
:::

The proof sketch has two steps. Step one: conditional on the completed data, the posterior mean and variance of $\beta_1$ are $\hat\beta_1$ and $\hat V$; iterated expectations give $\mathbb{E}[\beta_1 \mid \mathcal{O}] = \mathbb{E}[\hat\beta_1 \mid \mathcal{O}]$, and the law of total variance gives

$$\mathrm{Var}(\beta_1 \mid \mathcal{O}) = \mathbb{E}[\hat V \mid \mathcal{O}] + \mathrm{Var}(\hat\beta_1 \mid \mathcal{O}).$$

The expectations and the variance on the right are taken over the draws of the missing values; $\bar\beta_1$, $\bar V_{\mathrm{w}}$, and $V_{\mathrm{b}}$ are the corresponding sample means and sample variance and converge by the law of large numbers. Step two: for finite $L$, $\bar\beta_1$ still varies around $\mathbb{E}[\hat\beta_1 \mid \mathcal{O}]$ with variance $V_{\mathrm{b}}/L$, and adding it gives $V_{\mathrm{tot}}$. The combining rules are due to Rubin (1987); the derivation is given by this chapter.

In words: $\bar V_{\mathrm{w}}$ is the sampling error that would be there without missing values, and $V_{\mathrm{b}}$ is the additional error from not knowing the missing values. When a single imputation is analyzed as if it were real data, only the first term is left in the standard error. The 95% interval is centered at $\bar\beta_1$ and uses the square root of $V_{\mathrm{tot}}$ as the standard error; when $L$ is very small, the normal quantile should be replaced by a t quantile, with degrees of freedom given in Rubin (1987). The theorem is about the posterior mean and variance; whether the interval has 95% coverage in repeated samples depends on whether the imputation model is correct, and Section 6.9 checks the coverage by Monte Carlo. Drawing the parameters before drawing the missing values is also a necessary step: without it, the estimation error of the predictive model does not enter $V_{\mathrm{b}}$.

The imputation model must contain at least every relation in the analysis model (see Meng 1994). Leaving out $Y_i$ is case (ii) of Theorem 7. When the analysis model has $D_iX_i$ or $X_i^2$ and the imputation model has no corresponding term, the completed units do not carry this relation, and the coefficient on the product term is generally pulled toward zero; to test the effect modification of Section 3.10, one can impute separately in the treated and the control group. Variables outside the analysis model that predict the missing values, or predict whether a value is missing, should also enter the imputation model, and A6 becomes more credible as a result. When several variables have missing values, the usual approach is chained equations: impute each variable in turn conditional on the others (van Buuren and Groothuis-Oudshoorn 2011). When only the outcome is missing and the imputation uses only the regressors of the analysis model, multiple imputation adds no information to the complete cases; it adds only simulation error.

Weighting and multiple imputation both rest on A6 and divide the work differently: weighting needs a model only for $R_i$, but it uses only the complete cases, and units with a very small $e_R$ get extremely large weights; multiple imputation uses all units and is usually more precise, at the price of a model for $X_i$. Regressors with missing values can also be handled by GMM; see Abrevaya and Donald (2017). A report should state how many values are missing for each variable and how many in the treated and the control group; how $R_i$ is related to the recorded variables; which mechanism is claimed and why; the complete-case estimate side by side with the estimate of the chosen approach; and the specification of the imputation model and $L$. When A6 is claimed, add a sensitivity analysis: shift all imputed values up or down by a constant and see at what departure the conclusion changes, in the spirit of Chapter 25. How missing values are handled belongs to the analysis plan and is fixed before the outcomes are opened (Section 4.7).

The route of this section can be summarized as follows: in a randomized experiment the difference in means is enough, weighted by stratum when randomization is stratified, and baseline adjustment only improves precision; access, adoption, and exposure correspond to three different effects; swapping specifications cannot replace design; mechanisms need distinguishable predictions derived in advance; and in an observational study, the design stage does not see outcomes, the primary analysis plan is fixed in advance, and the two are organized into a one-page design plan. For an interaction term, report the whole marginal-effect curve with its confidence band and use bins to check linearity and common support; when a covariate has missing values, first argue what determines whether a value is recorded: if missingness depends only on the regressors, use the complete cases; if missingness depends on the outcome and A6 holds, weight by the recording probability, or use multiple imputation and combine by Theorem 8, and in both cases let the outcome enter the model of missingness or of imputation.

## 5 Anchor Papers

### 5.1 Rubin (1974)

::: {.case}
Paper: "Estimating Causal Effects of Treatments in Randomized and Nonrandomized Studies," Journal of Educational Psychology.

Method: define causal effects through treatment-specific potential outcomes, and discuss what randomization, matching, random sampling, and other ways of controlling extraneous variation each contribute to estimating causal effects; the conclusion is that one should randomize whenever possible, but that carefully controlled nonrandomized data can also support causal estimates.

Data: the paper is a methodological argument and does not rely on any one platform dataset.

Result: the core contribution is not an empirical number but the establishment that "the two potential outcomes of the same unit cannot be observed at once," so a causal design must say how the missing counterfactual is supported by assignment.

Limitation: the framework itself does not automatically supply a valid design. Treatment versions, interference, and dynamic exposure all need extra definition in a concrete application.
:::

### 5.2 Athey and Imbens (2017)

::: {.case}
Paper: "The State of Applied Econometrics: Causality and Policy Evaluation," Journal of Economic Perspectives.

Method: discuss recent work on identification strategies in policy evaluation, with a focus on synthetic control, RDD, external validity, and the causal interpretation of regression; then discuss how supplementary analyses, such as placebo, sensitivity, and robustness checks, make an identification strategy more credible, and how machine learning is used for high-dimensional adjustment and for estimating heterogeneous treatment effects.

Data: the review spans applications in education, labor, public economics, and policy evaluation.

Result: each of the three areas yields recommendations for applied research. On identification strategies, taking RDD as an example, the authors recommend local linear or local quadratic regression near the cutoff with an optimal bandwidth chosen by asymptotic arguments, rather than global high-order polynomials, together with tests of whether the density of the running variable or the covariate means jump at the cutoff. On supplementary analyses, a placebo analysis repeats the primary analysis with the outcome replaced by a pseudo outcome known not to be affected by the treatment (such as a pre-treatment outcome), and the estimate should be close to zero; robustness and sensitivity analyses report how much the estimate changes when critical assumptions are weakened or the specification is altered. On machine learning, with many covariates one can adjust flexibly with methods such as the lasso (a penalized regression), but they must be adapted to the causal goal: for example, select the covariates related to the outcome and those related to the treatment separately and regress on their union (double selection); when estimating heterogeneous effects, use half of the sample to find the subgroups and the other half to estimate the effects within them, so that the confidence intervals are valid. For this chapter, the point is that the credibility of an identification strategy must be supported by supplementary analyses such as placebo, sensitivity, and robustness checks.

Limitation: the review covers a wide range and cannot replace a dedicated treatment of interference and measurement in each design.
:::

### 5.3 Imbens (2020)

::: {.case}
Paper: "Potential Outcome and Directed Acyclic Graph Approaches to Causality: Relevance for Empirical Practice in Economics," Journal of Economic Literature.

Method: compare potential-outcome and DAG/structural-equation approaches, and discuss the different strengths of the two languages in economic empirical work.

Data: a methodological review that uses several economic designs as examples and reports no single treatment effect.

Result: potential outcomes are especially direct for making the intervention, estimand, and design explicit; DAGs are valuable for expressing complex conditional-independence assumptions. The two languages can complement each other.

Limitation: any representation relies on substantive assumptions. Drawing the graph completely does not mean the arrows have been verified by the data.
:::

## 6 A Complete Walkthrough on Aurora Data

This section first reruns the randomized experiment of Section 1 (Sections 6.1 to 6.3), then switches to the observational arm in which account managers pick merchants and works through it in two steps, the design stage and the analysis stage (Sections 6.4 and 6.5), continues with the two estimates of Lord's paradox (Section 6.6) and the magnitude check (Section 6.7), and ends with interaction terms (Section 6.8) and a covariate with missing values (Section 6.9). The code blocks run in order, and later blocks overwrite earlier objects of the same name.

### 6.1 The DGP

Aurora has 12,000 merchants, and the platform randomly opens the tool early to about half of them within 120 regions. The structural direct effect is $0.080$; the tool raises engagement by $0.50$ on average, and the marginal effect of engagement is $0.12$, so the total effect is $0.140$.

```r
set.seed(1010)
N <- 12000
baseline_quality <- rnorm(N)
region <- sample(1:120, N, replace = TRUE)
u_service <- rnorm(N)
early_access <- ave(runif(N), region,
  FUN = function(x) as.integer(x <= median(x)))
engagement <- 0.50*early_access + 0.30*baseline_quality +
  0.60*u_service + rnorm(N, sd=0.70)
log_sales <- 2 + 0.40*baseline_quality + 0.08*early_access +
  0.12*engagement + 0.50*u_service + rnorm(N, sd=0.60)
dat <- data.frame(seller_id = seq_len(N), region, baseline_quality,
  early_access, engagement, log_sales)
```

### 6.2 Three Specifications

```r
fit_diff <- lm(log_sales ~ early_access, data=dat)
fit_pre  <- lm(log_sales ~ early_access + baseline_quality + factor(region), data=dat)
fit_bad  <- lm(log_sales ~ early_access + baseline_quality + engagement +
              factor(region), data=dat)
```

The code block prints nothing itself; for each of the three fits, take from `coef(summary(fit))` the row for `early_access`, and the results are as follows.

| Specification | Estimate | SE | Target and question |
|---|---:|---:|---|
| Difference in means | 0.149 | 0.017 | Total effect of random assignment |
| Baseline adjusted | 0.157 | 0.015 | The same total effect, higher precision |
| Post-treatment control | −0.099 | 0.014 | Cuts the mediator and introduces collider bias |

![Estimates of the early-access coefficient under three specifications. The first two center on the true total effect; controlling for post-treatment engagement flips the coefficient negative. The structural direct effect shown by the purple line is not identified by that bad-control regression either.](assets/fig/fig_18_estimand_contrast.svg)

### 6.3 The Full Reconciliation

The conflict in the opening is not that the experiment gives two answers, but that the third regression changed the conditional comparison. Both the difference in means and the baseline adjustment use the original randomization, estimating $0.149$ and $0.157$, close to the true total effect $0.140$. Controlling for engagement gives $-0.099$, which is neither the total effect nor the structural direct effect $0.080$. By Theorem 2, the gap has two sources: holding engagement fixed removes the mediated path, and conditioning on engagement introduces selection bias in service capability. One more significant control makes the answer worse, not more credible.

### 6.4 The Observational Arm: The Design Stage

Now change the assignment mechanism. Aurora runs a hands-on onboarding program for the recommendation tool, and which of its 5,000 pilot merchants take part is decided by account managers picking them, not by a coin flip. The account managers favor merchants with higher sales, faster growth, better ratings, past purchases of platform ads, and shorter tenure on the platform; by construction, the account managers look only at these five variables, all on record before the onboarding begins, and selection depends only on observables, which is exactly the case the design stage can balance. The outcome is sales in the month after the onboarding (USD). The individual effect of the onboarding varies with the merchant's prior sales and growth, and the merchants the account managers favor have larger effects, so the average effect on the merchants picked (the ATT) is higher than the average effect on all merchants.

The code block below generates the data, writes the outcomes to a separate file, and then deletes them from memory; all that is left for the design stage is the merchant identifier, the five pre-treatment variables, and whether the merchant was picked.

```r
set.seed(161101)                                         # observational arm
N <- 5000
z_sales <- rnorm(N); z_growth <- rnorm(N); z_tenure <- rnorm(N); z_rating <- rnorm(N)
has_ads <- rbinom(N, 1, 0.35)                            # bought platform ads before
sales_pre_usd <- exp(log(20000) + 0.35 * z_sales)        # monthly sales before, USD
growth_pre    <- 2 + 4 * z_growth                        # three-month sales growth before, %
tenure_months <- exp(log(24) + 0.5 * z_tenure)           # months on the platform
rating        <- 4.2 + 0.2 * z_rating                    # store rating, stars
# account managers choose, looking only at what is recorded above
ps_true <- plogis(-0.3 + 0.50 * z_sales + 0.35 * z_growth - 0.15 * z_tenure +
                  0.20 * z_rating + 0.30 * (has_ads - 0.35))
treated <- rbinom(N, 1, ps_true)
y0  <- 3000 + 0.9 * sales_pre_usd + 150 * growth_pre + 25 * tenure_months +
       600 * has_ads + 4000 * (rating - 4.2) + rnorm(N, sd = 2500)
tau <- 1000 + 0.04 * (sales_pre_usd - 20000) + 50 * growth_pre + rnorm(N, sd = 400)
sales_post_usd <- y0 + treated * tau                     # sales in the month after, USD
merchant_id <- sprintf("M%05d", seq_len(N))
design <- data.frame(merchant_id, sales_pre_usd, growth_pre, tenure_months, rating,
                     has_ads, treated)                   # no outcome in here
saveRDS(data.frame(merchant_id, sales_post_usd), "obs_outcomes.rds")
att_true <- mean(tau[treated == 1]); ate_true <- mean(tau)
rm(y0, tau, sales_post_usd, ps_true)                     # the outcomes leave memory
```

In this sample, the true average effect on the 2,181 merchants picked is USD 1,260.34, and the average effect on all 5,000 merchants is USD 1,143.47. The truth used in the reconciliation below means exactly this average effect on these 2,181 merchants in this sample.

The design stage uses only `design`. The code block below estimates the propensity score following the hypothetical experiment of Section 2.4 (a logit, with ATT weights: merchants picked get weight 1, and merchants not picked get weight $\hat e/(1 - \hat e)$), checks overlap and balance, and writes the analysis plan to a file. The ATT weights reweight the merchants not picked so that the distribution of their pre-treatment variables comes close to that of the merchants picked: the higher the propensity of a merchant not picked, the more that merchant resembles the merchants picked, and the larger its weight $\hat e/(1 - \hat e)$.

```r
library(WeightIt)
covs <- c("sales_pre_usd", "growth_pre", "tenure_months", "rating", "has_ads")
plan <- list(
  estimand  = "ATT", treatment = "treated", outcome = "sales_post_usd",
  ps_model  = treated ~ log(sales_pre_usd) + growth_pre + log(tenure_months) + rating + has_ads,
  out_model = sales_post_usd ~ treated + sales_pre_usd + growth_pre + tenure_months +
              rating + has_ads,
  vcov = "asympt", level = 0.95, trimming = c(0.02, 0.98))
W <- weightit(plan$ps_model, data = design, method = "glm", estimand = plan$estimand)
range(W$ps)                                              # overlap
stopifnot(all(W$ps >= plan$trimming[1] & W$ps <= plan$trimming[2]))  # nobody trimmed
smd <- function(x, d, w = rep(1, length(x))) {           # denominator: raw pooled SD
  (weighted.mean(x[d == 1], w[d == 1]) - weighted.mean(x[d == 0], w[d == 0])) /
    sqrt((var(x[d == 1]) + var(x[d == 0])) / 2)
}
round(rbind(treated = colMeans(design[design$treated == 1, covs]),
            control = colMeans(design[design$treated == 0, covs])), 3)
round(rbind(raw = sapply(covs, function(v) smd(design[[v]], design$treated)),
            adj = sapply(covs, function(v) smd(design[[v]], design$treated, W$weights))), 3)
w0 <- W$weights[design$treated == 0]; sum(w0)^2 / sum(w0^2)   # effective control size
saveRDS(plan, "obs_plan.rds")                            # fixed before any outcome is read
```

| Covariate | Mean, picked | Mean, not picked | Standardized difference (before weighting) | Standardized difference (after ATT weighting) |
|---|---:|---:|---:|---:|
| Monthly sales (USD) | 23,158.74 | 19,618.13 | 0.478 | −0.021 |
| Three-month sales growth (%) | 2.83 | 1.48 | 0.344 | −0.012 |
| Months on the platform | 26.56 | 28.43 | −0.126 | 0.004 |
| Store rating | 4.22 | 4.18 | 0.192 | 0.003 |
| Share that bought ads before | 0.388 | 0.332 | 0.117 | −0.018 |

Of the 5,000 merchants, 2,181 are picked. Before weighting, the most unbalanced variable is monthly sales, with a standardized difference of 0.478; after ATT weighting, the largest absolute standardized difference across the five variables is 0.021, and all of them lie far below the 0.1 reference line introduced in Section 4.6 of Chapter 17 (the Love plot below). The denominator of the standardized difference is fixed at the square root of the average of the two groups' variances before weighting (the pooled SD of the code and the figure, defined as in Section 4.6 of Chapter 17), so the comparison before and after weighting uses the same ruler, and a smaller absolute value means improved balance. The estimated propensity scores lie between 0.050 and 0.896, no merchant falls outside the plan's trimming interval [0.02, 0.98], and the distributions of the two groups overlap over a wide range (the second figure below). The interval of the plan is wider than the [0.1, 0.9] that Section 7 of Chapter 17 uses as an example. The low lower bound does no harm under ATT weights, because a low propensity gives a merchant not picked a small weight $\hat e/(1 - \hat e)$; at the upper end, the largest estimate, 0.896, lies inside both intervals. How concentrated the control group's weights are can be measured by the effective sample size, the square of the sum of the weights divided by the sum of the squared weights: after weighting, the 2,819 merchants not picked are equivalent to about 1,778.

![Love plot of the observational arm: absolute standardized differences of the five pre-treatment variables before weighting (dots) and after ATT weighting (triangles); the denominator is the square root of the average of the two groups' variances before weighting, and the dashed line is the 0.1 reference line.](assets/fig/fig_18_love_obs.svg)

![Estimated propensity scores in the observational arm, with the merchants picked by account managers on top and the merchants not picked at the bottom; the two dashed lines are the plan's trimming bounds 0.02 and 0.98.](assets/fig/fig_18_ps_overlap.svg)

Up to this point, the design-stage code block has never opened the outcome file, and the analysis plan has been written to a file. If the balance were unsatisfactory, one could still go back and change the propensity model at this point, at the cost only of rerunning the design stage.

### 6.5 The Observational Arm: Following the Plan, Then Revealing the Outcomes

The analysis stage first reads the plan, records the hash of the plan file (a short string computed from the content of the file, which changes when the content changes), rebuilds the weights according to the plan, and only then reads in the outcomes.

```r
plan <- readRDS("obs_plan.rds")
digest::digest(file = "obs_plan.rds", algo = "sha256")   # a record of which plan was used
W   <- weightit(plan$ps_model, data = design, method = "glm", estimand = plan$estimand)
out <- readRDS("obs_outcomes.rds")                       # the outcomes enter only now
obs <- design
obs[[plan$outcome]] <- out[[plan$outcome]][match(obs$merchant_id, out$merchant_id)]
fit <- lm_weightit(plan$out_model, data = obs, weightit = W, vcov = plan$vcov)
est <- coef(fit)[[plan$treatment]]; se <- sqrt(vcov(fit)[plan$treatment, plan$treatment])
z <- qnorm(1 - (1 - plan$level) / 2)
round(c(est = est, se = se, lo = est - z * se, hi = est + z * se), 2)
# outside the plan, computed afterwards and shown for contrast only
naive <- lm(sales_post_usd ~ treated, data = obs)
round(c(coef(naive)[["treated"]],
        sqrt(sandwich::vcovHC(naive, type = "HC2")["treated", "treated"])), 2)
wonly <- lm_weightit(sales_post_usd ~ treated, data = obs, weightit = W, vcov = plan$vcov)
round(c(coef(wonly)[["treated"]], sqrt(vcov(wonly)["treated", "treated"])), 2)
```

| Comparison | Estimate (USD) | SE | 95% interval | Difference from the truth of 1,260.34 |
|---|---:|---:|---|---|
| Plan: ATT weights plus regression | 1,215.19 | 77.53 | [1,063.24, 1,367.14] | Lower by 0.58 SE |
| Naive difference in means (outside the plan, HC2 SE) | 4,723.40 | 210.04 | [4,311.72, 5,135.08] | Higher by 16.49 SE |
| Weighting only, no regression (outside the plan) | 1,061.22 | 163.93 | [739.93, 1,382.51] | Lower by 1.21 SE |

The estimate obtained by the plan is USD 1,215.19, its 95% interval covers the truth of USD 1,260.34, and the estimate falls 0.58 standard errors below the truth. The plan's standard error is computed by M-estimation (the two-step case of Section 3.6 of Chapter 7) and accounts for the estimation error in the propensity score itself. HC2 in the table is a heteroskedasticity-robust standard error that divides each squared residual by 1 minus the leverage of the observation. The naive comparison is USD 4,723.40, about 3.75 times the truth: the merchants picked sell more anyway, and all of this part of the gap is credited to the onboarding.

Three points need to be made clear. First, the truth is the average effect on the merchants picked in this sample, and the interval covering the truth is the result of this one draw only; drawing again with another seed, 95% intervals will sometimes miss the truth, and covering it once cannot prove that the design works. The design stands because selection depends only on the five recorded variables and the propensity model is correctly specified; both conditions are built into the simulation, and in a real study they have to rest on an argument like the one in Section 2.4. Second, the estimator fixed in the plan is weighting plus regression. With the same weights and no regression, the estimate is USD 1,061.22 with a standard error of 163.93, which is 2.11 times the standard error of the planned estimate. Regression makes the standard error smaller for the same reason as the baseline adjustment of Section 4.2: most of the differences in next-month sales come from the five pre-treatment variables, prior sales among them, and the regression takes this part of the differences out of the comparison. The weighting-only number was computed only after the planned estimate had been seen and serves only as a contrast; the conclusion must not be rewritten because the weighting-only number is farther from or closer to the truth. Third, the plan hash printed in the analysis stage records which plan the analysis followed; the hash is a record, not a guarantee: if the plan is changed after the design stage and the hash is recomputed, the hash itself raises no alarm.

### 6.6 Two Estimates for Lord's Paradox

The two tiers of Section 3.2 have 600 merchants each. Each merchant has a stable sales level (mean USD 29,000 in the Gold tier and USD 20,000 in the Standard tier), plus independent noise each month; the fee change in month 2 makes no distinction between the two tiers.

```r
set.seed(161201)
n <- 600
gold <- rep(0:1, each = n)
mu <- ifelse(gold == 1, 29000, 20000)                    # tier means, USD
a <- rnorm(2 * n, sd = 4000)                             # stable merchant level
sales_m1 <- mu + a + rnorm(2 * n, sd = 2800)             # month 1
sales_m2 <- mu + a + rnorm(2 * n, sd = 2800)             # month 2, after the fee change
round(rbind(m1 = tapply(sales_m1, gold, mean), m2 = tapply(sales_m2, gold, mean)))
round(coef(summary(lm(I(sales_m2 - sales_m1) ~ gold)))["gold", 1:2], 2)   # gain score
fit_anc <- lm(sales_m2 ~ gold + sales_m1)
round(coef(summary(fit_anc))["gold", 1:3], 2)                             # covariance
round(coef(fit_anc)[["sales_m1"]], 3)                                     # slope on month 1
r <- 4000^2 / (4000^2 + 2800^2); round(c(r = r, target = (1 - r) * (29000 - 20000)), 3)
```

The average month-1 sales of the two tiers are about USD 19,817 and USD 28,720, and they barely change in month 2. The gain-score analysis gives USD −17.38 (SE 230.33), against a target of 0; the covariance analysis gives USD 3,058.80 (SE 281.14), and the coefficient on month-1 sales is 0.654. By the derivation in Section 3.2, the target of the covariance analysis is $(1 - r)(\mu_{\mathrm{G}} - \mu_{\mathrm{S}})$; here the within-tier ratio of the variance of the stable level to the variance of single-month sales is $r = 0.671$, the gap between the tiers' stable levels is USD 9,000, and the target is USD 2,959.73, so the estimate is less than one standard error from its target. Both analyses estimate their own targets accurately. In this DGP, each merchant's stable level does not change between the two months, and nothing in month 2 treats the two tiers differently, so the USD 3,058.80 of the covariance analysis comes entirely from regression toward the tier means; only under the second assignment mechanism of Section 3.2, in which the Gold tier is assigned at random after month 1 among merchants with the same month-1 sales, does USD 3,058.80 read as the causal effect of the Gold tier.

![Simulated data for Lord's paradox: month-1 sales on the horizontal axis and month-2 sales on the vertical axis (thousands of USD). The points show one merchant in five from each tier (120 of 600), while the two solid lines, the diamond tier means, and the axis ranges use all merchants. The dashed line is the 45-degree line, and the gain score uses the 45-degree line as its benchmark; the two parallel solid lines, navy (Gold) and orange (Standard), are the fits of the covariance analysis, and the sample fitted line in the legend is drawn in black; at the same month-1 sales, the line of the Gold merchants is higher.](assets/fig/fig_18_lord_paradox.svg)

### 6.7 A Magnitude Check

The code block below demonstrates the magnitude check of Section 7: divide the ITT by the share of the assigned units that use the treatment, and ask whether the implied effect per user is plausible next to the sales of the users. Aurora offers an AI product-description assistant to a randomly chosen half of its merchants (10,000 of 20,000); only some of the invited merchants actually switch it on, and larger merchants switch it on more often; merchants not invited cannot use it. Switching the assistant on raises a merchant's monthly sales by USD 1,200 on average, and the invitation has no effect at all on merchants who do not switch it on.

```r
set.seed(161301)
N <- 20000
offered <- randomizr::complete_ra(N = N, m = N %/% 2)     # half get the offer
z_sales <- rnorm(N)
sales_pre <- exp(log(20000) + 0.35 * z_sales)            # month-1 sales, USD
would_use <- rbinom(N, 1, plogis(-1.9 + 0.5 * z_sales))  # larger merchants switch it on more
used <- offered * would_use                              # not offered, cannot use
tau <- rnorm(N, 1200, 400)                               # effect on a user, USD
sales_post <- sales_pre + 300 + rnorm(N, sd = 3000) + used * tau
f0  <- lm(sales_post ~ offered)                          # unadjusted, for comparison
round(c(coef(f0)[["offered"]], sqrt(sandwich::vcovHC(f0, type = "HC2")["offered", "offered"])), 2)
f   <- lm(sales_post ~ offered + sales_pre)
itt <- coef(f)[["offered"]]
itt_se <- sqrt(sandwich::vcovHC(f, type = "HC2")["offered", "offered"])
share <- mean(used[offered == 1]); share_se <- sqrt(share * (1 - share) / sum(offered))
implied <- itt / share
infl <- function(m)                                      # influence of each merchant on the estimate
  (sandwich::estfun(m) %*% sandwich::bread(m) / nobs(m))[, "offered"]
cov_is <- sum(infl(f) * infl(lm(used ~ offered)))        # covariance of the ITT and the share
implied_se <- sqrt(itt_se^2 / share^2 + itt^2 * share_se^2 / share^4 -
                   2 * itt * cov_is / share^3)           # delta method
round(c(itt = itt, itt_se = itt_se, share = share, implied = implied, se = implied_se,
        lo = implied - qnorm(0.975) * implied_se, hi = implied + qnorm(0.975) * implied_se,
        rel = implied / mean(sales_pre[used == 1])), 4)
```

The share of invited merchants who switch the assistant on is 13.5% (0.1353). Controlling for month-1 sales, the ITT of the invitation is USD 176.04 (SE 43.01); without the control it is USD 157.08 (SE 116.10), with an interval wide enough to cover zero: month-1 sales absorb most of the outcome noise, for the same reason as in Section 4.2. The implied effect on users is $176.04/0.1353$, that is, USD 1,301.13 (standard error 316.42 by the delta method, which includes the covariance of the ITT and the share, because both are computed from the same invited merchants; 95% interval [680.95, 1,921.30]), about 5.40% of the users' average month-1 sales. In the DGP the mean effect on users is USD 1,200. This ratio is the ITT divided by the share of adopters described in Section 4.3: merchants not invited cannot use the assistant, so the invited merchants who switch it on are the compliers, and the ratio has the same form as the Wald estimate with the invitation as the instrument and use as the treatment, except that the numerator is replaced by the ITT controlling for month-1 sales. Under one-sided noncompliance, the LATE of Chapter 20 is exactly the average effect on users.

### 6.8 Interaction Terms: the Linear Model, Bins, and Common Support

Aurora gives a sales-analytics tool at random to half of 12,000 merchants, recruited evenly over 0 to 60 months on the platform. The true effect of the tool on next-month sales depends only on months on the platform $x$: $\tau(x) = 1500 - 1.5(x - 20)^2$ USD, which averages USD 900, is largest at 20 months, and turns negative after about 52 months. The analyst divides time on the platform into three bins in advance, with boundaries at 20 and 40 months. The code block below first estimates the linear interaction model and then computes the binning estimates; it ends with a variant in which the merchants, the sales noise, and the random draw are the same, but merchants with 40 months or more are not eligible for the tool.

```r
tau_x <- function(x) 1500 - 1.5 * (x - 20)^2             # true effect at tenure x, USD
gen_X <- function(N = 12000) {
  tenure <- runif(N, 0, 60)                              # months on the platform
  tool   <- sample(rep(0:1, N / 2))                      # half get the tool, at random
  y0     <- 18000 + 60 * tenure + rnorm(N, sd = 3000)    # monthly sales without the tool, USD
  data.frame(tenure, tool, y0, sales = y0 + tool * tau_x(tenure))
}
effect_at <- function(f, x) {                            # b1 + b3 x and its standard error
  b <- coef(f); V <- sandwich::vcovHC(f, type = "HC2"); d <- "tool"; dx <- "tool:tenure"
  data.frame(x, est = b[[d]] + b[[dx]] * x,
             se = sqrt(V[d, d] + x^2 * V[dx, dx] + 2 * x * V[d, dx]))
}
bin_effects <- function(y, d, x, breaks) {
  k <- cut(x, breaks, include.lowest = TRUE, labels = FALSE)
  t(sapply(seq_len(length(breaks) - 1), function(q) {
    s <- k == q; mid <- mean(breaks[q + 0:1]); n <- c(sum(d[s]), sum(1 - d[s]))
    if (min(n) < 2) return(c(mid = mid, treated = n[1], control = n[2], est = NA, se = NA))
    f <- lm(y ~ d * z, data = data.frame(y = y[s], d = d[s], z = x[s] - mid))
    c(mid = mid, treated = n[1], control = n[2], est = coef(f)[["d"]],
      se = sqrt(sandwich::vcovHC(f, type = "HC2")["d", "d"]))
  }))
}
set.seed(161401); X <- gen_X()
fit <- lm(sales ~ tool * tenure, data = X)               # tool, tenure and their product
coef(fit); effect_at(fit, c(0, 10, 30, 50, 60))
coef(lm(sales ~ tool * I(tenure - 30), data = X))        # tenure centred at 30 months
coef(lm(sales ~ tool + tool:tenure, data = X))           # the term tenure left out
br <- c(0, 20, 40, 60)                                   # bins fixed in advance
bin_effects(X$sales, X$tool, X$tenure, br)
linearity_test(X$sales, X$tool, X$tenure, br)            # Wald test of a linear effect
# variant: merchants with 40 months or more cannot get the tool
V <- data.frame(tenure = X$tenure, tool = ifelse(X$tenure < 40, X$tool, 0))
V$sales <- X$y0 + V$tool * tau_x(V$tenure)
effect_at(lm(sales ~ tool * tenure, data = V), c(0, 10, 30, 50, 60))
bin_effects(V$sales, V$tool, V$tenure, br)
```

`linearity_test` is the Wald test of Section 4.9, a helper function not listed here. In the linear interaction model, the coefficient on the tool is 1,897.68 (SE 110.20), the coefficient on months on the platform is 60.25 (SE 2.19), and the coefficient on the product term is −31.02 (SE 3.18). The effects at different points are as follows, in USD; the probability limits are computed exactly from Theorem 5.

| Months on the platform | True effect | Probability limit of the linear model | Linear model (SE) | Bin estimate (SE) | Variant: linear model (SE) | Variant: bin estimate (SE) |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 900 | 1,800 | 1,897.68 (110.20) | | 1,425.60 (120.81) | |
| 10 | 1,350 | 1,500 | 1,587.52 (84.09) | 1,321.74 (94.57) | 1,385.18 (85.78) | 1,321.74 (94.57) |
| 30 | 1,350 | 900 | 967.20 (54.81) | 1,460.66 (94.37) | 1,304.35 (70.64) | 1,460.66 (94.37) |
| 50 | 150 | 300 | 346.88 (83.93) | 110.04 (94.53) | 1,223.52 (136.97) | No treated merchants |
| 60 | −900 | 0 | 36.72 (110.02) | | 1,183.10 (178.04) | |

![The effect of the tool on next-month sales against months on the platform. Left panel: every merchant can get the tool; right panel: merchants with 40 months or more cannot get it. The black solid line is the true effect, the navy dashed line and the shaded band are the linear interaction model with its pointwise 95% confidence band, and the orange points and vertical bars are the estimates of the three bins with 95% intervals. The bars at the bottom count the merchants in each 5-month interval, with the tool in the upper row and without the tool in the lower row; in the shaded area of the right panel, no merchant has the tool.](assets/fig/fig_18_marginal_effect.svg)

Take first the case in which every merchant can get the tool. Every estimate is within two standard errors of its own probability limit, so the problem is not sampling error but the line itself. The 95% interval at 0 months is [1,681.70, 2,113.67] and excludes the truth of 900; at 60 months it is [−178.91, 252.35] and excludes the truth of −900. A platform guided by the line would put the newest merchants first and would not see that the oldest merchants lose, and both judgments are wrong. All three bin estimates are within two standard errors of the truth; their probability limits are USD 1,300, 1,300, and 100, each USD 50 away from the truth, which is the approximation error of a line within a bin. The Wald statistic of the linearity test is 85.22 (4 restrictions), and a linear effect is rejected.

The rules of Section 3.10 can also be checked one by one. With months on the platform centered at 30, the coefficient on the tool becomes 967.20 (SE 54.81), exactly the effect at 30 months in the table, and the coefficient on the product term is still −31.02. Without the separate term for months on the platform, the coefficient on the product term becomes 29.24 (SE 2.31), which equals the sum of the coefficients on months on the platform and on the product term (the difference in the last digit from 60.25 minus 31.02 is rounding), with exactly the opposite sign.

The variant changes only the eligibility rule, yet the line gives a different answer: the coefficient on the product term is −4.04 (SE 4.49), not significant, and the tool appears to bring every merchant about USD 1,300. The estimate at 60 months is USD 1,183.10 with a 95% interval of [834.16, 1,532.05], and the truth is USD −900. The interval reflects only the sampling error of the line itself, not the extrapolation: none of the 4,025 merchants with 40 months or more received the tool, and the fitted line of the treated group comes entirely from merchants with less than 40 months. The binning estimator reports no number in the third bin, and the reader sees at a glance where the data stop.

### 6.9 A Covariate with Missing Values: Several Approaches against the Truth

Return to the hands-on onboarding, with a smaller dataset and a single confounder. Of 2,000 merchants, about half took part in the onboarding. Next-month sales $Y_i$ (thousand USD) depend on participation $D_i$ and on the operating-capability score $X_i$: the true effect of the onboarding is 1.00, and each additional point of the score raises sales by 2.00. The account managers favor merchants with high scores: the average score of participants is 0.8 higher than that of non-participants, which is equivalent to a probability of being picked that is a logit function of the score. The regression without the score therefore converges to $1 + 2\times0.8$, that is, 2.60. The score comes from a questionnaire that is sent out at the end of the next month and asks about the situation before the onboarding began. In the code, `miss` lists four answering rules: every merchant answers with the same probability, six in ten (`mcar`); the probability rises with sales only (`mar`); with the score only (`on_x`); with both sales and the score (`both`). The first two satisfy A6, and the last two do not.

```r
miss <- list(mcar = function(y, x) rep(0.6, length(y)),              # Pr(r = 1 | y, d, x)
             mar  = function(y, x) plogis(0.5 + 0.4 * (y - 20.5)),
             on_x = function(y, x) plogis(0.5 + x),
             both = function(y, x) plogis(0.5 + 0.4 * (y - 20.5) + x))
gen_R <- function(n, pr) {
  d <- rbinom(n, 1, 0.5)                                 # took part in the onboarding
  x <- 0.8 * (d - 0.5) + rnorm(n)                        # score; equivalent to Pr(d = 1 | x) = plogis(0.8 * x)
  y <- 20 + 1 * d + 2 * x + rnorm(n, sd = 3)             # sales in the month after, thousand USD
  r <- rbinom(n, 1, pr(y, x))
  data.frame(y, d, x = ifelse(r == 1, x, NA), r, x_full = x)
}
ols <- function(y, X) {                                  # coefficient of column 2 and its HC2 standard error
  A <- solve(crossprod(X)); b <- drop(A %*% crossprod(X, y)); e <- drop(y - X %*% b)
  h <- rowSums((X %*% A) * X)
  c(est = b[2], se = sqrt((A %*% crossprod(X * (e / sqrt(1 - h))) %*% A)[2, 2]))
}
simple_fits <- function(z) {
  k <- z$r == 1; xm <- ifelse(k, z$x, mean(z$x[k]))
  rbind(full = ols(z$y, cbind(1, z$d, z$x_full)), no_x = ols(z$y, cbind(1, z$d)),
        cc = ols(z$y[k], cbind(1, z$d, z$x)[k, ]), mean = ols(z$y, cbind(1, z$d, xm)),
        indicator = ols(z$y, cbind(1, z$d, xm, !k)))
}
```

`simple_fits` returns, in this order, the regression when every score is recorded, the regression without the score, the complete cases, mean imputation, and the missing-data indicator. The functions `ipw` and `mi` below implement the weighting and the multiple imputation of Section 4.10: in `ipw`, `g` and `u` are $g_i$ and the residual from the regression of $g_i$ on $s_i$, the score of the logit in Section 4.10, not the capability score; `mi` first draws the parameters, then the missing scores, and finally combines by Theorem 8. The predictive model is a normal linear model; in the design of this example, $X_i$ given $(D_i, Y_i)$ follows exactly such a model.

```r
ipw <- function(z) {
  Q <- cbind(1, z$y, z$d); p <- glm.fit(Q, z$r, family = binomial())$fitted.values   # Pr(r = 1 | y, d)
  w <- z$r / p; X <- cbind(1, z$d, ifelse(z$r == 1, z$x, 0))
  A <- solve(crossprod(X * w, X)); b <- drop(A %*% crossprod(X * w, z$y))
  g <- X * (w * drop(z$y - X %*% b))                     # weighted normal equations, zero when r = 0
  u <- lm.fit(Q * (z$r - p), g)$residuals                # residual on the score of the logit
  V <- function(m) sqrt((A %*% crossprod(m) %*% A)[2, 2])
  c(est = b[2], se = V(u), se_known = V(g))
}
mi <- function(z, M, use_y = TRUE) {
  k <- z$r == 1; Q <- cbind(1, z$d, if (use_y) z$y)
  G <- solve(crossprod(Q[k, ])); g <- drop(G %*% crossprod(Q[k, ], z$x[k]))
  rss <- sum((z$x[k] - Q[k, ] %*% g)^2); C <- t(chol(G)); df <- sum(k) - ncol(Q)
  one <- function(l) {
    s <- sqrt(rss / rchisq(1, df)); gl <- g + s * drop(C %*% rnorm(ncol(Q)))   # draw the parameters
    x <- z$x; x[!k] <- drop(Q[!k, ] %*% gl) + s * rnorm(sum(!k))               # then the missing scores
    ols(z$y, cbind(1, z$d, x))
  }
  a <- sapply(seq_len(M), one); W <- mean(a["se", ]^2); B <- var(a["est", ])   # within, between
  c(est = mean(a["est", ]), se = sqrt(W + (1 + 1 / M) * B), within = W, between = B,
    single = a[["est", 1]], single_se = a[["se", 1]])
}
set.seed(161501); z <- gen_R(2000, miss$mar); sum(z$r)
round(rbind(simple_fits(z), ipw = ipw(z)[1:2], mi_no_y = mi(z, 20, use_y = FALSE)[1:2],
            mi = mi(z, 20)[1:2]), 3)
```

In one sample under the answering rule `mar`, 1,176 of the 2,000 merchants answer. The estimates of the onboarding effect are as follows; the truth is 1.00.

| Approach | Estimate (thousand USD) | SE | 95% interval |
|---|---:|---:|---|
| Every score recorded (not available in practice) | 0.995 | 0.145 | [0.711, 1.279] |
| Score left out | 2.634 | 0.161 | [2.319, 2.949] |
| Complete cases | 0.859 | 0.174 | [0.519, 1.199] |
| Mean imputation | 2.017 | 0.164 | [1.695, 2.339] |
| Mean imputation plus missing-data indicator | 1.293 | 0.137 | [1.024, 1.561] |
| Weighting by the recording probability | 0.858 | 0.278 | [0.314, 1.402] |
| Multiple imputation, imputation model without $Y_i$ | 1.906 | 0.183 | [1.547, 2.265] |
| Multiple imputation, imputation model with $Y_i$ | 0.934 | 0.167 | [0.608, 1.261] |

One sample cannot separate bias from sampling error: the interval of the complete cases covers the truth as well. Where each approach converges in large samples can be computed exactly, by numerical integration over the two normal errors, with no simulation error.

| Approach | `mcar` | `mar` | `on_x` | `both` |
|---|---:|---:|---:|---:|
| Score left out | 2.60 | 2.60 | 2.60 | 2.60 |
| Complete cases | 1.00 | 0.81 | 1.00 | 0.83 |
| Mean imputation | 1.70 | 2.03 | 1.87 | 2.27 |
| Mean imputation plus missing-data indicator | 1.70 | 1.27 | 1.56 | 1.11 |
| Weighting by the recording probability | 1.00 | 1.00 | 1.14 | 1.45 |
| Multiple imputation, imputation model without $Y_i$ | 1.64 | 1.93 | 1.79 | 2.18 |
| Multiple imputation, imputation model with $Y_i$ | 1.00 | 1.00 | 1.13 | 1.40 |
| Multiple imputation with $Y_i$: coverage of the 95% interval | 0.95 | 0.95 | about 0.87 | below 0.4 |

The last row comes from a Monte Carlo with 20,000 replications per rule, each with 2,000 merchants and 20 imputations. Four points can be read from the table. First, only the complete cases and the two methods that rely on A6 recover the truth under some of the rules, and each has its own condition. Under `mar`, the complete cases are too low while weighting and multiple imputation are correct; under `on_x` the reverse holds, the complete cases are correct while weighting and multiple imputation are too high, because A6 fails. No approach is correct under all four rules, and under `both` no approach is correct. Second, mean imputation, the missing-data indicator, and imputation without $Y_i$ are too high under all four rules, and the values 1.70, 1.70, and 1.64 under `mcar` are exactly those given by the formulas of Theorem 7. The 1.11 of the missing-data indicator under `both` is the closest to the truth, but only by coincidence: among the merchants that answered the bias is downward, among those that did not the omitted score biases the estimate upward, and the two offset each other; under `on_x` the value is 1.56. Third, weighting and multiple imputation are both correct under `mar`, but their precision differs a great deal: the Monte Carlo standard deviation is about 0.3 for the former and about 0.17 for the latter, because merchants with low sales rarely answer and the few that do get large weights. Fourth, the combining rule cannot be skipped: under `mar`, when a single imputation is analyzed as if it were real data, the coverage of the 95% interval is 0.88, and with the combination of Theorem 8 it is 0.95.

A researcher has only one dataset and cannot see which column it belongs to. Both `mar` and `on_x` make answering correlated with sales, yet the two rules call for opposite methods. Before choosing a method, one must argue what determines whether a merchant answers.

## 7 Failure Modes and Robustness

The first kind of failure is that the treatment is unclear. Gaining the tool, opening the tool, accepting a recommendation, and following a recommendation are different interventions. If a paper says "AI adoption" in its motivation while the variable only records access, the conclusion must narrow to an assignment effect.

The second kind of failure is temporal misalignment. Using firm size, review score, or engagement updated after treatment as controls will control a mechanism, manufacture selection, or control a mechanism and manufacture selection at the same time. Building a table of variable timestamps usually prevents error better than running another set of fixed effects.

The third kind of failure is a mismatch between the unit and the randomization level. If the policy is randomized by city while the regression treats millions of users as independent observations, the standard errors will be severely understated. The unit of analysis can be finer than the randomization unit, but inference must respect the assignment dependence.

The fourth kind of failure is treating balance, placebo, or pre-trend as proof of the assumptions. These diagnostics can reveal obvious implementation errors, but they cannot verify all unobserved counterfactuals. A research report should separate design evidence, diagnostic evidence, and untestable assumptions.

The fifth kind of failure is mechanism overclaim. Treatment changes the mediator and the mediator predicts the outcome, which provides only mechanism-consistency evidence. Identifying mediation requires extra assignment, sequential ignorability (given the pre-treatment covariates, the treatment is as good as random, and given the treatment and the same covariates, so is the mediator), or other structural constraints.

The sixth kind of failure is settling the design after seeing the results. If, on observational data, one swaps the propensity model, the covariates, or the trimming rule and glances at the estimate each time, the design that finally remains is a design picked by the results, and the reported standard errors no longer have their original meaning. The only remedy is the one in Section 4.7: the design stage does not open the outcomes, the plan is fixed first, and every analysis outside the plan is labeled.

The seventh kind of failure is not checking magnitudes. At the summary stage, divide the ITT by the share of the assigned units that are actually affected, $\pi_{\mathrm{aff}}$, and see whether the implied individual effect $\text{ITT}/\pi_{\mathrm{aff}}$ is absurd: if only a small fraction of units actually used the treatment, yet the ITT is of the same order of magnitude as these units' own outcomes, the first thing to suspect is the design; writing up a mechanism is not the answer. Because an IV design names the channel, it is easier to judge whether its magnitude is plausible; an IV coefficient too large to make economic sense, or far larger than the OLS coefficient, is a warning that the only-through condition may fail (see Atanasov and Black 2021, pp. 1273, 1298). The ratio of the ITT to the affected share is the average effect on the affected units only under two conditions: assignment affects the outcome only through use, and those not assigned cannot use the treatment; the simulation of Section 6.7 satisfies both by construction, and in a real study both have to be argued. The check in Section 6.7 passed, with an implied effect of about 5.40% of users' monthly sales; but the 95% interval from the same run runs from USD 680.95 to USD 1,921.30, so a magnitude check can only rule out absurdity in the order of magnitude and cannot pin the effect down. Section 6.7 also demonstrates only a check that passes, not a check that raises an alarm.

The eighth kind of failure is a mismatch in the level of analysis. When a merchant-level experiment is used to answer a platform-level question, and part of the merchant-level gain consists of orders diverted from other merchants in the same category, the gain no longer holds once aggregated to the platform; conversely, a negative regional effect does not show that every adopting firm is cutting jobs (Section 2.1). Whatever level the estimate is made at, that is the only level at which the conclusion should be stated.

The ninth kind of failure is taking the coefficient on a product term as the whole answer about effect modification. Three forms are common. The moderator is measured after treatment, and the comparison within groups becomes the bad control of Theorem 2. The effect first rises and then falls, or a stretch has no treated units, and the line still delivers coefficients and a confidence band (Section 6.8). Only the treatment was randomized, yet the conclusion says that the moderator changes the effect (Theorem 4). The remedy is to fix the moderators, the scale, and the bins in the plan, to report the whole marginal-effect curve, and to show the distribution of $X_i$ in the two groups.

The tenth kind of failure is handling missing values without saying so. Many regression programs drop rows with missing values by default, and it is up to the researcher to report which units were dropped and how many. Mean imputation and the missing-data indicator preserve the sample size, but when the covariate is a confounder, the two approaches are biased even if values are missing completely at random (Theorem 7); an imputation model that omits the outcome has the same consequence; and when a single imputation is treated as real data, the interval is too narrow (Section 6.9). Each approach corresponds to an assumption about the missing-data mechanism, and the assumption has to be written down and argued, because the data cannot test MAR.

Last is external validity. Aurora identifies the short-run effect for eligible pilot merchants; it does not automatically answer the equilibrium consequences of all merchants, a mature version, or a whole-market rollout. Population, version, and horizon are all part of the estimand, not a range that the last sentence of the results section may freely widen; generalizing to the target population requires the assumptions of Theorem 3 and a statement of which effect modifiers have been observed.

Threading these problems together, the core discipline of research design is a single sentence: first state where the counterfactual comes from, then decide which estimator to summarize the counterfactual with. When the design is unclear, more controls, fancier machine learning, and smaller p-values will not fill in the missing counterfactual.

Once a design is chosen, the design-by-design checklists and the reporting standards are in Section 5 of Chapter 37.

## 8 Further Reading

::: {.readings}
Required reading, in the suggested order:

- Rubin (1974). Uses potential outcomes to write the causal question as a missing-counterfactual problem.
- Rubin (2008, *Annals of Applied Statistics*). Design before analysis: a design stage that does not see outcomes, the hypothetical randomized experiment, and the decision makers behind assignment; the source of Section 2 and Section 4.7 of this chapter.
- Athey and Imbens (2017). Places identification strategies in the whole landscape of applied econometrics.
- Imbens (2020). Compares the applicable boundaries of potential outcomes and DAGs.
- Hernán and Robins (2020). Builds a complete research-design language from the target trial, time-varying treatment, and causal diagrams.

Further reading:

- Angrist and Pischke (2009). Explains empirical design through institutional variation and the experimental ideal.
- Imbens and Rubin (2015). Treats assignment mechanisms, randomization inference, and observational designs systematically.
- Cochran (1965, *JRSS A*). The planning of observational studies, and the question of how the study would be done if an experiment were possible.
- Rubin (2005, *JASA*). A classification of assignment mechanisms, and why conditioning on a post-treatment variable goes wrong; Sections 2.4 and 3.3 of this chapter.
- Rubin (2007, *Statistics in Medicine*) and Bind and Rubin (2019, *Statistical Methods in Medical Research*). Design workflows that embed an observational study in a hypothetical randomized experiment.
- Hernán and Robins (2016, *American Journal of Epidemiology*). Using observational data to emulate a target trial when no randomized trial is available.
- Lord (1967, *Psychological Bulletin*) and Holland and Rubin (1983). The original statement of Lord's paradox and its causal reading; Section 3.2 of this chapter.
- Atanasov and Black (2016, *Critical Finance Review*; 2021, *Management Science*). Shock-based designs and pre-treatment balance; Section 3.7 of this chapter.
- Stuart, Cole, Bradshaw and Leaf (2011, *JRSS A*). Using the propensity score for entering the sample to assess whether trial results generalize; Section 3.9 of this chapter.
- Acemoglu and Restrepo (2020, *JPE*) and Dixon, Hong and Wu (2021, *Management Science*). Robot studies at the regional and at the firm level, a contrast in the level of analysis; Section 2.1 of this chapter.
- Baker et al. (2026, *JEL*). A practitioner's guide to DiD: fix the target parameter first, then choose the estimator.
- Olken (2015, *JEP*). The promises and perils of pre-analysis plans.
- VanderWeele (2009, *Epidemiology*). The distinction between effect modification and interaction; Section 3.10 of this chapter.
- Brambor, Clark and Golder (2006, *Political Analysis*) and Hainmueller, Mummolo and Xu (2019, *Political Analysis*). How to specify and read the linear interaction model, and how to check linearity and common support; Sections 3.10 and 4.9 of this chapter.
- Ai and Norton (2003, *Economics Letters*). Interaction terms in logit and probit models; Section 3.10 of this chapter and Section 3.3 of Chapter 14.
- Rubin (1976, *Biometrika*) and Little and Rubin (2019). The definitions of the missing-data mechanisms, and the textbook on missing data; Section 3.11 of this chapter.
- Jones (1996, *JASA*). The bias of the missing-indicator method; Section 3.11 of this chapter.
- Wooldridge (2007, *Journal of Econometrics*) and Seaman and White (2013, *Statistical Methods in Medical Research*). Inverse probability weighting for missing data; Section 4.10 of this chapter.
- Rubin (1987), Meng (1994, *Statistical Science*), and van Buuren and Groothuis-Oudshoorn (2011, *Journal of Statistical Software*). The combining rules of multiple imputation, the compatibility of the imputation model with the analysis model, and chained equations with the R package mice; Section 4.10 of this chapter.
- Abrevaya and Donald (2017, *Review of Economics and Statistics*). A GMM approach to missing regressors; Section 4.10 of this chapter.
:::

::: {.apa-refs}
- Abrevaya, J., & Donald, S. G. (2017). A GMM approach for dealing with missing data on regressors. *The Review of Economics and Statistics, 99*(4), 657-662. https://doi.org/10.1162/REST_a_00645
- Acemoglu, D., & Restrepo, P. (2020). Robots and jobs: Evidence from US labor markets. *Journal of Political Economy, 128*(6), 2188-2244. https://doi.org/10.1086/705716
- Ai, C., & Norton, E. C. (2003). Interaction terms in logit and probit models. *Economics Letters, 80*(1), 123-129. https://doi.org/10.1016/S0165-1765(03)00032-6
- Angrist, J. D., & Pischke, J.-S. (2009). *Mostly harmless econometrics: An empiricist's companion*. Princeton University Press. https://doi.org/10.1515/9781400829828
- Atanasov, V., & Black, B. (2016). Shock-based causal inference in corporate finance and accounting research. *Critical Finance Review, 5*(2), 207-304. https://doi.org/10.1561/104.00000036
- Atanasov, V., & Black, B. (2021). The trouble with instruments: The need for pretreatment balance in shock-based instrumental variable designs. *Management Science, 67*(2), 1270-1302. https://doi.org/10.1287/mnsc.2019.3510
- Athey, S., & Imbens, G. W. (2017). The state of applied econometrics: Causality and policy evaluation. *Journal of Economic Perspectives, 31*(2), 3-32. https://doi.org/10.1257/jep.31.2.3
- Baker, A., Callaway, B., Cunningham, S., Goodman-Bacon, A., & Sant'Anna, P. H. C. (2026). Difference-in-differences designs: A practitioner's guide. *Journal of Economic Literature, 64*(2), 498-557. https://doi.org/10.1257/jel.20251650
- Bind, M.-A. C., & Rubin, D. B. (2019). Bridging observational studies and randomized experiments by embedding the former in the latter. *Statistical Methods in Medical Research, 28*(7), 1958-1978. https://doi.org/10.1177/0962280217740609
- Brambor, T., Clark, W. R., & Golder, M. (2006). Understanding interaction models: Improving empirical analyses. *Political Analysis, 14*(1), 63-82. https://doi.org/10.1093/pan/mpi014
- Cochran, W. G. (1965). The planning of observational studies of human populations. *Journal of the Royal Statistical Society: Series A (General), 128*(2), 234-266. https://doi.org/10.2307/2344179
- Dixon, J., Hong, B., & Wu, L. (2021). The robot revolution: Managerial and employment consequences for firms. *Management Science, 67*(9), 5586-5605. https://doi.org/10.1287/mnsc.2020.3812
- Hainmueller, J., Mummolo, J., & Xu, Y. (2019). How much should we trust estimates from multiplicative interaction models? Simple tools to improve empirical practice. *Political Analysis, 27*(2), 163-192. https://doi.org/10.1017/pan.2018.46
- Hernán, M. A., & Robins, J. M. (2016). Using big data to emulate a target trial when a randomized trial is not available. *American Journal of Epidemiology, 183*(8), 758-764. https://doi.org/10.1093/aje/kwv254
- Hernán, M. A., & Robins, J. M. (2020). *Causal inference: What if*. Chapman & Hall/CRC.
- Holland, P. W., & Rubin, D. B. (1983). On Lord's paradox. In H. Wainer & S. Messick (Eds.), *Principals of modern psychological measurement: A festschrift for Frederic M. Lord* (pp. 3-25). Lawrence Erlbaum.
- Imbens, G. W. (2020). Potential outcome and directed acyclic graph approaches to causality: Relevance for empirical practice in economics. *Journal of Economic Literature, 58*(4), 1129-1179. https://doi.org/10.1257/jel.20191597
- Imbens, G. W., & Rubin, D. B. (2015). *Causal inference for statistics, social, and biomedical sciences: An introduction*. Cambridge University Press. https://doi.org/10.1017/CBO9781139025751
- Jones, M. P. (1996). Indicator and stratification methods for missing explanatory variables in multiple linear regression. *Journal of the American Statistical Association, 91*(433), 222-230. https://doi.org/10.1080/01621459.1996.10476680
- Little, R. J. A., & Rubin, D. B. (2019). *Statistical analysis with missing data* (3rd ed.). Wiley. https://doi.org/10.1002/9781119482260
- Lord, F. M. (1967). A paradox in the interpretation of group comparisons. *Psychological Bulletin, 68*(5), 304-305. https://doi.org/10.1037/h0025105
- Meng, X.-L. (1994). Multiple-imputation inferences with uncongenial sources of input. *Statistical Science, 9*(4), 538-558. https://doi.org/10.1214/ss/1177010269
- Olken, B. A. (2015). Promises and perils of pre-analysis plans. *Journal of Economic Perspectives, 29*(3), 61-80. https://doi.org/10.1257/jep.29.3.61
- Rubin, D. B. (1974). Estimating causal effects of treatments in randomized and nonrandomized studies. *Journal of Educational Psychology, 66*(5), 688-701. https://doi.org/10.1037/h0037350
- Rubin, D. B. (1976). Inference and missing data. *Biometrika, 63*(3), 581-592. https://doi.org/10.1093/biomet/63.3.581
- Rubin, D. B. (1987). *Multiple imputation for nonresponse in surveys*. Wiley. https://doi.org/10.1002/9780470316696
- Rubin, D. B. (2005). Causal inference using potential outcomes: Design, modeling, decisions. *Journal of the American Statistical Association, 100*(469), 322-331. https://doi.org/10.1198/016214504000001880
- Rubin, D. B. (2007). The design versus the analysis of observational studies for causal effects: Parallels with the design of randomized trials. *Statistics in Medicine, 26*(1), 20-36. https://doi.org/10.1002/sim.2739
- Rubin, D. B. (2008). For objective causal inference, design trumps analysis. *The Annals of Applied Statistics, 2*(3), 808-840. https://doi.org/10.1214/08-aoas187
- Seaman, S. R., & White, I. R. (2013). Review of inverse probability weighting for dealing with missing data. *Statistical Methods in Medical Research, 22*(3), 278-295. https://doi.org/10.1177/0962280210395740
- Stuart, E. A., Cole, S. R., Bradshaw, C. P., & Leaf, P. J. (2011). The use of propensity scores to assess the generalizability of results from randomized trials. *Journal of the Royal Statistical Society: Series A, 174*(2), 369-386. https://doi.org/10.1111/j.1467-985x.2010.00673.x
- van Buuren, S., & Groothuis-Oudshoorn, K. (2011). mice: Multivariate imputation by chained equations in R. *Journal of Statistical Software, 45*(3), 1-67. https://doi.org/10.18637/jss.v045.i03
- VanderWeele, T. J. (2009). On the distinction between interaction and effect modification. *Epidemiology, 20*(6), 863-871. https://doi.org/10.1097/EDE.0b013e3181ba333c
- Wooldridge, J. M. (2007). Inverse probability weighted estimation for general missing data problems. *Journal of Econometrics, 141*(2), 1281-1301. https://doi.org/10.1016/j.jeconom.2007.02.002
:::
