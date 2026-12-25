---
title: "Digital Experimentation"
subtitle: "Designing A/B Tests That Can Actually Detect What Matters"
seriesline: "Foundations of Information Systems Economics · Chapter 27"
series: "Foundations of Information Systems Economics: Empirical Methods for Information Systems Economics"
sidebartitle: "Foundations of Information Systems Economics"
sidebarsub: "Empirical Methods for Information Systems Economics"
chapterlabel: "Chapter 27 · Digital Experimentation"
---

## Introduction

Lumen's new feature is assigned by a coin flip, and at the start of the experiment the treatment and control groups balance almost impeccably. Two weeks in, the estimate is positive but not significant. The product manager says "no effect," the analyst says "let it run a few more days," and the dashboard gets checked once a day, until one afternoon the $p$ value finally drops below 0.05 and the team declares victory. Randomization worked the whole time, yet the conclusion lost its promised error rate somewhere in the wait for significance.

Experiments spare you from selection bias, but not from the responsibility of design. When the sample is too small, "not significant" may mean only that the experiment cannot see an effect large enough to matter commercially. When the metric is too noisy, even a flood of traffic gets burned for nothing. And repeated peeking, cherry-picking metrics, and after-the-fact slicing of the population can reliably manufacture good news out of pure noise. Random assignment answers "can we compare without bias," while power, variance, and the stopping rule answer "how much information does this particular comparison carry."

This chapter follows Lumen's decision process. The MDE forces the team to state, before the experiment starts, how small a lift is worth detecting. CUPED uses pre-treatment information to cut noise without stealing any post-treatment variable. Sequential methods reconcile continuous monitoring with a pre-committed error rate. Finally we check a problem that randomization cannot automatically remove: whether treatment and control are fighting over the same pool of delivery capacity or transactions. If they are, the individual-level A/B test still answers some question without bias, only that question need not be "what happens when we roll out to everyone." Chapter 28 takes up that piece.

Sections 3.7 to 3.9 then treat the assignment mechanism, covariate adjustment, noncompliance and the pre-analysis plan as parts of the design, and Section 6.6 runs each of them on a new Lumen experiment.

## 1 A Misread Null Result

::: {.case}
Lumen is a fictional delivery-marketplace platform. The product team has built a new checkout redesign and wants to know whether it lifts user spending. We tell the case with simulated data, whose advantage is that the true effect is fully known, so that the consequence of every design choice can be reconciled against the truth, a teaching condition that a real experiment can never grant. The outcome $Y$ is a user's revenue over the next two weeks. It is noisy: the mean is about 5 dollars but the standard deviation is 6 dollars. The simulated revenue is normally distributed; real platform revenue is heavier-tailed still, with a handful of heavy users accounting for most of the spending. This is exactly the situation Lewis and Rao (2015) document in advertising experiments, where the signal you are looking for is drowned in enormous user-level noise.

The true effect of the new checkout page is to lift revenue by 2%, that is, to add 0.10 on a baseline of 5. This is a genuine, worth-shipping improvement. The team runs the experiment at a size that sounds perfectly reasonable: 15,000 users per arm, treatment on the new page, control on the old, for two weeks.
:::

The experiment finishes and the team runs the most standard analysis: subtract the control group's mean revenue from the treatment group's and run a $t$ test. The difference is 0.059 with a standard error of 0.069, so $t = 0.86$ and $p = 0.392$. That $p$ value is nowhere near the 0.05 line. The product manager takes one look, and the conclusion writes itself: the redesign has no effect, do not ship, move the team onto something else.

The trouble is that we know the truth. The real effect is 0.10, an honest 2% lift, and this experiment missed it completely. Where did things go wrong? Not in identification, since random assignment was perfect. Not in the analysis, since the $t$ test was done correctly. The fault is that the experiment was doomed from the start never to see what it was looking for. With 15,000 per arm and noise this large, the experiment's MDE at 80% power is 0.194, a 3.9% lift, nearly twice the true effect. The real 2% effect sits well below that threshold, and the experiment's power against it is only 0.303. In other words, even if the effect is entirely real, this experiment has only a three-in-ten chance of returning a significant result. Verifying by simulation, rerunning this design many times, indeed only 30.6% of the experiments reject the null, agreeing tightly with the theoretical 0.303.

This is the first, and the most common, error the chapter guards against: reading the null result of an underpowered experiment as evidence of "no effect." $p = 0.392$ does not say the redesign is useless, it says the experiment was too small to see clearly. To detect the true 2% effect at 80% power, each arm needs about 56,500 users, nearly four times the actual investment. Section 3 will derive the formulas for MDE and sample size so that this kind of accident can be computed away before the experiment even starts. Section 6 will show that this same 15,000-user dataset, once run through the CUPED of Section 3.2, has its noise cut in half, letting the missed effect reappear.

## 2 The Economic Model and the Estimand

The nice thing about a randomized experiment is that the estimand and the identification are so simple they barely need saying, but precisely because they are simple, it is easy to rush past the parts that should be said clearly. This section sets the language straight, with the emphasis on the variance of the experimental estimator, because all of the design effort in the rest of the chapter is aimed at that variance.

We keep the potential outcomes of Chapter 17. User $i$ has two potential revenues: $Y_i(1)$ is the revenue realized if assigned to the new page, $Y_i(0)$ is the revenue under the old page, and the individual effect is $\tau_i = Y_i(1) - Y_i(0)$. The experiment splits users at random into two groups, the treatment indicator $D_i \in \{0, 1\}$ is decided by a coin flip, and the observed revenue is $Y_i = D_i Y_i(1) + (1 - D_i) Y_i(0)$. The target estimand is the average treatment effect:

$$\tau = \mathbb{E}[Y_i(1) - Y_i(0)].$$

Identification is free, and this is exactly where the entire advantage of an experiment over an observational study lies. Because $D_i$ is randomly assigned, it is independent of the potential outcomes, $\big(Y_i(0), Y_i(1)\big) \perp D_i$, and so the difference in the two groups' mean observed revenue estimates $\tau$ without bias:

$$\hat\tau = \frac{1}{n_1}\sum_{i: D_i = 1} Y_i - \frac{1}{n_0}\sum_{i: D_i = 0} Y_i.$$

You need not control for any covariate, you need no assumption about confounding, randomization zeroes out selection bias in one stroke. This is the heart of design-based inference (Chapter 17): the causal conclusion rests on the random assignment that the experimenter controls, not on modeling assumptions about the world.

What really matters is the variance of this estimator, because it decides whether the experiment sees clearly or not. Under random assignment, the variance of $\hat\tau$ is

$$\text{Var}(\hat\tau) = \frac{\sigma_1^2}{n_1} + \frac{\sigma_0^2}{n_0},$$

where $\sigma_1^2$ and $\sigma_0^2$ are the variances of the potential outcomes in the two groups (Neyman's classic result). When users are viewed as a sample drawn from a large population, this is the exact variance. For design-based inference about the users at hand, the exact variance also subtracts the variance of the individual effects $\tau_i$ divided by the total sample size, so this expression becomes an upper bound, attained only under constant effects. That is why Chapter 17 calls it the conservative formula: estimated by within-group sample variances, it is slightly conservative under heterogeneous effects, an honest direction to err in. When the two arms are equal in size and similar in variance, it simplifies to $2\sigma^2 / n$, where $n$ is the per-arm sample size. The formula is frighteningly plain, yet it is the axis of the chapter: the $\sigma^2$ in the numerator is the noise in the outcome, and the $n$ in the denominator is the sample size. Whether the experiment can detect an effect turns entirely on how large the effect $\tau$ is relative to the square root of this variance.

So there are only two ways to raise an experiment's sensitivity, and the design of the whole chapter travels along these two: either grow $n$ (expensive, and with linearly diminishing returns, since the variance falls only as $1/n$), or shrink $\sigma^2$ (this is where CUPED comes in, and it can halve the noise without adding a single user). The failed experiment of Section 1 was sick precisely because $2\sigma^2/n$ was too large and $\tau$ too small, so the signal-to-noise ratio $\tau / \sqrt{2\sigma^2/n}$ was too weak for the test to reject.

To summarize: identification in a randomized experiment is free, and the difference-in-means estimates the ATE without bias and without any modeling assumption. All of the technical tension in the chapter concentrates on the variance $2\sigma^2/n$ of the estimator, and lowering it runs along two roads, adding sample and cutting variance, which the later sections take up in turn.

## 3 Identification and Design: From Power to Interference

This is the most finely analyzed section of the chapter. Unlike the earlier chapters, it does not dissect identifying assumptions (in an experiment identification is free), it dissects design: how to compute, before the experiment starts, what it can see (power and MDE), how to cut noise so it sees more clearly (CUPED), how to hold the test level under continuous monitoring (sequential testing), and how to estimate the right thing even when units interfere with one another (cluster and switchback). The logic moves from shallow to deep, each subsection solving a new problem exposed by the one before.

Sections 3.7 to 3.9 turn to assignment and analysis themselves: how the assignment mechanism determines inference, when regression adjustment costs no precision, and what needs attention in noncompliance, in permutation tests for stratified designs and in the pre-analysis plan.

### 3.1 Power and MDE: The Sums You Should Do Before the Experiment Starts

The accident of Section 1 could have been avoided before the experiment ever started, just by doing some arithmetic. That arithmetic is the power analysis, and its product is the MDE.

First let us get the logic straight. We want to test the null $H_0: \tau = 0$ against the alternative $\tau \neq 0$, at level $\alpha$ (0.05 by convention), rejecting when $|\hat\tau / \text{SE}| > z_{1 - \alpha/2}$. Power is the probability $1 - \beta$ (0.80 by convention) that the test rejects the null when the true effect is in fact some $\tau$. Since $\hat\tau$ is approximately normal, centered at $\tau$ with standard deviation SE, power is approximately

$$\text{power} \approx \Phi\!\left(\frac{\tau}{\text{SE}} - z_{1 - \alpha/2}\right).$$

The formula says it plainly: for power to be high, the effect must be large enough relative to the standard error. Inverting it, setting power exactly to $1 - \beta$, gives the smallest effect detectable with that power, the MDE:

$$\text{MDE} = (z_{1 - \alpha/2} + z_{1 - \beta}) \cdot \text{SE} = (z_{1 - \alpha/2} + z_{1 - \beta}) \cdot \sigma\sqrt{\frac{2}{n}}.$$

At $\alpha = 0.05$ and power $= 0.80$, we have $z_{1 - \alpha/2} + z_{1 - \beta} = 1.96 + 0.84 = 2.80$. In Section 1, $\sigma = 6$ and $n = 15{,}000$, so SE $= 6\sqrt{2/15{,}000} = 0.0693$ and MDE $= 2.80 \times 0.0693 = 0.194$, exactly the Section 1 MDE that is nearly twice the true effect. Turning it around, replace the MDE with the effect $\tau$ you actually care about and solve for the required sample size:

$$n = \frac{2\sigma^2 (z_{1 - \alpha/2} + z_{1 - \beta})^2}{\tau^2}.$$

To detect Lumen's $\tau = 0.10$, plug $\sigma \approx 6$ into this, and each arm needs about 56,500, nearly four times the actual investment. This formula should be run once at the design stage, because it turns "is this experiment worth running" into a question that can be answered before the experiment starts.

Three implications are worth spelling out. First, sample size grows as $1/\tau^2$, so halving the effect quadruples the required sample, which is why the cost of detecting small effects rises so steeply, and why Lewis and Rao find that an informative advertising experiment can easily require more than 10 million person-weeks. Second, MDE falls only slowly, as $1/\sqrt{n}$, so piling on sample to buy sensitivity has diminishing returns, which pushes the incentive toward cutting variance. Third, a power analysis must be done before the experiment starts, since taking a nonsignificant result after the fact and computing an "observed power" is circular reasoning and utterly meaningless; the right question is always "given my sample and my noise, how large an effect could I have seen."

### 3.2 Variance Is the Enemy: CUPED

The MDE formula points its finger at $\sigma^2$: cut the variance of the outcome and you lower the MDE without adding a single user. CUPED (controlled experiment using pre-experiment data, Deng, Xu, Kohavi, and Walker 2013) is the variance-reduction tool most used across platforms, and its idea is elegant to the point of feeling like a free lunch.

The key insight is that a large part of a user's revenue during the experiment can be predicted from before the experiment ever began: a user who spent heavily in the previous two weeks probably spends heavily in these two weeks as well. That predictable variation has nothing to do with treatment, it is pure noise, and if we can subtract it off, the remaining variance shrinks. Let $X_i$ be user $i$'s pre-experiment revenue (a covariate known before the experiment begins). CUPED uses it to build an adjusted outcome:

$$Y_i^{cv} = Y_i - \theta (X_i - \bar X), \qquad \theta = \frac{\text{Cov}(Y, X)}{\text{Var}(X)}.$$

Here $\theta$ is exactly the slope of the regression of $Y$ on $X$, and $Y^{cv}$ is the residual of $Y$ after subtracting the part linearly predictable from $X$ (with a constant $\theta \bar X$ added back to keep the mean unchanged). Two properties make it work. First, unbiasedness is untouched: because random assignment guarantees that $X$ has the same distribution in both arms, $\mathbb{E}[X - \bar X]$ is zero in each, so for a given $\theta$ the difference-in-means computed on $Y^{cv}$ still estimates $\tau$ without bias (estimating $\theta$ from the same data adds only a bias of order $1/N$, as Section 3.8 explains). Second, a chunk of variance is cut away:

$$\text{Var}(Y^{cv}) = \text{Var}(Y)\,(1 - \rho^2), \qquad \rho = \text{corr}(Y, X).$$

The fraction of variance removed is exactly $\rho^2$, the square of the correlation between pre-experiment revenue and experiment-period revenue. In Lumen this correlation is about 0.69, so $\rho^2 \approx 0.48$, and nearly half the variance is cut, equivalently the variance drops to $1 - \rho^2 \approx 0.52$ times the original. Because sample size and variance enter the MDE formula equivalently, halving the variance is like doubling the sample for free: to reach the same power with CUPED you need only about 29,000 per arm rather than about 56,500, nearly a halving.

::: {.intuition}
CUPED is really something everyone has known for a long time, regression adjustment, which statisticians call ANCOVA. Regress $Y$ jointly on the treatment indicator $D$ and the pre-experiment covariate $X$, and the coefficient on $D$ is the CUPED estimate up to a term of order $1/N$ (Section 3.8). Adding $X$ absorbs the predictable part of the outcome's variation, so the coefficient on $D$ is estimated more precisely. Put differently, CUPED is not new magic, it is the old truth that "controlling for a strong predictor improves precision," applied to a randomized experiment. It shares the spirit of using the pre-period as a baseline in the DiD of Chapter 21, both cushioning the experiment-period comparison with information from before the experiment.
:::

One discipline must be kept: the covariate $X$ must take a pre-experiment value. This is CUPED's red line on the covariate, and crossing it can turn variance reduction into bias. If you adjust with a variable measured during or after the experiment (say a user's click count during the experiment), that variable may itself be affected by treatment, and subtracting it subtracts part of the treatment effect too, biasing the estimate toward zero. This is the same mistake as the bad control of Chapter 21. The safest covariates come from the world before the experiment started, the world the treatment has not yet touched; the red line is a conservative, sufficient rule, and Section 5.2 gives the weaker requirement of the CUPED paper. Section 6 will show that the same 15,000-user data that gave $p = 0.392$, once adjusted by CUPED, has its $p$ fall to 0.032, so the missed effect reappears, all without recruiting a single extra user. A second discipline matters just as much: whether to use CUPED, and with which covariate, must be written into the analysis plan before the outcome is seen; switching estimators after a null has come in is just another form of fishing.

CUPED is a form of regression adjustment. The bias and variance of regression adjustment under the randomization model, the Lin estimator with interaction terms, and the conditions under which CUPED is asymptotically as precise as the Lin estimator are taken up in Section 3.8.

### 3.3 Peeking and Sequential Testing

Both power and CUPED assume the experiment runs to a preplanned sample size and the result is looked at once, at the end. Real platforms do not work that way: the experiment sits on a live dashboard, the analyst refreshes it daily or even hourly, and the moment it looks significant there is an urge to stop and ship. This continuous monitoring combined with "stop as soon as it is significant" is called peeking, and it sends the false positive rate completely out of control.

First see how bad the problem is. Suppose the new checkout page actually has no effect at all (an A/A test, true $\tau = 0$), the experiment runs two weeks, the result is checked once a day, and significance is declared as soon as any day shows $p < 0.05$. On any single day the type I error is indeed 5%, but over fourteen days, stopping the moment any one day crosses the line, the cumulative false positive rate is far above 5%. Computing this by simulation: one look is 4.9%, two looks rise to 8.2%, five looks 14.5%, ten looks 19.3%, and all fourteen looks reach 21.3%. In other words, a redesign with no effect at all, allowed to be peeked at daily, has better than a one-in-five chance of being "found" to have a significant effect. This is not analyst dishonesty, it is that a fixed-threshold test was never designed for repeated looking, and the more you look, the more likely you are to run into an accidental significance.

::: {.warning}
The harm of peeking goes beyond the inflated false positive rate, it also poisons everything that comes after. Once you stop on some day because $p < 0.05$, the stopping rule itself makes your sample a selected one, and the effect estimate reported at that moment will systematically overstate (the day you cross the line tends to be the day noise happened to favor you), and the confidence interval is distorted too. So "peeking just lets me find a real effect sooner" is self-deception, it also makes you more likely to find a false effect and to overstate a real one.
:::

The remedy is the idea of always-valid inference: design a test whose type I error does not exceed $\alpha$ at any stopping time, no matter how many times you peek. Johari, Koomen, Pekelis, and Walsh brought this to A/B testing, with the mixture sequential probability ratio test (mSPRT) as the core tool. It places a prior over the effect size (the mixing distribution), builds a likelihood-ratio statistic $\Lambda_n$, and rejects only when $\Lambda_n \geq 1/\alpha$. The key property is that under the null $\Lambda_n$ is a martingale, so by the optional stopping theorem, whenever you stop, $\Pr(\exists n: \Lambda_n \geq 1/\alpha) \leq \alpha$. The analyst can therefore look every day and stop at any time with a clear conscience, and the test level holds. In the walkthrough of Section 6, monitoring the same fourteen times continuously, mSPRT's type I error is only 0.008 (exact value), comfortably below 0.05, while the naive approach is at 0.213 in simulation.

There is no free lunch, and this look-anytime guarantee is bought with power. To be robust to any stopping time, mSPRT is more conservative than a fixed-sample test that looks once at the end, and against the same small effect it has lower power (in Section 6, mSPRT's power against the true effect is 0.312, while the fixed-sample test at the same terminal sample size has 0.654). This cost is especially sharp for small effects, because a small effect can only be seen once the full sample is collected, and the sequential method rarely gets to stop early. The real value of sequential design comes when the effect is large: when the effect is obvious $\Lambda_n$ crosses the line quickly, and the experiment can end substantially early, saving time and traffic. Besides mSPRT, the other mainstream route is group-sequential methods, which use the O'Brien-Fleming or Pocock alpha-spending boundaries to allocate the total type I error budget across a preset number of checkpoints. O'Brien-Fleming uses very strict thresholds early and one close to the usual threshold at the end, while Pocock uses the same threshold, stricter than the usual one, at every checkpoint; each likewise holds the total level while allowing the experiment to stop partway. Both routes share one principle: to look anytime you must pay for the number of looks with test level or power, while naively reusing a fixed-threshold test simply gives the false positive rate away.

### 3.4 Multiple Testing

Peeking is repeated testing along the time dimension, and its twin problem is repeated testing along the metric dimension. An experiment often watches dozens of metrics at once (revenue, retention, clicks, time on site), or compares several variants at once, and declares success if any one is significant. The logic is exactly the same as peeking: the more tests you run, the higher the chance at least one is significant by accident, and the family-wise error rate (FWER, the overall type I error of a family of tests) balloons with the number of tests. Testing 20 metrics that are all truly null, the chance at least one is significant at the 0.05 level is $1 - 0.95^{20} \approx 0.64$ if the tests are independent.

The remedy comes in two kinds, depending on what you fear. If you must control the FWER (not a single false positive can be tolerated, as in a ship decision), the Bonferroni correction lowers each test's threshold to $\alpha / m$ ($m$ is the number of tests), guaranteeing the overall FWER stays below $\alpha$, at the cost of being conservative and low in power. If you can tolerate a few false positives and care more about the overall quality of discoveries (say, exploratory screening for which metrics moved), then controlling the false discovery rate (FDR) fits better, and the Benjamini-Hochberg procedure, which sorts the $p$ values and applies increasing thresholds, is far more powerful than Bonferroni. The common practice on platforms is to layer the metrics, looking first at a pre-specified primary metric for the ship decision, and managing the rest as guardrail and exploratory metrics separately, avoiding by design the fishing of "report whichever is significant."

### 3.5 SUTVA and Interference

This subsection is responsible only for identifying the problem and building the interface to Chapter 28, and does not fully develop the interference estimands here. Chapter 28 will rewrite this intuition as exposure-dependent potential outcomes and distinguish the direct, indirect, total, and overall effects.

The variance and testing problems of the earlier sections all assume something that holds by default but is often ignored: a user's outcome is determined only by which arm that user is assigned to, and is unaffected by anyone else's assignment. This is the SUTVA (stable unit treatment value assumption) of Chapter 21, whose first clause is no interference. On many platforms, especially marketplace platforms, this clause systematically fails, and once it fails, the perfect identification of randomization cannot save the estimate.

Lumen's setting lays the problem out plainly. It is a delivery marketplace, and delivery capacity (couriers) is a limited shared resource. Suppose the new checkout page raises users' willingness to place orders. In a user-level A/B, treatment and control users are mixed in the same pool of couriers, the same market, competing for capacity. Treatment users order more aggressively, consume more capacity, and crowd out the couriers who should have served control, so control users' experience is dragged down and their spending is suppressed. The result is that treatment looks especially good because control was made to look worse, and the difference between the groups folds this see-saw (cannibalization) into the effect.

To see the direction and size of the bias, we first have to be clear about the estimand we actually want. Management cares about the global average treatment effect: if the new page were given to all users versus the old page to all users, how much does average spending differ. This is the quantity a ship decision needs. But the user-level A/B does not estimate this. It estimates how much higher treatment is than control in that particular world where half the population is treated, and in that contrast control is cannibalized by treatment while treatment enjoys the capacity control gave up, so both sides are biased. In the simulation of Section 6, Lumen's true global effect is 0.040, while the user-level A/B gives 0.129, overstating by a factor of 3.2. The direction is systematic: for demand-side interventions that worsen congestion, the user-level experiment usually overstates, because after a full rollout the congestion would be far worse than under a half rollout, and the experiment only experienced the mild congestion of a half rollout.

::: {.warning}
The insidiousness of interference is that it does not violate randomization, the random assignment is still perfect, the $p$ value is still pretty, yet SUTVA has quietly broken underneath. Comparing the two arms of a user-level experiment cannot by itself reveal the interference, because interference is not a sampling problem but an estimand problem: you have precisely estimated a quantity you did not want. Judging whether you are contaminated by interference relies on economic judgment about the mechanism through which treatment propagates. Shared capacity, shared inventory, shared attention budget, social-network spillovers, general-equilibrium feedback through prices or auctions are all channels of interference, and they are everywhere on platforms. This is the same ghost as the SUTVA failure in the DiD of Chapter 21, only in an experiment it is more easily hidden behind the illusion that "I randomized, so all is well."
:::

### 3.6 Cluster and Switchback Designs

The cluster and switchback here serve only as a design preview, explaining why changing the granularity of randomization may come closer to the rollout effect. Assignment probabilities, two-stage saturation, carryover, exposure mapping, and the level of inference are all consolidated in Chapter 28.

The root of interference is splitting into different treatment arms the units that should have moved together. The fix follows naturally: switch the granularity of randomization so that mutually interfering units land in the same treatment state, and each unit thereby experiences a globally consistent world. Two mainstream designs correspond to two granularities.

Cluster randomization assigns by whole markets: an entire city or region is assigned to treatment or control, instead of splitting the users inside it. This way, all users within a market use either the new page or the old, the cannibalization of capacity happens within a single treatment state, and no longer contaminates across arms. As long as markets do not interfere with one another, the cluster experiment estimates the global effect without bias. The cost is variance: the effective sample size collapses from the number of users to the number of markets, and an experiment with tens of millions of users may be left with only a few dozen independent markets, so the standard error is much larger. This is the fundamental interference-variance tradeoff, cluster buying unbiasedness with variance.

Switchback design randomizes by time blocks: it flips the whole market back and forth between the new and old page over a sequence of time blocks, comparing the average outcome in treated blocks against control blocks. Within each time block the entire platform is in a single treatment state, and the congestion in the block is the true congestion of that state, so comparing treated blocks against control blocks approaches the global effect. Switchback suits resources like delivery capacity that clear quickly on short time scales especially well, since one block's capacity state does not readily bleed into the next. Its risk is along the time dimension: if treatment has a lagged effect across blocks (carryover), or there is strong time autocorrelation, adjacent blocks are no longer clean, and you must leave buffers between blocks or build the time autocorrelation into the variance estimate. In the simulation of Section 6, the user-level A/B overstates by a factor of 3.2, while switchback and cluster both land almost exactly on the true global effect of 0.040, at the cost of sampling variability markedly larger than the wildly biased but very stable user-level estimate, the interference-variance tradeoff laid out in numbers.

### 3.7 The Assignment Mechanism Is Also Design

Up to this point, random assignment has been treated as a single coin flip. The experimenter can in fact also choose the assignment mechanism itself, and four are in common use. Complete randomization takes the $N = n_1 + n_0$ users and draws $n_1$ of them at random into the treatment group, every split being equally likely. Stratified randomization first divides the users into $N_{\mathrm{B}}$ strata by pre-treatment variables and then randomizes completely within each stratum; $B_i$ denotes the stratum of user $i$, and stratum $j$ has $n_j$ users, of whom $n_{1j}$ go to treatment and $n_{0j}$ to control. Pairing is stratification with two users per stratum. Rerandomization first draws a complete randomization and, if the covariates are not balanced enough, discards it and draws again, until the balance measure falls within a range fixed in advance. Under all four mechanisms the probability that each user is treated is known in advance; they differ in which splits can occur, that is, in the set of assignments $\mathcal{D}$ of Section 4.1 of Chapter 17. A different $\mathcal{D}$ gives a different sampling distribution of $\hat\tau$.

The gain from stratification is in the variance. When randomization is done separately within strata, outcome differences between strata no longer enter the estimator: the variance of the stratified estimator $\hat\tau_{\mathrm{strat}} = \sum_j (n_j/N)\,\hat\tau_j$ (where $\hat\tau_j$ is the difference in means in stratum $j$) contains only within-stratum variance, and the better the stratification variable predicts the outcome, the more the variance falls. The variance is also estimated stratum by stratum:

$$\widehat{\operatorname{Var}}(\hat\tau_{\mathrm{strat}}) = \sum_j \Big(\frac{n_j}{N}\Big)^2\Big(\frac{s_{1j}^2}{n_{1j}} + \frac{s_{0j}^2}{n_{0j}}\Big),$$

where $s_{dj}^2$ is the sample variance of the outcome in stratum $j$ for arm $d$; this is the Neyman formula of Section 2 applied stratum by stratum, and it is likewise conservative. When the treated shares differ across strata, the unstratified difference in means is also biased, and the comparison must be made within strata and then weighted (Theorem 1 of Chapter 18). Pairing takes this idea to the extreme, at the cost that each stratum has only one treated and one control user, so the within-stratum variance cannot be estimated, and the variance can only be estimated conservatively from the spread of the differences across pairs. Without stratification in advance, one can also weight by strata after a complete randomization; this is called post-stratification, and it is the special case of the Lin estimator of Section 3.8 in which the covariates are the stratum dummies (see Lin 2013, p. 298). Stratification can use only a few discrete variables; when the covariates are many and continuous, rerandomization is more convenient.

Rerandomization needs a balance measure first. Write the vector of $K$ pre-treatment covariates as $\mathbf{X}_i$ (the first being the pre-experiment revenue $X_i$ of Section 3.2); the Mahalanobis distance between the covariate means of the two arms is

$$\mathrm{MD} = \frac{n_1 n_0}{N}\,\big(\bar{\mathbf{X}}_{D=1} - \bar{\mathbf{X}}_{D=0}\big)'\,\widehat{\operatorname{Cov}}(\mathbf{X}_i)^{-1}\,\big(\bar{\mathbf{X}}_{D=1} - \bar{\mathbf{X}}_{D=0}\big),$$

MD abbreviates Mahalanobis distance and should not be read as a mean difference. A threshold $a$ is fixed in advance, and only assignments with $\mathrm{MD} \leq a$ are accepted (see Morgan and Rubin 2012, p. 1271). Under complete randomization $\mathrm{MD}$ is approximately distributed as $\chi^2_K$, so the acceptance probability $\pi_a = \Pr(\chi^2_K \leq a)$ and the threshold $a$ correspond one to one. When a platform assigns users by a hash of the user ID, rerandomization can be implemented by changing the salt of the hash and reassigning. With hash-based assignment the sizes of the two arms are not fixed in advance, and even though each user enters treatment with probability one half, the unbiasedness in Theorem 1 (i) below still requires an additive effect (p. 1270 of the same paper).

::: {.assumption}
**A1 (conditions for rerandomization; Morgan and Rubin 2012 Theorems 3.1 and 3.2)** Users, covariates and potential outcomes are all fixed, the only randomness comes from the assignment, $\tau$ denotes the average effect over these $N$ users, and: (i) the two arms are of equal size, $n_1 = n_0$; (ii) the effect is additive, $Y_i(1) = Y_i(0) + \tau$ for every user; (iii) over the distribution of complete randomizations, $\bar{\mathbf{X}}_{D=1} - \bar{\mathbf{X}}_{D=0}$ and $\bar Y_{D=1} - \bar Y_{D=0}$ are jointly normal (in a finite population this can hold only approximately, by the central limit theorem, so parts (ii) and (iii) of Theorem 1 are only approximations).
:::

::: {.theorem}
**Theorem 1 (unbiasedness and variance reduction under rerandomization; Morgan and Rubin 2012 Theorems 2.1, 3.1 and 3.2)** Suppose the assignment actually used is drawn with equal probability from the complete randomizations that satisfy $\mathrm{MD} \leq a$, and write $v_a = \Pr(\chi^2_{K+2} \leq a)/\Pr(\chi^2_K \leq a)$. (i) If A1 (i) holds, then $\mathbb{E}[\hat\tau \mid \mathrm{MD} \leq a] = \tau$. (ii) If A1 (i) and (iii) hold, then

$$\operatorname{Cov}\big(\bar{\mathbf{X}}_{D=1} - \bar{\mathbf{X}}_{D=0} \mid \mathrm{MD} \leq a\big) = v_a \operatorname{Cov}\big(\bar{\mathbf{X}}_{D=1} - \bar{\mathbf{X}}_{D=0}\big).$$

(iii) If all of A1 holds, then $\operatorname{Var}(\hat\tau \mid \mathrm{MD} \leq a) = \big[1 - (1 - v_a)R^2\big]\operatorname{Var}(\hat\tau)$, where $R^2$ is the coefficient of determination of the within-arm linear projection of $Y_i$ on $\mathbf{X}_i$.
:::

The proof sketch has three steps. Step one (A1 (i)): with equal arms, swapping the treatment and control groups does not change $\mathrm{MD}$, so each accepted assignment is exactly as likely as its swapped counterpart; each user is still treated with probability one half, and the expectation of $\hat\tau$ equals $\tau$ as usual. This step does not need an additive effect (p. 1270 of the paper). Step two (A1 (iii)): let $\boldsymbol\xi = \operatorname{Cov}(\bar{\mathbf{X}}_{D=1} - \bar{\mathbf{X}}_{D=0})^{-1/2}(\bar{\mathbf{X}}_{D=1} - \bar{\mathbf{X}}_{D=0})$; under complete randomization $\boldsymbol\xi \sim \mathcal{N}(\mathbf{0}, \mathbf{I}_K)$ and $\mathrm{MD} = \boldsymbol\xi'\boldsymbol\xi$. The condition $\boldsymbol\xi'\boldsymbol\xi \leq a$ treats every direction alike, so the conditional covariance is still a multiple of the identity matrix, and the multiple equals $\mathbb{E}[\boldsymbol\xi'\boldsymbol\xi \mid \boldsymbol\xi'\boldsymbol\xi \leq a]/K$. Writing $f_K$ for the density of $\chi^2_K$, the identity $x f_K(x) = K f_{K+2}(x)$ shows that this multiple is exactly $v_a$, and transforming back to the original coordinates gives (ii). Step three (A1 (ii)): let $\boldsymbol\gamma$ be the coefficient of the linear projection of $Y_i(0)$ on $\mathbf{X}_i$ and $u_i$ the projection residual; with an additive effect, $\hat\tau - \tau = \boldsymbol\gamma'(\bar{\mathbf{X}}_{D=1} - \bar{\mathbf{X}}_{D=0}) + (\bar u_{D=1} - \bar u_{D=0})$. The two terms are uncorrelated, and under normality independent; the acceptance rule looks only at the first term, (ii) multiplies the variance of the first term by $v_a$, and the second term is unchanged. The first term's share of $\operatorname{Var}(\hat\tau)$ is $R^2$, so together the factor is $v_a R^2 + (1 - R^2) = 1 - (1 - v_a)R^2$ (pp. 1273-1274 of the paper).

In words: with equal arms, selecting assignments by a measure such as $\mathrm{MD}$, whose value does not change when the two arms are swapped, does not tilt the comparison toward either side; the gain in precision comes only from the part of the outcome that the covariates explain linearly, in the proportion $(1 - v_a)R^2$. The factor $v_a$ depends only on the acceptance probability $\pi_a$ and the number of covariates $K$; the smaller $\pi_a$ and the smaller $K$, the smaller $v_a$. The residual that the covariates cannot explain is not touched at all by rerandomization. Lumen's new experiment has 4,000 users, $K = 4$ and $\pi_a = 0.10$, so $v_a = 0.169$; with $R^2 = 0.605$, (iii) predicts that the variance of the estimate falls to 0.497 times its value under complete randomization, and the simulation in Section 6.6 gives 0.488. A1 (iii) rests on the central limit theorem, and a few extreme accounts are enough to push the mean differences far from normality; Section 6.6 has a constructed example.

Theorem 1 also sets out the design tradeoff. The smaller $\pi_a$, the better the balance, at the cost of drawing $1/\pi_a$ times on average for each acceptance, and the randomization inference below further needs thousands of accepted reference assignments (see Morgan and Rubin 2012, p. 1268). The larger $K$, the closer $v_a$ is to 1, so only the few covariates that best predict the outcome should go in, first among them the pre-experiment value of the outcome (see Bruhn and McKenzie 2009, p. 211). The balance table should also be split: the covariates used for balancing look exceptionally balanced, while the other variables are about as balanced as under complete randomization (p. 217 of the same paper).

Inference must follow the assignment mechanism. The restriction $\mathrm{MD} \leq a$ narrows the distribution of $\hat\tau$, but the Neyman variance formula of Section 2 does not take the narrowing into account: the Neyman formula looks only at within-arm variances, and better covariate balance in fact makes the within-arm variances slightly larger. So after rerandomization the Neyman standard error computed as usual overstates the true sampling variability, the interval is too wide, and the test is too conservative (see Morgan and Rubin 2012, p. 1269). The approach consistent with the design is randomization inference: in the $p_{\mathrm{F}}$ of Section 4.1 of Chapter 17, the reference assignments are also redrawn only from assignments satisfying $\mathrm{MD} \leq a$, and the test is then exact; with an additive effect, inverting the test gives a confidence interval (pp. 1268-1269 of the same paper). Stratification and pairing work the same way: a design by strata calls for an analysis by strata, by comparing within strata, permuting within strata, or adding stratum dummies to the regression (see Bruhn and McKenzie 2009, pp. 217-219). For large-sample theory after rerandomization, see Li, Ding and Rubin (2018) in the further reading.

### 3.8 Covariate Adjustment: Bias, Variance and the Lin Estimator

Regression adjustment means an OLS regression of $Y_i$ on $D_i$ and $X_i$, taking the coefficient on $D_i$, written $\hat\tau_{\mathrm{reg}}$. The CUPED of Section 3.2 uses the pooled full-sample slope $\theta$; $\theta$ and the slope used by $\hat\tau_{\mathrm{reg}}$ differ only by a term of order $1/\sqrt N$, which is multiplied by the difference between the covariate means of the two arms, of the same order, so CUPED and $\hat\tau_{\mathrm{reg}}$ differ only by a term of order $1/N$, and the asymptotic results below for $\hat\tau_{\mathrm{reg}}$ hold for CUPED as well (this step is the chapter's own argument, not a result of Lin 2013). Randomization guarantees only that $D_i$ is independent of the covariates; it guarantees neither that the outcome is linear in the covariates nor that everyone has the same effect. Examined under a model in which only the assignment is random, $\hat\tau_{\mathrm{reg}}$ leads to three unsettling conclusions: adjustment can worsen asymptotic precision, the conventional OLS standard error is inconsistent, and the adjusted estimator is biased in small samples (Freedman 2008, as summarized in Lin 2013, p. 296). The third point matters least: the bias is of order $1/N$, and the standard error of order $1/\sqrt N$ (Lin 2013, §6). The remedy for the first two is to add interactions between the covariates and the treatment (Lin 2013, p. 298):

$$\begin{aligned}
\hat\tau_{\mathrm{Lin}} &= \Big[\bar Y_{D=1} - \hat\theta_{D=1}\big(\bar X_{D=1} - \bar X\big)\Big] \\
&\quad - \Big[\bar Y_{D=0} - \hat\theta_{D=0}\big(\bar X_{D=0} - \bar X\big)\Big],
\end{aligned}$$

where $\hat\theta_{D=d}$ is the OLS slope, in the sample of arm $d$, of $Y_i$ on $X_i$, and estimates the population least-squares slope over all users of $Y_i(d)$ on $X_i$, written $\theta_{D=d}$. The estimator $\hat\tau_{\mathrm{Lin}}$ is what an OLS regression of $Y_i$ on $D_i$, $X_i - \bar X$ and $D_i(X_i - \bar X)$ gives as the coefficient on $D_i$; with more than one covariate, $X_i$ becomes a vector and the slopes become coefficient vectors. Write the treated share as $\pi = n_1/N$.

::: {.assumption}
**A2 (regularity conditions under the Neyman model; Lin 2013 Conditions 1-3)** Users' potential outcomes and covariates are all fixed, and the assignment is a complete randomization with a fixed number of treated users; the experiment is viewed as a sequence of finite populations with $N$ increasing, in which the fourth moments of the potential outcomes and covariates are uniformly bounded, the second-moment matrix of the covariates (including the constant) converges to an invertible matrix, the first and second moments of the potential outcomes and covariates converge, $\pi$ converges to a limit in $(0, 1)$, and the number of covariates is fixed.
:::

::: {.theorem}
**Theorem 2 (asymptotic precision and robust standard errors of the Lin estimator; Lin 2013 Theorem 1, Corollaries 1.1 and 1.2, and Theorem 2)** Under A2, again writing $\pi$ for the limit of $\pi$, and with $\tau$ the average effect over these $N$ users: (i) $\sqrt N(\hat\tau_{\mathrm{Lin}} - \tau)$ is asymptotically normal, its asymptotic variance is no larger than that of the difference-in-means, and the two asymptotic variances are equal if and only if $(1 - \pi)\theta_{D=1} + \pi\theta_{D=0} = 0$. (ii) The asymptotic variance of $\hat\tau_{\mathrm{Lin}}$ is also no larger than that of $\hat\tau_{\mathrm{reg}}$; they are equal when $\pi = 1/2$ or $\theta_{D=1} = \theta_{D=0}$, and $\theta_{D=1} = \theta_{D=0}$ means that the population least-squares slope of the individual effect $\tau_i$ on $X_i$ is zero. (iii) The sandwich (Huber-White) variance estimators of $\hat\tau_{\mathrm{Lin}}$ and $\hat\tau_{\mathrm{reg}}$ are both consistent or asymptotically conservative; for $\hat\tau_{\mathrm{Lin}}$, the overestimate multiplied by $N$ converges to the variance over all users of $\tau_i - \tau - (\theta_{D=1} - \theta_{D=0})(X_i - \bar X)$.
:::

The proof sketch has three steps (the sampling analogy of Lin 2013 §3 and §4.1; the full proof is in the paper's supplementary material). Step one: the treatment group is a simple random sample drawn without replacement from the $N$ users, $\bar Y_{D=1}$ estimates the population mean of $Y_i(1)$, and the population covariate mean $\bar X$ is known, which is exactly the setting of the regression estimator in survey sampling. For any slope $q$ fixed in advance, $\bar Y_{D=1} - q(\bar X_{D=1} - \bar X)$ is the sample mean of $Y_i(1) - q(X_i - \bar X)$, its variance is smallest at $q = \theta_{D=1}$, and $q = 0$ is no adjustment; using $\hat\theta_{D=1}$ in place of $\theta_{D=1}$ introduces an error of order $1/\sqrt N$, which, multiplied by $\bar X_{D=1} - \bar X$ of the same order, adds only a term of order $1/N$ and is asymptotically negligible. The control group is handled the same way. The two group means come from complementary samples of the same users, so the variance of their difference is governed by the spread of $(1 - \pi)Y_i(1) + \pi Y_i(0)$; adjustment removes the part of this combination that $X_i$ explains linearly, and brings no gain only when the slope of the combination on $X_i$ is zero, which gives (i). Step two: $\hat\tau_{\mathrm{reg}}$ makes the two arms share one slope, which converges to $\pi\theta_{D=1} + (1 - \pi)\theta_{D=0}$, so one arm is under-adjusted and the other over-adjusted; with equal arms the covariate means of the two arms deviate from $\bar X$ by the same amount in opposite directions, and the two errors cancel exactly (pp. 297 and 303 of the paper), which gives (ii). Step three: the exact variance of the difference between the two adjusted means subtracts a term, the variance of the difference between the residuals of the two arms, which could be estimated only from both potential outcomes of the same user; the sandwich estimator estimates the residual variances arm by arm and omits this term, so it can only overestimate, which gives (iii).

In words: under a model in which only the assignment is random, the interaction terms fix the precision problem that Freedman pointed out and the sandwich standard error fixes the inference problem, and neither needs a linear model to hold. The guarantees are asymptotic: each arm must have far more users than there are covariates, and no single extreme user may dominate (p. 301 of the paper). CUPED and $\hat\tau_{\mathrm{reg}}$ are asymptotically the same (by the chapter's own argument at the start of this section), so (ii) also gives the two cases in which CUPED and the Lin estimator are asymptotically equally precise: equal arms, or covariates uncorrelated with the individual effects. Lumen's new experiment has 2,000 users in each arm and an additive effect, so both cases hold at once; in Section 6.6 the variances of the Lin estimator and of CUPED are both 0.555 times the unadjusted variance, and they differ by only $2.35 \times 10^{-4}$ of the unadjusted variance. This result comes from the design of the example: only when the arms are unequal and the covariates are correlated with the individual effects do the interaction terms bring a real gain.

Unequal arms are not rare on platforms: when, say, only five percent of users are kept as a holdout, $\pi$ is far from one half, and adjustment without interactions can be worse than no adjustment at all. With a single covariate, a necessary condition for this to happen is that more than three quarters of the users are in the same arm, or that the covariance of the covariate with the individual effects exceeds, in absolute value, its covariance with $\pi Y_i(1) + (1 - \pi)Y_i(0)$ (see Lin 2013, p. 304, summarizing Freedman 2008; the paper says only "larger," and the absolute value is added here); under such a design the Lin estimator is still asymptotically no worse than the difference-in-means. So when a holdout experiment is adjusted, adding interaction terms is the safer default. The CUPAC of Section 4.2 uses a machine-learning prediction as the covariate; as long as the prediction model is trained only on pre-experiment data, the prediction is a fixed covariate, and Theorem 2 applies just the same.

Rerandomization and regression adjustment address the same problem: a particular assignment that happens to be unbalanced. Rerandomization excludes such assignments before the experiment starts, and regression adjustment repairs the gap with the covariates afterward; the variance either can remove is bounded by the share $R^2$. When the sample is very small and the cost of estimating the regression coefficients is not negligible, rerandomization on the same covariates may remove more; when the sample is large, regression adjustment approaches the bound $R^2$, while rerandomization removes only $(1 - v_a)R^2$ (see Morgan and Rubin 2012, p. 1275).

### 3.9 Noncompliance, Permutation Within Strata and the Pre-Analysis Plan

Often what an experiment can assign is only the opportunity to receive treatment. Suppose Lumen pushes a monthly free-delivery pass to the treatment group, only some of whom claim it, while the control group cannot get it. Assignment and take-up are then no longer the same thing and need two separate variables, with notation as in Section 4.3 of Chapter 18 and in Chapter 20: in this section $Z_i$ is the random assignment and $D_i$ the actual take-up (in all other sections $D_i$ still denotes assignment). What randomization identifies directly is the effect of $Z_i$, the ITT (intention-to-treat effect), and the ITT answers how much the policy of "pushing the pass" is worth. Dividing the ITT by the first stage (the difference in take-up rates between the two arms) gives the CACE (complier average causal effect), which is the LATE of the LATE theorem in Section 3.4 of Chapter 20, under exclusion and monotonicity; the derivation is not repeated here. When the control group cannot get the pass, the four compliance types of Section 3.3 of Chapter 20 include no always-takers and no defiers, and monotonicity holds automatically; when the control group can buy the pass through other channels, always-takers appear, and monotonicity again becomes an assumption that has to be argued. Exclusion always has to be argued: the push itself must not change spending. When the take-up rate is very low, the first stage is close to zero and the sampling distribution of the Wald ratio is highly irregular, which is the weak-instrument problem of Section 4.4 of Chapter 20; for how the ratio is weighted across strata when the push is stratified, see Section 3.8 of Chapter 20.

Neither the per-protocol nor the as-treated comparison is the CACE. The per-protocol comparison sets the users in the treatment group who claimed the pass against the whole control group; the as-treated comparison sets everyone who claimed it against everyone who did not. Take-up is the users' own choice, so grouping by take-up brings selection bias back in. In the Lumen simulation of Section 6.6, high-value users both spend more and claim more often, and the per-protocol and as-treated comparisons exceed the true complier effect of 0.630 by 2.16 and 2.70 respectively.

Randomization inference in a stratified design must also follow the design. The $p_{\mathrm{F}}$ of Section 4.1 of Chapter 17 averages over all the assignments the design allows; under stratified randomization the allowed assignments are only those that keep the number treated in each stratum, $n_{1j}$, unchanged, so permutation must stay within strata. When the treated shares differ across strata, permuting across all users goes wrong: under the sharp null, the unstratified difference in means is centered at $\sum_j (n_{1j}/n_1 - n_{0j}/n_0)\,\bar Y_j$ (where $\bar Y_j$ is the mean outcome in stratum $j$), whereas the reference distribution from permuting across all users is centered at zero, so the outcome differences between strata are taken for an effect. The statistic should also be switched to $\hat\tau_{\mathrm{strat}}$, because with unequal shares the unstratified difference in means is itself biased (Section 3.7).

Last comes the pre-analysis plan. Chapter 18 explained that the analysis plan must be fixed before the results are opened; for a digital experiment the plan locks in at least the following (see the list in Olken 2015, pp. 65-67): the primary metric and its exact definition, the secondary metrics, the rules for including and excluding observations and for handling missing values, how the estimator and standard error are computed, the covariates that enter the adjustment, the subgroups to be examined, and the rules for interim looks and stopping. This chapter adds two items: the assignment mechanism itself, including the stratification variables, the acceptance threshold $a$ and the random seed, because inference has to rebuild the reference assignments from the assignment mechanism; and the sequential testing plan of Section 3.3.

Platforms run many experiments at once, and the plan need not be a long document: fix the items above in the experiment's configuration before launch, and the configuration is itself a plan that a machine can execute. No plan can write out the whole chain of reasoning, because later questions often depend on earlier answers. Analyses outside the plan can still be done; they simply count as exploratory results. In economics, confirming an exploratory result with a new study whose plan is fixed in advance is often too expensive (see Olken 2015, pp. 62-63), but on a platform another experiment is cheap, and a subgroup effect or a new metric found by exploration can be confirmed according to plan in the next experiment.

The main points of this section are as follows: identification in an experiment is free, but design is not free. Power and MDE let you compute before the experiment starts how large an effect you can see, avoiding the misreading of underpowered as no effect. CUPED uses pre-experiment information to cut variance, equivalent to doubling the sample for free. Peeking inflates false positives along time and multiple testing along metrics, and the sequential always-valid methods and the FWER/FDR corrections remedy them respectively, at the cost of power. Interference, which violates SUTVA, makes the user-level A/B precisely estimate the wrong quantity, and cluster and switchback cage the interference with a different randomization granularity, trading variance for unbiasedness.

Sections 3.7 to 3.9 add assignment and the analysis plan: the assignment mechanism determines the distribution of $\hat\tau$, and inference is computed under the same assignment mechanism (Theorem 1); the Lin estimator loses no asymptotic precision under the randomization model, and CUPED is asymptotically as precise as the Lin estimator when the arms are equal or the individual effects are uncorrelated with the covariates (Theorem 2 plus the argument at the start of Section 3.8); under noncompliance randomization identifies the ITT, a stratified design permutes only within strata, and the pre-analysis plan locks in these choices before the results are seen.

## 4 Estimation and Design Choices

The ideas are laid out, and this section is about putting them into practice: exactly how each design is computed, how it is implemented, and how they trade off against one another.

### 4.1 The Practice of Power and Sample Size

The pre-experiment power analysis, in practice, is just plugging your scenario into the formulas of Section 3.1. It takes three inputs: the minimum effect $\tau$ you care about (from business judgment, how small a lift is worth shipping), the standard deviation $\sigma$ of the outcome (from historical data), and the $\alpha$ and power targets. Plug into $n = 2\sigma^2(z_{1-\alpha/2} + z_{1-\beta})^2 / \tau^2$ for the per-arm sample size. If the outcome is binary (like a conversion rate $p$), plug in $\sigma^2 = p(1-p)$ directly. If the outcome is heavy-tailed (like revenue), be wary when estimating $\sigma$ from historical data that extreme values do not blow up the variance, which is precisely why the CUPED of the next section is worth doing. Conversely, if the sample size is constrained by traffic and cannot be freely enlarged, plug it into the MDE formula to get "the smallest effect this experiment can reliably see," and use that to judge whether it is worth running, rather than running an experiment doomed to see nothing.

### 4.2 Implementing CUPED

Putting CUPED into practice takes only two steps. First, take from the pre-experiment data a covariate $X$ strongly correlated with the outcome (the pre-experiment value of the same metric is usually best, say using the prior two weeks' revenue to predict the experiment-period two weeks' revenue), and estimate $\theta = \text{Cov}(Y, X) / \text{Var}(X)$ on the pooled sample. Second, construct $Y^{cv} = Y - \theta(X - \bar X)$, then do the usual difference-in-means and $t$ test on $Y^{cv}$. Equivalently, up to a difference of order $1/N$, regress $Y$ directly on $D$ and $X$ by OLS and read the coefficient on $D$. This ANCOVA form needs the sandwich (Huber-White) standard error, because, as Section 3.8 explains, the conventional OLS standard error is in general inconsistent. Two practical notes: $X$ can only take a pre-experiment value (the red line of Section 3.2), and you may use several pre-experiment covariates, or even use machine learning to combine them into a single predicted value $\hat Y$ and then treat that as $X$ (this is the generalization of CUPED, called CUPAC), and the stronger the correlation, the more variance is cut.

### 4.3 Implementing Sequential Testing

To look repeatedly during the experiment without breaking the test level, there are two mature routes. The mSPRT route: set a prior variance $\sigma_{\mathrm{mix}}^2$ for the effect (the prior $\mathcal{N}(0, \sigma_{\mathrm{mix}}^2)$ is the mixing distribution of Section 3.3, and the subscript mix distinguishes it from the outcome variance $\sigma^2$; Johari, Pekelis, and Walsh (2016) write it as $\tau^2$, but here $\tau$ is the ATE). The prior variance is usually set to your expected effect magnitude, and it affects only power, not level. At each checkpoint, compute the mixture likelihood ratio $\Lambda_n$, and stop and declare significance only when $\Lambda_n \geq 1/\alpha$; the corresponding always-valid $p$ value is the running minimum of $1/\Lambda_n$. The group-sequential route: fix the number of checkpoints in advance, and use O'Brien-Fleming or Pocock boundaries to allocate the total $\alpha$ budget, where O'Brien-Fleming is extremely strict early and close to the usual threshold late, suiting cases that want to preserve late-stage power, while Pocock uses one (stricter) threshold at every checkpoint, suiting cases that want to stop as early as possible. Both have mature implementations (such as gsDesign), and in practice you choose by the checking frequency the business can tolerate and its preference for early stopping. The core is that the design choices must be fixed before the experiment starts and cannot be changed as you go: the prior variance for mSPRT, the checkpoints and the $\alpha$ allocation for the group-sequential route.

### 4.4 Estimating Switchback and Cluster

The estimation of interference-robust designs turns on the variance, not the point estimate. The cluster design's point estimate is just the market-level difference-in-means, but the standard error must be clustered at the market level (the reasoning of Chapter 21), because the independent units are markets not users, and a user-level standard error would badly understate the uncertainty and produce spurious significance. The effective sample size is the number of markets, and when markets are few you also need the few-clusters first-aid kit of Chapter 21 (CR2, the wild cluster bootstrap). The switchback design's point estimate is the mean difference between treated and control blocks, and the variance estimate must confront time autocorrelation: adjacent blocks' outcomes are usually positively correlated, the independence assumption fails, and you need a block-level or autocorrelation-robust variance estimate. The switchback design itself also has an optimal solution: assuming the treatment's carryover lasts at most $\kappa$ periods (the notation of Chapter 28), the minimax optimal design (smallest variance in the worst case) flips a fair coin at each randomization point and re-randomizes once every $\kappa$ periods (the first and last blocks are $2\kappa$ periods long each), so block length should be set by how long the carryover physically lasts rather than by the granularity of a single period. Estimation uses the Horvitz-Thompson estimator (weighting by the inverse of the known assignment probabilities), comparing the time points at which the most recent $\kappa+1$ periods, the current one included, were all treated with those at which they were all control. Inference has two routes: an exact randomization $p$ value, obtained by redrawing assignment paths from the design under the sharp null of no effect at any time point, or conservative tests and confidence intervals from a finite-population central limit theorem (see Bojinov, Simchi-Levi and Zhao 2023, §2.4, §3 and §4). Both designs trade sample size (the number of independent units) for robustness to interference, and when reporting you should honestly disclose this variance cost, rather than applying a user-level formula that understates the uncertainty.

The practical points of this section are as follows: a power analysis takes three inputs available before the experiment starts (the minimum effect you care about, the outcome standard deviation, the test level and target power), plug them into the formula for the sample size or MDE. CUPED needs only one pre-experiment covariate and a single residualization, equivalent to running ANCOVA on $D$ and $X$ up to a term of order $1/N$. Sequential testing uses mSPRT or group-sequential boundaries to hold the level while allowing stopping partway, and the prior variance (mSPRT) or the checkpoints and the $\alpha$ allocation (group-sequential) must be fixed before the experiment starts. The difficulty of interference-robust designs lies entirely in the variance, cluster must cluster to the market level and switchback must be robust to time autocorrelation, both trading the number of independent units for unbiasedness.

## 5 Anchoring Papers

Methods prove themselves only in real research. This section anchors the chapter in three papers: one that shows how noise pushes a very large experiment to the edge of what can be measured, one that founds CUPED, and one that exposes interference in marketplace experiments. Each is laid out along the five elements of paper, method, data, results, and limitations, with a focus on how the design answers the difficulty.

### 5.1 Lewis and Reiley (2014)

::: {.case}
Paper: "Online Ads and Offline Sales: Measuring the Effect of Retail Advertising via a Controlled Experiment on Yahoo!", Quantitative Marketing and Economics. It is the textbook case of the predicament "identification is perfect, yet the noise is so large that the sample must be enormous": a sample of about 1.6 million consumers only just reaches the edge of what can be measured. This is the predicament of Section 1 at the scale of advertising.

Method: a clean large-scale randomized experiment. The authors worked at Yahoo! and matched Yahoo!'s user database to a large brick-and-mortar and online retailer, identifying about 1.6 million consumers, split 80/20 into treatment and control, with the treatment group shown the retailer's display ads while browsing Yahoo!, after which both groups' online plus offline purchases were tracked. Random assignment made ad exposure exogenous, and the identification itself is airtight.

Data: individual-level purchase records for about 1.6 million matched consumers, with per-person sales during the treatment period of about 1.89 but a standard deviation as high as 19 (the unit is the paper's "retail dollars": for confidentiality, dollar sales are multiplied by an undisclosed factor), and ad spend about 1% of the target consumers' sales. The mean, the standard deviation and the ad share are from the 2011 working-paper version (CCP Working Paper 11-9, p. 8).

Results: the randomized experiment finds a positive causal effect, with the ads raising purchases by about 5%, and the increase is profitable. Most of the increase occurs in brick-and-mortar stores, and most of it comes from consumers who never clicked the ads. The precision, however, is barely sufficient: the authors supplement the experimental variation with non-experimental variation from browsing behavior to improve efficiency, and they state that their large sample reaches the statistical frontier for measuring economically relevant effects.

Limitations: precision remains the binding constraint. A rough calculation with the numbers above shows why: ad spend is about 1% of sales, so telling a 10% ROI apart from zero requires a standard error of about one ten-thousandth of the sales standard deviation, which translates into a sample of hundreds of millions of consumers; Lewis and Rao (2015) work through this arithmetic systematically across a set of large advertising experiments. The paper also uses the experiment to check observational methods: in a naive comparison of users who "saw the ad" against those who "did not," the cross-sectional estimator has a negative bias about three times the experimental effect, because whether a user saw the ad depends on browsing behavior and is by no means random. This is exactly why one must run an experiment, and why the experiment must also be large enough.
:::

The value of this paper is that it turns the $2\sigma^2/n$ of Section 2 into a concrete account: with perfect identification but a large $\sigma$, more than a million users suffice to detect whether the effect exists but not to pin down the size of the return. A power analysis is not a formality; it is the first gate that decides whether the experiment lives or dies.

### 5.2 Deng, Xu, Kohavi and Walker (2013)

::: {.case}
Paper: "Improving the Sensitivity of Online Controlled Experiments by Utilizing Pre-Experiment Data", Proceedings of the Sixth ACM International Conference on Web Search and Data Mining (WSDM). It proposes CUPED, the standard tool across platforms for cutting variance and raising experimental sensitivity, and the source of the method in Section 3.2.

Method: the core is to build a control variable from pre-experiment data to cut the outcome variance. For each user take a pre-experiment covariate $X$ (the most effective is the pre-experiment value of the same metric), construct $Y^{cv} = Y - \theta(X - \bar X)$ with $\theta$ chosen to minimize variance. Because random assignment guarantees $X$ has the same distribution in both arms, the adjustment introduces no bias for a given $\theta$ (estimating $\theta$ from the same data adds only a bias of order $1/N$, see Section 3.8), yet the variance shrinks by a factor of $1 - \rho^2$. The paper also discusses generalizations using multiple covariates and stratification.

Data: real A/B tests on Microsoft's Bing search engine's large-scale online experimentation platform, with metrics including various user engagement measures.

Results: on Bing's experimentation system, CUPED with the same pre-experiment metric cut the variance of key metrics by about half, equivalent to halving the experiment time or sample size to reach the same sensitivity. This "double the sample for free" gain made CUPED quickly become a default component of the experimentation systems at major platforms.

Limitations: the gain depends entirely on how strongly the pre-experiment covariate correlates with the outcome, and a weak correlation gives limited reduction; for new users, or settings with no pre-experiment data, the covariate that usually works best, the pre-experiment value of the same metric, is missing; and the covariate must not be affected by the treatment, otherwise the adjustment introduces bias. Pre-experiment data meet this requirement by construction; the paper also allows information fixed before a user first meets the treatment, such as the day of the week on which the user is first observed in the experiment (pp. 5-6 of the authors' version).
:::

This paper carries through the road of "lowering $\sigma^2$" from Section 2, and its beauty is that without recruiting a single extra user, and at the cost of a bias of order only $1/N$, it doubles the experiment's sensitivity just by using a pre-experiment record that was sitting in the database all along.

### 5.3 Interference in Marketplace Experiments

::: {.case}
Paper: Blake and Coey (2014), "Why Marketplace Experimentation Is Harder Than It Seems: The Role of Test-Control Interference", Proceedings of the Fifteenth ACM Conference on Economics and Computation (EC). It uses a platform experiment to expose the systematic bias of the user-level A/B on marketplace platforms, and it is the empirical support for Sections 3.5 and 3.6; the methodological counterpart is Bojinov, Simchi-Levi, and Zhao (2023) on the theory of switchback design.

Method: the core argument is that on a marketplace platform the treatment and control groups interfere with each other through the shared market mechanism, making the standard A/B estimate deviate from the global effect. Taking an e-commerce platform as the example, if treatment raises the bids or activity of treatment-group buyers, they crowd out control-group buyers in the auction or the matching, so control is suppressed, and the difference between the groups overstates the effect of a full rollout. The paper uses a real experiment on eBay to show the magnitude of this interference by comparing auctions according to the mix of bidders: it compares only auctions in which most bidders are treated with auctions in which most bidders are controls, which weakens the see-saw within a single auction (interference across auctions may remain). Bojinov et al., for their part, give a formal framework, optimal design, and inference for switchback design.

Data: a marketing email experiment on eBay, randomized at the user level to decide who receives the email; users who received it and control users bid in the same auctions, so each extra auction one side wins is an auction the other side loses.

Results: the naive estimate that ignores test-control interference overstates the effect of the email campaign by about a factor of two, because some of the auctions the treatment group won were taken from the control group. The lesson is about design: to estimate the effect of a full rollout, the granularity of randomization must put competing units in the same treatment state, which is exactly the starting point of the cluster and switchback designs of Section 3.6, at the cost of fewer independent units and larger variance. This "trade bias for variance" tradeoff is the inescapable core tension of marketplace experiments.

Limitations: the effective sample size of a cluster design collapses to the number of markets, so the variance is large and it is especially hard on platforms with few markets; switchback relies on the treatment effect clearing quickly in time with no long lag, otherwise cross-block contamination reappears; and judging whether a given intervention is subject to interference, and how much, still needs a substantive judgment about the market mechanism, with no once-and-for-all test.
:::

Taken together, the three make the meaning of the anchoring clear: Lewis and Reiley show that even an experiment with perfect identification needs more than a million users to overcome the noise, so power is the first gate; Deng et al. show how to use pre-experiment data to halve the noise and double the sensitivity; Blake and Coey, and Bojinov et al., reveal that choosing the wrong randomization granularity makes the experiment precisely estimate the wrong quantity, and interference must be treated with design rather than statistics. Their common lesson is that the success or failure of an experiment is mostly decided in the design before it ever starts.

## 6 A Full Walkthrough on the Lumen Data

Now we run the earlier tools on Lumen from start to finish. The code below uses R 4.6.1 with a fixed random seed for reproducibility, and every number quoted in the text comes from the actual output of running this code. The basic setup: user two-week revenue has mean 5 and standard deviation 6, the correlation between pre-experiment revenue and experiment-period revenue is 0.69, and the true effect of the new checkout page is 0.10 (a 2% lift).

### 6.1 The DGP and the Opening Null Result

The design parameters are as follows: each user has a persistent value $v$, and both the pre-experiment revenue $X$ and the experiment-period control revenue $Y(0)$ equal $5 + 5v$ plus independent noise with standard deviation 3.317, so the correlation between the two is $5^2/(5^2 + 3.317^2) \approx 0.69$; treatment adds 0.10 to revenue.

```r
gen_users <- function(n) {
  v  <- rnorm(n)
  X  <- 5 + 5 * v + rnorm(n, 0, 3.317)   # pre-period revenue
  Y0 <- 5 + 5 * v + rnorm(n, 0, 3.317)   # control potential
  Y1 <- Y0 + 0.10                        # treated potential (2% lift)
  data.frame(X = X, Y0 = Y0, Y1 = Y1)
}
```

First reproduce the opening. With 15,000 users per arm, random assignment, and a difference-in-means $t$ test: the difference is 0.059, the standard error 0.069, $t = 0.86$, $p = 0.392$, not significant. Yet the true effect is 0.10. This design's 80%-power MDE at $n = 15{,}000$ is 0.194 (a 3.9% lift), and its power against the true 2% effect is only 0.303, and verifying by 2,000 simulation repetitions, the measured rejection rate is 0.306, in agreement with the theory. The null result is not no effect, it is an experiment too small.

### 6.2 Power and Sample Size

```r
za <- qnorm(0.975); zb <- qnorm(0.80); sigma <- 6; delta <- 0.10
mde <- (za + zb) * sigma * sqrt(2 / 15000)              # 0.194
n80 <- 2 * sigma^2 * (za + zb)^2 / delta^2              # ~56500
```

To detect the true 0.10 effect with 80% power, each arm needs about 56,500 users, nearly four times the actual investment. Power climbs with sample size as follows:

| Per-arm sample size | Power to detect the 2% effect |
|---|---|
| 5,000 | 0.13 |
| 10,000 | 0.22 |
| 15,000 | 0.30 |
| 25,000 | 0.46 |
| 40,000 | 0.65 |
| 56,500 | 0.80 |
| 80,000 | 0.92 |
| 120,000 | 0.98 |

Power climbs only slowly in $n$ (the signal-to-noise ratio in the power formula grows as $\sqrt{n}$; equivalently, the MDE falls as $1/\sqrt{n}$), and lifting it from 30% to 80% by piling on sample takes nearly four times the traffic, which pushes the incentive toward the variance reduction of the next section.

![Power to detect the true 2% effect as a function of per-arm sample size. The orange line is the naive difference-in-means, the blue line is after CUPED adjustment, and the dashed line is 80% power. The opening 15,000-user experiment (orange dot) has only 30% power; CUPED shifts the whole curve left, nearly halving the sample needed for the same power.](assets/fig/fig_27_power.svg)

### 6.3 CUPED: Cutting the Noise in Half

```r
theta <- cov(Y, X) / var(X)                    # 0.692
Ycv   <- Y - theta * (X - mean(X))
est   <- mean(Ycv[D == 1]) - mean(Ycv[D == 0])
```

Adjust with the pre-experiment revenue $X$ via CUPED. Here $\theta = 0.692$, and the variance of the adjusted estimator drops to 0.526 times the original (the empirical variance-retention ratio over 3,000 simulated experiments), agreeing with $1 - \rho^2 = 0.518$ computed from the design parameters, so about 47% of the variance is cut. Back to the opening 15,000-user data: before adjustment $p = 0.392$, after adjustment the estimate is 0.107 with standard error 0.050, $t = 2.14$, $p = 0.032$; the same data, the same experiment, and CUPED makes the missed effect significant. This is a demonstration with a known truth; in practice CUPED and its covariate must be fixed before the outcome is seen, as Section 3.2 says, not swapped in after a null has come in. The adjustment introduces at most a bias of order $1/N$ (Section 3.8). In the 3,000 simulated experiments the mean of the CUPED estimates differs from the true effect by 0.0009, about one Monte Carlo SE, so the simulation detects no bias. The gain in sensitivity is real: at $n = 15{,}000$, in a separate simulation of 3,000 experiments that applies both tests to the same draws, the power rises from 0.305 to 0.502, and the sample needed for 80% power falls from about 56,500 to about 29,000, nearly a halving, without recruiting a single extra user.

### 6.4 Peeking and the Always-Valid Test

```r
# A/A test (no effect): K equally spaced looks, stop at the first p < 0.05
lk <- round(seq(n_max / K, n_max, length.out = K))
hit <- FALSE
for (nk in lk) {
  db <- mean(yT[1:nk]) - mean(yC[1:nk])
  se <- sqrt(var(yT[1:nk]) / nk + var(yC[1:nk]) / nk)
  if (abs(db / se) > qnorm(1 - alpha / 2)) { hit <- TRUE; break }
}
```

First see the harm of peeking. Monitoring a truly null A/A test continuously, the naive fixed-threshold false positive rate balloons with the number of looks: 1 look 0.049, 2 looks 0.082, 5 looks 0.145, 10 looks 0.193, all 14 looks 0.213 (4,000 simulated experiments, Monte Carlo SE at most 0.007). A redesign with no effect, allowed to be peeked at daily, has better than a one-in-five chance of being "found." Switching to mSPRT, monitoring the same 14 times continuously, the type I error is only 0.008. The type I error of mSPRT also rises with the number of looks, from 0.0023 at one look, but it stays far below the nominal 0.05 at all five numbers of looks. The type I error rates of mSPRT are exact: revenue is normal with a known variance, so numerical integration from one look to the next gives the rates without simulation error. The cost is power. In this example each arm ends at 40,000 users, with 14 equally spaced looks and prior variance $\sigma_{\mathrm{mix}}^2 = 0.01$. Against the true 2% effect, mSPRT's power is 0.312 (4,000 simulated experiments, Monte Carlo SE 0.007), below the fixed-sample test's 0.654 at the same terminal size (the 40,000 row of the table in Section 6.2), and this conservatism is precisely the price of "stop anytime," especially sharp for a small effect like this one that can only be seen once the full sample is collected.

![The type I error rate under continuous monitoring as a function of the number of looks. The orange line is the naive fixed 0.05 threshold (4,000 simulated experiments), ballooning from the nominal 0.05 all the way to 0.21 at 14 looks; the blue line is mSPRT (exact values), which also rises with the number of looks, from 0.0023 at one look to 0.008 at 14 looks, and stays far below 0.05 throughout.](assets/fig/fig_27_peeking.svg)

### 6.5 Interference and Switchback

```r
# marketplace: capacity C shared; treated users cannibalize control's supply
slot_outcome <- function(want_prob) {
  wants  <- rbinom(length(want_prob), 1, want_prob)
  serve  <- if (sum(wants) > C) C / sum(wants) else 1   # capacity rationing
  wants * rbinom(length(wants), 1, serve)
}
```

Lumen's delivery marketplace has a shared-capacity constraint: 80 markets, 12 blocks per market, 600 users per block, and capacity 150 (when demand exceeds capacity, each user who wants to order is served with probability capacity divided by demand, so the capacity limit holds on average). The new page raises users' willingness to order from 0.20 to 0.35; each market-block's demand is further multiplied by a congestion multiplier drawn from $\mathrm{U}(0.6, 1.6)$ (some blocks are busy, others quiet), so willingness to order is at most $0.35 \times 1.6 = 0.56$. The true global effect (all-new versus all-old, each world simulated six times) is 0.040, with the all-control world producing 0.207 per person and the all-treatment world 0.247, a difference of 0.040. The estimates from three designs, over 200 replications:

| Design | Estimate | Bias | Sampling SD |
|---|---|---|---|
| User-level A/B | 0.129 | +0.089 | 0.001 |
| Switchback | 0.040 | 0.000 | 0.002 |
| Cluster | 0.040 | 0.000 | 0.002 |

The user-level A/B gives 0.129, overstating the true global effect by a factor of 3.2, because treatment users cannibalized control's capacity, and both sides are biased. Switchback (flipping whole blocks) and cluster (assigning whole markets) both land almost exactly on 0.040, because each block or market experiences a globally consistent treatment state, and the cannibalization happens within groups, not contaminating across them. The cost is variance: the sampling SD of the two interference-robust designs (0.002) is markedly larger than the wildly biased but very stable user-level estimate (0.001), the interference-variance tradeoff laid out in numbers.

![The effect estimates from the three designs against the true global effect (green dashed line). The user-level A/B overstates badly because of capacity cannibalization, while switchback and cluster land on the truth but with wider confidence intervals, trading variance for unbiasedness.](assets/fig/fig_27_interf.svg)

The walkthrough of this section can be summarized as follows: on one and the same platform, randomization is perfect throughout, and the opening 15,000-user experiment, being underpowered, misreports the true 2% effect as null; a power analysis could compute this before the experiment starts, CUPED uses pre-experiment data to halve the noise and make the effect significant on the same data, the sequential mSPRT holds the test level while allowing continuous monitoring where naive peeking pushes the false positive rate to 0.21, and the user-level A/B overstates the global effect by a factor of 3.2 because of capacity interference while switchback and cluster trade variance back for unbiasedness. The success or failure of an experiment is mostly in the design, not in the analysis.

### 6.6 Running Assignment, Adjustment and Noncompliance

The tools of Sections 3.7 to 3.9 are each run once on a new Lumen experiment. The experiment has 4,000 users and four pre-treatment covariates (pre-experiment revenue, activity, account age and lifetime value); the users fall into four spending segments by lifetime value, and the effect is additive and equal to 0.30. The scripts `07_rerand.R` to `10_ri_strat.R` do all the Monte Carlo work and store the results in `res_*.rds`; the blocks below start from the stored files. The assignment step reads only `lumen_design.rds`: the design stage of `07_rerand.R` does not open the outcome file.

```r
source("added_fns.R")
rule <- lumen_design_rule(".")                             # reads lumen_design.rds only: K = 4, pi_a = 0.10
d <- rerandomize(rule$X, rule$n1, rule$a, seed = 253002)    # first complete randomization with MD <= a
round(c(N = rule$n, K = rule$k, pi_a = rule$pa, a = rule$a, v_a = v_a(rule$k, rule$a), MD = attr(d, "M"),
        tries = attr(d, "tries")), 3)
out <- readRDS("lumen_outcomes_added.rds")                  # read only after the assignment is fixed
y <- ifelse(d == 1L, out$y1, out$y0)
r <- readRDS("res_rerand.rds")                              # Monte Carlo and reference sets (07_rerand.R)
round(c(tau = mean(out$y1 - out$y0), R = r$params$R, est = dim_est(y, d)$est,
        unlist(r$run[c("lo", "hi", "ri_lo", "ri_hi")]), ri_lo_max = max(r$run$ri_lo_seeds)), 3)
round(c(R2 = r$R2, var_x = r$var_ratio_x, v_a = r$va, var_y = r$var_ratio_y, var_y_mcse = r$var_ratio_y_mcse,
        theory_y = r$var_ratio_y_theory, se_over_sd = r$sd$neyman_se_rr / r$sd$rr_true,
        width_ratio = r$width$ratio_ri_neyman), 3)
round(c(acc_mcse = r$acc_rate_mcse, var_x_mcse = r$var_ratio_x_mcse, cover_ri_mcse = r$cover$ri_mcse,
        width_ratio_mcse = r$width$ratio_ri_neyman_mcse), 3)
round(c(acc = r$acc_rate, cover_neyman = r$cover$neyman_rate, cover_ri = r$cover$ri_rate,
        cover_ri_cr = r$cover$ri_cr_rate), 4)
```

The acceptance threshold $a = 1.06$ corresponds to $\pi_a = 0.10$, with $v_a = 0.169$; the assignment drawn in the code above (seed 253002) was accepted at the first draw, with $\mathrm{MD} = 0.761$. Of the candidate assignments drawn in 2,000 rerandomizations, a share of 0.0984 was accepted (Monte Carlo SE 0.002); the variance of the four covariate mean differences fell to 0.168 times its value under complete randomization (0.002), and the variance of the estimate to 0.488 times (0.015), against predictions of 0.169 and 0.497 from Theorem 1. The difference in inference is larger: the usual Neyman 95% interval covers the truth in a share of 0.9955 of the assignments, and the Neyman standard error is 1.43 times the true sampling standard deviation; when the reference assignments are redrawn under the same acceptance rule, the randomization interval covers at a rate of 0.9585 (Monte Carlo SE 0.007), and its average width is 0.721 times that of the Neyman interval (0.013); if the reference assignments are drawn by complete randomization instead, coverage goes back up to 0.996. The estimate under this assignment is 0.289: the Neyman interval [-0.090, 0.667] covers zero, while the interval under the acceptance rule, [0.017, 0.562], does not; across the reference set used here and three others, the lower endpoint lies between 0.017 and 0.030.

![The distribution of the difference in means in the new Lumen experiment over 2,000 complete randomizations (gray) and 2,000 rerandomizations (blue, $\mathrm{MD} \leq 1.06$, $\pi_a = 0.10$, written `M` and `p_a` in the legend). The solid dark blue line is the true effect of 0.30; the red dashed lines are drawn one Neyman 95% interval half-width on either side of the true effect, and the dark blue dotted lines one half-width of the randomization interval under the same acceptance rule on either side. Rerandomization narrows the distribution, and the Neyman interval does not narrow with it.](assets/fig/fig_27_rerand.svg)

```r
f <- r$fail                                                 # 100 accounts, K = 2, one account with x1 = 80
round(c(n = f$n, K = f$k, pi_a = f$pa, x1_over_median = unname(f$large / f$x1_median), acc = f$acc_rate,
        var_x1 = unname(f$var_ratio_x1), v_a = f$va, cover_ri = f$cover_ri_rate), 4)
c(var_x1_mcse = round(unname(f$var_ratio_x1_mcse), 4), cover_ri_mcse = round(f$cover_ri_mcse, 3))
```

The conditions of Theorem 1 can also fail. Construct an experiment with only 100 accounts and two covariates, in which the first covariate of one account is 24.4 times the median, so that the mean differences are far from normal: the acceptance rate is only 0.0189 (nominally 0.10), and the variance of the mean difference in this covariate falls only to 0.0876 times its value under complete randomization (Monte Carlo SE 0.0013), whereas $v_a = 0.0518$. Randomization inference under the same acceptance rule does not rely on the normal approximation, and its coverage is still 0.9535 (Monte Carlo SE 0.007).

```r
des <- readRDS("lumen_design.rds")
set.seed(253011); w <- integer(rule$n); w[sample.int(rule$n, rule$n1)] <- 1L   # one complete randomization
yw <- ifelse(w == 1L, out$y1, out$y0)
round(rbind(dim = unlist(dim_est(yw, w)), lin = unlist(lin_est(yw, w, cbind(des$x_pre))),
            cuped = unlist(cuped_est(yw, w, des$x_pre))[c("est", "se")]), 3)
s <- readRDS("res_strat_adjust.rds")                        # 2,000 assignments per design (08_strat_adjust.R)
round(c(strat_exact = s$strat$var_strat_exact / s$strat$var_cr_exact, strat = s$strat$var_ratio,
        poststrat = s$strat$var_ratio_poststrat, lin = s$adjust$var_ratio$lin$ratio,
        cuped = s$adjust$var_ratio$cuped$ratio, lin_all = s$adjust$var_ratio$lin_all$ratio), 3)
round(c(strat = s$strat$var_ratio_mcse, poststrat = s$strat$var_ratio_poststrat_mcse,       # their mcse
        sapply(s$adjust$var_ratio[c("lin", "cuped", "lin_all")], `[[`, "mcse")), 3)
cov6 <- c(unlist(s$adjust$cover[c("unadj_rate", "lin_rate", "cuped_rate", "lin_all_rate")]),
          s$strat$cover_strat_rate, s$strat$cover_poststrat_rate)
c(lin_cuped_gap = signif(s$adjust$lin_cuped_gap, 3), cover_min = min(cov6), cover_max = max(cov6))
```

On the same users, stratified randomization by spending segment gives a variance 0.520 times that of complete randomization (Monte Carlo SE 0.022; the exact ratio, computed directly from the within-stratum variances without simulation, is 0.537); post-stratification after a complete randomization gives 0.545 times (0.016); the Lin estimator using only pre-experiment revenue gives 0.555 times (0.017), and CUPED also 0.555 times (0.017); the Lin estimator using the four covariates plus the segment dummies gives 0.406 times (0.014). The 95% intervals of these five approaches and of the unadjusted difference in means cover at rates between 0.940 and 0.950. The variances of the Lin estimator and CUPED differ by only $2.35 \times 10^{-4}$ of the unadjusted variance, for the reason given in Section 3.8. In a single complete randomization, the unadjusted estimate is 0.264 (standard error 0.193), and the Lin estimator and CUPED both give 0.331 (standard error 0.140).

```r
nc <- readRDS("res_noncompliance.rds")                      # 1,000 samples of 20,000 users (09_noncompliance.R)
c(n = nc$n, R = nc$mc$R)
nc$params$complier_share
round(c(itt = nc$itt$est, itt_se = nc$itt$se, fs = nc$fs$est, fs_se = nc$fs$se, wald = nc$cace$est,
        wald_se = nc$cace$se, tsls_minus_wald = nc$tsls$est - nc$cace$est, truth = nc$truth), 3)
round(c(wald_mean = nc$mc$wald_mean, wald_mean_mcse = nc$mc$wald_mcse, cover = nc$mc$wald_cover_rate,
        cover_mcse = nc$mc$wald_cover_mcse, pp_bias = nc$mc$pp_mean - nc$truth,
        at_bias = nc$mc$at_mean - nc$truth), 3)
```

The noncompliance block is a separate simulation: each sample has 20,000 users, half of whom are pushed the pass; the probability of claiming it rises with user value and averages four in ten, and the control group cannot get it; the individual effects also rise with user value, and the average effect among compliers is 0.630. In one sample the ITT is 0.247 (standard error 0.086), the first stage is 0.395 (standard error 0.005), and the ITT divided by the first stage, the Wald estimate, is 0.625 (standard error 0.216), identical to 2SLS with $Z_i$ as the instrument. Over 1,000 samples the Wald estimate averages 0.620 (Monte Carlo SE 0.007), and the 95% interval covers at a rate of 0.951 (0.007); the average biases of the per-protocol and as-treated comparisons are 2.16 and 2.70, both upward.

```r
d2 <- assign_strat(rule$s, rule$share_capped, seed = 253031)   # treated shares 0.5, 0.5, 0.5, 0.25 by segment
y2 <- ifelse(d2 == 1L, out$y1, out$y0)
round(c(shares = rule$share_capped, dim = dim_est(y2, d2)$est, strat = unlist(strat_est(y2, d2, rule$s))), 3)
p_within <- ri_pvalue(y2, d2, rule$s, 4999, seed = 253032, scheme = "within", stat = "strat")$p
p_across <- ri_pvalue(y2, d2, rule$s, 4999, seed = 253033, scheme = "across", stat = "dim")$p
p_across_strat <- ri_pvalue(y2, d2, rule$s, 4999, seed = 253033, scheme = "across", stat = "strat")$p
round(c(p_within = p_within, p_across_dim = p_across, p_across_strat = p_across_strat), 3)
z <- readRDS("res_ri_strat.rds")$size                       # 200 placebo replications (10_ri_strat.R)
round(c(R = z$R, size_within = z$within_rate, size_within_mcse = z$within_mcse,
        size_across_dim = z$across_dim_rate, size_across_strat = z$across_rate), 3)
```

The last block switches to a different stratified design: the treated share in the heavy-spending segment is cut to a quarter, while the other three segments stay at one half. The true effect is a positive 0.30, yet the unstratified difference in means is -0.607: heavy users are under-represented in the treatment group, which pulls down its mean. The stratified estimate is 0.223. Both permutation tests test the sharp null that the treatment has no effect on anyone. Permuting within strata with the stratified statistic gives a p-value of 0.118, which does not reject at the 5% level: the standard error of the stratified estimate is 0.144, so even the true effect of 0.30 is only about two standard errors, and the failure to reject zero reflects the precision of this one experiment, not an error in the test. Permuting across all users with the difference in means gives a p-value of 0.002, declaring a positive effect significantly negative. With pre-experiment revenue used as a placebo outcome on which the effect is zero, in 200 replications permutation within strata rejects at a rate of 0.045 (Monte Carlo SE 0.015), while permutation across all users with the difference in means rejects in all 200, a rejection rate of 1.000. If permutation across all users is paired with the stratified statistic instead, the p-value in this example is 0.112 and the rejection rate 0.045, so the error is small; the validity of permutation within strata comes from the design and does not depend on such a coincidence.

The runs of this section can be summarized as follows: under the conditions of Theorem 1, rerandomization delivers the predicted variance reduction, and when the normality condition fails, both the acceptance rate and the variance reduction of the mean difference in the skewed covariate depart from the values the theorem gives; after rerandomization the usual Neyman interval is too wide, while randomization inference under the acceptance rule covers at close to the nominal level with narrower intervals; stratification and the various adjustments all remove nearly half of the variance or more, and the Lin estimator and CUPED differ negligibly when the arms are equal and the effect is additive; under noncompliance the Wald ratio lands near the complier effect, and the per-protocol and as-treated comparisons are biased upward in this setting, where high-value users claim more often; when the treated shares differ across strata, permutation across all users with the difference in means rejects in every one of the 200 placebo replications, while permutation within strata holds the test level.

## 7 Failure Modes and Robustness

Everything in the simulation is constructed, but real experiments come with a long list of pitfalls, and this section lays out the most common failure modes and their actionable remedies.

The most basic failure is being underpowered yet treating the null result as settled, already detailed in Section 1. Its twin error is post-hoc power analysis: taking a nonsignificant result and computing an "observed power" for self-comfort, which is circular reasoning, since observed power is just a monotone transform of the $p$ value and provides no information at all. The right discipline is to fix the MDE and sample size before the experiment starts, and even if the result is nonsignificant, report the confidence interval and let the width of the interval speak. A wide interval covering both 0 and a business-important effect should honestly be read as "not measured precisely," not as "no effect."

The second kind is sample ratio mismatch (SRM). The experiment is designed 50/50, but the two groups' sample proportions actually received deviate significantly (say 50.5/49.5, which can be anomalous in a large sample), and this is almost always the signal of a system bug: a flaw in the splitting logic, lost logs for one group, a redirect that drops some users. Once SRM appears, the premise of randomization has broken, and any effect estimate is untrustworthy. The response is to make the SRM test (a chi-square test on the group counts) the first automatic guardrail of every experiment, and if it fails, check the pipeline first and do not look at results.

The third kind is time-related contamination of the effect. The novelty effect is when users, briefly curious about a new feature, show inflated short-term metrics that fall back after a few weeks; the primacy effect is the reverse, users unaccustomed to the new page show deflated short-term metrics that slowly recover. Both make early readings unrepresentative of the long-run truth, and the response is to run long enough to see whether the metrics stabilize, or to analyze new versus returning users specifically and slice by exposure duration. Related are seasonality and day-of-week effects, where too short an experiment window mistakes the fluctuation of some special period for an effect, which is why an experiment is usually required to span at least a full weekly cycle.

The fourth kind is hiding interference behind a pretty $p$ value, already detailed in Section 3.5. Here we add one diagnostic in practice: if you suspect interference from a shared resource like capacity or inventory, you can stratify the experiment by the treatment share (say by randomly assigning different treatment proportions to different cities, the two-stage design of Section 3.3 of Chapter 28) and see whether the effect estimate varies systematically with the treatment share; if it does, the variation is evidence of interference. The cure is still to change the design (cluster or switchback), not to do any after-the-fact correction on user-level data.

The fifth kind is the confluence of multiple comparisons and selective reporting. Beyond the metric multiplicity of Section 3.4, there is a more insidious selectivity: the experiment fails to show an overall effect, so you slice into subgroups ("the overall effect is not significant, but it is for female users"), and slicing enough always finds a significant subgroup, which is subgroup fishing, essentially uncorrected multiple testing. The response is to pre-register the subgroups you will examine, apply a multiplicity correction to subgroup analyses, and treat any subgroup effect found after the fact as a hypothesis to be verified rather than a conclusion. Related is the winner's curse: picking the largest, most significant effect from a batch of experiments to ship, and its effect estimate is systematically too high, because being selected is precisely because noise favored it, so the prudent approach is to expect shrinkage on the post-ship effect, or to re-verify on held-out data.

Finally, the wisdom of Twyman's law: any result that looks especially interesting or especially anomalous is probably wrong. An absurdly large effect, a metric moving in a direction that defies common sense, the first response should be to check instrumentation (is the logging correct), check SRM, check the data pipeline, not to rush it into a ship report. The credibility of platform experiments is half in the design and half in this engineering discipline of staying skeptical of anomalous results.

The failures above can occur under any of the assignment mechanisms of Section 3.7; the design choices of Sections 3.7 to 3.9 bring two more. The first is to assign one way and infer another. After rerandomization, or after stratification with equal shares across strata, computing the Neyman standard error as if under complete randomization is too conservative on average, and effects that could have been detected are easily missed. In Section 6.6 the coverage of the Neyman interval after rerandomization is 0.9955; after stratification the interval is likewise conservative, on the evidence of existing simulations, which Section 6.6 does not repeat (see Bruhn and McKenzie 2009, pp. 217-218); when the shares differ across strata, permuting across all users with the difference in means as the statistic is not merely conservative but leads to wrong conclusions, and the rejection rate on the placebo outcome in Section 6.6 is 1.000. Nor is the conservatism guaranteed every time: on the same data, it is uncertain whether the version with or without stratum dummies gives the smaller p-value, so an analyst may try both and report the more significant one (see Bruhn and McKenzie 2009, pp. 218-219). Worse is redrawing without a recorded rule, drawing again whenever the split looks unbalanced: afterward there is no way to reconstruct which assignments could have occurred, and randomization inference based on the design becomes impossible (p. 219 of the same paper). The response is to write the stratification variables, the acceptance threshold and the seed into the pre-analysis plan, and to analyze as designed.

The second is picking the regression adjustment after the fact. Which covariates to use, whether to add interactions, CUPED or the Lin estimator: each switch is one more test on the same data, and choosing the most significant after seeing the results is the same mistake as the multiple testing of Section 3.4, only dressed up as "improving precision." The strongest reason for holding to the unadjusted estimate is precisely transparency and protection against specification search, and the unadjusted estimate should be reported first (see Lin 2013, pp. 295, 313). The response is to report the difference-in-means first and then the adjusted estimates written into the pre-analysis plan (see Olken 2015, p. 67), marking any adjustment outside the plan as such.

Stringing these failure modes together, the difficulty of digital experimentation has never been in identification, since randomization delivers identification as a free lunch; the difficulty is in designing the experiment so that it sees what it should see, is not fooled by noise or peeking, and does not mistake interference for effect. Power analysis, CUPED, sequential methods, the SRM guardrail, and interference-robust designs are all safeguards provided to make an experiment with perfect identification really answer the right question, and none of them can substitute for careful thought about the design before the experiment starts.

The checklist for a digital experiment is in Section 5.6 of Chapter 37.

## 8 Further Reading

::: {.readings}
Required reading, in suggested reading order:

- Kohavi, Tang and Xu (2020, Trustworthy Online Controlled Experiments). The authoritative survey textbook on platform experimentation, the practical panorama of every section of this chapter, best read first as an overview.
- Lewis and Reiley (2014, Quantitative Marketing and Economics). A large randomized experiment on online ads and offline sales whose sample only just reaches the edge of what can be measured, and read closely how it uses the experiment to check observational estimators.
- Lewis and Rao (2015, Quarterly Journal of Economics). The real-world version of Section 1 of this chapter, and read closely how noisy individual sales are relative to the per-person ad cost, and how large a sample that forces.
- Deng, Xu, Kohavi and Walker (2013, WSDM). The original CUPED paper, and read the derivation of the variance reduction and the choice of pre-experiment covariate closely.
- Johari, Koomen, Pekelis and Walsh (2017, KDD) and (2022, Operations Research). The peeking problem and always-valid inference, the source of mSPRT, and read the type I error control under continuous monitoring closely.
- Blake and Coey (2014, ACM EC). The cautionary work on interference in marketplace experiments, the empirical support for Section 3.5.

Further reading:

- Kohavi, Deng, Frasca, Walker, Xu and Pohlmann (2013, KDD). Lessons learned from large-scale online experimentation, the source of guardrails like SRM and Twyman's law.
- Bojinov, Simchi-Levi and Zhao (2023, Management Science). The optimal design and inference theory for switchback design, the methodological basis for Sections 3.6 and 4.4.
- Athey, Eckles and Imbens (2018, Journal of the American Statistical Association). Exact tests under network interference, making interference itself the object of hypothesis tests (null hypotheses about spillovers) rather than only a threat.
- Xu, Chen, Fernandez, Sinno and Bhasin (2015, KDD). LinkedIn's experimentation platform in practice, how engineering and statistics combine.
- Deng, Lu and Litz (2017, WSDM). The pitfalls, challenges, and solutions in analyzing online A/B tests, a practical checklist for avoiding traps.
- Bakshy, Eckles and Bernstein (2014, WWW). Facebook's experimentation infrastructure PlanOut, the design and execution of large-scale experiments.
- Morgan and Rubin (2012, The Annals of Statistics). The conditions under which rerandomization is valid and its theoretical properties, and the source of Theorem 1 in Section 3.7.
- Lin (2013, The Annals of Applied Statistics). A reply to Freedman's critique of regression adjustment, and the source of Theorem 2 in Section 3.8.
- Li, Ding and Rubin (2018, PNAS). Large-sample theory after rerandomization.
:::

::: {.apa-refs}
- Athey, S., Eckles, D., & Imbens, G. W. (2018). Exact p-values for network interference. *Journal of the American Statistical Association, 113*(521), 230-240. https://doi.org/10.1080/01621459.2016.1241178
- Bakshy, E., Eckles, D., & Bernstein, M. S. (2014). Designing and deploying online field experiments. In *Proceedings of the 23rd International Conference on World Wide Web* (pp. 283-292). Association for Computing Machinery. https://doi.org/10.1145/2566486.2567967
- Blake, T., & Coey, D. (2014). Why marketplace experimentation is harder than it seems: The role of test-control interference. In *Proceedings of the Fifteenth ACM Conference on Economics and Computation* (pp. 567-582). Association for Computing Machinery. https://doi.org/10.1145/2600057.2602837
- Bojinov, I., Simchi-Levi, D., & Zhao, J. (2023). Design and analysis of switchback experiments. *Management Science, 69*(7), 3759-3777. https://doi.org/10.1287/mnsc.2022.4583
- Bruhn, M., & McKenzie, D. (2009). In pursuit of balance: Randomization in practice in development field experiments. *American Economic Journal: Applied Economics, 1*(4), 200-232. https://doi.org/10.1257/app.1.4.200
- Deng, A., Lu, J., & Litz, J. (2017). Trustworthy analysis of online A/B tests: Pitfalls, challenges and solutions. In *Proceedings of the Tenth ACM International Conference on Web Search and Data Mining* (pp. 641-649). Association for Computing Machinery. https://doi.org/10.1145/3018661.3018677
- Deng, A., Xu, Y., Kohavi, R., & Walker, T. (2013). Improving the sensitivity of online controlled experiments by utilizing pre-experiment data. In *Proceedings of the Sixth ACM International Conference on Web Search and Data Mining* (pp. 123-132). Association for Computing Machinery. https://doi.org/10.1145/2433396.2433413
- Freedman, D. A. (2008). On regression adjustments to experimental data. *Advances in Applied Mathematics, 40*(2), 180-193. https://doi.org/10.1016/j.aam.2006.12.003
- Johari, R., Koomen, P., Pekelis, L., & Walsh, D. (2017). Peeking at A/B tests: Why it matters, and what to do about it. In *Proceedings of the 23rd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 1517-1525). Association for Computing Machinery. https://doi.org/10.1145/3097983.3097992
- Johari, R., Koomen, P., Pekelis, L., & Walsh, D. (2022). Always valid inference: Continuous monitoring of A/B tests. *Operations Research, 70*(3), 1806-1821. https://doi.org/10.1287/opre.2021.2135
- Johari, R., Pekelis, L., & Walsh, D. J. (2016). *Always valid inference: Bringing sequential analysis to A/B testing* (arXiv:1512.04922v2). arXiv. https://doi.org/10.48550/arXiv.1512.04922
- Kohavi, R., Deng, A., Frasca, B., Walker, T., Xu, Y., & Pohlmann, N. (2013). Online controlled experiments at large scale. In *Proceedings of the 19th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 1168-1176). Association for Computing Machinery. https://doi.org/10.1145/2487575.2488217
- Kohavi, R., Tang, D., & Xu, Y. (2020). *Trustworthy online controlled experiments: A practical guide to A/B testing*. Cambridge University Press.
- Lewis, R. A., & Rao, J. M. (2015). The unfavorable economics of measuring the returns to advertising. *The Quarterly Journal of Economics, 130*(4), 1941-1973. https://doi.org/10.1093/qje/qjv023
- Lewis, R. A., & Reiley, D. H. (2014). Online ads and offline sales: Measuring the effect of retail advertising via a controlled experiment on Yahoo! *Quantitative Marketing and Economics, 12*(3), 235-266. https://doi.org/10.1007/s11129-014-9146-6
- Li, X., Ding, P., & Rubin, D. B. (2018). Asymptotic theory of rerandomization in treatment-control experiments. *Proceedings of the National Academy of Sciences, 115*(37), 9157-9162. https://doi.org/10.1073/pnas.1808191115
- Lin, W. (2013). Agnostic notes on regression adjustments to experimental data: Reexamining Freedman's critique. *The Annals of Applied Statistics, 7*(1), 295-318. https://doi.org/10.1214/12-aoas583
- Morgan, K. L., & Rubin, D. B. (2012). Rerandomization to improve covariate balance in experiments. *The Annals of Statistics, 40*(2), 1263-1282. https://doi.org/10.1214/12-aos1008
- Olken, B. A. (2015). Promises and perils of pre-analysis plans. *Journal of Economic Perspectives, 29*(3), 61-80. https://doi.org/10.1257/jep.29.3.61
- Xu, Y., Chen, N., Fernandez, A., Sinno, O., & Bhasin, A. (2015). From infrastructure to culture: A/B testing challenges in large scale social networks. In *Proceedings of the 21th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 2227-2236). Association for Computing Machinery. https://doi.org/10.1145/2783258.2788602
:::
