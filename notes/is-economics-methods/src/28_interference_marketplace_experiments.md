---
title: "Interference, Marketplace Experiments & Equilibrium Effects"
subtitle: "Causal Design When One Unit's Treatment Changes Another's Outcome"
seriesline: "Foundations of Information Systems Economics · Chapter 28"
series: "Foundations of Information Systems Economics: Empirical Methods for Information Systems Economics"
sidebartitle: "Foundations of Information Systems Economics"
sidebarsub: "Empirical Methods for Information Systems Economics"
chapterlabel: "Chapter 28 · Interference, Marketplace Experiments & Equilibrium Effects"
---

## Introduction

Vela is a fictional delivery marketplace whose data are simulated. It randomly waives the delivery fee on half of its orders. The experiment runs flawlessly and the estimate is extremely precise: the treatment effect is $0.101$. On that basis the platform rolls the policy out to everyone, and the average outcome rises by only about $0.040$. This is not an experiment that failed. It is the market answering a question the researcher never asked.

When half of orders are subsidized, treated and control orders share the same pool of couriers. The subsidy delivers a direct benefit of $0.100$ to an individual order, but the higher treated share creates congestion, so every order bears a negative externality. The individual randomized experiment compares two kinds of orders inside the same mixed market. The full rollout changes the state of the entire market. Both numbers are causal effects, but they are not the same causal effect.

Once one person's treatment enters another person's potential outcome, writing down "a randomized experiment" is no longer enough. You must also state the randomization share, the boundary of interaction, the exposure mapping, and the target rollout scale. This chapter uses Vela to separate direct, indirect, total, and overall effects, and it compares individual, market-cluster, two-stage saturation, and switchback designs. The cluster and switchback designs deliver $0.044$ and $0.043$, closer to the full rollout of $0.040$, but their standard errors are wider too: the effective unit of randomization has moved from the order to the market-period (for the switchback, the market). There is no free lunch here, only an experiment that is more honest, and more expensive, about the right estimand.

Interference also brings three less visible problems, and Section 6 demonstrates each with a new Vela experiment. The first is the level of analysis: a restaurant featured on the homepage sells USD 762.41 a week more than its non-featured peers, yet total transaction value in the market rises by only USD 300.34 per featured slot, and the whole difference comes from what the non-featured peers stop selling. The second is exposure probabilities: restaurants with more competitors in the same cuisine are more likely to be pushed off the first screen, and a direct comparison of restaurants that were pushed off with those that were not mistakes differences in restaurant size for spillover. The third is carryover in time: a bonus for couriers keeps working for one more period after it is switched off, and a regression on the current assignment alone recovers only about four-fifths of the effect. None of the three is statistical noise; in each, the object of the comparison has changed. The theorems of this chapter state under which assumptions which comparison answers which question.

## 1 An "Unbiased" $0.101$ That Answers the Wrong Question

Within each market and period, Vela randomly gives half of orders free delivery. We regress the outcome on individual treatment while controlling for market and period fixed effects, and the coefficient is $0.101$ with an SE of $0.002$. The randomization is executed correctly and the standard error is small.

The platform then pushes the policy to all orders, and the average outcome rises by only $0.040$. Did the experiment fail? No. The individual contrast estimates the direct difference between treated and control orders at the same level of congestion. The full rollout also includes the congestion effect of $-0.060$ that every order bears in common. The experiment is unbiased for its own estimand, but it was used to answer a different policy estimand. Changing the granularity of randomization also changes the effective sample size: 192,000 rows of order data are not 192,000 independent cluster assignments.

::: {.warning}
Under interference, "a randomized experiment" is not a complete description of the estimand. You must also state the randomization share, the exposure mapping, the cluster boundary, and the target policy saturation.
:::

The same platform with a different treatment shows the problem from another side. Vela features a random set of restaurants on its homepage, and the featured restaurants sell far more than the non-featured restaurants in the same market; but customers' budgets and attention are limited, and part of what the featured restaurants gain would otherwise have gone to the non-featured restaurant next door. Merchants care about the first number, the platform about the market total. One experiment can answer both questions, provided that the design allows it and the analysis keeps them apart (Sections 2.4 and 6.4).

## 2 Exposure-dependent potential outcomes

### 2.1 From $Y_i(d)$ to $Y_i(d_i,\mathbf d_{-i})$

Without interference, unit $i$'s outcome depends only on its own assignment: $Y_i(d_i)$. With interference,

$$Y_i(\mathbf d)=Y_i(d_i,\mathbf d_{-i}),$$

the dimension of the assignment vector grows with the sample, and the potential outcomes cannot be identified one assignment vector at a time. An exposure mapping $f_i$ compresses the neighbors' assignments into a finite number of states $G_i=f_i(\mathbf d_{-i})$, and the potential outcome is written $Y_i(d_i,G_i)$. In a marketplace, $G_i$ might be the treated share in the same market, the number of nearby treated sellers, or the treatment history over recent periods. The mapping is the researcher's claim about how interference is transmitted: whose assignments matter, and in what way; Section 3.1 states it as assumption A2. Throughout this chapter, $g$ and $G_i$ always denote the exposure state and have nothing to do with the cohort $G_i$ of Chapters 21, 22, and 24; $g$ is never used as a group subscript either.

All estimands of this chapter are defined from the design-based viewpoint: units and potential outcomes are fixed, and the only randomness comes from the assignment. When the text below describes an estimand, $\mathbb E[\cdot]$ denotes the average over the units of the population.

### 2.2 Four kinds of effects

The direct effect holds the neighbors' exposure fixed at $g$:

$$\tau_D(g)=\mathbb E[Y_i(1,g)-Y_i(0,g)].$$

The indirect effect holds a unit's own treatment fixed at $d$ and changes the neighbors' exposure from $g_0$ to $g_1$:

$$\tau_I(d)=\mathbb E[Y_i(d,g_1)-Y_i(d,g_0)].$$

The exposure most often used in market experiments is the treated share of the market $c$ in which a unit sits, called its saturation $s_c$. Write $m(d,s)=\mathbb E[Y_i(d,s_c=s)]$ for the average potential outcome when a unit's own treatment status is $d$ and the saturation of its market is $s$; the four kinds of effects are then

$$\begin{aligned}
\tau_D(s) &= m(1,s)-m(0,s),\\
\tau_I(d;s,s') &= m(d,s)-m(d,s'),\\
\tau_T(s,s') &= m(1,s)-m(0,s'),\\
\tau_O(s,s') &= \bar m(s)-\bar m(s'),
\end{aligned}$$

where $\bar m(s)=s\,m(1,s)+(1-s)\,m(0,s)$ is the average outcome over all units in a market with saturation $s$, and the subscript $T$ stands for total and $O$ for overall. The total effect changes both a unit's own treatment and its environment; the overall effect compares the population mean under two assignment policies, asking not who is treated but only by how much the average outcome changes when the whole market is moved from one state to another. The definitions give directly

$$\tau_O(s,0)=s\,\tau_D(s)+\tau_I(0;s,0).$$

The policy effect equals the direct gain of the treated, counted in proportion $s$, plus the shift of all untreated-state outcomes caused by the change in the environment. In the order-subsidy experiment, Vela's direct effect is $0.100$ and the congestion effect from zero saturation to full saturation is $-0.060$, so the full-rollout effect is $0.040$. At $s=1$ no untreated unit is left in the market, and $m(0,1)$ and $\tau_D(1)$ here are the extension of the response surface to $s\to1$; for $0<s<1$ this step is not needed.

### 2.3 Partial interference

The most common simplification is partial interference: interference is assumed to occur only within a cluster and not to cross clusters. Markets, schools, villages, or geographic cells are often treated as clusters. This assumption must be supported by transaction boundaries and mobility; randomization cannot guarantee it. Couriers taking orders across zones, consumers searching across cities, or sellers operating on multiple platforms all break artificially drawn boundaries. An argument for partial interference has to rest on transaction data: what share of orders is placed across markets, what share of deliveries is completed across zones, what share of a seller's sales comes from outside its market; all of these shares can be computed before the experiment. In the homepage-featuring experiment of Section 6, customers see only their own market's homepage, so A1 holds by construction; in the experiment on competition within a cuisine, interference occurs only within the cell of one cuisine in one market.

::: {.assumption}
**A1 (partial interference)** Unit $i$'s potential outcome depends only on the assignment vector within its own cluster, and there is no treatment spillover between different clusters: if two assignment vectors $\mathbf d$ and $\mathbf d'$ agree within the cluster of $i$, then $Y_i(\mathbf d)=Y_i(\mathbf d')$.
:::

### 2.4 Congestion, business stealing, and the level of analysis

Marketplace interference usually runs in two directions. Congestion makes treatment compete for a limited supply, so the higher the treated share, the worse the service for everyone. Business stealing shifts transactions from untreated sellers to treated sellers, so the treated-control contrast also contains redistribution. The platform's total GMV may be almost unchanged while the seller-level treatment effect is large.

Section 2.1 of Chapter 18 lists the level of analysis among the items a design must state: the firm level and the market level answer different questions. Here are the definitions of the two estimands. Suppose a two-stage experiment sets the saturation of some markets to $\bar s\in(0,1)$ and of the rest to $0$:

$$\begin{aligned}
&\tau^{\mathrm{firm}}\equiv\tau_D(\bar s)=m(1,\bar s)-m(0,\bar s),\\
&\tau^{\mathrm{mkt}}\equiv\frac{\tau_O(\bar s,0)}{\bar s}=\frac{\bar m(\bar s)-m(0,0)}{\bar s}.
\end{aligned}$$

The firm-level effect compares treated and untreated firms in the same market and answers "when a share $\bar s$ of its peers is treated, how much more does a treated firm earn than its untreated peers"; this is the private return that a merchant, or a buyer of a featured slot, cares about. The market-level effect compares markets at saturation $\bar s$ with markets at $0$ and spreads the difference over the treated firms; it answers "on average, per firm that the treatment covers, by how much does the market total grow", which is the social return that the platform or a regulator cares about. Substituting the decomposition of Section 2.2 gives

$$\tau^{\mathrm{firm}}-\tau^{\mathrm{mkt}}=-\frac{\tau_I(0;\bar s,0)}{\bar s}.$$

The difference comes entirely from the spillover borne by the untreated. It is clearest with $\tau_T(\bar s,0)=m(1,\bar s)-m(0,0)$ as the baseline: $\tau^{\mathrm{firm}}=\tau_T(\bar s,0)-\tau_I(0;\bar s,0)$ and $\tau^{\mathrm{mkt}}=\tau_T(\bar s,0)+\frac{1-\bar s}{\bar s}\,\tau_I(0;\bar s,0)$. What the untreated firms stop selling because their peers are treated, $\tau_I(0;\bar s,0)<0$, is added to the gain of the treated in the firm-level comparison, because the control group is itself harmed, and in the market-level comparison it is subtracted from the total once more, with $(1-\bar s)/\bar s$ untreated firms for every treated firm; the two together give a coefficient of exactly $1/\bar s$. When the spillover is negative the firm-level effect exceeds the market-level effect; when it is positive (knowledge diffusion, network effects) the order reverses. In the order subsidy the units are orders rather than firms, and the formula holds just the same: $\tau_D(0.5)=0.100$, at half saturation $\tau_I(0;0.5,0)=-0.030$, and so the market-level effect is $0.100+(-0.030)/0.5=0.040$, which is exactly the full-rollout effect, because in this DGP congestion increases linearly with saturation.

The homepage-featuring experiment of Section 6.4 is built for the level of analysis. A featured restaurant receives more views, while the total views in the market grow only moderately with the featured share; by construction, which restaurants are featured does not change the market total, only who sells more. The true $\tau^{\mathrm{firm}}$ is USD 762.41 a week and $\tau^{\mathrm{mkt}}$ is USD 300.34; the difference, USD 462.07, is 60.6% of the firm-level effect and twice the loss of each non-featured peer ($1/\bar s=2$). This share is fixed by the parameters of the DGP and by $\bar s=0.5$ and is not a general regularity.

The same numbers answer a third question: compared with a world with no featuring program at all, how much more does a featured restaurant sell? This is $\tau_T(\bar s,0)=m(1,\bar s)-m(0,0)=\tau^{\mathrm{firm}}+\tau_I(0;\bar s,0)$, which in the homepage-featuring experiment is USD 531.38. A featured restaurant sells USD 762.41 more than the non-featured restaurants in its market, but each non-featured restaurant's own sales drop by USD 231.03 compared with no featuring, and the featured restaurant's gain relative to the no-featuring world is the difference of the two. When a restaurant decides whether to buy a featured slot, the featured share of the market is barely affected by this one restaurant, and the restaurant should look at $\tau^{\mathrm{firm}}$; to evaluate how much the program benefits the featured merchants, look at $\tau_T$; to evaluate how many transactions the program brings to the market, look at $\tau^{\mathrm{mkt}}$. The three estimands correspond to three counterfactuals, and none of them is "the real effect".

Both estimands are defined only under partial interference. $m(d,s)$ writes the potential outcome as a function of a unit's own treatment and the saturation of its own market, which presumes that how other markets are treated does not matter for this market (A1) and that within this market only the treated share matters (A2 of Section 3.1). If customers compare across markets and couriers take orders across zones, a market at saturation $0$ also loses orders because of featuring in neighboring markets; the difference between treated and control markets then mixes in redistribution across markets, this difference varies with how the other markets are assigned, $\tau^{\mathrm{mkt}}$ is no longer a well-defined number, and the decomposition above loses its meaning with it. The difference between treated and untreated units within one market can still be estimated, but it is the direct effect given that the other markets are assigned as in this experiment; a different assignment gives a different number. Regional studies depend on the same condition: an estimate at the commuting-zone level includes the indirect effect of the fall in local demand, and inferring the national aggregate effect requires a separate assumption about how commuting zones interact; once positive spillovers between commuting zones are taken into account, the aggregate effect is smaller than the regional estimate but still negative (see Acemoglu and Restrepo 2020, pp. 2191-2192). Firm-level studies point to the other side: firms that adopt a technology may raise productivity and employment, while non-adopters in the same industry may shrink as they lose competitiveness, so conclusions aggregated to the industry level can differ sharply from those at the firm level (see Dixon, Hong and Wu 2021, p. 5589). The firm-level estimate is not "biased"; it answers a different question. Whatever level the estimate is made at, that is the only level at which the conclusion should be stated.

### 2.5 Short-run and equilibrium effects

Within the experimental window, supply, prices, and participation are usually roughly fixed. A long-run rollout changes courier logins, seller entry, prices, inventory, and user expectations, and the congestion effect also changes with the horizon. We can write the policy effect as $\tau(h,s)$, where $h$ is the rollout horizon and $s$ is the saturation; a single two-week experiment at $s=0.5$ identifies only the neighborhood of that support and does not provide the entire response surface. Even if a cluster design identifies the short-run total effect, it does not automatically identify the long-run equilibrium effect; the latter requires longer experiments, different saturations, institutional extrapolation, or a structural model (Section 4.8).

To summarize this section: interference makes potential outcomes depend on the assignment environment; direct, indirect, total, and overall effects are not interchangeable; partial interference and the exposure mapping are dimension-reducing assumptions that must be defended; the difference between the firm-level and market-level effects comes entirely from the spillover borne by the untreated ($-\tau_I(0;\bar s,0)/\bar s$), and both estimands presuppose partial interference.

## 3 Identification: how design matches exposure

Sections 3.5, 3.6, and 6.5 of Chapter 27 previewed and simulated cluster and switchback designs with Lumen: the user-level A/B test overstated the global effect, and both designs bought back unbiasedness at the cost of variance. This section turns that intuition into identification conditions, stating which exposure each design matches and which estimand it identifies. The three disciplines of Sections 3.7 to 3.9 of Chapter 27 hold here as well, except that the unit of randomization changes from the user to the market or the period: the way of assigning determines the distribution of the estimator (Section 3.7 of Chapter 27), pre-treatment outcomes can be used to cut variance (Section 3.8 of Chapter 27), and inference permutes only among the assignments the design allows, with the analysis plan written down before the outcomes are seen (Section 3.9 of Chapter 27).

### 3.1 Identification under an exposure mapping

Start with the most general case. A population has $N$ units with fixed potential outcomes, and the researcher's code draws, according to a known design $\Pr(\mathbf D=\mathbf d)$, the assignment vector $\mathbf D$; the exposure condition of unit $i$ is $(D_i,G_i)$, with $G_i=f_i(\mathbf D_{-i})$. We want to compare two conditions $a=(d,g)$ and $b=(d',g')$, for example "not featured, with a competitor in the same cuisine featured" and "not featured, with no one in the same cuisine featured". Write $\pi_i(a)=\Pr\{(D_i,G_i)=a\}$. Identification rests on two assumptions.

::: {.assumption}
**A2 (correct exposure mapping)** For any two assignment vectors $\mathbf d$ and $\mathbf d'$, if $d_i=d_i'$ and $f_i(\mathbf d_{-i})=f_i(\mathbf d'_{-i})$, then $Y_i(\mathbf d)=Y_i(\mathbf d')$. Hence $Y_i(d,g)$ is well defined, and the observed outcome is $Y_i=Y_i(D_i,G_i)$.
:::

::: {.assumption}
**A3 (exposure probabilities known and positive)** The design is known, and each unit's $\pi_i(a)$ and $\pi_i(b)$ can be computed from it; the analysis uses only the units whose two probabilities are both positive, the set $\mathcal U=\{i:\pi_i(a)>0,\ \pi_i(b)>0\}$, with $n$ units.
:::

::: {.theorem}
**Theorem 1 (Horvitz-Thompson identification under an exposure mapping)** Under A2 and A3, let

$$\begin{aligned}
&\hat\tau_{\mathcal U}(a,b)=\frac{1}{n}\sum_{i\in\mathcal U}\Big[\frac{\mathbf 1\{(D_i,G_i)=a\}\,Y_i}{\pi_i(a)}\\
&\qquad -\frac{\mathbf 1\{(D_i,G_i)=b\}\,Y_i}{\pi_i(b)}\Big].
\end{aligned}$$

(i) In expectation over the design, $\mathbb E[\hat\tau_{\mathcal U}(a,b)]=\tau_{\mathcal U}(a,b)\equiv\frac{1}{n}\sum_{i\in\mathcal U}\big[Y_i(a)-Y_i(b)\big]$.

(ii) For units with $\pi_i(a)=0$ (and likewise for $b$), the distribution of the observed data does not depend on $Y_i(a)$; hence, when potential outcomes are unrestricted, no estimator is unbiased for an average effect that includes these units.
:::

The proof sketch has two steps. (i): by A2, when the event $(D_i,G_i)=a$ occurs, $Y_i=Y_i(a)$, so $\mathbf 1\{(D_i,G_i)=a\}Y_i=\mathbf 1\{(D_i,G_i)=a\}Y_i(a)$; $Y_i(a)$ is a fixed number, the expectation of the indicator is $\pi_i(a)$, and A3 guarantees that we can divide by it, which gives $\mathbb E[\mathbf 1\{(D_i,G_i)=a\}Y_i/\pi_i(a)]=Y_i(a)$. The same argument applies to condition $b$, and averaging over $\mathcal U$ gives the result. (ii): when $\pi_i(a)=0$, no assignment that occurs with positive probability puts unit $i$ in condition $a$, and the observed assignments and outcomes are determined by other potential outcomes only; changing $Y_i(a)$ to any value leaves the distribution of the data, and hence the expectation of any estimator, unchanged, while the estimand changes with it, so unbiasedness cannot hold for all values at once. Theorem 1 is derived in this chapter.

In words: identification rests on only two things. One is an assumption about how interference is transmitted (A2); it constrains the potential outcomes, the design cannot guarantee it, and the data cannot prove it; in the simulation of Section 6.5 the mapping is correct by construction, while in real research it is a claim that needs to be defended. The other is a fact about the design (A3): exposure probabilities can be computed from the assignment code before any outcome is seen. The probabilities vary across units: restaurants with more competitors in the same cuisine are more likely to have a competitor featured, so directly comparing the two exposure groups compares two sets of restaurants that were different to begin with, and the weights $1/\pi_i$ restore each group to the whole of $\mathcal U$. Units with probability zero are a different matter: the data hold no information about them in that condition, so the only options are to change the estimand to the average over $\mathcal U$ and say so in the report, to change the design so that their probabilities become positive, or to add an outcome model. In Section 6.5, the 60 restaurants that are alone in their cuisine cell can never have a competitor in the same cuisine featured, so the estimand of the spillover effect is defined only for the other 1,080. For the framework of compressing the high-dimensional assignment vector into a few exposure conditions with an exposure mapping and then weighting by exposure probabilities, see Aronow and Samii (2017).

When the probabilities have no closed form, one can rerun the assignment code $R$ times according to the design and estimate $\pi_i$ by the frequency with which each unit falls into each condition. The frequencies carry Monte Carlo error of their own, and the weights $1/\pi_i$ magnify the error of small probabilities, so $R$ must be large enough; more importantly, a condition that never occurs in the reruns has frequency zero although its true probability need not be zero, and the two should be told apart by an analytical argument or a larger $R$; such a unit cannot simply be treated as a zero-probability unit of Theorem 1 (ii). The script `05_exposure_ht.R` in this chapter's code folder checks the analytical probabilities used in Section 6.5 against the frequencies from 1,000 reruns, and the two agree up to Monte Carlo error.

Individual randomization is the simplest special case of Theorem 1. When about half of the orders in every market are treated, each order is in either condition with a probability of about one half, the weighted difference in means is the ordinary difference in means, and it identifies the direct effect at that saturation. The shared congestion is the same for both groups and cancels in the difference, which is why Vela estimates $0.101$, close to the direct effect of $0.100$. If the goal is exactly "who benefits under a half rollout," individual randomization is entirely appropriate; if the goal is an all-versus-none policy comparison, individual randomization does not carry enough information.

### 3.2 Cluster randomization

Assigning the whole market-period to treatment or control makes the assignment uniform within a cluster, which lets us compare the total effect of treated markets against control markets. The cost is that the effective number of units of randomization drops from the number of orders to the number of market-periods, and the standard error must reflect dependence at the cluster-assignment level.

::: {.assumption}
**A4 (cluster isolation and exchangeability)** Clusters are drawn before treatment; the treatment status of each cluster is randomized by a known mechanism, and units in the same cluster share the same status; there is no spillover between clusters, that is, A1 holds with these clusters as the groups.
:::

Under A4 no separate mapping assumption is needed: within a cluster the assignment vector can only be all 1 or all 0, A1 already guarantees that the outcome depends only on which of these two states obtains, and A2 holds automatically. Take $a=(1,1)$ and $b=(0,0)$; each unit's two probabilities are the probabilities that its cluster is treated and not treated, and Theorem 1 gives $\tau_T(1,0)=\tau_O(1,0)=m(1,1)-m(0,0)$, the all-versus-none policy effect. The cluster design also answers only this one question: there is no control within a cluster, so direct effects and spillovers cannot be separated.

Clusters drawn too small leave residual cross-cluster spillover, while clusters drawn too large cause the effective sample to collapse. When the boundaries leak, the difference between treated and control clusters compares two states in each of which about half of the neighboring clusters are treated, rather than all versus none; under spillovers transmitted through the treated share, such as congestion, the cross-boundary part is the same for both groups and cancels in the difference, so the estimate shifts from the policy effect toward the direct effect, and the more leakage, the further it shifts. Geographic clustering is a bias-variance tradeoff, not a case of bigger is better; the variance side of the account is worked out in Section 3.8.

### 3.3 Two-stage randomization

In two-stage randomization, the first stage randomizes clusters to different saturation levels, for example $0$, $0.5$, $1$; the second stage randomizes units within a cluster at the assigned saturation. This lets us estimate the direct effect at a given saturation and also compare the spillover of different saturations onto untreated units. Here is the simplest version: $M$ markets each have $\bar n$ units; $M_1$ markets are chosen completely at random and set to saturation $\bar s\in(0,1)$, and the remaining $M_0=M-M_1$ are set to $0$; in each $\bar s$ market exactly $\bar s\bar n$ units are treated at random. The exposure mapping is $G_i=s_{c(i)}$, where $c(i)$ is the market of unit $i$. Write $\mathcal M_1$ and $\mathcal M_0$ for the two groups of markets, $\bar Y_c$ for the mean over all units in market $c$, and $\bar Y_c^{1}$ and $\bar Y_c^{0}$ for the means of treated and untreated units in an $\bar s$ market $c$.

::: {.theorem}
**Theorem 2 (estimands identified by two-stage randomization)** Under the two-stage design above (markets of equal size, $1\le M_1<M$, both stages completely randomized), A1, and A2 (mapping $G_i=s_{c(i)}$):

(i) every unit has the same exposure probabilities, all positive: $\pi_i(1,\bar s)=\bar sM_1/M$, $\pi_i(0,\bar s)=(1-\bar s)M_1/M$, $\pi_i(0,0)=M_0/M$.

(ii) the following two estimators are unbiased for $\tau^{\mathrm{firm}}$ and $\tau^{\mathrm{mkt}}$ respectively:

$$\begin{aligned}
&\hat\tau^{\mathrm{firm}}=\frac{1}{M_1}\sum_{c\in\mathcal M_1}\big(\bar Y_c^{1}-\bar Y_c^{0}\big),\\
&\hat\tau^{\mathrm{mkt}}=\frac{1}{\bar s}\Big(\frac{1}{M_1}\sum_{c\in\mathcal M_1}\bar Y_c\\
&\qquad -\frac{1}{M_0}\sum_{c\in\mathcal M_0}\bar Y_c\Big).
\end{aligned}$$

(iii) their difference is identically $-\hat\tau_I/\bar s$, where $\hat\tau_I=\frac{1}{M_1}\sum_{c\in\mathcal M_1}\bar Y_c^{0}-\frac{1}{M_0}\sum_{c\in\mathcal M_0}\bar Y_c$ is unbiased for $\tau_I(0;\bar s,0)$.
:::

The proof sketch has three steps. (i): the probability that a unit's market is set to $\bar s$ is $M_1/M$, and given that, the probability that the unit is treated is $\bar s$; multiply the two. The other two probabilities follow in the same way, and none of them depends on the unit. (ii): substitute the probabilities of (i) into the weighted mean of Theorem 1. For condition $(1,\bar s)$, the numerator of $\frac{1}{N}\sum_i\mathbf 1\{(D_i,G_i)=(1,\bar s)\}Y_i/\pi_i(1,\bar s)$ is the sum of the outcomes of all treated units in $\bar s$ markets, $\sum_{c\in\mathcal M_1}\bar s\bar n\bar Y_c^{1}$, and the denominator $N\bar sM_1/M$ equals $\bar s\bar nM_1$, so the expression simplifies to $\frac{1}{M_1}\sum_{c\in\mathcal M_1}\bar Y_c^{1}$, which by Theorem 1 is unbiased for $m(1,\bar s)$. Likewise the average of $\bar Y_c^{0}$ over $\mathcal M_1$ is unbiased for $m(0,\bar s)$ and the average of $\bar Y_c$ over $\mathcal M_0$ is unbiased for $m(0,0)$; moreover $\bar Y_c=\bar s\bar Y_c^{1}+(1-\bar s)\bar Y_c^{0}$ corresponds to $\bar m(\bar s)$, and (ii) follows from the linearity of expectation. (iii): substitute the decomposition of $\bar Y_c$ into $\hat\tau^{\mathrm{mkt}}$ and take its difference from $\hat\tau^{\mathrm{firm}}$; the two terms in the means of treated units cancel exactly, leaving $-\hat\tau_I/\bar s$. Theorem 2 is derived in this chapter.

In words: one two-stage experiment answers both the firm-level and the market-level question, and the size of business stealing is estimated from the same experiment, provided that both levels are randomized. Randomizing only within markets (individual randomization) yields only $\tau^{\mathrm{firm}}$; randomizing only between markets, all versus none (cluster randomization), yields only $\tau_O(1,0)$. The cost falls at the market level: $\hat\tau^{\mathrm{mkt}}$ and $\hat\tau_I$ compare market means, and their precision is set by the numbers of markets $M_1$ and $M_0$, not by the number of units (Section 3.8). Here A2 means "within a market only the treated share matters, not who is treated"; if it also matters whether the treated units are adjacent or of the same type, $m(d,s)$ can be read only as an average over the random assignment within markets, and the estimand changes with the way the second stage assigns. For the systematic definition of the four kinds of effects under two-stage randomization, see Hudgens and Halloran (2008); the statement and proof of Theorem 2 are given in this chapter.

A two-stage design must also fix two numbers: the saturation $\bar s$ and the number of selected markets $M_1$. $\hat\tau^{\mathrm{mkt}}$ is divided by $\bar s$: the smaller $\bar s$, the more the difference in market means is magnified and the less precise the market-level estimate; the larger $\bar s$, the fewer untreated units remain in the $\bar s$ markets and the less precise $\hat\tau^{\mathrm{firm}}$ and $\hat\tau_I$, and at $\bar s=1$ neither can be estimated. $M_1$ divides the markets: $\hat\tau^{\mathrm{firm}}$ uses only the $M_1$ selected markets, while $\hat\tau^{\mathrm{mkt}}$ and $\hat\tau_I$ compare the selected markets with the other $M_0$, so too few markets in either group makes $\hat\tau^{\mathrm{mkt}}$ and $\hat\tau_I$ imprecise. The estimand itself also changes with $\bar s$: spillovers and congestion often vary nonlinearly with saturation, so at $\bar s=0.5$, $\tau^{\mathrm{firm}}$ cannot be taken as one merchant's gain under a full rollout, and extrapolating to other saturations requires more levels (Section 4.6).

In the order-subsidy DGP, the spillover onto control at half saturation is $-0.030$, and the all-versus-none total effect is $0.040$; these two numbers are estimands computed from the DGP, not estimates. Only the homepage-featuring experiment of Section 6.4 actually samples by two-stage randomization.

### 3.4 Graph-cluster randomization

If interference propagates along a buyer-seller, friendship, or transaction network, one can use graph-cluster randomization, grouping densely connected nodes into the same cluster to reduce cross-group edges. Exposure probabilities are then often unequal: how many of a node's neighbors fall in other clusters determines how likely it is that "all its neighbors are treated". Theorem 1 applies unchanged; $\pi_i(a)$ can be computed analytically from the design, or by rerunning the assignment code a thousand times and taking the frequency with which each node falls into each condition (the script `05_exposure_ht.R` checks the two methods against each other for the design of Section 6.5). The weights $1/\pi_i$ can be extremely large, which calls for Horvitz-Thompson or Hájek weighting and a report of the largest weight; whether the graph is defined before treatment or is itself changed by treatment must also be stated.

### 3.5 Switchback experiments

When an entire market must share a single policy, we can switch between treatment and control over time. Each market serves as its own control, which suits ride-hailing pricing, dispatch, and marketplace ranking. Identification requires the assignment schedule to be randomized and requires handling time trends, serial correlation, and carryover.

![Switchback schedule for six markets. Each market switches between treatment and control in two-period blocks, with a randomized starting state; the same market supplies its counterfactual in different periods.](assets/fig/fig_28_switchback.svg)

For market $c$ in period $t$, write $D_{ct}$ for the assignment, $D_{c,t-\kappa:t}=(D_{c,t-\kappa},\ldots,D_{ct})$ for the assignments of the last $\kappa+1$ periods, $\mathbf 1_{\kappa+1}$ and $\mathbf 0_{\kappa+1}$ for runs of $\kappa+1$ entries equal to 1 and $\kappa+1$ entries equal to 0, and $Y_{ct}$ for the market-period outcome, with $M$ markets and $T$ periods. $\kappa$ is the number of carryover periods; it is written like the anticipation $\kappa$ of Chapter 21 but points the other way: anticipation is future treatment affecting the present, carryover is past treatment affecting the present.

::: {.assumption}
**A5 (no anticipation)** The potential outcome in period $t$ does not depend on assignments after period $t$.
:::

::: {.assumption}
**A6 (carryover of at most $\kappa$ periods)** There is a $\kappa$, given in advance, such that the potential outcome of market $c$ in period $t$ depends only on the assignments of that market in the last $\kappa+1$ periods: $Y_{ct}=Y_{ct}(D_{c,t-\kappa:t})$; how other markets switch does not affect it, that is, A1 holds with markets as clusters.
:::

When the platform does not announce the switches, A5 is guaranteed by the design; the $\kappa$ in A6 is a known upper bound on the length of carryover and has to come from domain knowledge (see Bojinov, Simchi-Levi and Zhao 2023, pp. 6-7; this chapter cites the pages and numbering of that paper as in its arXiv version `arXiv:2009.00148v4`, whose pages differ from those of the journal version). The estimand is the average effect of persistent treatment against persistent control (equation (1) on p. 7 of the same paper, averaged here over markets as well):

$$\tau_\kappa=\frac{1}{M(T-\kappa)}\sum_{c=1}^{M}\sum_{t=\kappa+1}^{T}\big[Y_{ct}(\mathbf 1_{\kappa+1})-Y_{ct}(\mathbf 0_{\kappa+1})\big].$$

The estimator uses only the periods in which the assignments of the last $\kappa+1$ periods are all the same, weighted by the probabilities the design gives (equation (4) on p. 10 of the same paper):

$$\begin{aligned}
&\hat\tau_\kappa=\frac{1}{M(T-\kappa)}\sum_{c=1}^{M}\sum_{t=\kappa+1}^{T}Y_{ct}\Big[\\
&\qquad \frac{\mathbf 1\{D_{c,t-\kappa:t}=\mathbf 1_{\kappa+1}\}}{\Pr(D_{c,t-\kappa:t}=\mathbf 1_{\kappa+1})}\\
&\qquad -\frac{\mathbf 1\{D_{c,t-\kappa:t}=\mathbf 0_{\kappa+1}\}}{\Pr(D_{c,t-\kappa:t}=\mathbf 0_{\kappa+1})}\Big].
\end{aligned}$$

::: {.theorem}
**Theorem 3 (Horvitz-Thompson estimation in a switchback; Bojinov, Simchi-Levi and Zhao 2023 Proposition 1 and p. 18)** Suppose each market's switching schedule is drawn at random with probabilities fixed in advance, and every probability in $\hat\tau_\kappa$ is known and positive. (i) Under A5 and A6, $\mathbb E[\hat\tau_\kappa]=\tau_\kappa$. (ii) If the true carryover is shorter than $\kappa$ periods, $\tau_\kappa$ is still the effect of persistent treatment against persistent control, and (i) holds unchanged; if the true carryover is longer than $\kappa$ periods, $\hat\tau_\kappa$ is in general biased for the effect of persistent treatment against persistent control.
:::

The proof sketch has two steps. (i): by A5 and A6, when the last $\kappa+1$ periods are all 1, $Y_{ct}=Y_{ct}(\mathbf 1_{\kappa+1})$, which is a fixed number; the expectation of the indicator equals the probability in the denominator, so the expectation of the first term is $Y_{ct}(\mathbf 1_{\kappa+1})$; likewise for the second term, and averaging over $c$ and $t$ gives the result, by the same argument as for Theorem 1. Proposition 1 on p. 10 of the paper is stated for the time series of one experimental unit and for regular switchback designs (a coin is tossed at prespecified randomization points, so the probabilities are automatically positive); here the condition is written as probabilities known and positive, and the proof is unchanged. A6 already rules out spillovers between markets, so an equality that holds market by market still holds for the average over markets, and this step does not require the markets' schedules to be independent of one another. (ii): when carryover lasts only $\kappa'<\kappa$ periods, the potential outcomes after $\kappa+1$ and after $\kappa'+1$ persistent periods are the same, and A6 still holds; when carryover is longer than $\kappa$ periods, in the periods whose window is all 1 the outcome still depends on assignments before the window, which vary with the draw, so the expectation is a mixture of potential outcomes under different histories and in general differs from the potential outcome under persistent treatment, and the notation $Y_{ct}(\mathbf 1_{\kappa+1})$ itself no longer applies in this case (p. 18 of the paper).

In words: the Horvitz-Thompson estimator has washout built in. It uses only the periods with no switch in the last $\kappa+1$ periods and weights by probabilities to correct for how unevenly such periods occur in the schedule: Vela's courier-bonus experiment tosses a fair coin every two periods, and with $\kappa=1$, the second period of a block is necessarily the same as the period before, so the probability that both periods are treated is 1/2, while in the first period of a block the coins of this block and of the previous block must both come up treated, so the probability is 1/4; the probabilities that both periods are control are the same. The estimator needs no outcome model; the price is variance (Section 6.6). $\kappa$ is an assumption and is better taken large: taking it too large only loses sample, taking it too small creates bias. The optimal switching schedule (under its assumptions a fair coin is optimal; see Theorem 1 on p. 12 of the same paper) and the procedure for testing the carryover order from the data (from p. 18 of the same paper on) are not developed in this chapter.

### 3.6 Carryover and washout

If a subsidy still affects orders, courier positions, or user memory after it ends, the current outcome depends on treatment history, and a comparison of the current assignment alone is biased. The reason is an omitted variable: under A6 the outcome also depends on $D_{c,t-1}$, and when switching is by block, $D_{c,t-1}$ is positively correlated with $D_{ct}$ (the two periods of a block are the same), so in a regression on $D_{ct}$ alone only part of the carryover is absorbed by the current coefficient. Suppose the outcome is additive, $Y_{ct}=\alpha_c+\lambda_t+\beta D_{ct}+\gamma D_{c,t-1}+u_{ct}$, so that the persistent effect is $\beta+\gamma$. In a two-way fixed effects regression on $D_{ct}$ alone, the coefficient equals $\beta+\gamma\hat b$ plus a term that comes from $u_{ct}$ and averages to zero under a fair-coin schedule, where $\hat b$ is the slope of the regression of $D_{c,t-1}$ on $D_{ct}$ after both sets of fixed effects are removed. The first period of a block is assigned independently of the period before, and the other periods of a block equal the period before, so $\hat b$ is roughly the share of within-block periods, about one half with two-period blocks; the share of carryover that is missed is $1-\hat b$, and the longer the block, the closer $\hat b$ is to 1 and the smaller the bias.

There are three remedies: specify the number of carryover periods $\kappa$ in advance and drop the first $\kappa$ periods after each switch (washout periods), comparing only periods that have settled; put the lagged assignments in the regression, that is, extend the exposure mapping to $D_{c,t-\kappa:t}$; or use the Horvitz-Thompson estimator of Theorem 3. Longer blocks reduce carryover bias but reduce the number of switches and the effective sample. In Vela's courier-bonus experiment, dropping the first period after each switch removes 22.7% of the periods; the bias disappears, and the standard deviation grows by about 16% (Section 6.6).

The tradeoff in block length can also be seen through the estimator of Theorem 3. With too many randomization points, there are too few periods in which $\kappa+1$ consecutive assignments agree, and less data can be used; with too few randomization points, there are too few independent observations and the conclusions are unreliable (see Bojinov, Simchi-Levi and Zhao 2023, p. 13). Under the paper's assumptions, if the total number of periods is $T=n\kappa$ with $n\ge4$, the optimal schedule tosses a coin in period 1 and then, from period $2\kappa+1$ on, once every $\kappa$ periods, leaving $2\kappa$ periods for the last segment (Theorem 2 on p. 13 of the same paper); with $\kappa=1$, a coin is tossed every period except in the first and last segments. Block length should therefore follow the length of carryover rather than being as long as possible. Vela's two-period blocks are not this optimal schedule, and Section 6.6 uses them only to illustrate bias and washout.

### 3.7 Testability

Randomization code, exposure probabilities, cluster contamination, and treatment delivery can be audited. The complete absence of cross-cluster spillover, the adequacy of the chosen exposure mapping, carryover of at most $\kappa$ periods, and the isomorphism between long-run equilibrium and the short-run experiment cannot be verified from the current outcome alone. Distance gradients, boundary units, different cluster sizes, the response to different saturations, and different washout lengths can provide diagnostic evidence: if the estimate changes markedly when the washout is lengthened from one period to two, $\kappa$ was taken too small.

### 3.8 Design effect and effective sample size

The cost of cluster randomization is not just "the SE is larger." Let cluster $c$ have $n_c$ units, with total $N=\sum_c n_c$; all outcomes have variance $\sigma^2$, any two units in the same cluster have the same intracluster correlation (ICC) $\rho$, and units in different clusters are uncorrelated. The variance of the mean over all units is

$$\begin{aligned}
&\operatorname{Var}(\bar Y)=\frac{1}{N^2}\sum_c\big[n_c\sigma^2+n_c(n_c-1)\rho\sigma^2\big]\\
&\qquad =\frac{\sigma^2}{N}\Big[1+\Big(\frac{\sum_c n_c^2}{N}-1\Big)\rho\Big].
\end{aligned}$$

When all clusters have size $\bar n$, the term in brackets is the design effect:

$$DE=1+(\bar n-1)\rho.$$

This is the square of the Moulton factor of Section 3.4 of Chapter 10, whose $\rho$ is the same intracluster correlation coefficient. Relative to individual randomization, the effective sample size is about $N/DE$. Even when $\rho$ is small, the loss can be substantial when $\bar n$ is large. The formula has four premises: the variances are equal and the within-cluster correlation can be summarized by a single $\rho$; outcomes in different clusters are uncorrelated, which is an assumption about the correlation structure of the shocks and differs from A1 (A1 says that the treatment of other clusters does not enter this cluster's potential outcomes); the comparison is of unadjusted unit means; and the total sample size $N$ is fixed. With unequal sizes, replace $\bar n$ by $\sum_c n_c^2/N$, which by the Cauchy-Schwarz inequality is no smaller than $\bar n$, so the loss is larger. Adjusting for pre-treatment outcomes can lower both $\sigma^2$ and $\rho$: in the homepage-featuring experiment of Section 6.4, counting 40 restaurants per market, the ICC of weekly GMV without featuring is 0.0385 and the design effect 2.50; after subtracting the GMV of the previous week, the ICC falls to 0.0248 and the design effect to 1.97. The market-level standard error shrinks to about one third (Section 6.4); the fall in the design effect accounts for only the smaller part of this, and the larger part comes from the fall in $\sigma^2$.

Precision has to be weighed against bias. The individual design of the order subsidy has an SE of only $0.002$, but it is 0.061 away from the full-rollout effect, 28.62 times its own SE when the ratio is computed from the unrounded numbers; the cluster design has an SE of $0.005$ and is less than one SE away from the full-rollout effect. If the decision needs the full-rollout effect and the individual design is used to estimate it, the mean squared error is almost entirely bias, and the more precise design is in fact worse; if interference is weak and the bias is much smaller than the difference between the two designs' SEs, the conclusion reverses.

A marketplace design should choose the cluster size by weighing bias reduction against variance inflation, and should use pre-treatment data to estimate the ICC, serial correlation, and cross-boundary traffic for the power calculation (Section 3.1 of Chapter 27). The market-level comparison of a two-stage design pays the same bill as the cluster design; a switchback pays it in time: the stronger the correlation between periods and the fewer the switches, the smaller the effective sample.

### 3.9 Choosing a design

At the design stage, two questions must be answered before any outcome is seen: which estimand the decision maker needs, and through which channel and over what range the interference is transmitted. The table below lines up the common combinations.

| Decision question | Design | Estimand identified | Key assumptions | Main cost |
|---|---|---|---|---|
| How much more the treated earn than peers in the same environment | individual randomization within markets | $\tau^{\mathrm{firm}}=\tau_D(\bar s)$ | A2: within a market only the treated share matters | Does not answer the question about the market total |
| All rolled out against none | cluster randomization | $\tau_O(1,0)$ | A1, A4: cluster boundaries stop the spillover | Effective sample falls to the number of clusters |
| Firm level, market level, and spillover all needed | two-stage | $\tau^{\mathrm{firm}}$, $\tau^{\mathrm{mkt}}$, $\tau_I$ | A1, A2 | Needs enough markets, with units in every $(d,s)$ cell |
| Interference transmitted through a network | graph-cluster | Exposure effects defined by the mapping | A2, with $\pi_i$ computed from the graph and the design | Unequal probabilities, possibly extreme weights |
| The policy can only be switched on or off for a whole market | switchback | $\tau_\kappa$ | A5, A6 | Washout periods lose sample; few switches mean large variance |

Every cell of the table can be settled before the outcomes are opened. First, state the level of analysis as in Section 2.1 of Chapter 18: is the target the merchant's private return or the market total? Second, draw the clusters with pre-treatment data on transactions, views, and deliveries, and measure the share of transactions that cross boundaries; when the share is high, enlarge the clusters first rather than hope for an after-the-fact correction. Third, write down the exposure mapping, compute each unit's $\pi_i$ from the assignment code, and count the units with probability zero: either change the design (raise the treatment probability, merge cells) or exclude them explicitly from the estimand. Fourth, estimate the ICC and the serial correlation from pre-treatment data and compute the effective sample and power as in Section 3.8; for a switchback, also fix $\kappa$ and the washout rule from domain knowledge. Fifth, carry the assignment disciplines of Sections 3.7 to 3.9 of Chapter 27 over to the market level: the first stage can be stratified by market size or rerandomized, with the analysis weighting in the same way (Section 3.7 of Chapter 27); market-level pre-treatment outcomes can be used for a CUPED-style adjustment (Section 3.8 of Chapter 27), and Section 6.4 uses the GMV of the previous week to shrink the standard error of the market-level estimate to about one third of its former value; randomization inference permutes only among the assignments the design allows, which for a two-stage design means permuting the markets' saturations first and then permuting within markets, and for a switchback means permuting each market's sequence of coin tosses; these choices are written into the pre-analysis plan together with the estimand (Section 3.9 of Chapter 27).

The key points of this section can be summarized as follows: when the exposure mapping is correct and the exposure probabilities are known and positive, the Horvitz-Thompson contrast identifies the average effect over $\mathcal U$, which leaves out units with probability zero (Theorem 1); cluster randomization identifies only the all-versus-none effect; two-stage randomization identifies the firm-level and market-level effects at once, and their difference is estimated from the same experiment (Theorem 2); in a switchback with carryover of at most $\kappa$ periods, the effect is identified by a weighted estimator that uses only settled periods (Theorem 3); and randomizing at a higher level means paying a precision cost set by the design effect.

## 4 Estimation: different designs imply different weights

### 4.1 Individual difference

In this chapter's marketplace example, the exposure state $g$ is the market's treated share $s$. At a fixed saturation $s$, the treated-control difference estimates $\tau_D(s)$. When individuals are randomized within markets, shared shocks are the same for both groups and order-level SEs can be used (the individual design of Section 6.2 computes them this way); once assignment takes place at the cluster level, the SE must be computed at the level of the unit of randomization (Section 4.2).

### 4.2 Cluster-level estimator

The most transparent approach first aggregates the outcome to the unit of randomization and then compares treated and control clusters. Regression adjustment can improve precision, but the number of clusters, not the number of rows, drives the leading asymptotic approximation. When there are few clusters, use randomization inference or small-cluster corrections. The $\hat\tau^{\mathrm{mkt}}$ of a two-stage design is just such a comparison of market means: its standard error combines the sample variances of the two groups' market means in Neyman form and then divides by $\bar s$; the standard error of $\hat\tau^{\mathrm{firm}}$ is the sample standard deviation, across the $\bar s$ markets, of the within-market differences $\bar Y_c^{1}-\bar Y_c^{0}$, divided by $\sqrt{M_1}$. Both are conservative in a finite population, for the same reason as the Neyman variance of Chapter 27.

### 4.3 Two-stage Horvitz-Thompson

For exposure condition $(d,g)$, weight by its known exposure probability $\pi_i(d,g)$:

$$\widehat\mu(d,g)=\frac{1}{N}\sum_i\frac{\mathbf 1\{D_i=d,G_i=g\}Y_i}{\pi_i(d,g)}.$$

Differences among the various $\widehat\mu(d,g)$ construct the direct and spillover effects; the sum can run only over units whose two condition probabilities are both positive, with $N$ replaced accordingly by $n$ (Theorem 1). Under a two-stage design with markets of equal size they reduce to the market means of Theorem 2; with unequal sizes the two differ, and the Hájek form, which replaces the denominator by the sum of the weights, usually has smaller variance but is only approximately unbiased. Another way to reduce variance is to replace the outcome by the change from the pre-treatment value, $Y_i-X_i$, where $X_i$ is fixed before the assignment: every step of the proof of Theorem 1 still holds and the estimator is still unbiased, but the weights now multiply smaller numbers. In Section 6.5 this shrinks the standard deviation of the spillover estimate to about one thirteenth. The reason is visible at once in the variance formula below: every term is a potential outcome times a weight, the largest weights reach several tens, and the higher the absolute level of the outcomes, the larger these terms. The Horvitz-Thompson mean has one more weakness: if the same constant is added to every unit's outcome, the estimate changes with the sum of the weights that actually fall in the two conditions; the Hájek form is insensitive to such a shift and is another remedy for the same problem.

The variance of the estimator depends on the joint exposure probabilities of pairs of units, $\pi_{ij}(k,l)=\Pr\{(D_i,G_i)=k,(D_j,G_j)=l\}$, $k,l\in\{a,b\}$, with the conventions $\pi_{ii}(k,k)=\pi_i(k)$ and $\pi_{ii}(a,b)=0$. Under A2 and A3,

$$\begin{aligned}
&\operatorname{Var}\big(\hat\tau_{\mathcal U}(a,b)\big)=\frac{1}{n^2}\sum_{i,j\in\mathcal U}\Big[\\
&\qquad Y_i(a)Y_j(a)\,\frac{\pi_{ij}(a,a)-\pi_i(a)\pi_j(a)}{\pi_i(a)\pi_j(a)}\\
&\qquad +Y_i(b)Y_j(b)\,\frac{\pi_{ij}(b,b)-\pi_i(b)\pi_j(b)}{\pi_i(b)\pi_j(b)}\\
&\qquad -2\,Y_i(a)Y_j(b)\,\frac{\pi_{ij}(a,b)-\pi_i(a)\pi_j(b)}{\pi_i(a)\pi_j(b)}\Big].
\end{aligned}$$

Terms with positive joint probability can be estimated unbiasedly from the observed data. Terms with zero joint probability involve two conditions that can never occur together, for example $a$ and $b$ for the same unit, and can never be estimated.

::: {.theorem}
**Theorem 4 (conservative variance of a Horvitz-Thompson contrast)** Under A2 and A3, suppose all $\pi_{ij}(k,l)$ can be computed from the design. Construct $\widehat V$ as follows: in every term of the variance formula with positive joint probability, replace $Y_i(k)Y_j(l)$ by $\mathbf 1\{(D_i,G_i)=k\}\mathbf 1\{(D_j,G_j)=l\}Y_iY_j/\pi_{ij}(k,l)$; every term with zero joint probability equals, for a pair in the same condition ($i\ne j$), $-Y_i(k)Y_j(k)$, and for a cross pair $2Y_i(a)Y_j(b)$; replace these by the upper bounds $[Y_i(k)^2+Y_j(k)^2]/2$ and $Y_i(a)^2+Y_j(b)^2$ respectively, and then replace each $Y_i(k)^2$ in them by $\mathbf 1\{(D_i,G_i)=k\}Y_i^2/\pi_i(k)$. Then

$$\begin{aligned}
&\mathbb E[\widehat V]-\operatorname{Var}\big(\hat\tau_{\mathcal U}(a,b)\big)\ \ge\ \frac{1}{n^2}\sum_{i\in\mathcal U}\big[Y_i(a)-Y_i(b)\big]^2\\
&\qquad \ge\ 0.
\end{aligned}$$
:::

The proof sketch has three steps. Step one: by A2, in $\hat\tau_{\mathcal U}(a,b)$ each $Y_i$ can be replaced by $Y_i(a)$ or $Y_i(b)$; the potential outcomes are constants and only the indicators are random, the covariance of two indicators is $\pi_{ij}(k,l)-\pi_i(k)\pi_j(l)$, and expanding gives the variance formula. Step two: when $\pi_{ij}(k,l)>0$, $\mathbb E[\mathbf 1\{(D_i,G_i)=k\}\mathbf 1\{(D_j,G_j)=l\}]/\pi_{ij}(k,l)=1$, so the replaced terms are unbiased; when the joint probability is zero, the coefficient $[\pi_{ij}-\pi_i\pi_j]/(\pi_i\pi_j)$ equals $-1$, so the term is $-Y_i(k)Y_j(k)$ or the $2Y_i(a)Y_j(b)$ in a cross term, which by $2xy\le x^2+y^2$ is no larger than the bound that replaces it, while $\mathbb E[\mathbf 1\{(D_i,G_i)=k\}Y_i^2/\pi_i(k)]=Y_i(k)^2$, so the bound is estimated unbiasedly, and therefore $\mathbb E[\widehat V]\ge\operatorname{Var}$. Step three: when $i=j$ the cross term is always a zero-probability term; it equals $2Y_i(a)Y_i(b)$, and replacing it by $Y_i(a)^2+Y_i(b)^2$ adds $[Y_i(a)-Y_i(b)]^2$, while the excess from the other zero-probability terms is also nonnegative, which gives the lower bound. Theorem 4 is derived in this chapter; for the framework of exposure conditions and exposure probabilities, see Aronow and Samii (2017).

In words: $\widehat V$ is conservative in expectation, by at least $1/n^2$ times the sum of squared unit effects, so the larger and more dispersed the effects, the wider the interval. But being conservative in expectation does not mean that the coverage of the interval reaches the nominal level. The interval uses $\sqrt{\widehat V}$, and the square root pulls the expectation down, $\mathbb E\sqrt{\widehat V}\le\sqrt{\mathbb E\widehat V}$; when a few units carry extremely large weights, the distribution of the estimator is skewed and the normal approximation also fails; more directly, the estimate and $\widehat V$ are driven by the same large-weight units, and when these units do not fall into the corresponding condition, the estimate is pushed to one side and $\widehat V$ is too small at the same time, so the interval is narrow exactly when it most needs to be wide. For the spillover effect of Section 6.5, the root of the expected variance estimate in levels, $\sqrt{\mathbb E\widehat V}$, is USD 1,224.84, indeed larger than the design standard deviation of USD 1,208.92, but over the 1,000 redraws the mean SE is only 0.947 of the standard deviation of the redrawn estimates, and the coverage of the 95% interval is only 90.5%; in changes the situation is reversed: $\sqrt{\mathbb E\widehat V}$ is USD 142.25, about half again as large as the design standard deviation of USD 92.12, and the coverage is 1.000. Both distortions should be reported, together with the largest weight. $\widehat V$ needs all pairwise joint probabilities; under a Bernoulli design, units in different cells are independent and their terms are zero, so only the pairwise probabilities within cells are needed.

### 4.4 Switchback regression

We can regress the market-period aggregate outcome on current treatment, market FE, time FE, and pre-specified lag exposures, and infer at the market or randomization-block level. If the schedule is randomized by block, we cannot treat each order as an independent randomization. The three implementations correspond to the three remedies of Section 3.6: regress only on the periods after the washout; put $D_{c,t-1},\ldots,D_{c,t-\kappa}$ in the regression, with the persistent effect equal to the sum of the coefficients, which requires the effects of the periods to be additive; or use the estimator of Theorem 3, with the standard error taken as the standard deviation of the market estimates divided by $\sqrt M$; the markets draw their schedules independently, and this approach is conservative. The CR1 standard error of the regressions, clustered by market, also counts the differences in effects across markets and is likewise conservative. With few markets and few periods, large-sample approximations are unreliable, and randomization-based inference can be used instead: under the sharp null the outcome of each period does not vary with the assignment, and redrawing each market's coin sequence according to the design and recomputing the estimator gives the reference distribution. For switchbacks designed with the optimal schedule, both kinds of inference have ready procedures: exact randomization-based p-values, and conservative tests and intervals based on a finite-population central limit theorem (see Bojinov, Simchi-Levi and Zhao 2023, p. 1).

### 4.5 Policy value curve

Multiple saturation levels let us estimate the curve of the population outcome as a function of the rollout share. It is better suited than a single A/B coefficient to answering "how far to roll out," but it is credible only within the saturation support the experiment covers; extrapolating from $0.5$ to $1$ still requires a shape assumption.

### 4.6 Saturation design and the response surface

The value of two-stage randomization is not just "correcting the standard error" but actively varying each cluster's treatment saturation. First randomize each market $c$ to a treated share $s_c\in\{0,0.25,0.5,0.75,1\}$, then assign individuals within a market according to $s_c$, which lets us estimate the response surface of the outcome as a function of own treatment and market saturation:

$$m(d,s)=\mathbb{E}[Y_i(d,s_c=s)].$$

The four kinds of effects of Section 2.2 are all differences on this surface. If treatment competes for a shared resource, $m(0,s)$ will fall with $s$; if there is knowledge diffusion or a network gain, it may rise. The saturation curve is therefore itself an empirical prediction about the economic mechanism, not merely a technical design choice. Estimation must use the two-stage assignment probabilities: a treated unit in a high-saturation market cannot be compared with equal weight to a control unit in a low-saturation market, because they represent different exposure cells. For rare $(d,s)$ cells, report positivity and the effective sample size; with no market close to $s=1$, you cannot extrapolate the full-deployment effect from a functional form and call it an experimental estimate.

### 4.7 Bipartite interference: treat one side, measure the outcome on the other

Platforms often have two kinds of nodes: drivers and riders, sellers and buyers, advertisers and consumers. Treatment may be applied on the supply side while the outcome is observed on the demand side. In this case an ordinary social-network exposure mapping is not enough, and a bipartite graph is needed. Let $A_{ij}$ indicate whether supply node $j$ might serve demand node $i$; the demand-side exposure can be written as

$$G_i=\frac{\sum_j A_{ij}D_jw_{ij}}{\sum_j A_{ij}w_{ij}},$$

where $w_{ij}$ can be defined by historical match probabilities or capacity contributions. After AI dispatch is opened to some drivers, a rider's waiting time depends on the treated share among the drivers who can reach that rider, not on the rider's own treatment.

This design requires the assignment graph to be constructed before treatment. If neighbors are defined by actual matching after treatment, the matching itself has already been affected by treatment, producing post-treatment selection. You can build the exposure from a historical window, geographic reachability, or a pre-defined candidate set, and do sensitivity analysis over different graph definitions; you should also distinguish extensive-margin spillover (whether service is obtained) from intensive-margin spillover (waiting time or price).

### 4.8 From a short-run experiment to a market-equilibrium counterfactual

Even if a cluster experiment unbiasedly identifies the short-run market-level effect, that effect does not automatically equal the long-run equilibrium effect. Supply entry, exit, cross-zone migration, consumer learning, and competitor responses usually take longer. Let the short-run state be $S_0$, with the post-policy transition $S_{t+1}=\mathcal T(S_t,D,\varepsilon_{t+1})$; the short-run experiment estimates the one-step response given $S_0$, while the long-run policy cares about the average welfare under the new steady-state distribution.

Empirically we can proceed at three levels. First, extend the experiment and plot the duration response, checking whether the effect drifts with the length of exposure; an extended design can randomize different saturations and lengthen the treatment duration in some clusters, separately identifying short-run congestion and medium-run supply elasticity. Second, measure state variables such as active supply, cross-zone mobility, and repeat use, treating them as outcomes of equilibrium adjustment rather than as controls. Third, compare clusters of different sizes and different degrees of boundary openness; if a larger cluster gives an effect closer to the platform-wide counterfactual, that indicates cross-boundary substitution is an important mechanism. If the long-run state is never observed in the experiment, the final extrapolation must depend explicitly on an economic model or a structural assumption; it cannot be obtained from cluster-robust SEs, nor can a short-run A/B coefficient be allowed to overreach.

The route of this section can be summarized as follows: the design determines the weights, and the individual, cluster, and two-stage designs each have a corresponding comparison of means; the variance of a Horvitz-Thompson contrast can be estimated conservatively in expectation, but coverage has to be checked separately; the three implementations of a switchback all deal with carryover; and the saturation curve, the bipartite graph, and equilibrium extrapolation each push the experiment toward a larger policy question.

## 5 Anchor papers

### 5.1 Hudgens and Halloran (2008)

::: {.case}
Paper: "Toward Causal Inference With Interference," Journal of the American Statistical Association.

Method: under partial interference and two-stage randomized designs, formally defines direct, indirect, total, and overall effects and gives randomization-based estimators.

Data: illustrated with infectious-disease vaccine and group-intervention scenarios showing how one person's treatment protects others.

Result: different effects correspond to different assignment-policy contrasts and cannot be summarized by a single individual effect.

Limitation: partial interference relies on the correct clusters; cross-group transmission breaks identification.
:::

### 5.2 Aronow and Samii (2017)

::: {.case}
Paper: "Estimating Average Causal Effects Under General Interference," Annals of Applied Statistics.

Method: uses an exposure mapping to compress the high-dimensional assignment vector into a finite set of exposure conditions and builds design-unbiased estimators weighted by exposure probabilities.

Data: the paper runs a simulation on the Add Health school friendship networks and applies the method to a field experiment on an anti-conflict program in 56 schools.

Result: as long as the exposure mapping and assignment probabilities are known, several exposure-specific average effects can be identified.

Limitation: a wrong exposure mapping merges distinct potential outcomes; rare exposures produce extreme weights and low precision.
:::

### 5.3 Holtz et al. (2025)

::: {.case}
Paper: "Reducing Interference Bias in Online Marketplace Experiments Using Cluster Randomization: Evidence from a Pricing Meta-experiment on Airbnb," Management Science.

Method: runs individual-randomized and cluster-randomized pricing experiments simultaneously on Airbnb, directly comparing the two designs.

Data: a platform field experiment in the Airbnb listing marketplace.

Result: at least about $20\%$ of the total-effect estimate from the individual design can be attributed to interference bias, which cluster randomization removes.

Limitation: the cluster design lowers bias but increases variance, and the magnitude of the result depends on that platform's substitution network and cluster construction.
:::

### 5.4 Bojinov, Simchi-Levi and Zhao (2023)

::: {.case}
Paper: "Design and Analysis of Switchback Experiments," Management Science; the pages below follow arXiv version v4.

Method: treats the assignment path over the periods of one experimental unit (for example, a ride-hailing platform in one city) as the random object; under two assumptions, non-anticipating potential outcomes and carryover of finite length (pp. 6-7), it defines the average effect of persistent treatment against persistent control (p. 7), estimates it with a Horvitz-Thompson estimator (p. 10), and chooses a design within the family of regular switchback designs by the criterion of worst-case risk (pp. 12-13).

Data: a simulation study examines how the designs and the inference perform (from p. 19 on).

Result: under the two assumptions the Horvitz-Thompson estimator is unbiased (p. 10, Proposition 1); the optimal design tosses a fair coin at each randomization point (p. 12, Theorem 1); when the assumed carryover order exceeds the true order the conclusions are unchanged, and when it falls short of the true order the estimator is biased (p. 18).

Limitation: the conclusions rest on the premise that carryover has a known upper bound; the framework is for the time series of a single experimental unit, and interference across units requires separate assumptions.
:::

## 6 A full walkthrough on the Vela data

This section first reruns the three designs of the order subsidy (Sections 6.1 to 6.3) and then uses three new Vela experiments to demonstrate the level of analysis (Section 6.4), exposure probabilities (Section 6.5), and carryover (Section 6.6). Each new experiment has its own simulated population and seed; each population is drawn once and then held fixed, and the 1,000 redraws redraw only the assignment, so "unbiased" and "coverage" below refer to the assignments of these restaurants or markets and say nothing about other populations. The registered assignment (in the switchback, the registered schedule) is the one assignment that each experiment drew with its seed and stored in its data file, and the registered estimate is the estimate computed from the registered assignment. MCSE is the Monte Carlo standard error, which measures the error that a quantity computed from the redraws carries because the number of redraws is finite: for the mean or the bias of an estimator, MCSE is the standard deviation of the redrawn estimates divided by $\sqrt{1{,}000}$; for a coverage rate $p$, MCSE is $\sqrt{p(1-p)/1{,}000}$. The code blocks run in order in the chapter's code folder, and later blocks overwrite objects of the same name defined by earlier ones.

### 6.1 DGP

Each design has 120 markets, 20 periods, and 80 orders per market-period, for 192,000 observations in total. The outcome response is

$$Y_{ict}=\alpha_c+\lambda_t+0.10D_{ict}-0.06S_{ct}+\varepsilon_{ict},$$

where $S_{ct}$ is the treated share of market $c$ in period $t$. The error $\varepsilon_{ict}$ is the sum of two parts: a shock shared by all orders in the same market-period, with standard deviation $0.12$, and order-level noise, with standard deviation $0.45$. The individual direct effect is $0.100$, and full rollout relative to zero rollout is $0.040$.

### 6.2 Three designs

The cluster and switchback estimates first aggregate orders into market-period cells and then regress the cell means on treatment, market FE, and period FE. The cluster design randomizes cell by cell and uses the conventional SE on the cells; the switchback draws only one starting state per market and then alternates mechanically in two-period blocks, so its SE is clustered by market. The first code block reads in the data of the three designs, the second computes the switchback estimate, and the third prints its result and the summary of the three designs:

```r
D <- readRDS("meridian_marketplace.rds")      # the three designs of 6.1, one data frame each
dat <- D$switchback                           # the next block aggregates the switchback design
```

```r
# cluster and switchback designs: aggregate orders to market-period cells
agg <- aggregate(cbind(y, d) ~ market + period, dat, mean)
fit <- lm(y ~ d + factor(market) + factor(period), agg)
# switchback: only each market's start phase is random, so cluster by market (CR1)
X <- model.matrix(fit); cl <- agg$market
bread <- solve(crossprod(X)); meat <- crossprod(rowsum(X * resid(fit), cl))
n_cl <- length(unique(cl)); n_obs <- nrow(X); k <- ncol(X)
se_d <- sqrt((bread %*% meat %*% bread)["d", "d"] * n_cl / (n_cl - 1) * (n_obs - 1) / (n_obs - k))
```

```r
round(c(est = coef(fit)[["d"]], se = se_d), 3)                 # switchback
res <- readRDS("meridian_results.rds")$table                   # the three designs
transform(res, estimate = round(estimate, 3), se = round(se, 3))
round(res$se[2:3] / res$se[1], 2)                              # SE ratios to the individual design
gap <- res$estimate[1] - D$truth[["overall"]]                  # individual design against the rollout effect
round(c(gap = gap, in_se = gap / res$se[1]), 3)
```

| Design | Estimate | SE | Corresponding estimand |
|---|---:|---:|---|
| Individual randomization | 0.101 | 0.002 | Half-saturation direct effect |
| Market-period cluster | 0.044 | 0.005 | All-versus-none total effect |
| Switchback | 0.043 | 0.005 | All-versus-none period effect |

![Treatment contrasts for the three randomization designs. The individual design is correct for the direct effect but clearly exceeds the global rollout effect; the cluster and switchback designs change the entire market environment and estimate close to the full-rollout effect.](assets/fig/fig_28_market_interference.svg)

### 6.3 Two-stage estimands

At half saturation, the direct effect is $0.100$; the spillover onto control units relative to zero-saturation markets is $-0.030$; and the all-versus-none total effect is $0.040$. All three numbers are correct within the same DGP, and the difference comes from the policy contrast. These three numbers are computed directly from the DGP's response surface: the order-subsidy simulation generates only the individual, cluster, and switchback designs, not a two-stage randomization, so they are estimands rather than estimates and have no SE. Following Section 2.4, they also give the level of analysis at the order level: $\tau^{\mathrm{firm}}=0.100$ and $\tau^{\mathrm{mkt}}=0.040$.

### 6.4 Firm level and market level: homepage featuring

Vela features restaurants on its homepage. Each of 100 markets has 40 restaurants, and a restaurant's weekly GMV (in USD) has two parts: what its regular customers bring, and its share of the market's total views. A featured restaurant receives 1.6 times the views of a non-featured one; when the featured share is $s$, the total views in the market grow by the factor $1+0.20s$, and the total views per restaurant are worth about USD 1,500 on average. The design is two-stage: 50 markets are chosen at random, each featuring 20 restaurants, and the other 50 markets feature none. By construction, which restaurants are featured does not change the market total, so the design value of $\tau^{\mathrm{mkt}}$ is 0.20 times USD 1,500, that is, USD 300; the exposure mapping (whether the restaurant itself is featured, and the featured share of its market) and partial interference hold exactly in the DGP. Estimation uses the change from the previous week, and the two estimators are the $\hat\tau^{\mathrm{firm}}$ and $\hat\tau^{\mathrm{mkt}}$ of Theorem 2.

```r
source("int_fns.R")                           # helper functions of the chapter's code
U <- readRDS("vela_level.rds")$units          # 4,000 restaurants: potential outcomes and the registered draw
truth <- c(firm  = mean(U$y_d1s - U$y_d0s),
           mkt   = mean(0.5 * U$y_d1s + 0.5 * U$y_d0s - U$y_d00) / 0.5,
           spill = mean(U$y_d0s - U$y_d00), total = mean(U$y_d1s - U$y_d00))
round(c(truth, gap = truth[["firm"]] - truth[["mkt"]], stolen = 1 - truth[["mkt"]] / truth[["firm"]]), 3)
est_level <- function(z) {                    # z: outcome of every restaurant under the registered draw
  s5 <- U$sat > 0                             # the 50 markets at saturation 0.5
  Tc <- tapply(z[s5 & U$d == 1], U$market[s5 & U$d == 1], mean)   # featured mean, by market
  Uc <- tapply(z[s5 & U$d == 0], U$market[s5 & U$d == 0], mean)   # non-featured mean, by market
  Ac <- tapply(z, U$market, mean); As <- Ac[names(Tc)]; A0 <- Ac[!names(Ac) %in% names(Tc)]
  rbind(firm  = c(est = mean(Tc - Uc), se = sd(Tc - Uc) / sqrt(length(Tc))),
        mkt   = c(est = (mean(As) - mean(A0)) / 0.5, se = sqrt(var(As) / length(As) + var(A0) / length(A0)) / 0.5),
        spill = c(est = mean(Uc) - mean(A0), se = sqrt(var(Uc) / length(Uc) + var(A0) / length(A0))))
}
gain <- est_level(U$y_usd - U$x_usd)          # change from the pre-period week
round(cbind(gain, z = (gain[, "est"] - truth[c("firm", "mkt", "spill")]) / gain[, "se"]), 2)
round(c(gap = gain["firm", "est"] - gain["mkt", "est"], minus_spill_over_s = -gain["spill", "est"] / 0.5), 2)
raw <- est_level(U$y_usd)                     # the same without the pre-period week
round(c(raw[, "est"], se_ratio_mkt = raw["mkt", "se"] / gain["mkt", "se"]), 2)
icc <- c(gain = icc_anova(U$y_d00 - U$x_usd, U$market), raw = icc_anova(U$y_d00, U$market))
round(c(icc = icc, de = 1 + (40 - 1) * icc), 4)
mc <- readRDS("res_level.rds")$mc$draws       # 1,000 redrawn two-stage assignments
summ <- function(k, t0) {
  x <- mc[, k]; s <- mc[, paste0(k, "_se")]; cv <- mean(abs(x - t0) <= qnorm(0.975) * s)
  c(mean = mean(x), bias = mean(x) - t0, mcse = sd(x) / sqrt(length(x)), sd = sd(x),
    se_sd = mean(s) / sd(x), cover = cv, cover_mcse = sqrt(cv * (1 - cv) / length(x)))
}
round(rbind(firm = summ("firm", truth[["firm"]]), mkt = summ("mkt", truth[["mkt"]])), 3)
round(sd(mc[, "mkt_raw"]) / sd(mc[, "mkt"]), 2)
```

| Estimand | Truth | Registered estimate (SE) | Distance from truth | Mean over 1,000 redraws | Bias (MCSE) | Coverage |
|---|---:|---:|---:|---:|---:|---:|
| $\tau^{\mathrm{firm}}$ | 762.41 | 745.53 (31.33) | −0.54 SE | 763.05 | 0.63 (1.06) | 0.966 |
| $\tau^{\mathrm{mkt}}$ | 300.34 | 194.67 (56.77) | −1.86 SE | 297.90 | −2.45 (1.78) | 0.945 |

Under the registered assignment, the firm-level estimate is USD 745.53, less than one standard error from the truth; the market-level estimate is USD 194.67 and falls 1.86 standard errors below the truth, and the upper end of its 95% interval only just exceeds 300.34. Taken alone, this draw would easily lead one to read the market-level effect as small. The redraws give the full picture: over 1,000 assignments the average bias of both estimators is within two MCSEs, the coverages are 0.966 and 0.945, and the registered draw is just one draw from the left side of the market-level distribution.

The firm-level estimate is not biased either: it accurately estimates the firm-level estimand; it is only that this estimand counts the peers' losses as gains of the featured restaurants. When a merchant asks "what is a featured slot worth," the answer is USD 762.41 a week; when the platform asks "how much more does the market sell because of featuring," the answer is USD 300.34 per featured slot. Because its peers are featured, each non-featured restaurant's weekly sales drop by USD 231.03, and dividing the unrounded drop by 0.5 gives exactly the difference of the two, USD 462.07. The identity of Theorem 2 (iii) also holds exactly in the sample: under the registered assignment the spillover estimate for the non-featured restaurants is USD −275.43 (SE 29.34), and divided by 0.5 it equals exactly the difference between the firm-level and market-level estimates, USD 550.86. The spillover estimate falls 1.51 standard errors below the truth, and the estimated difference is correspondingly too high by the same number of standard errors; this is the other side of the same draw in which the market-level estimate is too low. The share of 60.6% comes from two parameters of the DGP (1.6 times the views and 20% growth in the total) together with the saturation of 0.5, and is not a general conclusion; in the DGP the market total grows linearly with the featured share, so the market effect per featured slot is the same at every saturation, which is a modeling choice; the experiment ran only 0.5 against 0, and it has no entry, prices, or long-run adjustment either.

On precision: without the previous week, comparing weekly GMV directly, the standard error of the market-level estimate is 3.21 times its value with changes, and the ratio of the standard deviations over the 1,000 redraws is 3.19. Differences in total views across markets are the largest source of noise in the market-level comparison, and the data of the previous week remove most of it; this is the logic of CUPED and regression adjustment in Sections 3.2 and 3.8 of Chapter 27 carried over to the market level.

![The four estimands of the homepage-featuring experiment. Dots and horizontal lines are the estimates and 95% intervals under the registered assignment, gray bands are the middle 95% of the estimates over 1,000 redraws, and diamonds are the true values; the difference between the firm level and the market level equals twice the loss of the non-featured restaurants (saturation 0.5).](assets/fig/fig_28_level.svg)

### 6.5 Exposure mapping and Horvitz-Thompson: competition within a cuisine

Vela changes the way it features restaurants: each restaurant is featured independently with probability 0.25 (a Bernoulli design). Restaurants compete within "market by cuisine" cells: 40 markets and 8 cuisines make 320 cells, with 1,140 restaurants; popular cuisines have large cells, and restaurants in larger cells sell more. A featured restaurant's weekly GMV rises by 30%; as soon as one competitor in the same cell is featured, the restaurant is pushed off the first screen and its GMV falls by 20%, with no difference between one featured competitor and several. The mapping "$G_i=1$ if and only if at least one competitor in the same cell is featured" is therefore correct by construction. The spillover estimand is the average difference for non-featured restaurants between $(D_i,G_i)=(0,1)$ and $(0,0)$. When unit $i$'s cell has $K_i$ restaurants (including itself), the joint design probabilities of its own status and its exposure are $\pi_i(0,0)=0.75^{K_i}$ and $\pi_i(0,1)=0.75\,(1-0.75^{K_i-1})$.

```r
V  <- readRDS("vela_exposure.rds")$units      # 1,140 restaurants in 320 market-cuisine cells
pi <- exposure_prob(list(type = "bernoulli", p = 0.25, market = V$cell), "any")
alone <- pi[, "d0g1"] == 0                    # alone in its cell: can never have a featured competitor
c(alone = sum(alone), share = round(mean(alone), 4))
Vu <- V[!alone, ]; pu <- pi[!alone, ]
round(c(range(pu[, "d0g0"]), max_weight = max(1 / pu[, "d0g0"])), 4)
w1 <- pu[, "d0g1"]; w0 <- pu[, "d0g0"]         # who tends to be exposed: Y(0, 0) weighted by each probability
round(c(exposed = sum(w1 * Vu$y_d0g0) / sum(w1), unexposed = sum(w0 * Vu$y_d0g0) / sum(w0)), 2)
pij <- exposure_pairs(list(type = "bernoulli", p = 0.25, market = Vu$cell), "any", "d0g1", "d0g0")
e <- Vu$exposure; y <- Vu$y_usd; dy <- y - Vu$x_usd
naive <- function(z) { a <- z[e == "d0g1"]; b <- z[e == "d0g0"]
  c(est = mean(a) - mean(b), se = sqrt(var(a) / length(a) + var(b) / length(b))) }
t0 <- mean(Vu$y_d0g1 - Vu$y_d0g0)
reg <- rbind(naive = naive(y), ht = unlist(ht_exposure(y, e, pu, "d0g1", "d0g0", pij)[c("est", "se_cons")]),
             ht_change = unlist(ht_exposure(dy, e, pu, "d0g1", "d0g0", pij)[c("est", "se_cons")]),
             naive_change = naive(dy))
round(c(truth = t0), 2); round(cbind(reg, z = (reg[, 1] - t0) / reg[, 2]), 2)
dv  <- ht_design_var(Vu$y_d0g1, Vu$y_d0g0, w1, w0, pij)         # exact, from the potential outcomes
dvc <- ht_design_var(Vu$y_d0g1 - Vu$x_usd, Vu$y_d0g0 - Vu$x_usd, w1, w0, pij)
round(rbind(level = sqrt(c(sd = dv$var, se_expected = dv$var_cons_expected)),
            change = sqrt(c(sd = dvc$var, se_expected = dvc$var_cons_expected))), 2)
mc <- readRDS("res_exposure.rds")$mc$draws    # 1,000 redrawn assignments
round(rbind(naive = summ("sp_nv", t0), ht = summ("sp_ht", t0), ht_change = summ("sp_htc", t0),
            naive_change = summ("sp_nvc", t0)), 3)
```

In all, 60 restaurants (5.3%) are alone in their cell, with $\pi_i(0,1)=0$: they can never have a competitor in the same cuisine featured. By Theorem 1 (ii), no estimator can be unbiased for an average spillover that includes them, so the spillover estimand is defined only for the other 1,080 restaurants, with true value USD −901.28, about one fifth of their average GMV without featuring. For the other restaurants $\pi_i(0,0)$ ranges from 0.0238 (cells of 13) to 0.5625 (cells of 2), and the largest weight is 42.09. For a restaurant alone in its cell, "a competitor in the same cuisine is featured" is not merely unobserved; it cannot happen in this market structure at all. Saying that their spillover is zero is an economic judgment about the market structure, not an estimate. The report should state over which 1,080 restaurants the spillover effect is averaged.

| Estimator | Registered estimate (SE) | Distance from truth | Mean over redraws | Bias (MCSE) | Standard deviation | Coverage |
|---|---:|---:|---:|---:|---:|---:|
| Naive comparison, levels | −287.69 (135.40) | 4.53 SE | −138.34 | 762.93 (4.99) | 157.92 | 0.000 |
| Horvitz-Thompson, levels | −1,692.29 (1,129.79) | −0.70 SE | −908.26 | −6.98 (37.85) | 1,196.78 | 0.905 |
| Horvitz-Thompson, changes | −846.39 (140.70) | 0.39 SE | −902.95 | −1.67 (2.82) | 89.06 | 1.000 |
| Naive comparison, changes | −930.04 (57.97) | −0.50 SE | −941.39 | −40.12 (1.82) | 57.70 | 0.905 |

The naive comparison directly subtracts the non-featured restaurants with no competitor featured from those with a competitor featured; its average over 1,000 redraws is USD −138.34 against a truth of USD −901.28, a bias of USD 762.93, about 153 MCSEs, with zero coverage. The reason lies in the probabilities: the restaurants with a competitor featured are mostly in large cells and sold more to begin with. Weighted by $\pi_i(0,1)$, the average GMV without featuring is USD 4,802.66; weighted by $\pi_i(0,0)$ it is only USD 3,986.14, and most of the spillover is offset by "large cells sell more". Horvitz-Thompson weights by the design probabilities, and its bias of USD −6.98 (MCSE 37.85) is indistinguishable from zero. Under the registered assignment it gives USD −1,692.29, less than one standard error from the truth, yet almost twice the truth: a single estimate has to be read together with the distribution over redraws.

The coverage column has to be read case by case. The variance estimate in levels is conservative in expectation: the root of the expected variance estimate, $\sqrt{\mathbb E\widehat V}$, is USD 1,224.84, larger than the design standard deviation of USD 1,208.92; yet the 95% interval covers the truth in only 90.5% of the redraws (MCSE 0.009), clearly below the nominal level. The mean SE is only 0.947 of the standard deviation over the redraws: a few restaurants with extremely large weights skew the distribution, the square root pulls the mean SE down, and the estimate and the SE are also distorted in the same direction (see the discussion after Theorem 4 in Section 4.3). The largest weights belong to restaurants in large cells where, by chance, no one is featured; in the redraws in which they do not appear, the weighted mean of the control condition is too small, the spillover estimate is too high, even to the point of changing sign, and the SE is too small along with it; the intervals that miss the truth all lie on this side of it. In changes the situation is reversed: the estimator is still unbiased, its standard deviation falls from 1,196.78 to 89.06, and $\sqrt{\mathbb E\widehat V}$ is USD 142.25, yet about half again as large as the design standard deviation of USD 92.12; the coverage is 1.000 and the intervals are too wide. Differencing does not rescue the naive comparison either: a naive comparison of changes still has a bias of USD −40.12 (MCSE 1.82) and a coverage of 0.905, because the spillover is proportional, so its size varies with the size of the restaurant, and size is correlated with exposure. Finally, the mapping is correct by construction here, and this section does not demonstrate the consequences of a wrong mapping; in real research "one featured competitor or several makes no difference" is an assumption that needs an argument (Section 7).

![Exposure probabilities and spillover estimates under competition within a cuisine. Left: two joint design probabilities $\pi_i(0,g)$ by cell size, $\pi_i(0,1)$ that the restaurant itself is not featured and at least one competitor is, and $\pi_i(0,0)$ that neither the restaurant nor any competitor is featured; the two add up to 0.75, the probability that the restaurant is not featured, and the larger the cell, the higher $\pi_i(0,1)$ and the lower $\pi_i(0,0)$. Right: the distributions of the three estimators over 1,000 redrawn assignments, with the dashed line at the truth; draws beyond the whiskers are not shown, and for Horvitz-Thompson in levels there are 31 of them, all in the lower tail. The naive comparison is concentrated far from the truth, the Horvitz-Thompson estimator in levels is centered on the truth but widely dispersed, and the one in changes is both accurate and narrow.](assets/fig/fig_28_exposure.svg)

### 6.6 Carryover in a switchback: courier bonuses

Vela pays bonuses to couriers market by market. There are 120 markets and 20 two-hour periods, grouped in blocks of two periods; each market tosses a fair coin at the start of each block, and period 0 before the experiment is control everywhere. The outcome is the average delivery time (in minutes). The bonus changes delivery time in the current period, by −2.04 minutes on average across markets; couriers drawn online by the bonus also stay for one more period and shorten delivery time by another 1.2 minutes in the next period, so $\kappa=1$ and the carryover is additive. The estimand is the effect of keeping the bonus on against keeping it off, averaged over periods 2 to 20, with true value −3.24 minutes. The old switchback of Section 6.2 draws only one starting state per market and then alternates mechanically; here each block tosses its own coin, which is the random switching schedule that Theorem 3 refers to. The estimator of Theorem 3 uses the change from the same period of the previous week, with weights based on a probability of 1/4 for the first period of a block and 1/2 within a block.

```r
C <- readRDS("vela_switchback.rds")$cells     # 120 markets x 20 two-hour periods
A <- C[C$period >= 2, ]                       # period 1 follows period 0, which is outside the experiment
tau  <- mean(A$y_l1d1 - A$y_l0d0)             # bonus kept on against kept off
keep <- A$d == A$d_lag                        # washout: drop the first period after each switch
fe <- function(i, lag = NULL) unlist(fe_switchback(A$y_min[i], A$d[i], A$market[i], A$period[i], lag)[c("est", "se")])
est <- rbind(naive = fe(TRUE), washout = fe(keep), lag = fe(TRUE, A$d_lag),
  ht = unlist(ht_switchback(A$y_min - A$x_min, A$d, A$d_lag, sw_pi_same(A$period, 2), A$market)[c("est", "se")]))
round(c(tau = tau, cells = nrow(A), dropped = sum(!keep), share = mean(!keep)), 4)
round(cbind(est, z = (est[, "est"] - tau) / est[, "se"]), 4)
mc <- readRDS("res_switchback.rds")$mc$draws  # 1,000 redrawn schedules
round(rbind(naive = summ("naive", tau), washout = summ("washout", tau), lag = summ("lag", tau), ht = summ("ht", tau)), 4)
round(c(washout_to_naive = sd(mc[, "washout"]) / sd(mc[, "naive"]), ht_to_washout = sd(mc[, "ht"]) / sd(mc[, "washout"])), 3)
```

| Estimator | Registered estimate (SE) | Distance from truth | Bias over redraws (MCSE) | Standard deviation | Coverage |
|---|---:|---:|---:|---:|---:|
| Current period only | −2.6593 (0.0831) | 6.95 SE | 0.6271 (0.0016) | 0.0493 | 0.000 |
| Washout | −3.2895 (0.0963) | −0.55 SE | −0.0030 (0.0018) | 0.0572 | 0.993 |
| Regression with lag | −3.2772 (0.0953) | −0.42 SE | −0.0034 (0.0018) | 0.0570 | 0.996 |
| Horvitz-Thompson (Theorem 3) | −3.1497 (0.2088) | 0.42 SE | −0.0001 (0.0059) | 0.1855 | 0.952 |

A regression on the current assignment alone gives −2.6593 minutes on the registered schedule, 6.95 standard errors from the truth; over 1,000 schedules the average bias is 0.6271 (MCSE 0.0016) and the coverage is zero, so it recovers only about four-fifths of the effect. This is the omitted variable of Section 3.6: in the second period of a block the previous period equals the current one, in the first period of a block the two are independent, and the current coefficient absorbs only part of the carryover. Dropping the first period after each switch (518 of 2,280 market-periods on the registered schedule, 22.7%) brings the bias down to −0.0030 (MCSE 0.0018) with a coverage of 0.993, at the cost of a standard deviation 1.161 times that of the current-period-only regression. Putting the assignment of the previous period into the regression gives almost the same result, which depends on the additive DGP. The estimator of Theorem 3 needs no outcome model; its bias is −0.0001 and its coverage 0.952, but its standard deviation is 3.24 times that of the washout regression. It is noisy because it compares outcomes of different periods directly: the fixed differences between markets and between periods all remain in the comparison, with only part of them removed by subtracting the outcome of the same period of the previous week, and the weights of 4 for the first period of a block and 2 within a block magnify some periods further. The fixed effects regression absorbs the differences between markets and periods before comparing, so it is much more precise, at the price of assuming additive outcomes. The CR1 standard errors of the regressions are conservative: the mean SE of the washout regression is about 1.44 times its standard deviation, mainly because it also counts the differences in effects across markets.

The size of the bias in this example depends on the block length and the size of the carryover and is not a general number; only $\kappa=1$ was run, the estimand is defined for $\kappa=1$, and the consequences of a wrong $\kappa$ are not demonstrated. The optimal schedule and the variance bound of the paper cited for Theorem 3 are not used in this example, and blocks of two periods are not the optimal schedule for $\kappa=1$.

![Four estimators in the courier-bonus experiment. The box plots are the distributions of the estimates over 1,000 random switching schedules (the draws beyond the whiskers, 9 or 10 for each estimator, are not shown), the dots are the estimates on the registered schedule, and the dashed line is the true effect of keeping the bonus on against keeping it off. The current-period-only regression is biased toward zero as a whole; the washout regression and the regression with a lag are centered on the truth; the Horvitz-Thompson estimator is centered on the truth too, but much more dispersed.](assets/fig/fig_28_carryover.svg)

### 6.7 Full reconciliation

The individual experiment's $0.101$ is not statistical bias but an estimand mismatch. The market-period cluster's $0.044$ and the switchback's $0.043$ target the change in the whole-market state and are close to the true value of $0.040$; both have an SE of $0.005$, wider than the individual design's $0.002$, which makes the variance cost of changing the unit of randomization truly visible. This gap comes from the design effect of Section 3.8. The shared market-period shock gives an ICC of $\rho=0.12^2/(0.12^2+0.45^2)\approx0.066$, and each cell has $\bar n=80$ orders, so $DE=1+79\times0.066\approx6.2$ and $\sqrt{DE}\approx2.5$, roughly the factor by which the SEs of both designs grow; the actual factors are 2.55 and 2.40. The switchback's SE is clustered by market, but the shared shock is correlated only within its own market-period, so the clustered SE is close to the conventional cell-level SE, and the same factor applies to it approximately. A study that only writes "treatment increased outcomes by 0.101," without stating the saturation and exposure environment, will mis-sell a local direct effect as a rollout effect.

Each of the three new experiments adds an entry. In the homepage-featuring experiment, the firm-level estimate is accurate, and the error lies in using it to answer the market's question; the two-stage design gives both answers at once, and the difference is $1/\bar s$ times the loss of each peer, here twice. In the experiment on competition within a cuisine, the trouble with the naive comparison lies not in interference itself but in the correlation between exposure and restaurant size; weighting by the design probabilities removes the bias, precision has to be recovered with pre-treatment data, and coverage still has to be checked separately. In the courier-bonus experiment, carryover makes the current-period-only regression miss about one fifth of the effect, and washout buys back unbiasedness at the cost of a standard deviation about 16% larger. In each case, the single registered estimate has to be read together with the distribution over redraws: the market-level USD 194.67 and the spillover of USD −1,692.29 are each misleading when read alone.

## 7 Failure modes and robustness

First, cluster leakage. When units trade or move between clusters, cluster randomization still has contamination, and the firm-level and market-level effects also lose their definition (Section 2.4). You should report the share of cross-boundary transactions and do a boundary sensitivity analysis.

Second, the wrong level of inference. Hundreds of thousands of orders are not hundreds of thousands of independent assignments. The SE must respect the market-period or block randomization, and the market-level comparison of a two-stage design computes its precision from the number of markets.

Third, carryover that is ignored or underestimated. Switchback blocks that are too short let the previous state contaminate the current outcome; if $\kappa$ is taken shorter than the true carryover, the estimator of Theorem 3 is biased as well. Varying the block length and the washout rule is a necessary sensitivity check.

Fourth, an exposure mapping that is too coarse, or that is treated as a fact. Using only the treated-neighbor count may ignore edge weights, capacity, and direction; the mapping is the assumption A2, not a fact given by the data. You should compare theoretically reasonable mappings rather than fitting the best graph to the outcome.

Fifth, units with zero exposure probability handled silently. Whether they are left in the denominator or quietly deleted, the estimand changes without notice. Count them first, and state over which units the estimand is averaged (Theorem 1).

Sixth, a variance that is conservative in expectation taken as a guarantee of coverage. With extremely large weights the interval can still be too narrow; report the largest weight, and check the interval with redraws or randomization inference (Section 6.5).

Seventh, business stealing mistaken for total creation. Seller-level gains may be nothing more than transfers from controls. The firm-level effect answers the merchant's question and the market-level effect the platform's; the platform should report both the redistribution of transactions and the market total (Section 2.4).

Eighth, an estimate at one saturation taken as the full-rollout effect. At $\bar s=0.5$, $\tau^{\mathrm{firm}}$ and $\tau^{\mathrm{mkt}}$ describe only one point on the response surface; if spillovers vary nonlinearly with saturation, getting to $s=1$ requires either more saturation levels or an explicit statement of the shape assumption relied on (Sections 4.5 and 4.6).

Ninth, extrapolating a short-run experiment to the long-run equilibrium. Supply entry, price response, and user learning usually fall outside a short experiment. You should narrow the conclusion, extend the horizon, or explicitly introduce an equilibrium model.

Finally, cluster randomization is not the default answer. If interference is weak, the individual design is more precise; if the policy can only be implemented market-wide, a switchback is more natural; if you need to separate direct from spillover effects, only a two-stage saturation design provides the required variation. The design choice is determined by the estimand and the interference mechanism.

The checklist for interference and marketplace experiments is in Section 5.7 of Chapter 37.

## 8 Further reading

::: {.readings}
Required reading:

- Hudgens and Halloran (2008). The foundational definitions of direct, indirect, total, and overall effects.
- Aronow and Samii (2017). Exposure mappings and general-interference estimation.
- Holtz et al. (2025). A direct meta-experiment of individual versus cluster designs in a marketplace.
- Bojinov, Simchi-Levi and Zhao (2023). Switchback design, carryover, and inference; Section 3.5 of this chapter.

Further reading:

- Baird et al. (2018). The design and analysis of two-stage randomized experiments.
- Johari et al. (2022). Bias and variance in two-sided marketplace experimentation.
- Bajari et al. (2023, *Statistical Science*). Experimental design in marketplaces.
- Ugander et al. (2013, KDD). Graph-cluster randomization; Section 3.4 of this chapter.
- Sävje, Aronow and Hudgens (2021, *Annals of Statistics*). Average treatment effects when the structure of interference is unknown.
- Leung (2022, *Econometrica*). Causal inference under approximate neighborhood interference.
- Zigler and Papadogeorgou (2021, *Statistical Science*). Interference on bipartite graphs; Section 4.7 of this chapter.
- Wager and Xu (2021, *Management Science*). Experimenting in market equilibrium; Section 4.8 of this chapter.
- Acemoglu and Restrepo (2020, *JPE*) and Dixon, Hong and Wu (2021, *Management Science*). Robot studies at the regional and the firm level, a contrast in the level of analysis; Section 2.4 of this chapter.
:::

::: {.apa-refs}
- Acemoglu, D., & Restrepo, P. (2020). Robots and jobs: Evidence from US labor markets. *Journal of Political Economy, 128*(6), 2188-2244. https://doi.org/10.1086/705716
- Aronow, P. M., & Samii, C. (2017). Estimating average causal effects under general interference, with application to a social network experiment. *The Annals of Applied Statistics, 11*(4), 1912-1947. https://doi.org/10.1214/16-AOAS1005
- Baird, S., Bohren, J. A., McIntosh, C., & Özler, B. (2018). Optimal design of experiments in the presence of interference. *The Review of Economics and Statistics, 100*(5), 844-860. https://doi.org/10.1162/rest_a_00716
- Bajari, P., Burdick, B., Imbens, G. W., Masoero, L., McQueen, J., Richardson, T. S., & Rosen, I. M. (2023). Experimental design in marketplaces. *Statistical Science, 38*(3), 458-476. https://doi.org/10.1214/23-sts883
- Bojinov, I., Simchi-Levi, D., & Zhao, J. (2023). Design and analysis of switchback experiments. *Management Science, 69*(7), 3759-3777. https://doi.org/10.1287/mnsc.2022.4583
- Dixon, J., Hong, B., & Wu, L. (2021). The robot revolution: Managerial and employment consequences for firms. *Management Science, 67*(9), 5586-5605. https://doi.org/10.1287/mnsc.2020.3812
- Holtz, D., Lobel, F., Lobel, R., Liskovich, I., & Aral, S. (2025). Reducing interference bias in online marketplace experiments using cluster randomization: Evidence from a pricing meta-experiment on Airbnb. *Management Science, 71*(1), 390-406. https://doi.org/10.1287/mnsc.2020.01157
- Hudgens, M. G., & Halloran, M. E. (2008). Toward causal inference with interference. *Journal of the American Statistical Association, 103*(482), 832-842. https://doi.org/10.1198/016214508000000292
- Johari, R., Li, H., Liskovich, I., & Weintraub, G. Y. (2022). Experimental design in two-sided platforms: An analysis of bias. *Management Science, 68*(10), 7069-7089. https://doi.org/10.1287/mnsc.2021.4247
- Leung, M. P. (2022). Causal inference under approximate neighborhood interference. *Econometrica, 90*(1), 267-293. https://doi.org/10.3982/ecta17841
- Sävje, F., Aronow, P. M., & Hudgens, M. G. (2021). Average treatment effects in the presence of unknown interference. *The Annals of Statistics, 49*(2), 673-701. https://doi.org/10.1214/20-aos1973
- Ugander, J., Karrer, B., Backstrom, L., & Kleinberg, J. (2013). Graph cluster randomization: Network exposure to multiple universes. In *Proceedings of the 19th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining* (pp. 329-337). Association for Computing Machinery. https://doi.org/10.1145/2487575.2487695
- Wager, S., & Xu, K. (2021). Experimenting in equilibrium. *Management Science, 67*(11), 6694-6715. https://doi.org/10.1287/mnsc.2020.3844
- Zigler, C. M., & Papadogeorgou, G. (2021). Bipartite causal inference with interference. *Statistical Science, 36*(1), 109-123. https://doi.org/10.1214/19-sts749
:::
