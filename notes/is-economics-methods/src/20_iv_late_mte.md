---
title: "IV: LATE, MTE & Control Functions"
subtitle: "From Encouragement to the Marginal Treatment Effect"
seriesline: "Foundations of Information Systems Economics · Chapter 20"
series: "Foundations of Information Systems Economics: Empirical Methods for Information Systems Economics"
sidebartitle: "Foundations of Information Systems Economics"
sidebarsub: "Empirical Methods for Information Systems Economics"
chapterlabel: "Chapter 20 · IV: LATE, MTE & Control Functions"
---

## Introduction

Meridian's data hand us a pleasant answer: client firms that adopt the analytics dashboard do far better than those that do not, and the gap stays large even after we throw in a long list of observable characteristics. What is genuinely unsettling is that the sharpest firms are also the most eager to adopt. If a firm's sharpness goes unrecorded, no list of controls, however long, can coax it out of the error term. OLS does its arithmetic diligently, yet it very likely mistakes "who adopts" for "what adoption does."

Instrumental variables switch the question. Rather than compare adopters with non-adopters directly, we look for an exogenous nudge: something that changes the probability of adoption but that should not change the outcome through any other channel. Randomized encouragement supplies exactly this kind of variation. The change in the outcome per unit change in the encouragement, divided by the change in the adoption rate per unit change in the encouragement, gives us not some magically cleansed population average effect, but the effect on those whom this particular encouragement pushes toward adoption.

This distinction is the crux of the whole chapter. IV removes endogeneity by using less but cleaner variation, usually at the price of a larger standard error; and the LATE it identifies belongs to the compliers, not automatically to every client firm. Only those whom the instrument moves enter the answer. The MTE will further show that different instruments, OLS, the ATE, the ATT, and the LATE in fact place weights on different marginal populations. So every time you see an IV coefficient, you should first ask two questions: does this instrument really act only through the treatment? And even if the answer is yes, whose effect exactly is it reporting?

## 1 An Absurdly Large Number

::: {.case}
Meridian is a fictional B2B SaaS platform that sells an analytics dashboard to a large base of client firms. We tell the story with simulated data, and the payoff is that the data-generating process is fully known, so every estimator can be reconciled against the truth, a teaching luxury that real data can never offer. The outcome $Y$ is a client firm's monthly engagement (a 0-to-100 activity index). The treatment $D$ is whether the firm has adopted the analytics dashboard. Adoption is voluntary: the sharper, faster-growing firms are the ones that adopt on their own, and "sharpness" is precisely the thing the platform cannot observe. Management's question is direct: how much more engaged does adopting the dashboard actually make a client?

Start with the most natural calculation: subtract the average engagement of firms that did not adopt from the average engagement of firms that did. That difference is 12.104 (SE 0.102). Laid out in a growth report, it says that clients who adopt the dashboard are 12 points more engaged, a number juicy enough for the product team to take credit for.

The platform's data scientist did not take it at face value. She worried that adopters were simply a more engaged bunch to begin with, so she threw every observable firm characteristic she had into the regression, the most important being firm size $W$ (larger firms are both sharper and keener to try new things). After the adjustment, the coefficient on $D$ fell from 12.104 to 5.285 (SE 0.063). A big drop, but still high.
:::

Neither number is credible, and Chapter 17 has already told us why. The naive comparison, 12.104, equals the true treatment effect plus a selection bias: firms that adopt the dashboard would have been more engaged even without it. Controlling for firm size shaves off the part of that bias proxied by size, which is why the number falls from 12.104 to 5.285. The trouble is that the "sharpness" driving adoption is unobserved, and firm size is only an imperfect shadow of it. Once size is held fixed, the part of sharpness that size fails to proxy stays in the residual and keeps propping up adopters' engagement. This is exactly the ineradicable remainder from Chapter 17: selection lands on the unobservables, and no amount of clever covariate adjustment leaves no tail behind.

So what is the truth? Because this is a simulation, we know it. The average effect of adopting the dashboard on firms that did adopt (the ATT) is 3.056, and the average effect on a randomly drawn firm from the client base (the ATE) is 2.018. The naive comparison 12.104 minus the ATT 3.056 leaves 9.048, all of it selection bias, nearly three-quarters of the reported number. The adjusted 5.285 still exceeds the ATT by 2.230 (computed before rounding), and that 2.230 is the residual bias that size cannot proxy away, attached to the unobserved sharpness.

::: {.intuition}
Meridian's predicament fits in one sentence: adopters are highly engaged partly because of the dashboard and mostly because they were sharp to begin with. Covariate adjustment is like taking a not-quite-clean rag to wipe off this illusion. It removes what the rag can reach (the sharpness that size proxies) and cannot remove what it cannot reach (the sharpness that size fails to proxy). The lesson of Chapter 17 is that as long as selection still clings to an unobserved factor, this rag will never wipe the surface clean. To cure it, we need a completely different idea: not to wipe, but to go around.
:::

Going around is something Meridian happened to do once. The platform's customer success team ran a round of randomized encouragement: from the client base they drew a random batch and gave them an extra push, an onboarding invitation plus a set of getting-started tutorials; the rest of the clients carried on as usual. Call this randomly assigned encouragement $Z$, with $Z=1$ for firms that got the push and $Z=0$ for those that did not. The encouragement was decided by a coin flip, so it has nothing to do with whether a firm is sharp or not, a fact guaranteed by design and requiring no modeling whatsoever.

Encouragement is not the same as adoption. Only some of the encouraged firms actually went on to adopt the dashboard (this batch, which moves only when given a push, are the compliers); some firms would have adopted on their own even without encouragement (always-takers, the die-hard adopters); and some firms would not adopt no matter how hard they were pushed (never-takers, the immovable). This imperfect compliance is exactly where IV earns its keep, and it is also the root of why IV can see only the compliers. What the rest of this chapter sets out to make clear is how this random push pulls the causal effect of adoption out of the contamination of selection, and whose effect it is that gets pulled out.

## 2 The Economic Model and the Estimand

Before doing anything, get two things straight: which causal quantity we actually want, and what notation writes down endogeneity and the instrument precisely.

### 2.1 Potential Outcomes Plus Potential Treatments

The potential outcomes from Chapter 17 carry over unchanged. Each firm has two potential engagement levels, $Y_i(1)$ being the engagement it would realize if it adopted the dashboard and $Y_i(0)$ the engagement it would realize if it did not, with the individual effect $\tau_i = Y_i(1) - Y_i(0)$ varying from firm to firm (heterogeneous effects). Observed engagement is given by the switching equation, $Y_i = Y_i(0) + \tau_i D_i$. So far this is all old notation.

What is new in IV is that we give the treatment itself a set of potential outcomes too. Introduce potential treatments $D_i(z)$: whether firm $i$ would adopt when the encouragement takes value $z$. Here $D_i(1)$ is its adoption status when encouraged and $D_i(0)$ its adoption status when not encouraged. Just as with the outcome, we only ever observe one of them, because a firm is either encouraged or not, and the realized adoption status is

$$D_i = D_i(0) + \big(D_i(1) - D_i(0)\big)\, Z_i.$$

Here $D_i(1) - D_i(0)$ is the individual causal effect of encouragement on this firm's adoption. It takes three values: equal to 1 means this firm adopts only when pushed (complier), equal to 0 means adoption is unaffected by encouragement (always-taker or never-taker), and equal to $-1$ means it perversely does the opposite of what the encouragement suggests (defier). Because the pair $\big(D_i(0), D_i(1)\big)$ is never seen in full, which compliance type a firm belongs to is not identified at the individual level, and this is the starting point for understanding all of IV's subtleties.

### 2.2 Endogeneity: Why OLS Is Neither ATE nor ATT

Write the outcome equation in the decomposition form from Chapter 17, $Y_i = \mu_0 + \tau_i D_i + \eta_i$, where $\eta_i = Y_i(0) - \mu_0$ collects everything other than adoption that determines baseline engagement (that is, the deviation of $Y_i(0)$ from its mean). The precise meaning of endogeneity is $\mathbb{E}[\eta_i \mid D_i] \neq 0$: adopters and non-adopters differ to begin with, even apart from adoption. At Meridian, sharp firms both adopt more readily and are more engaged to begin with (higher $\eta$), so adoption is positively correlated with the disturbance; this is the selection problem.

Once there is endogeneity, the OLS estimate $\hat\beta$ converges to neither the ATE nor the ATT. That skeleton decomposition from Chapter 17 still holds here: the naive comparison equals the ATT plus selection bias, $\mathbb{E}[Y\mid D=1] - \mathbb{E}[Y\mid D=0] = \text{ATT} + \big(\mathbb{E}[Y(0)\mid D=1] - \mathbb{E}[Y(0)\mid D=0]\big)$. When the selection-bias term is nonzero, OLS departs from the ATT; and even if the selection bias were miraculously zero, heterogeneous effects would still make the ATT depart from the ATE. Meridian's 12.104 is this decomposition made flesh: the ATT of 3.056 plus selection bias of 9.048, exact to the decimal. What OLS converges to is a number inflated by selection, corresponding to none of the causal quantities we care about.

::: {.intuition}
This endogeneity problem has an ancient incarnation, and it is the one that forced IV into being. Economics first met it in demand estimation (Working 1927). You have a cloud of price-and-quantity data points and want to estimate the slope of the demand curve, but price never falls from the sky; it is set jointly by supply and demand, and $P$ carries both demand shocks and supply shocks. Regress $Q$ on $P$ directly and the "statistical demand curve" you estimate is not the demand curve in any economic sense, because price and the demand disturbance are tangled together. To identify the demand slope, you need something that moves supply only and does not touch demand (weather affecting the catch, say), and you use it to manufacture exogenous variation in price. That supply-shifting-only thing is the earliest instrument. Meridian's randomized encouragement pushes adoption only and does not touch the engagement disturbance; the logic is one and the same.
:::

And so the suspense is set: if OLS estimates neither the ATE nor the ATT, then what exactly does IV with randomized encouragement estimate? The answer, in the next section, is the LATE, an effect on the compliers. To see why it is that, and whether it is worth trusting, we have to lay the four assumptions IV rests on out on the table one at a time.

## 3 Identification

Section 1's randomized encouragement gave us a design that goes around selection, but going around is not the same as identifying. We will see immediately that dividing the two differences (encouragement on adoption, encouragement on engagement) yields a clean and tidy number, but by what right is it the causal effect of adoption, and whose causal effect is it? Answering these two questions rests not on arithmetic but on a set of assumptions about counterfactual worlds. Identification logically precedes estimation. Identification asks whether, under a set of such assumptions, the causal quantity we want can be written as a function of the observed data distribution; that answer depends only on the design and the institutional background, and has nothing to do with which estimator or how large a sample we use afterward. This is the most finely worked section of the whole chapter. We start from the intuition of a ratio, to make plain what IV is actually computing, then dissect one by one the four assumptions it rests on, then prove the LATE theorem, discuss why LATE is not the ATE, and finally set up MTE as the master object that unifies everything, giving the control function as a parametric equivalent route.

### 3.1 A Ratio: First, What IV Is Computing

Lay out the arithmetic of IV first, because it is simpler than you would think. Randomized encouragement is a coin flip, so the encouraged group and the non-encouraged group have no systematic difference of any kind before the encouragement. Comparing two things across the two groups is enough.

The first thing is the effect of encouragement on adoption, called the first stage: the adoption rate of the encouraged group minus the adoption rate of the non-encouraged group. At Meridian, about 42.2% of firms adopt on their own when not encouraged, and the adoption rate rises to 88.8% once encouraged, so the first stage is this rise, about 0.466. The second thing is the effect of encouragement on the outcome, called the reduced form or intention-to-treat (ITT) effect: the average engagement of the encouraged group minus the average engagement of the non-encouraged group. Note that the ITT never mentions adoption at all; it looks only at the change in engagement brought about by the act of "giving a push" itself, and that change is 0.369.

The crucial step is to divide the two. Encouragement lifted the adoption rate by 0.466 and lifted engagement by 0.369, so for every firm that adopts because of the encouragement, how much engagement improvement does it bring on average?

$$\hat\beta_{IV} = \frac{\text{ITT}}{\text{first stage}} = \frac{0.369}{0.466} = 0.792.$$

This ratio is the Wald estimator (Wald 1940). The intuition is that it undoes the dilution of the ITT: encouragement changes the adoption behavior of only 46.6% of firms, and the rest either adopt anyway or refuse no matter what, so for them encouragement has no effect on engagement that works through adoption. The ITT spreads the change in engagement evenly over everyone; dividing by the first stage amounts to spreading it only over those who were genuinely moved, which gives their effect per unit change in adoption.

The value 0.792 is worth stopping to examine. It is far below the OLS 12.104, below the covariate-adjusted 5.285, and even below the true ATT of 3.056 and ATE of 2.018. Why it is credible, and whose effect it is, are two questions answered respectively by the assumptions and the theorem in the next three subsections. For now, remember the shape of this ratio: a clean numerator (the ITT) divided by a clean denominator (the first stage), and that is the entire machinery of IV.

### 3.2 Four Identifying Assumptions

For the Wald ratio to really equal a meaningful causal quantity, four assumptions are needed. Their division of labor is clean; we state each in turn, explain each with Meridian, and say clearly for each which can be tested and which can only be argued.

::: {.assumption}
**A1 (relevance)** The instrument really affects the treatment: $\text{Cov}(D_i, Z_i) \neq 0$, equivalently $\mathbb{E}[D_i \mid Z_i = 1] - \mathbb{E}[D_i \mid Z_i = 0] \neq 0$.
:::

Relevance is just the first stage being nonzero. Encouragement has to actually push some firms into adopting, otherwise the denominator is zero and the ratio is meaningless. This is the only one of the four assumptions that can be tested directly, because both $D$ and $Z$ are observed, and one just regresses $D$ on $Z$ and checks whether the coefficient is significant. Meridian's first stage is 0.466, encouragement lifted the adoption rate by 46.6 percentage points, and relevance is beyond question. But how weak relevance has to get before things go wrong is the theme of the weak-instrument discussion in Section 4, where we will see that a seemingly significant first stage can still be nowhere near enough.

::: {.assumption}
**A2 (random assignment / as-good-as-randomly-assigned)** The instrument is independent of all potential outcomes and potential treatments. To let random assignment and the exclusion below each mind its own business, we index the potential outcomes here doubly by the encouragement value $z$ and the adoption value $d$:

$$Z_i \perp \big(\{Y_i(z,d)\}_{z,d \in \{0,1\}},\, D_i(0), D_i(1)\big).$$
:::

A2 says the instrument is as good as randomly assigned. It requires that the assignment of encouragement be unrelated to any of a firm's potential outcomes or any compliance type: the platform cannot have singled out firms that were going to take off anyway for the push. At Meridian this is designed in, since encouragement rests on a coin flip and is independent by construction. In real research, instruments are rarely handed out by a coin flip, and this condition then has to be argued from institutional detail; and it is itself untestable, because what it constrains is the relationship between the instrument and potential outcomes that are never observed.

::: {.assumption}
**A3 (exclusion restriction)** The instrument affects the outcome only through the treatment: for all $z, z', d$, $Y_i(z, d) = Y_i(z', d)$, so that the outcome can be written as a function of the treatment alone, $Y_i(d)$.
:::

Exclusion is the soul of IV, and also the one most easily talked past. It requires that the entire effect of encouragement on engagement run through the single channel of "bringing about adoption," with no other channel at all. At Meridian the threat is concrete: could that onboarding invitation and the tutorials themselves make a firm run its business more attentively, even if it ends up not adopting the dashboard? Could the extra few calls the customer success team placed themselves improve the client relationship and engagement? As long as encouragement retains such a direct channel that bypasses adoption, exclusion is broken, the ITT gets mixed with effects not running through adoption, and the Wald ratio is no longer the effect of adoption.

Here it is worth spelling out the division of labor between A2 (random assignment) and A3 (exclusion), because many textbooks blur them into a single word, "exogeneity," when in fact they are two different things. Random assignment is about whether the instrument is cleanly tossed. Exclusion is about the channel: whether the instrument has only the one path, adoption, to the outcome. An instrument can perfectly well be randomly assigned (A2 holds) yet still have a side door straight to the outcome (A3 fails). The most typical vulnerability of randomized encouragement is exactly this: the coin flip is beyond reproach, yet the act of encouragement itself may carry a placebo-like direct effect. A2 and A3 together are what we usually call instrument exogeneity, and it is exactly the kind of independence the LATE proof later actually uses. Exclusion, like random assignment, is untestable; it is an economic claim about mechanism, one you can only reason about, never let the data prove for you.

::: {.assumption}
**A4 (monotonicity)** The instrument works in a consistent direction for everyone; there are no defiers: $D_i(1) \geq D_i(0)$ holds for all $i$.
:::

Monotonicity requires that the push of encouragement point the same way for every firm, and that nobody perversely refuses to adopt because they were encouraged. It rules out defiers. This condition is also untestable, because it requires knowing a firm's adoption status both when encouraged and when not, and we observe only one of the two. It is usually justified by a latent-index model: a firm adopts when its adoption propensity crosses a threshold, $D_i(z) = \mathbf{1}\{\pi_0 + \pi_{1,i} z - V_i > 0\}$ (with $V_i$ the unobserved resistance to adoption), and as long as the sign of $\pi_{1,i}$ does not vary from firm to firm (encouragement pushes everyone toward adoption, or at most fails to move them), monotonicity holds. At Meridian this is natural: one more onboarding invitation will not make any firm dig in and refuse out of spite. But it can fail in other settings, and Section 7 gives a counterexample.

::: {.warning}
Of the four assumptions, only relevance can be tested directly. Random assignment, exclusion, and monotonicity are each untestable on their own (Section 3.9 shows what the data can say about the three jointly); what they constrain are counterfactuals that are never observed. This means the credibility of an IV paper rests almost entirely on the argument for these three, and not on any statistical test. Exclusion especially so: it is often waved through with a "of course this instrument works only through the treatment," and that very sentence is the one most in need of being broken down and argued out. The reason for excluding the instrument from the outcome equation is itself an argument: the author has to explain why the instrument does not reach the outcome by any route other than the treatment, and the explanation has to convince.
:::

### 3.3 The Four Compliance Types and How Monotonicity Erases the Defiers

With potential treatments in hand, we can sort firms into four types by $\big(D_i(0), D_i(1)\big)$.

| | $D_i(0) = 0$ | $D_i(0) = 1$ |
|---|---|---|
| $D_i(1) = 0$ | never-taker (does not adopt even when pushed) | **defier** (does the opposite) |
| $D_i(1) = 1$ | **complier** (adopts only when pushed) | always-taker (adopts even without a push) |

A never-taker is $(0,0)$, not adopting whether pushed or not. An always-taker is $(1,1)$, adopting whether pushed or not. A complier is $(0,1)$, not adopting without a push and adopting once pushed, the only group the instrument genuinely moves. A defier is $(1,0)$, going out of its way to do the opposite of the encouragement.

The role of monotonicity (A4) is to strike the defier cell from this table. Why it must be struck is something the proof in the next subsection makes very clear: the defiers' effect enters the Wald ratio with a negative sign and cancels against the compliers' effect, and once you allow them to exist, the ratio becomes an uninterpretable soup. After striking the defiers, the two observed groups each mix only two types: those who adopt in the encouraged group ($D=1, Z=1$) are always-takers plus the moved compliers, and those who adopt in the non-encouraged group ($D=1, Z=0$) are pure always-takers. This "only two types left per group" structure is the key that lets the LATE theorem go through.

Here you can already see IV's fundamental limitation, and the line this chapter returns to again and again: IV can learn only about the compliers. The adoption status of always-takers and never-takers does not vary with the instrument at all, so the instrument manufactures no contrast on them, and IV knows nothing of their effects. Whichever compliers this instrument of yours pushes, that is the group you get to learn about. Switch to another instrument, it pushes another group, and what you learn is another effect.

In the statistics literature the four compliance types are called principal strata, and the practice of stratifying units by their potential treatments $\big(D_i(0), D_i(1)\big)$ is called principal stratification (for the name, see Frangakis and Rubin 2002). A compliance type is defined by two potential values and does not change with the realized value of $Z_i$, so under A2 a comparison of $Z_i = 1$ with $Z_i = 0$ within one type is still a randomized comparison; the LATE is this comparison within the complier stratum.

### 3.4 The LATE Theorem

We now connect the ratio of Section 3.1 with the type classification of Section 3.3 and prove that the Wald ratio equals exactly the average treatment effect among the compliers. This is the LATE theorem of Imbens and Angrist (1994) and Angrist, Imbens, and Rubin (1996).

::: {.theorem}
**(LATE theorem)** Under the four assumptions of relevance, random assignment (independence), exclusion, and monotonicity,

$$\beta_{IV} = \frac{\mathbb{E}[Y_i \mid Z_i = 1] - \mathbb{E}[Y_i \mid Z_i = 0]}{\mathbb{E}[D_i \mid Z_i = 1] - \mathbb{E}[D_i \mid Z_i = 0]} = \mathbb{E}\big[Y_i(1) - Y_i(0) \mid \text{complier}\big].$$

The numerator is the ITT (reduced form), the denominator is the first stage, and the ratio equals the average treatment effect on the compliers, that is, the LATE.
:::

The derivation goes step by step, and each step uses up one assumption. Start from the numerator. Exclusion lets us write the outcome as $Y_i = Y_i(0) + \tau_i D_i$ (depending only on adoption, not directly on encouragement). Substituting into the ITT leaves an extra term $\mathbb{E}[Y_i(0)\mid Z_i=1]-\mathbb{E}[Y_i(0)\mid Z_i=0]$, and random assignment guarantees that encouragement is unrelated to $Y_i(0)$, so this term is zero, leaving only:

$$\mathbb{E}[Y_i \mid Z_i = 1] - \mathbb{E}[Y_i \mid Z_i = 0] = \mathbb{E}[\tau_i D_i \mid Z_i = 1] - \mathbb{E}[\tau_i D_i \mid Z_i = 0].$$

Independence guarantees that the joint distribution of $\tau_i$ with the potential treatments does not vary with $Z$, so we can replace $D_i$ with the corresponding potential treatment, and the right-hand side becomes $\mathbb{E}\big[\tau_i \big(D_i(1) - D_i(0)\big)\big]$. Now split by the three values of $D_i(1) - D_i(0)$:

$$\mathbb{E}\big[\tau_i (D_i(1) - D_i(0))\big] = \underbrace{\Pr(\cdot = 1)\, \mathbb{E}[\tau_i \mid \cdot = 1]}_{\text{compliers}} + \underbrace{\Pr(\cdot = 0)\cdot 0}_{\text{always/never}} + \underbrace{\Pr(\cdot = -1)\, \mathbb{E}[-\tau_i \mid \cdot = -1]}_{\text{defiers}}.$$

The middle term is mechanically zero, because for always-takers and never-takers $D_i(1) - D_i(0) = 0$, and the instrument manufactures no adoption change on them. The third term is the defiers, carrying a negative sign. Enter monotonicity: it sets $\Pr(D_i(1) - D_i(0) = -1) = 0$, and the defier term vanishes entirely. This is why the defiers must be ruled out, otherwise they would contaminate the numerator with a negative sign. What is left is only the compliers:

$$\mathbb{E}[Y_i \mid Z_i = 1] - \mathbb{E}[Y_i \mid Z_i = 0] = \Pr(\text{complier})\, \mathbb{E}[\tau_i \mid \text{complier}].$$

Finally look at the denominator. The first stage equals exactly the share of compliers, $\mathbb{E}[D_i \mid Z_i = 1] - \mathbb{E}[D_i \mid Z_i = 0] = \Pr(\text{complier})$, because the extra people who adopt in the encouraged group relative to the non-encouraged group are precisely the compliers who adopt only when pushed. Dividing numerator by denominator, the complier share cancels, leaving $\mathbb{E}[\tau_i \mid \text{complier}]$, the LATE. QED.

::: {.intuition}
The intuition of the LATE theorem can be remembered this way. The ITT is "how much engagement one push brings," the first stage is "how much adoption one push brings," and both are clean contrasts at the level of the full sample, because encouragement is random. But in the full sample only the compliers' adoption is genuinely moved; the always-takers' and never-takers' adoption does not budge, and their contribution to both numerator and denominator is zero. So this ratio automatically, and only on the compliers, does its division, computing "one push brings about one adoption, and this adoption brings how much engagement," precisely the compliers' average effect. The instrument is like a spotlight, illuminating only the group it can move, and those it cannot reach have no bearing on the estimate.
:::

### 3.5 LATE Is Not the ATE

LATE is the effect on the compliers, not the effect on everyone. This is no wordplay; it has precise algebra. Denote the individual first-stage strength $\Delta_i = D_i(1) - D_i(0)$ (which under monotonicity takes 0 or 1). With one binary instrument, 2SLS (two-stage least squares; Section 3.2 of Chapter 11) equals the Wald ratio, and Section 3.4 found the numerator of the ratio to be $\mathbb{E}[\tau_i\, \Delta_i]$ and the denominator $\mathbb{E}[\Delta_i]$, so the probability limit of 2SLS is an effect average weighted by first-stage strength:

$$\hat\beta_{IV} \xrightarrow{p} \frac{\mathbb{E}[\tau_i\, \Delta_i]}{\mathbb{E}[\Delta_i]} = \text{ATE} + \frac{\text{Cov}(\tau_i, \Delta_i)}{\mathbb{E}[\Delta_i]}.$$

The ratio after the arrow says that LATE weights each person's effect by "how much the instrument moves them," with people whose adoption propensity is untouched by the instrument ($\Delta_i = 0$, the always/never-takers) getting weight zero and dropping straight out of the estimate. The equality rewrites the ratio as the ATE plus a covariance term, making it plain at a glance when LATE equals the ATE: if and only if the individual effect $\tau_i$ is uncorrelated with the individual instrument responsiveness $\Delta_i$, the covariance term is zero and LATE equals the ATE.

At Meridian these two numbers are far apart: LATE is 0.784 (the true value in the simulated sample, which the 0.792 of Section 3.1 estimates), ATE is 2.018. The covariance term is $0.784 - 2.018 = -1.234$, well below zero. Why negative? Because in this DGP, the sharpest firms with the lowest resistance to adoption are both die-hard always-takers and the group that gains the most from the dashboard; whereas the compliers genuinely moved by randomized encouragement are exactly the firms with moderate-to-high resistance and modest gains to begin with. The instrument moves the low-gain people, so the compliers' average effect is below the population average. This is not an estimation error; it is the setting speaking: what randomized encouragement can pry loose is by nature not the die-hards who should adopt most and gain most (they adopt without a push), but the fence-sitters who were undecided in the first place.

This leads straight to a consequence that is deadly in practice: two valid instruments will trace out different complier populations and give different LATEs, and both are right. The classic example is raising college enrollment. Use a need-based grant as the instrument, and you move poor students who would have stayed out of college only for lack of money (the compliers are a liquidity-constrained group, whose returns are not necessarily the highest); use a merit scholarship as the instrument, and you move top students who would not have enrolled without the scholarship (the compliers are a high-ability group, whose returns may be higher). Both instruments are clean, yet they give different LATEs because they move different people. This is also why we will later see that an overidentification test can reject even when both instruments are perfectly valid: what it rejects is not validity but the hypothesis that "the two LATEs are equal," which under heterogeneous effects should not be expected to hold in the first place.

### 3.6 MTE: The Master Object That Unifies Everything

LATE is the effect on the compliers, but who the compliers are depends in turn on the instrument. Is there a more fundamental object of which ATE, ATT, LATE, and even OLS are all different weightings? There is: the marginal treatment effect (MTE), first proposed by Björklund and Moffitt (1987) in a parametric selection model, then developed systematically by Heckman and Vytlacil in a line of work built around the MTE.

We now write the latent-index selection model of Section 3.2 formally. A firm adopts when its adoption propensity crosses a threshold, which after standardization reads

$$D_i = \mathbf{1}\{U_{D,i} \leq P(Z_i)\}, \qquad P(Z_i) = \Pr(D_i = 1 \mid Z_i),$$

where $U_{D,i}$ is an unobserved adoption resistance standardized to a uniform distribution on $[0,1]$: firms with smaller $U_D$ are more easily pushed into adopting (the sharpest, the keenest to try new things), and larger $U_D$ marks the immovable die-hard hold-outs. The standardization applies the distribution function $F_V$ of the resistance $V_i$ to both sides of the rule in Section 3.2: when $V_i$ is continuously distributed and the push $\pi_1$ is the same for every firm, $U_{D,i} = F_V(V_i)$ is uniform and $P(z) = F_V(\pi_0 + \pi_1 z)$. As the counterpart of A2, $U_{D,i}$ and the potential outcomes are independent of $Z_i$. Here $P(Z)$ is the propensity score, the adoption probability given the instrument value. The beauty of this formulation is that it organizes "who adopts" into a clean line: everyone with resistance below the threshold $P(Z)$ adopts, and the instrument's role is to move this threshold. Encouragement pushes the threshold from $P(0) = 0.421$ up to $P(1) = 0.885$ (the probabilities set in the simulation; the 42.2% and 88.8% of Section 3.1 are sample shares), and the firms swept over by this stretch of threshold movement ($0.421 < U_D \leq 0.885$) are the compliers.

The MTE is defined as the marginal effect taken along this resistance dimension: the average treatment effect of the group of firms standing exactly on the edge of adopting or not ($U_D = u$, that is, indifferent exactly when $P(Z) = u$),

$$\Delta^{MTE}(u) = \mathbb{E}\big[Y_i(1) - Y_i(0) \mid U_{D,i} = u\big].$$

It is a function of resistance $u$, drawing the treatment effect as a curve along the spectrum "from most willing to adopt to least willing to adopt." In Meridian's DGP this curve is $\Delta^{MTE}(u) = 6 - 8u$: the least-resistant firms ($u \to 0$) gain 6 points from adopting the dashboard, the effect hits zero at resistance $u = 0.75$, and beyond that (the most stubborn firms) adoption is even slightly harmful. That the MTE slopes downward is itself the signature of selection on gains: the more a firm resists adoption, the smaller its return to adopting, which is why it resists in the first place.

The MTE has three equivalent characterizations, each giving one kind of intuition. The first is as a limit of LATE (for the formal result see Heckman and Vytlacil 1999, 2005, and also Heckman 1997): do a Wald between two infinitesimally close instrument values, $\Delta^{MTE}(P(z)) = \lim_{z' \to z} \text{Wald}(z, z')$, so that at the threshold $u = P(z)$, MTE is a LATE that is as local as it can possibly get, prying loose the thin layer of compliers at the threshold. The second is local IV: $\Delta^{MTE}(p) = \partial\, \mathbb{E}[Y \mid P(Z) = p] / \partial p$, differentiating the conditional mean of the outcome in the propensity. The third comes from direct derivation. Split the adoption gain into $Y_i(1) - Y_i(0) = \text{ATE} + (U_{1i} - U_{0i})$, where $U_{1i}$ and $U_{0i}$ are the deviations of $Y_i(1)$ and $Y_i(0)$ from their means (Section 3.8 of Chapter 17), and $U_{1i} - U_{0i}$ is the unobserved heterogeneous part of the gain (the amount by which the individual gain deviates from the ATE). The conditional mean is $\mathbb{E}[Y \mid P(Z) = p] = \mathbb{E}[Y_i(0)] + p\,\text{ATE} + \mathbb{E}[D\,(U_1 - U_0) \mid P(Z) = p]$, whose last term is the unobserved gain of adopters averaged over all firms with $P(Z) = p$ (non-adopters count as zero); because the firms with $U_D \leq p$ adopt and $U_D$ is uniform, this last term equals $\int_0^p \mathbb{E}[U_1 - U_0 \mid U_D = u]\, du$, and differentiating the whole conditional mean in $p$ gives exactly $\Delta^{MTE}(p) = \text{ATE} + \mathbb{E}[U_1 - U_0 \mid U_D = p]$, the latter term being the deviation-from-average unobserved gain of the group at the threshold.

Vytlacil's (2002) equivalence theorem endorses this framework: the four LATE assumptions (essentially independence plus monotonicity) are completely equivalent to the constraints that this nonparametric latent-index selection model imposes on counterfactual data. That is, whether you use the language of LATE or the language of the selection model, the identifying power is the same, and LATE is no more general than a Heckman-style selection model. The difference is only in the framing. The selection in this model is into treatment; in the sample selection model of Section 3.10 of Chapter 8, the index decides instead whether the outcome is recorded, and the error in the index is assumed to be normal.

The most elegant conclusion is that every treatment-effect parameter we know is a weighted integral of this one MTE curve, only the weights differing:

$$\text{ATE} = \int_0^1 \Delta^{MTE}(u)\, du,$$

$$\text{LATE}(z, z') = \frac{1}{P(z) - P(z')} \int_{P(z')}^{P(z)} \Delta^{MTE}(u)\, du,$$

$$\text{ATT} = \int_0^1 \Delta^{MTE}(u)\, \omega_{ATT}(u)\, du, \qquad \omega_{ATT}(u) = \frac{\Pr(P(Z) > u)}{\mathbb{E}[P(Z)]}.$$

The ATE averages the whole curve with equal weights. The LATE averages uniformly only over the threshold interval $[P(z'), P(z)]$ of the compliers. The ATT gives more weight to the low-resistance end, because adopters are concentrated at the easy-to-adopt end to begin with: $\omega_{ATT}(u)$ is the density of resistance among adopters, that is, the adoption probability of a firm with resistance $u$, $\Pr(P(Z) > u)$, divided by the overall adoption rate $\mathbb{E}[P(Z)]$. OLS is also a weighted integral, except that its weights include the extra selection terms $\mathbb{E}[U_1 \mid U_D = u]$ and $\mathbb{E}[U_0 \mid U_D = u]$; this is exactly the algebraic reason why OLS, under selection on gains, is neither the ATE nor the ATT. A picture is worth a thousand words: the ATE, ATT, and LATE are three ways of weighting the same MTE curve, and they produce three different numbers. At Meridian the three numbers are an ATE of 2.018, an ATT of 3.056, and a LATE of 0.784; Section 6 will express the ATE, the LATE, and, in the continuous-instrument design, the ATT as weighted integrals of this one curve.

To identify the entire MTE curve, the price is not small: it requires the propensity $P(Z)$ to sweep the whole $(0,1)$ interval (full support), that is, an instrument strong enough to push the adoption threshold all the way from near 0 to near 1. This is far stronger than the relevance of ordinary IV. In real data instruments are rarely this powerful, and what can be identified is often only a segment of the curve, which is also why MTE estimation is data-hungry by birth.

### 3.7 The Control Function and the Forbidden Regression

The term $\mathbb{E}[D\,(U_1 - U_0) \mid P(Z) = p]$ in the third characterization of Section 3.6 already contains the idea of the control function, a parametric equivalent route to IV. The thought is to grab the first-stage residual and stuff it into the outcome equation as a control variable. Written out it is two steps:

$$D_i = \pi_0 + \pi_1' Z_i + v_i, \qquad Y_i = \beta_0 + \beta_1 D_i + \rho\, \hat v_i + e_i,$$

where $\hat v_i$ is the first-stage residual. The intuition is this: adoption is endogenous because the part of $D_i$ not explained by the instrument ($v_i$) is correlated with the outcome disturbance; once $v_i$ is put explicitly into the outcome equation as a control, the remaining variation in $D_i$ is clean. Under joint normality or linear-projection assumptions, conditioning on $\hat v_i$ washes out the endogeneity and $\hat\beta_1$ is consistent. Moreover, the coefficient $\rho$ itself provides a test: $\rho = 0$ means that OLS and 2SLS have the same probability limit. When the effect is the same for every firm, $\rho \neq 0$ means that adoption is endogenous; when effects differ across firms, $\rho$ can also be nonzero because OLS and 2SLS weight the effects differently (Section 4.3). The idea of controlling for $v_i$ also underlies the Hausman (1978) test and the Heckman selection correction (for the results and the test in the linear case, see Section 3.4 of Chapter 11, Theorem 4 (i); for the selection model, see Sections 3.10 and 4.3 of Chapter 8). In a parametric MTE model, that is, one that gives $\mathbb{E}[U_1 - U_0 \mid U_D = u]$ a functional form such as the linear one of Section 6.6, the control function and the MTE machinery are one and the same: the term $\mathbb{E}[D\,(U_1 - U_0) \mid P(Z) = p]$ in $\mathbb{E}[Y \mid P(Z) = p]$ is a control function written in terms of the propensity, and differentiating this term in $p$ gives $\mathbb{E}[U_1 - U_0 \mid U_D = p]$, the MTE minus the ATE. The advantage of the control function is that it extends to nonlinear models, such as a probit for a discrete outcome, where no ready-made two-stage least squares exists, provided that the treatment is continuous. With a binary treatment such as adoption, putting the first-stage residual into a probit gives a valid test of exogeneity but not consistent estimates (Sections 3.5 and 3.6 of Chapter 14).

::: {.warning}
Close to the control function lies a classic trap, the forbidden regression. After fitting a probit to binary adoption, some researchers plug the fitted value $\hat D_i$ directly into the second stage as a regressor. When the outcome equation is linear in $D_i$, this is consistent only if the probit is correctly specified, whereas using $\hat D_i$ as an instrument does not require that. The forbidden regression in the strict sense is worse: substituting a nonlinear transform of the fitted value, $g(\hat D_i)$, for $\widehat{g(D_i)}$ is in general inconsistent even when the first stage is linear, because projection does not pass through a nonlinear function: $\mathbb{E}[g(D) \mid Z] \neq g(\mathbb{E}[D \mid Z])$. The safe routes are linear 2SLS or an explicit control function. The same trap has a milder version: even if the first stage is linear, do not run the two regressions by hand, because the second-stage standard errors will then be wrong (they compute residuals from the fitted $\hat D$ rather than $D$, so the error-variance estimate is inconsistent; see Chapter 11, Section 4.1). The correct practice is to use an integrated IV command (such as `feols(Y ~ 1 | D ~ Z)`), so that the software constructs the residuals from the actual $D$.
:::

### 3.8 What IV Estimates with Covariates

Meridian's encouragement is a single coin flip for the whole client base, so $Z_i$ is unrelated to every characteristic fixed before assignment and to the potential outcomes. Real instruments are often as good as randomly assigned only given some covariates; for example, the platform may set a separate encouragement share for each firm-size tier. Denote by $X_i$ the covariates given which the instrument is independent; $X_i$ takes finitely many values $x$, and each value is a cell. Each cell has four quantities: the encouragement share $q(x) = \Pr(Z_i = 1 \mid X_i = x)$, which is the instrument's propensity score; the complier effect $\text{LATE}(x) = \mathbb{E}[Y_i(1) - Y_i(0) \mid \text{complier}, X_i = x]$; and the first stage $\text{FS}(x)$ and the reduced form $\text{ITT}(x)$, that is, the differences between the $Z_i = 1$ and $Z_i = 0$ groups within the cell in the mean of $D_i$ and in the mean of $Y_i$. This $X_i$ is not the firm size $W$ used in Section 6.4 to describe the compliers, nor the regressor matrix $\mathbf{X}$ of Section 4.1.

::: {.assumption}
**A5 (instrument assumptions given covariates)** For each value of $X_i$, denoted $x$: (i) $Z_i \perp \big(Y_i(1), Y_i(0), D_i(0), D_i(1)\big) \mid X_i = x$; (ii) $0 < q(x) < 1$; (iii) every unit in the cell has $D_i(1) \geq D_i(0)$, and $\Pr\big(D_i(1) > D_i(0) \mid X_i = x\big) > 0$.
:::

A5 restates A1, A2, and A4 cell by cell, and (ii) adds an overlap condition; exclusion (A3) is unchanged.

::: {.theorem}
**Theorem 1 (saturated 2SLS is a weighted average of the cell LATEs)** Suppose A3 and A5 hold and $X_i$ takes finitely many values. The 2SLS that uses the cell dummies as exogenous controls and the interactions of $Z_i$ with the cell dummies as instruments (the specification saturated in $X_i$) converges to

$$\begin{aligned}
&\beta_{\mathrm{sat}} = \sum_x \omega_{\mathrm{sat}}(x)\, \text{LATE}(x), \\
&\omega_{\mathrm{sat}}(x) = \\
&\quad \frac{\Pr(X_i = x)\, q(x)\big(1 - q(x)\big)\, \text{FS}(x)^2}{\sum_{x'} \Pr(X_i = x')\, q(x')\big(1 - q(x')\big)\, \text{FS}(x')^2}.
\end{aligned}$$

The weights are nonnegative and sum to 1, and $q(x)\big(1 - q(x)\big)\text{FS}(x)^2 = \mathrm{Var}\big(\mathbb{E}[D_i \mid X_i, Z_i] \mid X_i = x\big)$.
:::

The proof sketch: once the cell dummies absorb the cell means, the first-stage fitted value of the saturated specification within cell $x$ is $\big(Z_i - q(x)\big)\text{FS}(x)$. 2SLS equals the covariance of the fitted value with $Y_i$ divided by the covariance of the fitted value with $D_i$; computing cell by cell, $\mathbb{E}[(Z_i - q(x))Y_i \mid X_i = x] = q(x)(1 - q(x))\,\text{ITT}(x)$, and likewise for $D_i$, so $\beta_{\mathrm{sat}} = \sum_x \Pr(X_i = x)\, q(x)(1 - q(x))\,\text{FS}(x)\,\text{ITT}(x) \big/ \sum_x \Pr(X_i = x)\, q(x)(1 - q(x))\,\text{FS}(x)^2$. Under A3 and A5, apply the LATE theorem of Section 3.4 once in each cell, $\text{ITT}(x) = \text{FS}(x)\,\text{LATE}(x)$, and substitute. With population moments replaced by sample cell means and $\text{LATE}(x)$ by the within-cell Wald ratio, the same identity holds exactly in every sample. This derivation is the chapter's own; the result first appears in Angrist and Imbens (1995).

In words: when the specification is saturated in the covariates, 2SLS is still a convex average of complier effects, with weights tilted toward cells where the encouragement share is close to one half and the encouragement moves many firms; saturated 2SLS generally differs from the LATE of all compliers, which weights each cell by its number of compliers, $\Pr(X_i = x)\,\text{FS}(x)$. If $X_i$ enters both stages only linearly, the convex-average reading can fail altogether: when $\mathbb{E}[Z_i \mid X_i]$ is not a linear function of $X_i$, the residual from the linear projection of the instrument on $X_i$ has a nonzero mean within cells, so 2SLS also compares the outcome levels of different cells, and the estimate can fall outside the range of all the $\text{LATE}(x)$. Under A3 and A5, linear IV with $Z_i$ as the single instrument and $X_i$ as a control is a nonnegative weighted average of complier effects, whatever values the levels of the potential outcomes take, if and only if $\mathbb{E}[Z_i \mid X_i]$ is exactly a linear function of $X_i$. This is the rich covariates condition, and it has two special cases: the controls are a full set of cell dummies, or $Z_i$ is mean independent of $X_i$; when the condition fails, the estimator depends on the levels of the potential outcomes, which is called level dependence (see Blandhol et al. 2026, Theorem 1, Proposition 4, and §4.2). In the stratified encouragement of Section 6.8, 2SLS with the size tier entered linearly converges to 4.352, which is 1.821 above even the largest tier LATE.

::: {.theorem}
**Theorem 2 (κ weighting identifies the complier mean of any function)** Suppose A3 and A5 hold, and let

$$\kappa_i = 1 - \frac{D_i(1 - Z_i)}{1 - q(X_i)} - \frac{(1 - D_i)Z_i}{q(X_i)}.$$

Then $\mathbb{E}[\kappa_i] = \Pr(\text{complier})$, and for any function $h(Y_i, D_i, X_i)$ whose expectation exists,

$$\mathbb{E}\big[h(Y_i, D_i, X_i) \mid \text{complier}\big] = \frac{\mathbb{E}[\kappa_i\, h(Y_i, D_i, X_i)]}{\mathbb{E}[\kappa_i]}.$$

With $h = Y_i \big(D_i / q(X_i) - (1 - D_i)/(1 - q(X_i))\big)$, the left-hand side is the LATE of all compliers, and the right-hand side equals $\sum_x \Pr(X_i = x)\,\text{ITT}(x) \big/ \sum_x \Pr(X_i = x)\,\text{FS}(x)$.
:::

The proof sketch: take conditional expectations by compliance type and $X_i$; defiers are already ruled out by A5 (iii). An always-taker has $D_i = 1$, so $\kappa_i = 1 - (1 - Z_i)/(1 - q(X_i))$; given the type and $X_i$, $h$ is random only through $Y_i(1)$, A5 (i) makes $h$ independent of $Z_i$, and $\mathbb{E}[\kappa_i \mid \text{always-taker}, X_i] = 0$, so the conditional expectation of $\kappa_i h$ is zero. The same holds for a never-taker, with $\kappa_i = 1 - Z_i / q(X_i)$. A complier has $D_i = Z_i$, so the numerators of both fractions contain $Z_i(1 - Z_i) = 0$, and $\kappa_i = 1$. Together, $\mathbb{E}[\kappa_i h] = \Pr(\text{complier})\,\mathbb{E}[h \mid \text{complier}]$, and taking $h = 1$ gives $\mathbb{E}[\kappa_i]$. For the specified $h$, a complier has $D_i = Z_i$, and A5 (i) gives $\mathbb{E}[h \mid \text{complier}, X_i] = \mathbb{E}[Y_i(1) - Y_i(0) \mid \text{complier}, X_i]$; since $h = Y_i\big(D_i - q(X_i)\big) / \big(q(X_i)(1 - q(X_i))\big)$, and in each of the four combinations of $D_i$ and $Z_i$, $\kappa_i\big(D_i - q(X_i)\big) = Z_i - q(X_i)$, the ratio on the right comes from $\mathbb{E}[\kappa_i h \mid X_i = x] = \mathbb{E}[(Z_i - q(x))Y_i \mid X_i = x] / \big(q(x)(1 - q(x))\big) = \text{ITT}(x)$. This proof sketch is the chapter's own. The identity for a general $h$ is due to Abadie (2003), whose weight already contains $q(X_i)$, and it also appears in Theorem 8 in Section 3.7 of Chapter 15; the ratio form is the nonparametric identification formula for the LATE with covariates (see Frölich 2007, Theorem 1, p. 41).

In words: $\kappa_i$ separates the compliers from the whole population without knowing who the compliers are, so besides the LATE it also gives the compliers' covariate means and outcome distributions; the $\mathbb{E}[W \mid \text{complier}]$ of Section 6.4 is the special case in which $X_i$ contains $W$, $h = W$, and $q(X_i)$ is constant. There is a price in two places. The ratio of means in Theorem 2 requires $q(X_i)$ to be correctly specified: when there are few cells, using the encouragement share within each cell, κ weighting gives the LATE of all compliers. Weighting by $\kappa_i$ and regressing $Y_i$ on $D_i$ and a linear $X_i$ is a different estimator: even when $\kappa_i$ uses the true $q(X_i)$, as long as $\mathbb{E}[Z_i \mid X_i]$ is not a linear function of $X_i$, the regression coefficient loses its complier-effect reading, just as linear IV does (see Blandhol et al. 2026, Proposition 7).

### 3.9 Testable Implications of the LATE Assumptions

Section 3.2 said that random assignment, exclusion, and monotonicity are each untestable. Taken together, however, the three have an implication for the observed data that can be refuted: the adopters in the encouraged group are always-takers plus compliers, while the adopters in the non-encouraged group are always-takers only, so at every value of the outcome the sub-density of adopters in the encouraged group cannot lie below that of adopters in the non-encouraged group. Let $f_{dz}(y)$ denote, within the cell $D_i = d$, $Z_i = z$, the sub-density of $Y_i$, that is, $f_{dz}(y)\,dy = \Pr(Y_i \in dy, D_i = d \mid Z_i = z)$, with the subscripts in the order $d$ first, $z$ second.

::: {.theorem}
**Theorem 3 (testable implication of the LATE assumptions; the density form of Kitagawa 2015, equation (1.1))** Suppose A2, A3, and A4 hold. For all $y$,

$$f_{11}(y) - f_{10}(y) \geq 0, \qquad f_{00}(y) - f_{01}(y) \geq 0.$$

The two differences are the sub-densities of the compliers' $Y_i(1)$ and $Y_i(0)$, respectively. Integrated over $y$ on any interval of outcomes, the inequalities still hold.
:::

The proof sketch: once A4 removes the defiers, the cell $D_i = 1$, $Z_i = 1$ contains always-takers and compliers, and the cell $D_i = 1$, $Z_i = 0$ contains only always-takers; A3 makes the observed outcome in both cells $Y_i(1)$, and A2 makes the share of always-takers and the distribution of their $Y_i(1)$ the same in the $Z_i = 1$ and $Z_i = 0$ groups. Subtracting the sub-densities of the two cells, the always-takers' parts cancel, leaving the compliers' share times the density of the compliers' $Y_i(1)$, which is nonnegative. The two cells with $D_i = 0$ work the same way, with never-takers and $Y_i(0)$ instead (see Kitagawa 2015, p. 2044, equation (1.1), and p. 2045, footnote 3; on p. 2044 the paper notes that these inequalities come from earlier literature, including Proposition A.5 of Heckman and Vytlacil 2005).

In words: the IV assumptions can be refuted by the data but cannot be confirmed by them. A negative complier density at some value of the outcome rejects the conjunction of A2 to A4. These inequalities are already all the restrictions that the three assumptions place on the distribution of observables, yet when all the inequalities hold one can still construct a model that violates the assumptions and generates the same observed distribution, so "not rejected" is not evidence that "the assumptions hold" (see Kitagawa 2015, Proposition 1.1, p. 2047). The test sees only violations that push a complier density below zero: if the direct effect of the encouragement is too small to make the density negative anywhere, the inequalities hold all the same. Three tests are available: a variance-weighted Kolmogorov-Smirnov-type test (see Kitagawa 2015, p. 2048); a test of four moment inequalities, which requires the point-identified always-taker and never-taker means to lie within their respective bounds (the cell $D_i = 1$, $Z_i = 0$ identifies the always-takers' mean of $Y_i(1)$, and the mixed cell $D_i = 1$, $Z_i = 1$, given the share of always-takers in the cell, bounds the same mean; never-takers are analogous; see Huber and Mellace 2015, pp. 398-399); and a test written as conditional moment inequalities (see Mourifié and Wan 2017, p. 305). Section 6.8 uses a simplified binned version written for this chapter.

The main points of this section summarize as follows: the Wald ratio is the ITT divided by the first stage; under relevance, random assignment, exclusion, and monotonicity it equals the compliers' LATE, of which only relevance is testable; LATE is generally not the ATE, but the ATE plus a covariance term between the effect and instrument responsiveness, and different instruments trace different compliers; MTE is the marginal effect along the unobserved-resistance dimension, and ATE, ATT, LATE, and OLS are all its weighted integrals; the control function is IV's parametric equivalent route, to be used while steering clear of the forbidden regression.

Sections 3.8 and 3.9 add two layers. When the instrument is random only given covariates, 2SLS is a convex average of the cell LATEs only if it is saturated in the covariates (or the rich covariates condition holds), and κ weighting gives the LATE of all compliers (Theorems 1 and 2). A2 to A4 are each untestable, but together they imply that complier sub-densities are nonnegative, so the data can reject the conjunction of the three assumptions but cannot confirm them (Theorem 3).

## 4 Estimation

Identification made clear what IV estimates; this section covers how to estimate it, and under what circumstances it cannot be estimated at all. The machinery of 2SLS, namely consistency, the asymptotic variance, overidentification tests, and weak instruments, was covered in Sections 3.2 through 3.5 of Chapter 11; this section only asks how each piece must be reread when effects are heterogeneous.

### 4.1 From Wald to 2SLS

With only a single binary instrument, estimation is just the Wald ratio of Section 3.1 of this chapter, using sample means in place of population means. When the instrument is continuous, or there are multiple instruments, or exogenous covariates are also included, we use 2SLS: the first stage regresses adoption $D$ on the instrument $Z$ (together with the exogenous covariates) and takes the fitted value $\hat D$; the second stage regresses $Y$ on $\hat D$ (together with the same covariates). In matrix form, with $\mathbf{X}$ collecting the constant, $D$, and the covariates, and $\mathbf{Z}$ the constant, the instruments, and the same covariates, $\hat\beta_{2SLS} = (\hat{\mathbf{X}}'\hat{\mathbf{X}})^{-1}\hat{\mathbf{X}}'\mathbf{y}$, where $\hat{\mathbf{X}} = \mathbf{Z}(\mathbf{Z}'\mathbf{Z})^{-1}\mathbf{Z}'\mathbf{X}$; its consistency and asymptotic normality are in Sections 3.2 and 3.3 of Chapter 11 (Theorems 2 and 3), and the traps of running the two stages by hand are in Chapter 11, Section 4.1. In the just-identified case, 2SLS reduces to $\hat\beta_{IV} = (\mathbf{Z}'\mathbf{X})^{-1}\mathbf{Z}'\mathbf{y}$, and with a single binary instrument it is numerically identical to the Wald ratio.

What heterogeneity changes is the interpretation. Section 3.2 of Chapter 11 noted that when effects vary across units, 2SLS estimates a weighted average with nonnegative weights under two conditions, namely that the instrument moves everyone's treatment in the same direction and that the effects are unrelated to the instrument; the weights are set by how far the instrument moves each unit's treatment, and when the conditions fail, they can be negative. The monotonicity and random assignment of Section 3.2 of this chapter are exactly these two conditions, and Section 3.5 of this chapter expressed the case of a single binary instrument as the LATE. With several instruments, if they are mutually exclusive binary instruments or one multi-valued instrument (entered in the first stage as a full set of value dummies) and they satisfy joint monotonicity (between any two instrument values, everyone's treatment moves in the same direction), 2SLS estimates a weighted average of the LATEs between instrument values that are adjacent when ordered by the adoption probability $P(z)$, with nonnegative weights determined by their relative strength in the first stage (Imbens and Angrist 1994, Theorem 2; Angrist and Pischke 2009, §4.5.1). It is not enough for each instrument to satisfy A1 to A4 on its own; the weights can still be negative (Mogstad, Torgovitsky, and Walters 2021). Within this framework, the instrument that moves more people gives its compliers more weight; the weights are determined by the first stage, not chosen by the researcher.

### 4.2 The Price of IV: Precision

IV buys consistency at the cost of precision. The variance of 2SLS is the sandwich of Section 3.3 of Chapter 11, whose bread contains only the part of treatment variation that the instrument explains; with one endogenous regressor under homoskedasticity, the variances of 2SLS and OLS differ only by a factor of $R^2_{XZ}$, the share of the variation in the endogenous variable explained by the instrument. Because $R^2_{XZ} \leq 1$, the variance of IV is never smaller than that of OLS, and the weaker the instrument ($R^2_{XZ} \to 0$) the more the variance explodes. The language of LATE gives this cost an intuitive interpretation: IV uses only the variation in adoption that the instrument induces among the compliers and discards all the variation from always-takers and never-takers; with less information, larger standard errors follow naturally, which echoes Section 3.5 of this chapter. At Meridian the instrument is extremely strong, and the SE of 2SLS (0.247) is still acceptable; once the instrument weakens, the cost appears at once, and this is the theme of Section 4.4 of this chapter.

### 4.3 Overidentification and Optimal Weighting

When the number of instruments exceeds the number of endogenous variables (overidentification), multiple moment conditions are available (notation as in Section 3.2 of Chapter 11: $\mathbf{x}_i$ and $\mathbf{z}_i$ are the regressors and instruments, $\varepsilon_i$ the structural error). 2SLS is the GMM with moment condition $\mathbb{E}[\mathbf{z}_i\varepsilon_i] = 0$ (OLS uses $\mathbb{E}[\mathbf{x}_i\varepsilon_i] = 0$) and weight $(\mathbf{Z}'\mathbf{Z}/n)^{-1}$, which is efficient GMM under homoskedasticity, while under heteroskedasticity two-step GMM is more efficient (Section 3.3 of Chapter 11). The extra instruments allow an overidentification test, namely the Sargan (1958) statistic under homoskedasticity or Hansen's $J$, which does not require homoskedasticity (Section 3.4 of Chapter 11, Theorem 4): if all instruments are valid, the coefficients estimated from different subsets of instruments should agree, and the test checks whether their differences are too large to be sampling noise.

But both statistics have fallen out of favor under heterogeneous effects, for exactly the reason discussed in Section 3.5: different instruments trace different compliers and give different LATEs, and $J$ will reject because two LATEs are unequal, even when both instruments are perfectly valid. So a $J$ rejection cannot be read simply as "some instrument is invalid"; it may simply mean that "the two instruments illuminate different populations." By the same token, the Durbin-Wu-Hausman test of endogeneity (which checks whether OLS and 2SLS agree) can also reject because OLS estimates a different quantity while 2SLS estimates the LATE; a rejection shows that the limits of OLS and 2SLS differ, which does not by itself establish endogeneity. Both of these tests must be read with care.

### 4.4 Weak Instruments and the Complier Share

The mechanics of weak instruments were laid out in Section 3.5 of Chapter 11 (Theorem 5): when the first-stage signal is of the same order as sampling noise, 2SLS is no longer consistent, its sampling distribution is non-normal with its center pulled toward OLS, and the conventional $t$ test and confidence interval are distorted. In finite samples this shift is roughly the OLS bias times $1/F_{\mathrm{fs}}$, with $F_{\mathrm{fs}}$ the first-stage F statistic (Bound, Jaeger, and Baker 1995, p. 446); and if the instrument is even slightly contaminated ($\text{Cov}(Z, \varepsilon) \neq 0$), the shrinking denominator in the probability limit $\beta_1 + \text{Cov}(Z, \varepsilon)/\text{Cov}(Z, D)$ amplifies this contamination (Section 3.2 of Chapter 11). The modern diagnostics are also covered there (Sections 3.5 and 4.2 of Chapter 11), and they are far more careful than the old "F greater than 10" rule. Traditionally, for a single endogenous variable one checks whether the first-stage F exceeds 10 (the rule of thumb of Staiger and Stock 1997), a threshold that is too low for conventional $t$ inference: for the conventional $|t| > 1.96$ to correspond to a true 5% significance level, F must be far greater than 10, roughly above 100, which is why the tF procedure of Lee et al. (2022) lets the critical value vary smoothly with F. Under heteroskedasticity or clustering, this F statistic is itself invalid, and the effective F of Montiel Olea and Pflueger (2013) should be used instead, compared with its own critical values rather than with 10.

LATE adds a layer of meaning to weak instruments that is absent from Chapter 11. Section 3.4 of this chapter proved that the first stage is the complier share, so, with the sample size and everything else equal, a weaker instrument means fewer compliers: a first stage near 0 is a complier share near 0. The denominator of the Wald ratio is the share of this small group, the numerator is the ITT in which their effect is diluted over the whole sample, and both are nearly drowned in noise. Even with a perfectly clean instrument and correct inference, the answer concerns only a very small number of people.

Meridian builds a weak-instrument variant to illustrate this problem: when the push of encouragement on adoption is turned down to almost zero, the first stage is only 0.011, that is, an estimated complier share of only about 0.011. A single 2SLS estimate is 2.817, with an SE as high as 9.480. Over 1,000 replications of this weak design, the median 2SLS estimate is 3.382 (Monte Carlo standard error 0.36), above the weak design's true LATE of 2.59 (this design moves a different group of compliers), that is, biased in the direction of OLS. The mean reaches 29.133, but just-identified 2SLS has no finite mean, so 29.133 is only the average over 1,000 draws and will not converge. The coverage of the conventional 95% confidence interval for the true value is only 0.931 (Monte Carlo standard error 0.008), short of the nominal 0.95. This is when one should switch to the Anderson-Rubin test (Anderson and Rubin 1949): for each candidate value $\beta^{\circ}$ (the value under the null, in the notation of Section 3.5 of Chapter 11; $\beta_0$ is kept for the intercept), testing $H_0: \beta = \beta^{\circ}$ only requires regressing $Y - \beta^{\circ} D$ on $Z$ and checking whether the instruments are jointly significant. It never uses the first-stage denominator, so its size is correct whether the instrument is strong or weak, and inverting it gives a weak-instrument-robust confidence set. In this sample the conventional interval is $[-15.764, 21.398]$, while the Anderson-Rubin set is the two rays $(-\infty, 15.870] \cup [1{,}317.636, \infty)$ (Section 3.5 of Chapter 11 explains the shape): the latter, by being unbounded, honestly admits that "so few compliers cannot pin down $\beta$," whereas the former gives a range that looks finite but is misleading.

When the instruments are many relative to how much of the treatment they explain, the 2SLS fitted value $\hat D$ overfits the disturbance and the estimate is biased toward OLS, possibly even in a very large sample; this is many-instrument bias, and the quarter-of-birth instruments of Section 5.1 of Chapter 11 are a case in point. LIML is approximately median-unbiased (Section 4.3 of Chapter 11), at the cost of fatter tails, while JIVE (jackknife IV; Angrist, Imbens, and Krueger 1999) removes the overfitting from each unit's own observation by leaving that observation out. These estimators come up again in Section 7.

### 4.5 The Control Function Two-Step

In estimation, the control function of Section 3.7 becomes a two-step procedure: first run the first stage and store the residual $\hat v$, then put $\hat v$ into the outcome equation as an extra regressor. Because the second step uses the residual estimated in the first, using the second step's OLS standard errors directly understates the uncertainty of $\hat\beta_1$ (under the null $\rho = 0$, the robust test of $\hat\rho$ based on its $t$ statistic needs no such correction); the correct practice is to bootstrap the whole two-step procedure or to use an analytic variance that accounts for the estimation uncertainty of both steps. Its advantages over 2SLS are that it can handle nonlinear outcomes when the treatment is continuous and gives the test on $\rho$ of Section 3.7 along the way. In the linear case $\hat\beta_1$ is numerically equal to 2SLS (Section 3.4 of Chapter 11, Theorem 4 (i)); outside the linear case, the cost is an extra functional-form assumption about how $v$ enters the outcome, which 2SLS does not need.

### 4.6 Design Diagnostics

Before estimating, run three design diagnostics, all of which use only observed data. The first is a balance regression: regress $Z_i$ on the characteristics fixed before assignment and test jointly that all slopes are zero. If the instrument is random only given $X_i$ (Section 3.8), the regression must include dummies for $X_i$, so that balance is tested within cells. Balance tests only what A2 implies for observable characteristics; it says nothing about exclusion or monotonicity.

The second is to group units by characteristics fixed before assignment and plot each group's first stage and reduced form with their confidence intervals. The first-stage plot shows in which groups the compliers are concentrated. When A2 to A4 hold within the groups, each group's reduced form equals that group's first stage times that group's LATE, so a group whose first stage is close to zero while its reduced form is clearly nonzero shows that at least one of the three fails in that group: most often the encouragement bypasses adoption and acts on the outcome directly, but compliers and defiers within the group may also offset each other in number.

The third is visual IV: a scatter plot of the groups' reduced forms against their first stages. If the groups' points lie on a line through the origin, the groups have the same LATE; if the points deviate from that line by more than sampling error, either the LATE varies across groups or exclusion fails in some groups, and the plot cannot tell these two cases apart. When all groups have the same LATE, a fitted line with an intercept passes through the origin up to sampling error; when the LATE varies with the first stage, the intercept is generally nonzero even if the instrument is perfectly valid (the same issue as with the overidentification tests of Section 4.3), so a nonzero intercept cannot be read directly as a violation of exclusion. The slope of a line through the origin, fitted with weights equal to group size times $q_g(1 - q_g)$ (where $q_g$ is the encouragement share within the group), is the saturated 2SLS with groups as cells, that is, the weighted average of Theorem 1 in Section 3.8, and it generally differs from the 2SLS that ignores the groups. This reading of the plot is derived in this chapter; for further reading, see Angrist and Hull (2023).

### 4.7 Where Instruments Come From

Common instruments come from four kinds of design. Inference is done at the level where the identifying variation lies: the standard error has to reflect the randomness at the level that generates the identifying variation.

| Source | Identifying variation | Level of inference | Still to be argued |
|---|---|---|---|
| Random encouragement | units (or randomly assigned clusters) | the level of random assignment | exclusion, monotonicity |
| Judge or examiner design | random assignment of cases to examiners | the level at which assignment happens | exclusion, monotonicity |
| Shift-share (exogenous shocks) | industry shocks $g_k$ | shock level, exposure-robust standard errors | shocks unrelated to the exposure-weighted errors |
| Shift-share (exogenous shares) | units' exposure shares $s_{ik}$ | conventional robust standard errors at the unit level | parallel trends for every share |
| Recentered IV | shocks, net of the expected instrument | shock level, randomization inference with redrawn shocks | a known shock assignment process |

Random encouragement is Meridian's design; the relation between the ITT and the LATE under imperfect compliance is taken up again in Chapter 27, from the side of experimental design. Examiner and judge designs exploit the random assignment of cases to examiners who differ in stringency; the instrument is the treatment rate among the other cases the examiner handles (leave-one-out stringency), and the case itself is left out to avoid the many-instrument bias of Section 4.4. When exclusion and monotonicity hold, IV identifies a nonnegative weighted average of LATEs. The monotonicity here is pairwise monotonicity: an individual whom an examiner with a lower treatment propensity would treat would also be treated by any examiner with a higher propensity. When cases are assigned to examiners in batches and which batch a case enters is not random, standard errors are clustered by batch rather than, out of habit, by examiner (see Chyn, Frandsen and Leslie 2025, pp. 402-403; §4.1, p. 412).

A shift-share instrument is written $Z_i = \sum_k s_{ik} g_k$: $k$ indexes industries (unrelated to the $k$ of the k-class estimators in Section 7), $s_{ik}$ is unit $i$'s exposure share in industry $k$, and $g_k$ is the industry shock. One identification route relies on many exogenous shocks (this route comes from Adão, Kolesár and Morales 2019 and Borusyak, Hull and Jaravel 2022): the shares may be endogenous, and when the industry shocks are as good as randomly assigned with equal expected values and each unit's shares sum to 1, the share-weighted shocks are also as good as randomly assigned. A shift-share IV is always numerically equal to an exposure-weighted industry-level IV regression with $g_k$ as the instrument (the outcome and the treatment of industry $k$ are averages over units, weighted by $s_{ik}$, of the unit-level outcome and treatment net of the controls), and the conventional robust standard error of that regression is the exposure-robust standard error. Unit-level robust standard errors cannot be used, because units with similar shares are hit by the same set of shocks, so the instrument and the error are correlated across these units (see Borusyak, Hull and Jaravel 2022, Assumption 1, Propositions 1 and 5, pp. 188, 190, 197; Borusyak, Hull and Jaravel 2025, pp. 186-187). The other route relies on exogenous shares (this route comes from Goldsmith-Pinkham, Sorkin and Swift 2020) and requires every share to satisfy parallel trends (had the treatment not changed, the outcomes of units with a high and a low value of the share would have followed the same trend; Section 3.2 of Chapter 21); when industry employment shares serve as exposure, the shares also transmit many unseen industry shocks, and this route is hard to sustain (see Borusyak, Hull and Jaravel 2025, p. 188, and Table 2 on p. 190). A study of robots and jobs builds an instrument for the exposure of US regions from industry-level robot adoption rates in leading European countries, and reports no significant association between exposure and the changes in employment and wages from 1970 to 1990, as evidence that there were no pre-existing trends (see Acemoglu and Restrepo 2020, pp. 2200, 2222-2223).

When expected shocks differ across industries and exposure is not random, $Z_i$ can still be correlated with the error even if the shocks are random: units exposed to industries with high expected shocks expect a larger $Z_i$. The expected instrument $\mu_i^Z$ is the mean of $Z_i$ over counterfactual assignments of the shocks; the omitted variable bias is determined entirely by the correlation of $\mu_i^Z$ with the error, and the recentered instrument $\tilde Z_i = Z_i - \mu_i^Z$ removes it (see Borusyak and Hull 2023, §3.2, pp. 2164-2165). Computing $\mu_i^Z$ requires redrawing many sets of shocks from the shock assignment process, recomputing the instrument for each set, and averaging, so the assignment process must be known; inference can use randomization inference (Section 4.3 of Chapter 10) based on the same assignment process (see Borusyak and Hull 2023, Assumption 2 in §3.3, and §3.5, pp. 2166, 2169).

For methods that replace the exclusion restriction by an assumption on distributions when no credible instrument is available, see Section 3.10 of Chapter 25.

## 5 Anchoring Papers

Methods prove themselves only in real research. This section anchors the chapter in three papers: one that is a classic vehicle for LATE, one that reminds us to ask whose effect an IV coefficient measures, and one that is a representative IS study that uses randomized encouragement as an instrument. Each is laid out along the five elements of paper, method, data, results, and limitations, with a focus on how the assumptions are defended.

### 5.1 Angrist (1990)

::: {.case}
Paper: "Lifetime Earnings and the Vietnam Era Draft Lottery: Evidence from Social Security Administrative Records," American Economic Review. It is the most classic empirical vehicle for the LATE theorem, turning instrumental variables from an old trick of demand estimation into a tool for identifying treatment effects.

Method: the goal is to estimate the causal effect of military service on later earnings, but who serves is not random, and whether one enlists is tangled with family background, ability, and employment prospects, so comparing veterans with non-veterans directly is contaminated by selection. Angrist uses the Vietnam-era draft lottery as the instrument: lottery numbers are randomly assigned by birth date, and lower numbers are more likely to be drafted. The lottery number is $Z$, service is the endogenous $D$, and earnings are $Y$. The exclusion story is that the lottery number can affect earnings only by affecting whether one serves, and the number itself does not enter the wage equation; monotonicity is that a lower number only increases, never decreases, the probability of service.

Data: administrative earnings records from the Social Security Administration, matched to lottery numbers defined by birth date.

Results: the lottery number has a strong first stage on service and a measurable reduced form on earnings, and the Wald ratio shows that white veterans earned about 15% less per year than non-veterans in the early 1980s. The compliers here are those who "served only because they drew a low number and would not have served otherwise," and what is estimated is the LATE on them, not the effect on all veterans, and certainly not the effect on voluntary enlistees.

Limitations: LATE's external validity is the core limitation. The compliers the lottery pries loose need not represent all veterans, and voluntary enlistees (always-takers) and those who would never serve no matter what (never-takers) are not in this number. Exclusion also has debatable points, for instance a low number might make people stay in school longer to dodge the draft, thereby affecting earnings while bypassing service.
:::

This paper's defense strategy is the model for IV: the randomness of the instrument comes from an institution (the lottery), exclusion is argued from mechanism rather than statistical test, and the estimate's scope is honestly confined to the compliers, without overreaching to speak of everyone.

### 5.2 Angrist and Krueger (1991): Who the Compliers Are

::: {.case}
Paper: "Does Compulsory School Attendance Affect Schooling and Earnings?", Quarterly Journal of Economics. Section 5.1 of Chapter 11 has already read it as a model natural experiment and a classic weak-instrument case; here we ask a different question: whom does quarter of birth move, and whose return to schooling does IV estimate?

Method: the goal is to estimate the return to an additional year of schooling, but schooling is endogenous (ability affects both years of schooling and earnings). The authors use quarter of birth (QOB) as the instrument: compulsory schooling laws allow students to drop out once they reach a certain age, while school entry is determined by a birth-date cutoff, so children born early in the year start school older and have completed fewer grades when they reach the legal dropout age. Quarter of birth thus becomes an instrument for schooling, the rationale being that it is nearly random yet affects earnings only through years of schooling.

Data: the 1970 and 1980 US Censuses, with quarter of birth, years of schooling, and weekly earnings. The main samples are men aged 40 to 49 with positive earnings: 247,199 born 1920 to 1929 (1970 Census) and 329,509 born 1930 to 1939 (1980 Census) (pp. 995 to 1000).

Results: for men whom the compulsory schooling laws kept in school, the authors put the return to a year of schooling at about 7.5%, hardly different from OLS (p. 981). With interactions of quarter and year of birth as instruments and only year-of-birth dummies as controls, 2SLS gives 7.7% and OLS 8.0% for men born 1920 to 1929 (Table IV, p. 999), and 8.9% and 7.1% for men born 1930 to 1939 (Table V, p. 1000); neither difference is statistically significant. To improve precision, the authors add interactions of quarter and state of birth, for 180 instruments in all (30 with year and 150 with state of birth; Table VII, p. 1003). With state-of-birth dummies and controls for race, marital status, and place of residence, 2SLS for men born 1930 to 1939 is then 8.3% and OLS 6.3% (p. 1004).

Limitations: the compliers here are those who drop out as soon as the law allows, the only people the compulsory schooling law binds; people who would finish high school whatever their quarter of birth do not change their schooling with the instrument and do not enter this estimate. So the 7.5% is the return for people on the margin of dropping out, and need not apply to people considering college. Schooling is also not a binary treatment: if quarter of birth moves everyone's schooling in the same direction (monotonicity in schooling), the Wald ratio is a weighted average of the unit effects across grades, with the weights concentrated on the grades where the compulsory schooling law bites (Angrist and Imbens 1995; Angrist and Pischke 2009, §4.5.3). On the weak- and many-instrument side, Section 5.1 of Chapter 11 presents the Staiger-Stock reanalysis; Bound, Jaeger, and Baker (1995, pp. 448 to 449) also replaced quarter of birth with randomly generated values: the 2SLS estimates average 0.060 to 0.062, next to the OLS estimate of 0.063, and their standard errors look reasonable; only the first-stage F, close to 1, reveals that the instruments carry no information.
:::

In this chapter, the paper serves as a reminder: given an IV coefficient, first ask whose effect it is. Quarter of birth moves people on the margin of dropping out, the lottery of Angrist (1990) moves those who served only because they drew a low number, and Meridian's encouragement moves the hesitant middle; each of the three estimates is clean, yet they answer questions about three different groups of people.

### 5.3 Bapna and Umyarov (2015)

::: {.case}
Paper: "Do Your Online Friends Make You Pay? A Randomized Field Experiment on Peer Influence in Online Social Networks," Management Science 61(8):1902-1920. It is a representative work in the IS field of using randomized gifting as exogenous variation to identify causality, sharing a core with Meridian: relying on a randomly assigned encouragement to render the endogenous paying status exogenous.

Method: to estimate peer influence in online social networks, that is, whether a friend becoming a paying member really makes one upgrade to paying oneself, rather than mere correlation. The difficulty is that a friend's paying is highly positively correlated with one's own paying, but this could be genuine influence or just birds of a feather (homophily) and common shocks, and observational comparison cannot tell them apart. The authors ran the experiment on the music community Last.fm: they gave one month of premium membership to each of 1,000 randomly selected users (the manipulated group) and nothing to another 1,000 randomly selected users. A gift cannot be declined, and every recipient became a premium member, so the gift is an encouragement with full compliance. The users under study are the friends of the two groups: friends of the recipients form the treatment group, friends of the other 1,000 users form the control group, and anyone with friends in both groups is excluded. The outcome is whether a friend newly becomes a paying member within one month of the gifts (pp. 1908-1911).

Data: a panel of about 3.8 million Last.fm users, including the random-gift assignment, the friendship network, paying status, and social activity.

Results: the treatment group has 66 new paying members and the control group 41, a difference of 61% (pp. 1911-1912; the counts are comparable because each group consists of the friends of 1,000 users drawn at random); in the authors' summary, a friend's gift raises the odds that a user pays by more than 60% (p. 1904). The relative increase is stronger for users with fewer friends, because the absolute increase is about the same while their baseline adoption rate is lower (pp. 1913-1914). Because the gifts were assigned at random, homophily and common shocks cannot explain the difference. Observational methods do not err in one direction only: compared with the experiment, the authors' quasi-experiment on the same data tends to overestimate peer influence for users with many friends and to underestimate it for users with few (p. 1919).

Limitations: what is estimated is the effect on friends of turning a nonpaying user into a premium member, and the influence of users who chose to pay may differ (pp. 1909, 1918); exclusion requires arguing that receiving the gift does not directly affect friends' behavior through some other channel (say friends hearing about a free gift); the external validity of a single platform is the usual reservation.
:::

Taken together, the three papers make the point of the anchoring clear: Angrist shows how a lottery delivers a clean LATE and honestly limits its scope, Angrist-Krueger reminds us to ask whose return an IV coefficient measures, and Bapna and Umyarov show how random gifts on a platform separate peer influence from homophily. All three share one core idea: find variation that is as good as randomly assigned and use it to make the endogenous treatment status exogenous. Meridian applies this idea to the most direct question of all: randomly encourage adoption, then measure the effect of adoption on the adopting firm itself.

## 6 A Complete Walkthrough on the Meridian Data

Now run the earlier tools on Meridian from start to finish. The code uses R 4.6.1, and every number cited in the text comes from actual run output. In Sections 6.1 to 6.7 the Meridian sample is generated with random seed 404 and IV estimation uses the IV syntax of `fixest::feols`; Section 6.8 has its own seeds and helper functions.

### 6.1 The Data-Generating Process

The design parameters are as follows: a Heckman-Vytlacil threshold-crossing model with $n = 30{,}000$ firms. One unobserved adoption resistance $U_D \sim \text{Uniform}(0,1)$ drives adoption, baseline engagement, and the adoption gain all at once, and this is the "sharpness" that observable covariates cannot fix. The smaller $U_D$, the sharper and the quicker to adopt when pushed; the larger, the more of a stubborn hold-out.

```r
set.seed(404); n <- 30000
U_D <- runif(n)                                  # unobserved adoption resistance
W   <- -0.7 * qnorm(U_D) + sqrt(0.51) * rnorm(n) # firm size, correlated with sophistication
Y0  <- 60 + 5 * W - 12 * U_D + rnorm(n, 0, 3)     # baseline engagement
tau <- 6 - 8 * U_D + rnorm(n, 0, 1.5)             # adoption gain, declining in resistance

Z   <- rbinom(n, 1, 0.5)                          # randomized encouragement (binary instrument)
a0 <- -0.20; a1 <- 1.40
D   <- as.integer(pnorm(a0 + a1 * Z) > U_D)       # adoption: threshold crossing, monotone in Z
Y   <- Y0 + D * tau                               # observed engagement
```

A few design choices need explaining. The gain $\tau = 6 - 8 U_D$ declines with resistance, and so does the baseline $Y_0$, so adopters (low $U_D$) look good for two reasons: a high true gain and a high starting point. This is why OLS is severely biased upward. The adoption thresholds are $P(0) = \Phi(a_0) = 0.421$ and $P(1) = \Phi(a_0 + a_1) = 0.885$; the medium-to-high-resistance firms swept over by this range of thresholds are the compliers, and their gains are modest to begin with, so the ATT exceeds the ATE and the ATE exceeds the LATE, a stark ordering. Firm size $W = -0.7\,\Phi^{-1}(U_D) + \sqrt{0.51}\,\xi$ (with $\xi$ independent standard normal noise) is correlated with sharpness, so covariate adjustment can remove part of the bias but not all of it, because $W$ is only an imperfect shadow of $U_D$. The threshold is monotone in $Z$ by construction, and there are no defiers.

The true values computed from the individual gains: the ATE is 2.018, the ATT is 3.056, the LATE on the compliers is 0.784, and the MTE curve is $6.000 - 8.000\, u$. The three averages are taken over the 30,000 simulated firms, so they differ slightly from the population values that integrating $6 - 8u$ gives (2 for the ATE, 0.777 for the LATE); the target of 2.59 for the weak design in Section 6.5 is a population value. These few numbers are the target every estimator that follows is reconciled against.

### 6.2 OLS's Two Bad Answers

```r
b_ols <- coef(lm(Y ~ D))["D"]                    # naive
b_adj <- coef(lm(Y ~ D + W))["D"]                # control for firm size
```

Naive OLS gives 12.104 (SE 0.102), and controlling for firm size drops it to 5.285 (SE 0.063). The true ATT is 3.056, the selection bias is $12.104 - 3.056 = 9.048$, and the absurdly large number of Section 1 is confirmed here. Controlling for size shaves off the part of the bias size can proxy, yet it still exceeds the ATT by 2.230, and that 2.230 is the residual attached to the unobserved resistance $U_D$ that size cannot reach. This is exactly the suspense of Chapter 17: selection lands on the unobservables, and covariate adjustment cannot save it.

### 6.3 IV: First Stage, ITT, Wald, and 2SLS

```r
dd  <- data.frame(Y, D, Z)
fs  <- feols(D ~ Z, data = dd)                   # first stage
itt <- feols(Y ~ Z, data = dd)                   # reduced form / ITT
iv  <- feols(Y ~ 1 | D ~ Z, data = dd)           # just-identified 2SLS
F_iid <- fitstat(fs, "wald", vcov = "iid")$wald$stat
F_eff <- fitstat(fs, "wald", vcov = "hetero")$wald$stat
```

The first stage is 0.466 (SE 0.005), and encouragement lifts the adoption rate from 42.2% to 88.8%. The first-stage F reaches about 9,483 (effective F about 9,486; with a single instrument it is the robust F), and the instrument is strong beyond dispute; with an F this large, the Anderson-Rubin set that Section 7 asks for with a single instrument is a bounded interval that nearly coincides with the conventional one (Section 3.5 of Chapter 11 explains the shape of the set), so only the conventional standard errors are shown here. The ITT is 0.369 (SE 0.117), that is, a random push brings on average a 0.369-point lift in engagement. The Wald ratio, ITT divided by first stage, is $0.369 / 0.466 = 0.792$ (SE 0.247), and the integrated 2SLS gives 0.792 (SE 0.247), the two agreeing and both hugging the true LATE of 0.784 (off by 0.008).

Worth savoring is the drop across this string of numbers: OLS says 12.104, controlling for size says 5.285, and clean IV says 0.792. IV pulls the adoption effect out of the mire of selection, and what it pulls out is a far smaller number, because the compliers randomized encouragement pries loose are exactly the fence-sitters, who gain less than the average firm.

### 6.4 Who the Compliers Are

The first stage of 0.466 is the estimate of the complier share: about 42.2% of firms adopt on their own without encouragement (always-takers), encouragement raises the adoption rate to about 88.8%, the increase of roughly 46.6 percentage points consists of compliers, and the remaining roughly 11.2% are never-takers. To describe what the compliers look like, one can use the $\kappa$ weighting of Abadie (2003), which computes the mean of any observable characteristic in the complier subpopulation. Write $q = \Pr(Z = 1)$; the weight is $\kappa = 1 - D(1 - Z)/(1 - q) - (1 - D)Z/q$. With defiers ruled out (A4), only three types remain: always-takers always adopt, so $\kappa = 1 - (1 - Z)/(1 - q)$; never-takers never adopt, so $\kappa = 1 - Z/q$; compliers have $D = Z$, so both numerators equal $Z(1 - Z)$, which is always zero, and $\kappa = 1$. Being a coin flip, the encouragement satisfies A2 and is also jointly independent of compliance type and $W$, so the mean of $\kappa$ is zero for the first two types; hence $\mathbb{E}[\kappa W] = \Pr(\text{complier})\,\mathbb{E}[W \mid \text{complier}]$ and $\mathbb{E}[\kappa] = \Pr(\text{complier})$, and their ratio is the mean of $W$ among the compliers. The code below replaces expectations with sample means.

```r
pz <- mean(Z)
kappa <- 1 - D * (1 - Z) / (1 - pz) - (1 - D) * Z / pz
w_complier <- sum(kappa * W) / sum(kappa)        # E[W | complier]
```

The estimate is $\mathbb{E}[W \mid \text{complier}] = -0.299$ (oracle true value $-0.296$), while the mean $W$ over all firms is about 0.006. Compliers are smaller-than-average firms, which matches intuition: large firms tend to be always-takers who adopt without a push, and what randomized encouragement pries loose are the small firms that were originally hesitant. Being able to characterize the compliers' features is a practical way to ease the extrapolation anxiety of LATE: at least one can say clearly whom this local effect is local to.

![Left: randomized encouragement lifts the adoption rate from about 42.2% (Z=0) to about 88.8% (Z=1), and the lifted 0.466 is the first stage, also the estimate of the complier share. Right: cut the line of unobserved adoption resistance U_D into three segments by adoption propensity, with always-takers about 42.2%, compliers about 46.6%, and never-takers about 11.2%, and IV sees only the middle segment of compliers.](assets/fig/fig_20_compliers.svg)

### 6.5 The Weak-Instrument Variant

```r
a1_weak <- 0.028                                 # turn the push down to almost zero
D_weak  <- as.integer(pnorm(a0 + a1_weak * Z) > U_D)
Y_weak  <- Y0 + D_weak * tau
iv_weak <- feols(Y_weak ~ 1 | D_weak ~ Z, data = data.frame(Y_weak, D_weak, Z))
```

With the push weakened, the first stage is only 0.011, and the first-stage F is 3.77 (effective F 3.77), far below any reasonable threshold. A single 2SLS estimate is 2.817, with an SE as high as 9.480 and a conventional 95% interval of $[-15.764, 21.398]$; the Anderson-Rubin set is the two rays $(-\infty, 15.870] \cup [1{,}317.636, \infty)$, which, by being unbounded, honestly admits that the effect cannot be pinned down. Over 1,000 repeated samples, the 2SLS median is 3.382 (Monte Carlo standard error 0.36) and the mean is 29.133 (just-identified 2SLS has no finite mean, so this mean will not converge); the median lies above the weak design's true LATE of 2.59, biased toward OLS (about 15.9), and the coverage of the conventional interval for the true value is only 0.931 (Monte Carlo standard error 0.008). This confirms Section 4.4: under weak instruments a single estimate looks respectable, but the sampling distribution has in fact broken down, and robust inference must rely on Anderson-Rubin rather than the conventional interval.

### 6.6 MTE: One Curve, Three Weightings

To draw the entire MTE curve, one needs an instrument that can sweep the full range of adoption propensity, so we switch to a continuous instrument (think of it as a randomly assigned tier of onboarding-push strength), whose propensity sweeps from near 0 to near 1, achieving full support.

```r
Zc  <- runif(n)                                            # continuous instrument
D_c <- as.integer(pnorm(-2.40 + 4.80 * Zc) > U_D)         # propensity covers (0,1)
Y_c <- Y0 + D_c * tau
P   <- fitted(glm(D_c ~ Zc, family = binomial("probit")))  # estimated propensity
# local IV: differentiate the conditional mean of Y_c in P (slope of a quadratic)
liv <- lm(Y_c ~ P + I(P^2))                                # MTE(u) = b1 + 2 b2 u
# control function two-step: E[U_D | D, P] and W into the outcome equation, recover MTE intercept and slope
```

The MTE estimated by local IV is $5.661 - 7.098\, u$ (slope SE 1.346), correct in direction and magnitude but noisy: local IV uses only how the mean outcome moves with the propensity, and all other variation in engagement, including the part due to firm size, stays in the error (local IV is consistent; its variance is simply large at this sample size). The two-step control function starts from the selection-correction term $\mathbb{E}[U_D \mid D, P(Z)]$: because $U_D$ is uniform and the adopters are the firms with $U_D \leq P(Z)$, the term equals $P(Z)/2$ for adopters and $(1 + P(Z))/2$ for non-adopters. The outcome is then regressed on firm size $W$, $D$, the correction term, and the product of the term with $D$; with a linear MTE, the coefficient on $D$ is the intercept of the curve and the coefficient on the product is the slope. The result is a more precise curve, $6.135 - 8.184\,u$, with an implied ATE of 2.043 (bootstrap SE 0.079), close to the true value.

The most elegant step is to integrate the control-function curve under three weightings, recovering three familiar quantities: uniform weight (the full interval) gives ATE 2.043 (true value 2.018); averaging uniformly only over the complier threshold interval $[0.421, 0.885]$ gives LATE 0.792 (2SLS 0.792, true value 0.784); and using the low-resistance-weighted ATT weights gives 2.970 (the true ATT of the continuous design is 2.922, not the 3.056 of Section 6.1, because a different set of firms adopts). The same MTE, weighed differently, measures out three different numbers, and this is the literal redemption of "everything is a weighted MTE."

![The MTE curve drawn along unobserved adoption resistance U_D (true value 6-8u, the control-function estimate, and the noisy local-IV dashed line). The low-resistance sharp firms gain the most, and the stubborn firms with resistance above about 0.75 are harmed by adopting. The ATE (uniform over the full interval, 2.04), LATE (averaged over the complier threshold window [0.42,0.88], 0.79), and ATT (weighted toward the low-resistance end, 2.97) are all weighted integrals of this same curve.](assets/fig/fig_20_mte.svg)

### 6.7 The Full Reconciliation

Putting all the estimators side by side, the target of the main design is the true LATE of 0.784 (with the ATE of 2.018 and the ATT of 3.056 as references):

| Estimator | Estimate | SE | Target |
|---|---|---|---|
| Naive OLS | 12.104 | 0.102 | none (biased by 9.048) |
| OLS controlling for firm size | 5.285 | 0.063 | none (still exceeds ATT by 2.230) |
| ITT (reduced form) | 0.369 | 0.117 | a diluted version of complier LATE |
| Wald = ITT / first stage | 0.792 | 0.247 | LATE |
| 2SLS (feols IV) | 0.792 | 0.247 | LATE (true value 0.784) |
| Weak-instrument 2SLS (single) | 2.817 | 9.480 | weak-design LATE 2.59; breaks down, no valid inference |

The reconciliation of this section summarizes as follows: naive OLS is propped up by selection to 12.104, controlling for the observable firm size can only press it down to 5.285, still unable to remove the residual attached to the unobserved resistance; IV with randomized encouragement, first stage 0.466, ITT 0.369, divided gives 0.792, hugging the true complier-LATE 0.784; this number is far below the ATE and ATT, because what encouragement pries loose are fence-sitters who gain less than the average firm; switch the instrument to a continuous version that can sweep full support, and the entire MTE curve can be drawn, with ATE, ATT, and LATE all becoming its weighted integrals; and turn the instrument weak, and the whole inference machinery breaks at once, with only Anderson-Rubin still standing.

### 6.8 Running the Stratified Encouragement, the Inequality Test, the Diagnostics, and Shift-Share

This section runs Sections 3.8, 3.9, 4.6, and 4.7 on Meridian, one at a time. The blocks read saved data or saved Monte Carlo results from `.rds` files, and the helper functions are in `added_fns.R`; the stratified encouragement is a data block of its own (seed 183001), separate from the sample of Section 6.1.

```r
source("added_fns.R")                                  # tsls_unsat(), tsls_sat(), kappa_late(), cov_truth(), ...
cb <- readRDS("meridian_cov.rds"); m <- cb$dat         # stratified encouragement: seed 183001, n = 40,000
tr <- cov_truth(cb$params)                             # population values (analytic, U uniform)
round(c(q_tier = cb$params$pz, late_tier = tr$late_cells, linear_pop = tr$unsat_pop,
        above_max = tr$unsat_pop - max(tr$late_cells)), 3)
round(rbind(r = tr$decomp$r, net_level = tr$decomp$net_level, w_sat = tr$w_sat), 3)
tg <- c(linear = tr$unsat_pop, saturated = tr$late_sat_weighted, kappa = tr$late, dummies = tr$late_dummies_weighted)
est <- with(m, list(linear = tsls_unsat(y, d, z, x), saturated = tsls_sat(y, d, z, x),
                    kappa = kappa_late(y, d, z, x), dummies = tsls_dummies(y, d, z, x)))
round(rbind(target = tg, sapply(est, function(e) c(est = e$est, se = e$se))), 3)
round(sapply(names(tg), function(k) (est[[k]]$est - tg[[k]]) / est[[k]]$se), 2)   # distance in own SEs
wb <- with(m, wald_by_cell(y, d, z, x))                # tier Wald ratios: theorems 1 and 2 in the sample
c(sat_minus_weighted_wald = est$saturated$est - with(m, sum(sat2sls_weights(d, z, x) * wb$wald)),
  kappa_minus_ratio = est$kappa$est - sum(wb$n * wb$rf) / sum(wb$n * wb$fs))
mc <- readRDS("res_cov_iv.rds")$mc                     # 500 fresh samples of the same design
round(sapply(mc[c("unsat", "sat", "kappa", "dummies")],
             function(v) c(mean = v$mean, mcse = v$mcse, cover = v$cover, cover_mcse = v$cover_mcse)), 3)
```

The customer success team sets the encouragement share by size tier: $q(x)$ is 0.2, 0.8, and 0.3 in the small, medium, and large tiers (coded 1, 2, 3, with 50%, 30%, and 20% of the firms and first stages of 0.444, 0.367, and 0.230), adoption is monotone within each tier, and the three tier LATEs are 2.531, 1.164, and −0.161. The population value of 2SLS with the tier entered linearly is 4.352, which is 1.821 above even the largest tier LATE, so it is not any convex average of the three tier LATEs. Across 500 fresh samples the mean of the linear specification is 4.358 (Monte Carlo standard error 0.007), and the share of 95% intervals that cover 4.352 is 0.954 (Monte Carlo standard error 0.009): the standard error is fine, and the IV assumptions also hold in every tier; the problem is the target of the linear specification. The mechanism is level dependence: $q(x)$ is not linear in the tier, so after the linear control the instrument residual still has means of −0.108, 0.361, and −0.270 in the three tiers, which puts net weights of −0.639, 1.278, and −0.639 on the tiers' outcome levels (the share of firms in the tier times the residual mean, divided by the covariance of the residual with $D_i$, 0.0846); under the saturated specification these net weights are zero. The three convex averages each have their own target: saturated 2SLS targets 1.925 (weights 0.644, 0.265, 0.091), κ weighting targets the LATE of all compliers, 1.805, and 2SLS with only the tier dummies and $Z_i$ as the single instrument targets 1.733 (weights 0.565, 0.281, 0.154, proportional to $\Pr(X_i = x)\, q(x)\big(1 - q(x)\big)\, \text{FS}(x)$). Across the 500 samples the means of the three estimators are 1.927, 1.804, and 1.731 (Monte Carlo standard errors all 0.008), with coverage of 0.958, 0.962, and 0.962 (Monte Carlo standard errors all 0.009). In this one sample, the linear specification gives 4.186 (SE 0.150), saturated 2SLS 1.644 (SE 0.183), κ weighting 1.494 (SE 0.188), and the dummies specification 1.406 (SE 0.193). The last three are below their respective targets, at distances of −1.53 to −1.69 of their own standard errors: the three estimators use the same sample, so their being low together is the result of one and the same draw, and whether each is centered on its target is shown by the means over the 500 samples above. Saturated 2SLS and the $\omega_{\mathrm{sat}}$-weighted average of the tier Wald ratios, and the κ estimate and the ratio of Theorem 2 in Section 3.8, are equal within numerical error.

```r
p9 <- ineq_params(); set.seed(183011); s <- gen_ineq(p9)     # one Meridian sample, n = 5,000
y_bad <- s$y + p9$delta * s$z                          # the contact itself lowers engagement by 3 points
ys <- list(valid = s$y, violation = y_bad)
tst <- sapply(ys, function(yy) unlist(late_ineq_test(yy, s$d, s$z, p9$n_bins, p9$B, seed = 183501)[c("stat", "p")]))
round(tst, 3)                                          # 20 inequalities, B = 999 multiplier draws
one <- rep(1, p9$n)
round(sapply(ys, function(yy) c(wald = wald_by_cell(yy, s$d, s$z, one)$wald,
                                se = cell_se(yy, s$d, s$z, one)$wald_se)), 3)
iq <- readRDS("res_ineq.rds")                          # 200 fresh samples per design
colSums(iq$mc$p < 0.05); sum(iq$mc$p[, "valid"] < 0.10)
round(c(delta_in_sd = -p9$delta / iq$sd_y0, late_pop = iq$wald$late_pop,
        half_rate = iq$mc$viol_half_rate, half_mcse = iq$mc$viol_half_mcse), 3)
```

The test turns Theorem 3 of Section 3.9 into 20 moments: the pooled outcome is cut at its deciles into 10 bins, and each bin has one complier mass for $D_i = 1$ and one for $D_i = 0$ (the two inequalities of Theorem 3), all of which should be nonnegative; the statistic $T$ is the largest standardized violation, and the p-value is computed with a Gaussian multiplier bootstrap at the point where every inequality binds: each of $B = 999$ draws multiplies the centered contributions of each observation to the moments by one independent standard normal variable and recomputes the statistic. This statistic is a binned version of the inequalities in Kitagawa (2015), not that paper's variance-weighted KS-type test. The violation design lets the encouragement itself lower engagement by 3 points (0.359 times the standard deviation of $Y_0$), which breaks only exclusion. In this one sample, the valid design gives $T = 0.019$ and p = 1.000, and the violation design gives $T = 7.518$ and p = 0.001; the same violation pulls the Wald estimate from 0.586 (SE 0.625) to −6.040 (SE 0.749), against a population complier effect of 0.777 (the 0.784 of Section 6.1 is the complier average in that sample). Across 200 fresh samples, the violation design is rejected in all 200, and with the violation halved the rejection rate is 0.685 (Monte Carlo standard error 0.033); the valid design is rejected in 0 at the 5% level and in 1 at the 10% level. The rejection rate of 0 is below the nominal 5%, as expected: the critical values are set with every inequality binding, most inequalities have slack in the valid design, and the test is conservative by construction. Binning has one more limitation: some cells have almost no observations (for example, non-adopting firms in the two bins with the highest outcomes), and the normal approximation in these cells is unreliable.

```r
mr <- readRDS("meridian_data.rds")$dat                 # the seed-404 sample of 6.1
qb <- quantile(mr$W, seq(0, 1, 0.2), names = FALSE); qb[c(1, 6)] <- c(-Inf, Inf)
q <- cut(mr$W, qb, labels = FALSE)                     # firm-size quintiles
bal <- balance_test(mr$Z, cbind(W = mr$W, sapply(2:5, function(k) as.numeric(q == k))))
round(c(wald = bal$wald, df = bal$df, p = bal$p_joint), 3)
sp <- sqrt((var(mr$W[mr$Z == 1]) + var(mr$W[mr$Z == 0])) / 2)
sprintf("%.4f", (mean(mr$W[mr$Z == 1]) - mean(mr$W[mr$Z == 0])) / sp)   # standardised mean difference
fr <- wald_by_cell(mr$Y, mr$D, mr$Z, q)                # by quintile: the two figures
cs <- cell_se(mr$Y, mr$D, mr$Z, q)                     # their standard errors
round(rbind(t(fr[, c("fs", "rf", "wald")]), fs_se = cs$fs_se, wald_se = cs$wald_se), 3)
vis <- tsls_sat(mr$Y, mr$D, mr$Z, q)                   # slope of the visual-IV line
round(c(slope = vis$est, se = vis$se), 3)
```

The balance regression does not reject: regressing $Z_i$ on firm size $W$ and its quintile dummies gives an HC1 joint Wald statistic of 1.331 (5 degrees of freedom), p = 0.932, and the standardized mean difference of $W$ is −0.0002. Meridian has only one pre-treatment characteristic, $W$; the five regressors are the level of $W$ and its quintiles, so the joint test still concerns a single characteristic. The first stage falls from 0.664 (SE 0.010) in the second quintile to 0.162 (SE 0.007) in the largest, where most firms are always-takers that adopt without a push, consistent with Section 6.4. The slope of the visual-IV line is 0.710 (SE 0.127), equal to the saturated 2SLS with quintiles as cells; the quintile Wald ratios rise from 0.052 (SE 0.257) to 2.144 (SE 0.953), the points scatter around the line, and the complier effect rises with size. The 0.710 and the 2SLS 0.792 of Section 6.3 are two weightings of the quintile effects, not two estimates of the same quantity.

![Left: the first stage by firm-size quintile with 95% intervals; the dashed line is the pooled 0.466. Right: the reduced form by the same groups; the dashed line is the pooled ITT 0.369.](assets/fig/fig_20_fs_rf.svg)

![Visual IV: the reduced form against the first stage for the five firm-size quintiles; point size increases with the saturated-2SLS weight, and the vertical bars are 95% intervals. The slope of the line through the origin, 0.710, is the saturated 2SLS with quintiles as cells.](assets/fig/fig_20_visual_iv.svg)

```r
pss <- ss_params(); set.seed(183601)                   # replication 1 of the 500-replication run
u <- gen_ss_units(pss); e <- rnorm(pss$K, 0, pss$sd_g) # 1,000 firms, 100 industries, shock deviations
g <- ss_means(pss, "nonrandom") + e                    # industries 1 to 25: higher expected shock
z <- ss_instrument(u$S, g); x <- 2 + z + u$v; y <- 1 + pss$beta * x + u$eps
G <- matrix(rnorm(pss$K * 1000, 0, pss$sd_g), pss$K) + ss_means(pss, "nonrandom")
mu <- ss_expected(u$S, G)                              # expected instrument over 1,000 re-drawn shocks
round(rbind(plain = unlist(iv_slope(y, x, z)), recentred = unlist(iv_slope(y, x, z - mu)),
            shock_level = unlist(ss_shock_iv(y, x, u$S, g - rowMeans(G)))), 4)
ss <- readRDS("res_shiftshare.rds"); r2 <- ss$r2000    # 2,000 replications, true coefficient 0.5
k <- c("exo", "nonrandom", "recentered", "recentered_exact")
round(sapply(r2[k], function(v) c(mean = v$mean, mcse = v$mcse)), 4)
round(sapply(r2[k], function(v) 100 * v$bias_share), 1)            # bias, % of the coefficient
round(sapply(r2[c("exo", "recentered")], function(v) c(unit = v$cover$rate, unit_mcse = v$cover$mcse,
      exposure = v$cover_shock$rate, exposure_mcse = v$cover_shock$mcse)), 3)
sprintf("%.4f", c(gap_M100 = ss$rc_gap_M$mean, gap_mcse = ss$rc_gap_M$mcse)); round(ss$cor_mu_eps, 3)
```

The shift-share simulation: 1,000 client firms sell to 100 industries, $s_{ik}$ is a sales share, $g_k$ is an industry-level integration push, the instrument drives weekly hours of dashboard use, the outcome is engagement, and the true coefficient is 0.5 (0.5 points per weekly hour); firms selling to the first 25 industries are more engaged to begin with, so the shares are endogenous. When every industry has the same expected shock, every firm has the same expected instrument, and the mean of IV is 0.4960 (Monte Carlo standard error 0.0022), a bias of −0.8% of the coefficient. When the first 25 industries have larger expected shocks (4 instead of 1, with a standard deviation of 3), the shocks are still random, yet the mean is 0.7641 (0.0016), a bias of +52.8%, because the correlation between the expected instrument and the error is 0.361. Computing $\mu_i^Z$ from 1,000 sets of redrawn shocks and recentering (see Borusyak and Hull 2023, §3.3) gives a mean of 0.4922 (0.0023), a bias of −1.6%; with the exact expected instrument the mean is 0.4923 (0.0023), and when $\mu_i^Z$ uses only 100 redraws, the difference from using 1,000 is −0.0007 (Monte Carlo standard error 0.0004, 500 replications). What remains is the finite-sample bias of a just-identified IV estimator (the difference between the Monte Carlo mean and the truth), here about 1% to 2% of the coefficient. The coverage of unit-level HC1 intervals is only 0.800 (equal expected shocks) and 0.802 (recentered), with Monte Carlo standard errors of 0.009 for both; robust standard errors from the shock-level regression raise coverage to 0.943 and 0.939 (Monte Carlo standard errors both 0.005), still slightly below the nominal 95%. The shock-level standard error after recentering is this chapter's own procedure: it applies the exposure-robust standard error to the shocks net of their redrawn means, with only a constant as the industry-level control (for the original result, see Borusyak, Hull and Jaravel 2022, Proposition 5); the code also multiplies by a degrees-of-freedom factor $N_{\mathrm{ind}}/(N_{\mathrm{ind}} - 2)$ (where $N_{\mathrm{ind}}$ is the number of industries), which the paper's formula does not have. The simulation redraws from the true distribution of the shocks; in practice this step requires the assignment process to be known.

## 7 Failure Modes and Robustness

In a simulation the assumptions are built in, and in real research they can fail at any moment. This section combs through the most common ways of failing and the actionable responses.

Weak instruments are the number-one threat, and their damage has already been quantified above. Practice calls for three rules. First, report the strength of the first stage, and report it correctly: give the first-stage F of the excluded instruments (after removing the exogenous regressors), replaced by the effective F under heteroskedasticity or clustering, and stop relying on the old "F greater than 10" threshold, which is theoretically inadequate. Second, when the instrument may be weak, base the main inference on weak-instrument-robust methods such as Anderson-Rubin rather than on the conventional $t$ interval, and with a single instrument report the Anderson-Rubin set whatever the first-stage F (Section 4.2 of Chapter 11); an Anderson-Rubin confidence set, even if unbounded, is more honest than a conventional interval that looks finite but is in fact distorted. Third, do not manufacture a large set of instruments for the sake of precision, since many instruments aggravate the bias toward OLS; this is exactly the lesson of the Angrist-Krueger controversy in Section 5.1 of Chapter 11: better one strong instrument than a hundred weak ones.

Exclusion violation is the most insidious threat, because it is untestable and can only be argued. At Meridian the threat is concrete: that onboarding invitation and the tutorials themselves may raise engagement, even if the firm ends up not adopting the dashboard; the extra calls the customer success team placed themselves improve the client relationship. As long as encouragement retains such a direct channel bypassing adoption, the ITT gets mixed with effects not running through adoption, and the Wald ratio is no longer the effect of adoption. The first response is design and argument: design the encouragement to be as "pure" as possible (doing only actions directly related to adoption, carrying no other kind of care alongside), argue institutionally that no side channel exists, and if necessary find a cleaner instrument with no suspicion of a direct effect. When a small direct effect cannot be ruled out, let the direct effect vary within a chosen set, take the union of the resulting intervals, and report how large a direct effect would overturn the conclusion (Section 3.7 of Chapter 25). No statistical test can prove exclusion for you, and this point must be faced head-on in the paper, with a whole paragraph making clear by what right this instrument is excluded.

Monotonicity failure means defiers exist, and the Wald ratio loses its LATE reading. It is reasonable in many settings (one more push will not make anyone dig in and refuse out of spite), but it can also fail. The classic hazard appears when the instrument itself has a heterogeneous direction: an encouragement design that is an incentive for some clients but an annoyance for others (frequently pestered clients simply churn and refuse to adopt) manufactures defiers. Judging monotonicity rests on a substantive understanding of the instrument's mechanism, not on a statistical test. When defiers exist, the Wald ratio still has a fallback: if a subgroup of compliers can be found with the same population share and the same average effect as the defiers, the two groups cancel in the Wald ratio, and the ratio is the average effect of the remaining compliers, whose share is exactly the first stage; such a subgroup always exists if, at every value of the effect, compliers are at least as many as defiers (see de Chaisemartin 2017, Section 2.1, Theorems 2.1 and 2.2).

LATE's extrapolation limitation is the property most in need of an honest reckoning, and it is the through-line of this chapter. IV estimates the effect on the compliers, and the compliers are in turn determined by the instrument. At Meridian LATE 0.784 is far below the ATE 2.018, because what randomized encouragement pries loose are fence-sitters who gain less than the average firm; if management took this 0.784 to argue "the dashboard is useless and not worth promoting," it would be badly wrong, because the firms that should adopt most and gain most (the always-takers) are not in this number at all. Conversely, if the policy question is exactly "should we give the hesitant fence-sitters one more push," then LATE is precisely the most fitting answer. Before using LATE, ask clearly: is the population your policy targets the same batch as the compliers this instrument pries loose? Characterizing the compliers' observable features (like the Abadie $\kappa$ of Section 6.4) and seeing, within the MTE framework, which segment of the resistance spectrum LATE falls on, are both means of easing this extrapolation anxiety.

The forbidden regression, flagged earlier, is a purely technical but very common trap: using probit fitted values directly as a regressor is consistent only if the probit is correctly specified, and plugging in a nonlinear transform of them is in general inconsistent; the safe routes are linear 2SLS (the probit fitted values may serve as an instrument) or an explicit control function. Even with a linear first stage, do not run the two regressions by hand, because the second-stage standard errors will then be wrong; use an integrated IV command instead.

The choice of estimator under heteroskedasticity and many instruments is also worth mentioning. Under heteroskedasticity, 2SLS is still consistent but not optimal, and the effective F is the right yardstick for instrument strength in this case. When many-instrument bias is severe, LIML is approximately median-unbiased and has better weak-instrument properties, at the cost of fatter tails: in finite samples it does not even have a mean. The Fuller (1977) correction addresses exactly this. 2SLS and LIML both belong to the k-class: IV estimation with $\mathbf{X} - k\hat{\mathbf{V}}$ as instruments, where $\hat{\mathbf{V}}$ is the first-stage residual (the residual from regressing the regressors on all instruments and exogenous variables); with $k = 1$ the instruments are the fitted values, which is 2SLS, and LIML computes its $k$ from the data. The Fuller correction lowers LIML's $k$ by $b/(n - K)$ ($K$ is the total number of instruments and exogenous variables; usually $b = 1$; Section 4.3 of Chapter 11 writes $k$ as $\kappa$ and $K$ as $r$), and the resulting estimator has a finite mean, so its bias is defined. JIVE removes each unit's own overfitting by leaving that unit out. All of these are more robust choices than 2SLS.

Bad instruments often send warning signs. When OLS is close to zero while IV is an order of magnitude larger, and the story that the instrument acts only through the treatment does not hold together, one should first suspect the instrument rather than celebrate a large effect: the higher the ratio of 2SLS to OLS, the stronger the warning, but a high ratio is not by itself proof that the instrument is invalid (see Atanasov and Black 2021, §2.2, p. 1273). Under heterogeneous effects IV and OLS estimate different quantities to begin with (Sections 3.5 and 3.6), and when the first stage is weak even a small violation of exclusion is magnified (Section 4.4), so what a high ratio is good for is prompting the researcher to re-examine A1 to A4 one by one.

Using an exogenous shock as the instrument also requires pretreatment balance: only if the shocked and unshocked units were similar before the shock are exogeneity and the only-through-treatment condition credible. Concretely, this means assignment to the groups that is close to random, balance in the pretreatment values of covariates and outcomes, common support for the two groups, and parallel pretreatment trends (see Atanasov and Black 2021, §2.1, pp. 1272-1273). The balance regression of Section 4.6 and the pre-trend check of Section 4.7 put this requirement into practice; a shift-share design also requires balance tests on the shocks themselves (see Borusyak, Hull and Jaravel 2025, Table 2 on p. 190).

Taken together, these failure modes show that the credibility of IV rests ultimately not on the mechanics of 2SLS but on two things: whether the instrument is really both strong and clean (relevance plus independence plus exclusion), and whether you have thought clearly about who the compliers it moves are and whether this local effect is relevant to your policy question. When the instrument does not hold up, the right response is not to switch to a fancier estimator but to admit that the design cannot answer the question, or to look elsewhere for identification (for example, using a panel structure to difference out time-invariant unobserved heterogeneity, as with FE and FD in Sections 3.3 and 3.4 of Chapter 12; DiD is developed in Chapter 21). Being honest about the limits of IV means laying out these two things clearly, rather than papering over them with an impressive first-stage F.

The checklist for an IV design is in Section 5.2 of Chapter 37.

## 8 Further Reading

::: {.readings}
Required reading, in suggested reading order:

- Angrist and Pischke (2009, *Mostly Harmless Econometrics*), Chapter 4. The most readable introduction to IV and LATE; the way this chapter speaks of compliers, as-good-as-random assignment, and the exclusion restriction, and the tone of the chapter, are modeled on it.
- Imbens and Angrist (1994, *Econometrica*). The original paper on the LATE theorem, read for how the four assumptions jointly lock the Wald ratio onto the complier effect.
- Angrist, Imbens and Rubin (1996, *JASA*). Recasts IV in the language of potential outcomes, the source of the never-taker / always-taker / complier / defier classification, to be read together with the discussion of exclusion and monotonicity.
- Heckman and Vytlacil (2005, *Econometrica*). The magnum opus establishing MTE as the unifying master object, and the weighting table for ATE/ATT/LATE/OLS is right here, the full version of Section 3.6 of this chapter.

Further reading:

- Vytlacil (2002, *Econometrica*). Proves that the LATE assumptions are equivalent to the nonparametric latent-index selection model, and reading it makes clear that LATE and the latent-index selection model of Section 3.6 are two sides of one coin.
- Montiel Olea and Pflueger (2013, *JBES*). The effective F and robust weak-instrument testing, the modern practice that replaces "F greater than 10" under heteroskedasticity/clustering.
- Andrews, Stock and Sun (2019, *Annual Review of Economics*). A practical survey of weak instruments, covering the first-stage F, Anderson-Rubin, and conditional likelihood ratio in one sweep, a self-check list before writing an IV paper.
- Angrist and Krueger (1991, *QJE*) and Bound, Jaeger and Baker (1995, *JASA*). The quarter-of-birth instrument and its critique, the most classic cause célèbre of weak and many-instrument bias, and the two must be read together.
- Carneiro, Heckman and Vytlacil (2011, *AER*). The benchmark empirical work on MTE, estimating the marginal return to college education with the NLSY79, demonstrating how to draw the entire curve.
- Blandhol, Bonney, Mogstad and Torgovitsky (2026, *Review of Economic Studies*) and Słoczyński (2026, working paper). When linear IV with covariates is still a weighted average of LATEs, developing Section 3.8 further.
- Borusyak, Hull and Jaravel (2025, *JEP*). A practical checklist for shift-share instruments, developing Section 4.7 further.
:::

::: {.apa-refs}
- Abadie, A. (2003). Semiparametric instrumental variable estimation of treatment response models. *Journal of Econometrics, 113*(2), 231-263. https://doi.org/10.1016/S0304-4076(02)00201-4
- Acemoglu, D., & Restrepo, P. (2020). Robots and jobs: Evidence from US labor markets. *Journal of Political Economy, 128*(6), 2188-2244. https://doi.org/10.1086/705716
- Adão, R., Kolesár, M., & Morales, E. (2019). Shift-share designs: Theory and inference. *The Quarterly Journal of Economics, 134*(4), 1949-2010. https://doi.org/10.1093/qje/qjz025
- Anderson, T. W., & Rubin, H. (1949). Estimation of the parameters of a single equation in a complete system of stochastic equations. *The Annals of Mathematical Statistics, 20*(1), 46-63. https://doi.org/10.1214/aoms/1177730090
- Andrews, I., Stock, J. H., & Sun, L. (2019). Weak instruments in instrumental variables regression: Theory and practice. *Annual Review of Economics, 11*(1), 727-753. https://doi.org/10.1146/annurev-economics-080218-025643
- Angrist, J. D. (1990). Lifetime earnings and the Vietnam era draft lottery: Evidence from Social Security administrative records. *American Economic Review, 80*(3), 313-336.
- Angrist, J. D., & Hull, P. (2023). Instrumental variables methods reconcile intention-to-screen effects across pragmatic cancer screening trials. *Proceedings of the National Academy of Sciences, 120*(51), Article e2311556120. https://doi.org/10.1073/pnas.2311556120
- Angrist, J. D., & Imbens, G. W. (1995). Two-stage least squares estimation of average causal effects in models with variable treatment intensity. *Journal of the American Statistical Association, 90*(430), 431-442. https://doi.org/10.1080/01621459.1995.10476535
- Angrist, J. D., Imbens, G. W., & Krueger, A. B. (1999). Jackknife instrumental variables estimation. *Journal of Applied Econometrics, 14*(1), 57-67. <https://doi.org/10.1002/(SICI)1099-1255(199901/02)14:1%3C57::AID-JAE501%3E3.0.CO;2-G>
- Angrist, J. D., Imbens, G. W., & Rubin, D. B. (1996). Identification of causal effects using instrumental variables. *Journal of the American Statistical Association, 91*(434), 444-455. https://doi.org/10.1080/01621459.1996.10476902
- Angrist, J. D., & Krueger, A. B. (1991). Does compulsory school attendance affect schooling and earnings? *The Quarterly Journal of Economics, 106*(4), 979-1014. https://doi.org/10.2307/2937954
- Angrist, J. D., & Pischke, J.-S. (2009). *Mostly harmless econometrics: An empiricist's companion*. Princeton University Press. https://doi.org/10.1515/9781400829828
- Atanasov, V., & Black, B. (2021). The trouble with instruments: The need for pretreatment balance in shock-based instrumental variable designs. *Management Science, 67*(2), 1270-1302. https://doi.org/10.1287/mnsc.2019.3510
- Bapna, R., & Umyarov, A. (2015). Do your online friends make you pay? A randomized field experiment on peer influence in online social networks. *Management Science, 61*(8), 1902-1920. https://doi.org/10.1287/mnsc.2014.2081
- Björklund, A., & Moffitt, R. (1987). The estimation of wage gains and welfare gains in self-selection models. *The Review of Economics and Statistics, 69*(1), 42-49. https://doi.org/10.2307/1937899
- Blandhol, C., Bonney, J., Mogstad, M., & Torgovitsky, A. (2026). When is TSLS actually LATE? *The Review of Economic Studies*. Advance online publication. https://doi.org/10.1093/restud/rdag029
- Borusyak, K., & Hull, P. (2023). Nonrandom exposure to exogenous shocks. *Econometrica, 91*(6), 2155-2185. https://doi.org/10.3982/ECTA19367
- Borusyak, K., Hull, P., & Jaravel, X. (2022). Quasi-experimental shift-share research designs. *The Review of Economic Studies, 89*(1), 181-213. https://doi.org/10.1093/restud/rdab030
- Borusyak, K., Hull, P., & Jaravel, X. (2025). A practical guide to shift-share instruments. *Journal of Economic Perspectives, 39*(1), 181-204. https://doi.org/10.1257/jep.20231370
- Bound, J., Jaeger, D. A., & Baker, R. M. (1995). Problems with instrumental variables estimation when the correlation between the instruments and the endogenous explanatory variable is weak. *Journal of the American Statistical Association, 90*(430), 443-450. https://doi.org/10.1080/01621459.1995.10476536
- Carneiro, P., Heckman, J. J., & Vytlacil, E. J. (2011). Estimating marginal returns to education. *American Economic Review, 101*(6), 2754-2781. https://doi.org/10.1257/aer.101.6.2754
- de Chaisemartin, C. (2017). Tolerating defiance? Local average treatment effects without monotonicity. *Quantitative Economics, 8*(2), 367-396. https://doi.org/10.3982/QE601
- Chyn, E., Frandsen, B., & Leslie, E. (2025). Examiner and judge designs in economics: A practitioner's guide. *Journal of Economic Literature, 63*(2), 401-439. https://doi.org/10.1257/jel.20241719
- Frangakis, C. E., & Rubin, D. B. (2002). Principal stratification in causal inference. *Biometrics, 58*(1), 21-29. https://doi.org/10.1111/j.0006-341X.2002.00021.x
- Frölich, M. (2007). Nonparametric IV estimation of local average treatment effects with covariates. *Journal of Econometrics, 139*(1), 35-75. https://doi.org/10.1016/j.jeconom.2006.06.004
- Fuller, W. A. (1977). Some properties of a modification of the limited information estimator. *Econometrica, 45*(4), 939-953. https://doi.org/10.2307/1912683
- Goldsmith-Pinkham, P., Sorkin, I., & Swift, H. (2020). Bartik instruments: What, when, why, and how. *American Economic Review, 110*(8), 2586-2624. https://doi.org/10.1257/aer.20181047
- Hausman, J. A. (1978). Specification tests in econometrics. *Econometrica, 46*(6), 1251-1271. https://doi.org/10.2307/1913827
- Heckman, J. J. (1997). Instrumental variables: A study of implicit behavioral assumptions used in making program evaluations. *The Journal of Human Resources, 32*(3), 441-462. https://doi.org/10.2307/146178
- Heckman, J. J., & Vytlacil, E. (1999). Local instrumental variables and latent variable models for identifying and bounding treatment effects. *Proceedings of the National Academy of Sciences, 96*(8), 4730-4734. https://doi.org/10.1073/pnas.96.8.4730
- Heckman, J. J., & Vytlacil, E. (2005). Structural equations, treatment effects, and econometric policy evaluation. *Econometrica, 73*(3), 669-738. https://doi.org/10.1111/j.1468-0262.2005.00594.x
- Huber, M., & Mellace, G. (2015). Testing instrument validity for LATE identification based on inequality moment constraints. *The Review of Economics and Statistics, 97*(2), 398-411. https://doi.org/10.1162/REST_a_00450
- Imbens, G. W., & Angrist, J. D. (1994). Identification and estimation of local average treatment effects. *Econometrica, 62*(2), 467-475. https://doi.org/10.2307/2951620
- Kitagawa, T. (2015). A test for instrument validity. *Econometrica, 83*(5), 2043-2063. https://doi.org/10.3982/ECTA11974
- Lee, D. S., McCrary, J., Moreira, M. J., & Porter, J. (2022). Valid t-ratio inference for IV. *American Economic Review, 112*(10), 3260-3290. https://doi.org/10.1257/aer.20211063
- Mogstad, M., Torgovitsky, A., & Walters, C. R. (2021). The causal interpretation of two-stage least squares with multiple instrumental variables. *American Economic Review, 111*(11), 3663-3698. https://doi.org/10.1257/aer.20190221
- Montiel Olea, J. L., & Pflueger, C. (2013). A robust test for weak instruments. *Journal of Business & Economic Statistics, 31*(3), 358-369. https://doi.org/10.1080/00401706.2013.806694
- Mourifié, I., & Wan, Y. (2017). Testing local average treatment effect assumptions. *The Review of Economics and Statistics, 99*(2), 305-313. https://doi.org/10.1162/REST_a_00622
- Sargan, J. D. (1958). The estimation of economic relationships using instrumental variables. *Econometrica, 26*(3), 393-415. https://doi.org/10.2307/1907619
- Słoczyński, T. (2026). *When should we (not) interpret linear IV estimands as LATE?* (arXiv:2011.06695v8). arXiv. https://doi.org/10.48550/arXiv.2011.06695
- Staiger, D., & Stock, J. H. (1997). Instrumental variables regression with weak instruments. *Econometrica, 65*(3), 557-586. https://doi.org/10.2307/2171753
- Vytlacil, E. (2002). Independence, monotonicity, and latent index models: An equivalence result. *Econometrica, 70*(1), 331-341. https://doi.org/10.1111/1468-0262.00277
- Wald, A. (1940). The fitting of straight lines if both variables are subject to error. *The Annals of Mathematical Statistics, 11*(3), 284-300. https://doi.org/10.1214/aoms/1177731868
- Working, E. J. (1927). What do statistical "demand curves" show? *The Quarterly Journal of Economics, 41*(2), 212-235. https://doi.org/10.2307/1883501
:::
