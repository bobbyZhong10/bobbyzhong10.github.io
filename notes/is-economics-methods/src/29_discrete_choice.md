---
title: "Discrete Choice: From RUM to Mixed Logit"
subtitle: "Random Utility, IIA, and the Road to Random Coefficients"
seriesline: "Foundations of Information Systems Economics · Chapter 29"
series: "Foundations of Information Systems Economics: Empirical Methods for Information Systems Economics"
sidebartitle: "Foundations of Information Systems Economics"
sidebarsub: "Empirical Methods for Information Systems Economics"
chapterlabel: "Chapter 29 · Discrete Choice: From RUM to Mixed Logit"
---

## Introduction

If a food delivery platform raises the delivery fee on restaurant A by one dollar, where do the lost orders go? Perhaps they move to restaurant B down the same street with a similar menu, perhaps they switch to a different cuisine, perhaps the customer simply orders nothing at all. If the researcher only reports "how much did orders fall," the platform still does not know who A's true competitors are. And if the model treats every alternative as equally close, it may even deliver a very precise answer that happens to be very wrong. The difficulty in discrete choice research has never been merely to explain "which one the user picked," but to recover, from choice after choice, the substitution relationships among the alternatives.

Random utility maximization (RUM) offers a clean language for this. The utility of every option has a part that the researcher can see and a part that the researcher cannot, and the consumer picks the option with the highest total utility. Assign a probability distribution to the unobservable part, and individual optimization turns into an estimable choice probability. This step looks like nothing more than adding a random term, but it is in fact the most crucial link between consumer theory and data. Problems follow immediately: the level and scale of utility need to be normalized, price is often correlated with unobserved quality, and the distributional assumption on the error term directly dictates who substitutes for whom.

This chapter starts from the most computationally convenient model, the logit. Its closed form is a pleasure to work with, but the restriction called independence of irrelevant alternatives (IIA, Section 3.3) may force a similar restaurant and a completely different outside option (ordering nothing) to absorb the lost demand in the same proportion. Nested logit uses within-group correlation to admit that "close neighbors are more alike," and mixed logit lets consumers have different tastes. Price endogeneity is handled separately by instrumental variables or a control function. The Selva delivery-platform case that runs through the whole chapter is deliberately built so the truth is known, so that each model must not only fit the data but also account for exactly how far off it got the elasticities and the diversion ratios (the shares of the lost orders that go to each other option). Choices that the market has never offered can be designed by the researcher: Section 3.6 covers choice experiments and conjoint analysis, Section 4.6 covers their estimation, and Section 6.7 runs one on a new block of data.

What we really need to deliver, then, is not just a likelihood function that converges, but a substitution logic we can articulate: which normalizations the parameters depend on, whether IIA is credible here, and toward whom a price change pushes consumers. The differences among logit, nested logit, and mixed logit only reveal their economic content once you look at elasticities and diversion ratios. The next chapter will move the lens from individual choice to market shares: once "who bought whom" disappears, the Berry inversion takes over the job that the individual likelihood used to do.

## 1 A number that does not add up

::: {.case}
Selva is a fictional food delivery platform. We build this case on simulated data. The advantage is that the DGP is fully known, so every number an estimator returns can be reconciled against the truth, a teaching condition that real data can never provide. The setup is as follows. The platform operates in 300 city-week markets, and in each market users can choose among four restaurant brands, labeled A, B, C, D, plus an outside option of "not ordering." The four brands belong to two cuisine nests: A and B are Western comfort food (comfort), and C and D are Asian cuisine (asian). The data are at the order level: 1,200 users each place 8 orders within the window, for 9,600 choices in total, and each time a user picks exactly one of the five options available in that market at that moment. Each order falls in a market drawn at random, so the prices and ratings a user faces vary from order to order. The first thing the platform wants to know is basic: how sensitive are users to price, and if a brand raises its price by one dollar, how many orders does it lose, and to whom?
:::

Start with the most direct approach. Treat each choice as the dependent variable and run a standard conditional logit (a logit whose regressors are the characteristics of the options, Section 3.1) with brand fixed effects, star ratings, and price in utility. Estimate the price coefficient by maximum likelihood, and then convert it into a demand elasticity. Brand A's own-price elasticity comes out to $-1.78$: a one-dollar price increase (6.17% of A's mean price) cuts A's order volume by 11.0%. The elasticity is less than 2 in absolute value, so demand does not look especially sensitive. Written into a brief for the operations team, the conclusion would read: "users are not that price-conscious, and A still has room to raise prices."

The problem is that we know the truth. These data were generated from a world with a distinctly higher price elasticity, and A's true own-price elasticity is $-2.78$. The naive logit understates the price sensitivity of demand by more than a third, and a recommendation to raise prices based on it could point in entirely the wrong direction. The regression itself is not miswritten, maximum likelihood converges cleanly, and the standard errors are small. So where exactly does the $-1.78$ go wrong?

The answer comes in two layers, and this chapter peels them off one at a time. The first layer is endogeneity: expensive brands are often also better along dimensions the researcher cannot see (faster preparation, more consistent flavor, a more prominent recommendation slot), and this unseen quality both raises price and attracts orders on its own, so the price coefficient is diluted by the illusion that "good things are naturally expensive and still sell well," and the elasticity is pulled toward zero. Section 3 will spell out where this bias comes from, and Section 4 uses a control function to push the price coefficient back from $0.141$ to $0.245$, with the elasticity moving accordingly from $-1.78$ to around $-3.00$. The second layer is more subtle, and is more the theme of this chapter: even with the endogeneity of price removed, the logit still wrongly assumes that after A raises its price the lost orders are distributed in proportion to the other options' shares, whereas the truth is that A's same-nest Western sibling B picks up more of them than any other option and more than its share implies. Fixing this layer takes nested logit and mixed logit. By the time Section 6 has run all four estimators on Selva, A's own-price elasticity lands at $-2.8$, and the within-nest substitution is recovered as well.

## 2 The economic model and the estimand

Before touching estimation, pin down two things: what target quantity we want to estimate, and in what model language we write it down. The target quantity in discrete choice is very different from that in linear regression, and it is worth stating clearly first.

Demand estimation has two core deliverables, one being the own-price elasticity, and the other the substitution pattern, the latter often characterized by the diversion ratio. The own-price elasticity says how much a brand's own sales fall when it raises its price; the diversion ratio says where that lost fraction of orders goes, with $D_{A\to B}$ denoting the share of A's lost orders that B picks up. Together, these two answer the questions that operations and regulators actually care about: how much pricing power a brand has, whether a merger of two brands would markedly raise prices because they are close neighbors, and where delisting an option would push demand. Section 6 will show that both the own-price elasticity and the diversion ratio that the naive logit hands back are wrong, and that the direction of the error is set by the model specification, not by sampling noise. The estimand of this chapter is therefore not any single coefficient, but this whole set of elasticities and diversion ratios, all of which are functions of the utility parameters: estimate the parameters and substitute them into the corresponding formulas (closed-form for logit and nested logit, simulated integrals for mixed logit).

To write these quantities down we need the notation of random utility. Index the decision maker by $i$, let the choice set for one decision be $\{0,1,\dots,J\}$, where $0$ is the outside option (not ordering) and $1$ through $J$ are the $J$ inside products. Decision maker $i$ gets utility from option $j$ equal to

$$U_{ij} = V_{ij} + \varepsilon_{ij}$$

$V_{ij}$ is the observable part (also called the representative utility), a function of product characteristics and parameters; $\varepsilon_{ij}$ is the part the researcher cannot observe, which is given a probability distribution when it enters the model. The decision maker picks the option with the highest utility, so the probability of choosing $j$ is

$$s_{ij} = \Pr\big(U_{ij} > U_{ik}\ \ \forall k \neq j\big) = \Pr\big(\varepsilon_{ik} - \varepsilon_{ij} < V_{ij} - V_{ik}\ \ \forall k \neq j\big)$$

This expression stitches economics (pick the highest utility) to statistics (a probability over $\varepsilon$). The choice probability is a $J$-dimensional integral over the joint distribution of $\varepsilon$, and exactly what it looks like depends entirely on what distribution you assign to $\varepsilon$. Set it to multivariate normal and you get multinomial probit; set it to independent and identically distributed Type-I extreme value and you get the star of this chapter, the logit, whose integral has a closed form. Choosing a continuous, full-support distribution has two further advantages: the choice probability is smooth and differentiable in $V$ everywhere, and it always lands in the open interval $(0,1)$, so any observed choice pattern can be rationalized by the model.

The representative utility is usually set to be linear. In the Selva setup,

$$V_{ij} = \delta_j + \beta_r\, \mathrm{rating}_{j} - \alpha\, \mathrm{price}_{j} + \xi_{j}$$

$\delta_j$ is the brand fixed effect (the outside option is normalized to $\delta_0 = 0$), $\mathrm{rating}_j$ is the star rating, $\mathrm{price}_j$ is the price, $\alpha > 0$ is the disutility of price, and $\xi_j$ is a product quality that the researcher cannot observe but that both the decision maker and the platform know full well (rating, price, and $\xi_j$ all vary by market; the market subscript is suppressed here). Although the researcher does not observe $\xi_j$, $\xi_j$ is placed in $V_{ij}$ because all orders in a market face the same $\xi_j$; $\varepsilon_{ij}$ keeps only what differs from one choice to the next. $\xi_j$ is the source of the endogeneity problem that runs through the whole chapter: it enters utility and is also correlated with price. Section 3 treats it in detail. For now, just remember that the $\xi_j$ in $V_{ij}$ is precisely what the naive logit omits, and hence what biases its price coefficient.

::: {.intuition}
Think of $\varepsilon_{ij}$ as the decision maker's mood of the moment and every chance factor the researcher cannot measure: today they especially want something spicy, last time one place let them down, a friend just recommended some brand. The researcher sees none of this and can only treat it as a random variable. The cleverness of RUM is that it does not pretend to observe these moods; it admits it cannot, packs them into a distribution, and then asks "under this distribution, what is the probability of choosing each option." A deterministic model of individual optimization thereby becomes, in the researcher's eyes, a probability model, and probability is exactly the share we can count in the data. That is how theory and data get connected.
:::

To summarize: the estimand in discrete choice is the whole substitution structure of own-price elasticity and diversion ratio, the language that carries it is random utility, the presence of the outside option lets the "order or not" margin into the model too, and that unobservable $\xi_j$ in utility is the seed of endogeneity. This section has not yet touched what distribution to give $\varepsilon$, which is the first step in the next section's building up of the logit.

## 3 Identification

Identification comes logically before estimation. This section asks: given the RUM framework, which utility parameters and which substitution patterns can the choice shares in the data actually pin down, and which features are in principle not identified, so that normalization conventions or extra assumptions must supply them?

### 3.1 From random utility to logit: how the Gumbel distribution gives a closed form

Sections 2.1 and 3.9 of Chapter 14 presented the latent-variable model and the MNL probability (Theorem 11), and the MNL there is a reduced form. This section arrives at the same formula from random utility. If the unobservable utility $\varepsilon$ follows some distribution, the choice probability of Section 2 of this chapter is in general a high-dimensional integral that can only be simulated numerically. The whole magic of the logit lies in picking the right distribution, one that collapses the integral into a single line of algebra.

That distribution is the Type-I extreme value, also called the Gumbel distribution. Its cumulative distribution function and density are

$$F(\varepsilon) = \exp\big(-e^{-\varepsilon}\big), \qquad f(\varepsilon) = e^{-\varepsilon}\exp\big(-e^{-\varepsilon}\big)$$

The standard Gumbel has mean equal to the Euler-Mascheroni constant $\gamma \approx 0.577$ and variance $\pi^2/6$. It looks like a right-skewed bell, and the reason it is called an extreme value distribution is that it is the limiting distribution of the maximum of a large class of distributions, which makes it natural for characterizing "the most prominent among several unseen factors."

Now do that collapsing integral. Assume $\varepsilon_{i0},\dots,\varepsilon_{iJ}$ are independent and identically distributed standard Gumbel. Given $\varepsilon_{ij}$, choosing $j$ requires $\varepsilon_{ik} < \varepsilon_{ij} + V_{ij} - V_{ik}$ for all $k \neq j$, and by independence the conditional probability is the product of the individual CDFs,

$$\Pr(j \mid \varepsilon_{ij}) = \prod_{k \neq j} \exp\!\Big(-e^{-(\varepsilon_{ij} + V_{ij} - V_{ik})}\Big)$$

Then integrate over $\varepsilon_{ij}$ against its density. Folding the $k = j$ term into the product too (it equals $\exp(-e^{-\varepsilon_{ij}})$, which just completes a piece of the density), rearrange into

$$s_{ij} = \int_{-\infty}^{\infty} e^{-\varepsilon_{ij}} \exp\!\Big(-e^{-\varepsilon_{ij}} \underbrace{\textstyle\sum_{k} e^{-(V_{ij}-V_{ik})}}_{\equiv\, A}\Big)\, d\varepsilon_{ij}$$

Make the substitution $t = e^{-\varepsilon_{ij}}$, so $dt = -e^{-\varepsilon_{ij}}d\varepsilon_{ij}$, and the integral becomes $\int_0^\infty e^{-At}\,dt = 1/A$. And since $A = \sum_k e^{-(V_{ij}-V_{ik})} = e^{-V_{ij}}\sum_k e^{V_{ik}}$, substituting back gives

$$s_{ij} = \frac{e^{V_{ij}}}{\sum_{k} e^{V_{ik}}}$$

This is the logit choice probability, in multinomial logistic form. With the outside-option normalization $V_{i0} = 0$, that term in the denominator is just $e^0 = 1$, so

$$s_{ij} = \frac{e^{V_{ij}}}{1 + \sum_{k=1}^{J} e^{V_{ik}}}$$

Formally, this is the $P_m(x)$ of Section 3.9 of Chapter 14 with Free as the base; here the outside option is the base category. The difference is that here the regressors are option characteristics and the coefficients are utility parameters, which makes it the conditional logit. The probability of choosing an option depends only on utility differences. The Gumbel assumption buys exactly this closed form, and the price it charges is the IIA that the next several subsections must pay back.

::: {.intuition}
The quantity $\log\big(\sum_k e^{V_{ik}}\big)$ is called the inclusive value or log-sum, and it is in fact the expected maximum utility $\mathbb{E}[\max_k U_{ik}]$ available to the decision maker (up to a constant $\gamma$). It is a smooth approximation to the max: $\max(10, 20) = 20$, while $\log(e^{10}+e^{20}) \approx 20.00005$, almost identical, but differentiable everywhere. When we get to nested logit, this log-sum will reappear as "the attractiveness of a nest"; in the welfare calculation of Section 4.4 of Chapter 31, the change in the log-sum divided by the price coefficient is the change in consumer surplus. Remember that in the logit world, "the total value of a set of options" is the log-sum-exp of their utilities.
:::

### 3.2 Only differences and scale are identified: two normalizations

RUM has two natural indeterminacies that cannot be pinned down without conventions, and they must be stated up front or the coefficients later will be uninterpretable.

The first is location (level). Choice depends only on the relative heights of utilities, so adding the same constant $a$ to the utilities of all options leaves the ranking untouched and the choice probabilities unchanged. Algebraically, replace each $V_{ij}$ with $V_{ij} + a$, and numerator and denominator both multiply by $e^a$ and cancel. The consequence is that the absolute level of utility is not identified, only differences are. The convention in practice is to set the outside option's utility to zero and read every other option's $\delta_j$ relative to it. By the same logic, anything that varies with the decision maker but not the option (for instance income $Y_i$ entering utility on its own) appears in the same amount across all options and cancels in the difference, and is uniformly not identified, unless it interacts with an option characteristic (for instance $\mathrm{price}_j / Y_i$) or has a separate coefficient for each option, as the firm characteristics do in the MNL of Section 3.9 of Chapter 14. Both specifications bring cross-option variation, and the second identifies only the coefficients relative to the base option.

The second is scale. Multiply all utilities by the same positive number $\kappa$, and the ranking still does not change, but $\mathrm{Var}(\kappa\varepsilon) = \kappa^2\mathrm{Var}(\varepsilon)$ does. The scale of utility and the variance of $\varepsilon$ are therefore tied together: pinning down either one pins down the other. The logit convention fixes the variance of $\varepsilon$ at $\pi^2/6$ (the variance of the standard Gumbel; the difference of two independent Gumbels is logistic with variance $\pi^2/3$, which is the scale of the binary logit in Section 2.1 of Chapter 14). Every coefficient is therefore scaled inversely by the standard deviation of $\varepsilon$, and comparing coefficients across data sets also compares scales. What a structural model can compare is the ratio of coefficients, for instance $\beta_r / \alpha$, which is the marginal rate of substitution between rating and price; the scale cancels between numerator and denominator.

::: {.warning}
Interpreting the coefficients of a logit or any discrete choice model as "the absolute marginal utility" is wrong; they only have relative meaning. Comparing coefficient magnitudes across models or across samples, when the two error scales differ, may produce differences that are purely differences in scale. To compare, compare identified ratios (such as willingness-to-pay $= \beta_x/\alpha$) or elasticities, which are immune to the scale normalization.
:::

These two normalizations are not technical fastidiousness: they decide which quantities can be interpreted. The normalizations do not resolve the price-elasticity puzzle from Section 1. The willingness-to-pay for a rating is $\beta_r / \alpha$, a dollar-denominated ratio; as long as the price coefficient $\alpha$ is biased by endogeneity, this ratio is wrong along with it, and the scale normalization by itself cannot save it, which takes the control function of Section 4.

### 3.3 IIA: the logit's strongest restriction

The logit's closed form is beautiful, but it quietly takes on a very strong behavioral restriction, and understanding it is the key to understanding the whole back half of the chapter. Take any two options $j$ and $k$; the ratio of their choice probabilities is

$$\frac{s_{ij}}{s_{ik}} = \frac{e^{V_{ij}}}{e^{V_{ik}}} = e^{V_{ij} - V_{ik}}$$

This ratio depends only on the utilities of $j$ and $k$ themselves, and has nothing whatever to do with what some third option $\ell$ is, whether it exists, or how good it is. This is the independence of irrelevant alternatives, IIA. It sounds like a harmless technicality, but it is actually a strong behavioral assertion.

The classic counterexample is the red bus and blue bus (Section 7 of Chapter 14). Imagine a commute with only two options, driving and taking a red bus, each with half the share, so the ratio is 1. Now a blue bus is introduced, identical to the red bus except for color. IIA forces the ratio of "car to either bus" to remain 1, so the model predicts that each of the three options takes a third, with driving's share dropping from 1/2 to 1/3. But common sense tells us that the red and blue buses are nearly the same thing to a commuter, that the blue bus should mostly steal riders from the red bus, that driving's share should stay near 1/2, and that the two buses should each take about 1/4. The logit goes wrong precisely because it treats the two buses, like "driving," as new options independent of each other, and fails to recognize that the red and blue buses are close neighbors. The root cause is that the logit assumes the $\varepsilon$ are mutually independent, which rules out "my preference for the red bus and my preference for the blue bus are highly positively correlated."

Translate IIA into elasticities and the problem is clearer. The logit's own-price and cross-price elasticities have closed forms:

$$\mathcal{E}_{jj} = \frac{\partial s_{ij}}{\partial p_j}\frac{p_j}{s_{ij}} = -\alpha\, p_j\,(1 - s_{ij}), \qquad \mathcal{E}_{jk} = \frac{\partial s_{ij}}{\partial p_k}\frac{p_k}{s_{ij}} = \alpha\, p_k\, s_{ik}$$

Focus on the cross elasticity $\mathcal{E}_{jk}$: it depends only on the price and share of the option $k$ whose price rises, and has nothing at all to do with which option $j$ is affected. In other words, after $k$ raises its price, the shares of all other products are pushed up by the same proportion, regardless of how similar they are to $k$. This is called proportional substitution. In terms of the diversion ratio,

$$D_{j \to k} = \frac{s_{ik}}{1 - s_{ij}}$$

$j$'s lost demand is distributed entirely in proportion to the shares of the remaining options, and there is simply no place in the model for "who is closer to whom." This is exactly the deeper error from Section 1: when Selva's A raises its price, the truth is that B, which is also Western, takes more than its proportional part, but the logit merely apportions the lost orders by share across B, C, D, and the outside option, siphoning away the part that should have gone to B. The numbers in Section 6 will nail this down.

IIA does have one historically useful corollary: under IIA, the $\beta$ estimated from the choices that fall in a subset of the options is consistent when the subset does not depend on the realized utilities (Theorem 11 (iv) of Chapter 14 is the case of dropping one category), and researchers once used this to subsample options and save computation when the options were very numerous. The set of products that a consumer has inspected does depend on the realized utilities, and a logit on the inspected set is biased (Section 3.4 of Chapter 35). But for modern demand estimation, IIA is a restriction that must be relaxed, because the substitution pattern is exactly the product we need to deliver.

### 3.4 Price endogeneity: another threat to identification

IIA is an ailment of the substitution structure, while price endogeneity is an ailment of the level parameters; the two are independent and must be treated separately. Return to that $\xi_j$ in utility. It is a product quality the researcher cannot observe but the platform and users know clearly: more reliable preparation, better packaging, a more prominent recommendation slot. The platform sees $\xi_j$ when it prices, good things are naturally priced higher, so $\mathrm{Cov}(\mathrm{price}_j, \xi_j) > 0$. The naive logit stuffs $\xi_j$ into the error, and since price is positively correlated with this error, the standard endogeneity bias arrives.

The direction of the bias can be worked out. High-$\xi$ products are both expensive and popular, and if you do not control for $\xi$, the model sees that "the expensive ones actually sell well" and pushes the disutility of price toward zero, so $\alpha$ is underestimated and demand looks less sensitive than it truly is. This is exactly where the $-1.78$ of Section 1 comes from: the true $\alpha = 0.30$, but the naive estimate is only $0.141$, less than half. Note that this bias is unrelated to sample size, and no amount of extra data will remove it; it is a problem at the level of identification. Note too that it is present just as much in individual choice data, and is not caused by "data that are not fine enough"; even if we observed every choice of every person, as long as price is correlated with $\xi$, $\alpha$ is biased.

Curing it requires an instrument: a variable that can move price but does not enter utility directly. In Selva this variable is each brand's local input cost in each market (courier hourly wages, food cost, and the like), which pushes up price but does not affect the user's preference for a given order, satisfying the exclusion restriction. With an instrument in hand, there are two routes to correcting $\alpha$. One is the control function, which is especially convenient with individual data and is detailed in Section 4. The other is to invert shares into the mean utility of each product (the whole of $V_{ij}$ in Section 2, price and $\xi_j$ included) and then run IV-GMM; this is the main approach for market-level data and is taken up in Chapter 30. Here we only set up the identification logic: the root of price endogeneity is that $\xi$ enters both utility and pricing, and the cure is to find exogenous variation that enters pricing only, not utility.

### 3.5 Relaxing IIA: what nested logit and random coefficients change

The root of IIA is that the $\varepsilon$ are independent, so relaxing it means allowing the $\varepsilon$ to be correlated, or equivalently, letting each person have their own tastes. What each of these two roads identifies is worth spelling out first.

Nested logit takes the road of "building a structure for the correlation." Sort the options into several nests, which in Selva are the Western nest $\{A, B\}$, the Asian nest $\{C, D\}$, and the outside option as a nest of its own. The unobservable utilities of same-nest products are allowed to be positively correlated, while across nests they remain independent. This is achieved through a generalized extreme value (GEV) joint distribution, and the choice probability it gives is

$$s_{ij} = \frac{e^{V_{ij}/\lambda_g}\Big(\sum_{k \in g} e^{V_{ik}/\lambda_g}\Big)^{\lambda_g - 1}}{\sum_{h}\Big(\sum_{k \in h} e^{V_{ik}/\lambda_h}\Big)^{\lambda_h}}$$

![The nest structure of the nested logit: one order is first allocated among the outside option and the two cuisine nests, and then among the products within a nest; the unobservable utilities of same-nest products are allowed to be positively correlated. The smaller the nest parameter $\lambda$, the stronger the within-nest correlation, and the value marked in the figure is the $\lambda = 0.875$ estimated on Selva in Section 4.3.](assets/fig/fig_29_nest.svg)

Here $g$ is the nest that $j$ belongs to (this chapter uses $g$ and $h$ for nests, unrelated to the book-wide convention of writing cohort as $g$), and $\lambda_g \in (0, 1]$ is the nest parameter. $\lambda_g = 1$ falls back to the ordinary logit (no extra within-nest correlation); $\lambda_g \to 0$ means same-nest products are nearly perfect substitutes (correlation tending to 1). The joint distribution function of the $\varepsilon$ behind the formula is $\exp\big\{-\sum_h\big(\sum_{k \in h} e^{-\varepsilon_{ik}/\lambda_h}\big)^{\lambda_h}\big\}$; when all $\lambda_h = 1$, the joint distribution function is the product of the Gumbel distribution functions of Section 3.1. Differentiating the joint distribution function in $\varepsilon_{ij}$ and integrating as in Section 3.1 gives the formula above. IIA still holds within a nest but no longer holds across nests, so a flow from A to B that exceeds B's proportional part can now be accommodated. What identifies $\lambda_g$? Variation of the kind "how changing the characteristic of some product in a nest affects the whole nest's share relative to other nests": how strong within-nest substitution is leaves an imprint in the response of the nest's total share to characteristics. In the log-sum notation of Section 3.1, you can read it as a two-level choice: first pick a nest by the nests' inclusive values, then pick a product within the nest by a logit, $s_{ij} = s_{ij \mid g}\cdot s_{ig}$, though the essence is a correlation structure of $\varepsilon$ rather than a genuine two-step process. The price is that the nests must be specified by the researcher before estimation, and if the nests are drawn wrong, the substitution pattern is wrong too.

Mixed logit (random-coefficients logit) takes a more flexible route: it lets tastes differ across people. Suppose each person's coefficients $\beta_i$ follow some distribution $F(\beta \mid \theta)$, for instance the price coefficient $\alpha_i = \bar\alpha + \sigma_\alpha \nu_i$ and the preference for the Western nest $b_i = \sigma_b \eta_i$ (the random coefficient $b_i$ here is unrelated to the nest parameter $\lambda_g$ of the nested logit, and is denoted separately to avoid confusion), where $\nu_i, \eta_i$ are the individual's taste draws (independent standard normal in Sections 4.4 and 6.1, so that $\sigma_\alpha$ and $\sigma_b$ are standard deviations). Given $\beta_i$, each person's choice is still a logit; integrating the individual logit over the taste distribution gives the aggregate choice probability

$$s_{ij}(\theta) = \int \frac{e^{\,\beta\, x_{ij}}}{\sum_k e^{\,\beta\, x_{ik}}}\, dF(\beta \mid \theta)$$

Here $x_{ij}$ collects everything that enters the utility of option $j$ (brand dummies, rating, price with a minus sign, and the dummy for the Western nest), and $\beta$ collects the matching coefficients. This integral generally has no closed form and must be computed by simulation. Why does it relax IIA? Because substitution is no longer determined by shares but by "who is like whom in characteristics": two products that are both cheap are favored simultaneously by the same group of price-sensitive people, so when one raises its price, demand flows more toward the other cheap one, rather than being scattered by share. McFadden and Train (2000) proved that as long as the characteristics are chosen richly enough, mixed logit can approximate any random utility model, including probit, making it the most general tool in discrete choice.

One point about the identification of mixed logit must be spelled out, and it also explains a deliberate feature of this chapter's Selva data. In principle, the distribution of random coefficients does not require a panel: if the choice sets and product characteristics that different decision makers face vary richly enough and independently of tastes, a cross section of single choices can identify the taste distribution too. The extra value of a panel is that the correlation among the same person's choices across situations directly reveals persistent tastes, and helps separate this heterogeneity from utility shocks that are independent from one choice to the next. Having each Selva user place 8 orders exploits precisely the internal consistency of these 8 choices (always picking the cheap option, always picking Western) to strengthen the identification of $\sigma_\alpha$ and $\sigma_b$. Under this chapter's particular DGP and limited cross-sectional variation, cutting each person's choices to 1 makes the estimates of the variance terms very unstable. That is a symptom of insufficient information in this example, and it cannot be extrapolated into the general claim that "a pure cross section cannot identify mixed logit."

### 3.6 Choices designed by the researcher: choice experiments and conjoint analysis

All the choices of the previous subsections take place in a market. In three situations market data do not help: the product does not exist yet, the price has never varied, or the product is free, as many digital products are. Selva wants to introduce a 30-minute delivery guarantee. No past order carried this service, so no number of orders can reveal what the guarantee is worth. Stated-preference methods let the researcher create the choices: respondents answer about several hypothetical profiles whose attributes the researcher sets. Conjoint analysis is the general name for methods that have respondents evaluate profiles made of several attributes and then decompose the evaluations into the contribution of each attribute (Green and Srinivasan 1978, 1990). The form in which respondents choose among profiles is called a choice experiment (Louviere and Woodworth 1983). The likelihood is still the logit of Section 3.1. Two things change: the researcher controls the regressors, and the choice need not have consequences.

Four things define a choice experiment. The first is the attributes and their levels, for example a cuisine (Asian, Western), a delivery guarantee (yes, no), a rating (3.8, 4.2, 4.6 stars), and a price (10, 13, 16, 19 dollars). The second is the profile, which assigns one level to every attribute. The third is the choice task, which shows $J$ profiles side by side. The fourth is the option "neither" (the opt-out), which corresponds to the outside option of Section 2. Let $x_{ijt}$ denote, for respondent $i$ in task $t$, the non-price attributes of profile $j$, and write the representative utility as

$$V_{ijt} = \delta + x_{ijt}'\beta - \alpha\,\mathrm{price}_{ijt}, \qquad V_{i0t} = 0,$$

where the elements of $\beta$ are called part-worths and $\delta$ is the constant of any profile relative to the opt-out. If a task shows two profiles and has no opt-out, the respondent must pick one of the two, and the probability of picking profile 1 depends only on $V_{i1t} - V_{i2t}$; $\delta$ cancels in the difference, as in the first normalization of Section 3.2. The trade-offs among attributes are still identified, but the level of demand is not: the researcher cannot say how many people would order nothing, and so cannot compute a share; the price that makes $V_{ijt} = 0$, $(\delta + x_{ijt}'\beta)/\alpha$, is the willingness-to-pay for the product as a whole, and it cannot be computed either.

Turning every combination of levels into a profile is called a full factorial design. The example of Section 6.7 has 48 profiles, which form 1,128 pairs. Nobody can answer them all, and each respondent sees only a few pairs. There are two ways to choose the pairs. A random design draws the level of every attribute of every profile independently. An efficient design picks the combinations of profiles that make the information matrix of the logit as large as possible (Huber and Zwerina 1996). The price is that the part-worths must be guessed beforehand and that the levels of the attributes are no longer independent, so the difference in means below cannot be used directly. Both ways must watch for dominated pairs: when one profile is at least as good as the other on every attribute, the choice says almost nothing about how respondents trade attributes off.

A randomly drawn price is unrelated to everything that is not written in the profile. The endogeneity problem of Section 3.4 is removed by design, and no instrument is needed. Randomization cannot control what respondents infer. If the profile does not state the quality of the food, respondents may believe that the more expensive one is better, and $\alpha$ then mixes in the role of price as a signal of quality. The questionnaire should therefore state that the profiles are the same in every respect that is not listed.

::: {.assumption}
**A1 (randomized choice tasks)** Respondents are drawn independently from the study population. For every respondent, every task, every profile, and every attribute, the researcher draws the level independently from a distribution fixed in advance, every level has positive probability, and the draws are independent of the tastes of the respondent and of $\varepsilon$.
:::

::: {.assumption}
**A2 (no influence between tasks)** How a respondent chooses in a task depends only on the profiles shown in that task, and the rule of choice does not change with the order of the tasks.
:::

The same choices can answer two different questions. The first question is about preferences: how much respondents would pay for an attribute. Let $\omega_q = \beta_q/\alpha$, that is, when attribute $q$ rises by one unit, the number of dollars by which the price must rise to leave $V_{ijt}$ unchanged. Section 3.2 showed that the coefficients carry the scale: multiply all utilities by a positive number $\kappa$, and choices do not change, $\beta_q$ and $\alpha$ are both multiplied by $\kappa$, and $(\kappa\beta_q)/(\kappa\alpha) = \beta_q/\alpha$. When two groups of respondents answer with different degrees of randomness, their coefficients are not comparable and $\omega_q$ is.

When price sensitivity differs across people, $\omega_{iq} = \beta_q/\alpha_i$ is a random variable (here $\beta_q > 0$ is taken to be common to all), and the "average willingness-to-pay" can be computed in two ways. Since $1/\alpha_i$ is a convex function of $\alpha_i > 0$, Jensen's inequality makes the mean of the individual ratios, $\mathbb{E}[\beta_q/\alpha_i]$, larger than the ratio of the means, $\beta_q/\mathbb{E}[\alpha_i]$; the two are equal only if $\alpha_i$ is constant. Let $\ln\alpha_i$ be normal with mean $m$ and variance $s^2$. Then $\mathbb{E}[\alpha_i] = e^{m + s^2/2}$ and $\mathbb{E}[1/\alpha_i] = e^{-m + s^2/2}$, and their product is $e^{s^2}$, which is exactly 1 plus the square of the coefficient of variation of $\alpha_i$ (its standard deviation divided by its mean). The mean of the individual ratios is therefore larger than the ratio of the means by the factor $e^{s^2}$. When the density of $\alpha_i$ near zero is no lower than some positive number $c$, the mean of $\omega_{iq}$ does not exist at all: for a sufficiently small $a_0 > 0$,

$$\mathbb{E}\,|\omega_{iq}| \;\geq\; \int_0^{a_0} \frac{\beta_q}{a}\, c\; da = \infty.$$

The normal distribution that Section 6.1 gives to $\alpha_i$ is of this kind, and a few people with $\alpha_i$ close to zero can dominate the sample mean. One remedy is a distribution with no mass near zero, such as the lognormal. Another is to give the ratio itself a distribution: write utility as $\delta_i + \alpha_i(x_{ijt}'\omega_i - \mathrm{price}_{ijt})$ with $\alpha_i > 0$, and specify the distribution of $\omega_i$ instead of that of the coefficients, so that the mean becomes a parameter to estimate. The median always exists and should be reported as well. If the researcher also wants the part-worths of each respondent, a few choices by one person cannot pin them down. The idea of hierarchical Bayes is to treat the distribution of tastes in the population as the prior and the choices of that person as the data, and to use the posterior distribution to borrow information from the other respondents (Lenk et al. 1996). Section 4.6 gives the formula.

The second question is descriptive: in this design, by how much does moving one attribute from one level to another change, on average, the probability that a profile is chosen. Answering it requires no utility model. Let $d_{ijt} = 1$ if respondent $i$ in task $t$ chooses profile $j$, and let $x_{ijtq}$ denote, for profile $j$, the level of attribute $q$ (price also counts as an attribute).

::: {.theorem}
**Theorem 1 (average marginal component effect: identification, and its form under the logit)** Let $\mathbf{r}_{ijt}$ be all levels in task $t$ other than $x_{ijtq}$, that is, the other attributes of profile $j$ and all attributes of the other profiles, and let $d_{ijt}(v, \mathbf{r})$ indicate, when attribute $q$ is at level $v$ and the rest are at $\mathbf{r}$, whether respondent $i$ chooses profile $j$. The average marginal component effect (AMCE; Hainmueller, Hopkins and Yamamoto 2014) of moving attribute $q$ from $v_0$ to $v_1$ is defined as

$$\mathrm{AMCE}_q(v_1, v_0) = \mathbb{E}\big[d_{ijt}(v_1, \mathbf{r}_{ijt}) - d_{ijt}(v_0, \mathbf{r}_{ijt})\big],$$

where the expectation is over respondents, over $\varepsilon$, and over the distribution of $\mathbf{r}_{ijt}$ in the design. Under A1 and A2, (i)

$$\mathrm{AMCE}_q(v_1, v_0) = \mathbb{E}\big[d_{ijt} \mid x_{ijtq} = v_1\big] - \mathbb{E}\big[d_{ijt} \mid x_{ijtq} = v_0\big].$$

Moreover, (ii) if choices given the tastes of the respondent follow the logit of Section 3.1, and $\Delta_{iq}$ is the difference in representative utility between the two levels with the other attributes held fixed, then

$$\begin{aligned}
\mathrm{AMCE}_q(v_1, v_0) &= \mathbb{E}\big[\Lambda(Z_{ijt} + \Delta_{iq}) - \Lambda(Z_{ijt})\big],\\
Z_{ijt} &= V_{ijt}(v_0) - \ln\Big(1 + \sum_{k \neq j,\, k \geq 1} e^{V_{ikt}}\Big),
\end{aligned}$$

where $\Lambda(z) = e^z/(1 + e^z)$ and $V_{ijt}(v_0)$ is, with attribute $q$ at $v_0$, the representative utility of profile $j$.
:::

Proof sketch, in two steps. Step one: by A2, the choice depends only on the profiles shown in task $t$, so the observed $d_{ijt}$ is $d_{ijt}(x_{ijtq}, \mathbf{r}_{ijt})$. By A1, $x_{ijtq}$ is independent of tastes, of $\varepsilon$, and of $\mathbf{r}_{ijt}$, so $\mathbb{E}[d_{ijt} \mid x_{ijtq} = v] = \mathbb{E}[d_{ijt}(v, \mathbf{r}_{ijt})]$; writing this for $v_1$ and for $v_0$ and subtracting gives (i). Step two: divide the numerator and the denominator of the logit probability by the sum of $e^{V}$ over the other options, $1 + \sum_{k \neq j,\, k \geq 1} e^{V_{ikt}}$. The probability becomes $\Lambda(\cdot)$ evaluated at $V_{ijt}$ minus the logarithm of that sum; moving attribute $q$ from $v_0$ to $v_1$ only adds $\Delta_{iq}$ to the argument, and taking expectations gives (ii).

In words: randomization alone identifies the AMCE, and a difference in means or a linear regression estimates it without any belief in the logit. But the AMCE is not the part-worth. By the mean value theorem, $\Lambda(Z + \Delta) - \Lambda(Z) = \Delta\,\Lambda(z^*)\{1 - \Lambda(z^*)\}$ with $z^*$ between $Z$ and $Z + \Delta$. With common tastes the AMCE has the sign of $\Delta_q$ and is at most $|\Delta_q|/4$ in absolute value, and the rate of conversion is set by the distribution of $Z_{ijt}$, that is, by the distribution of the levels of the other attributes. If the experiment shows only expensive profiles, most profiles would not be chosen anyway, $Z_{ijt}$ is low, and the same $\Delta_q$ buys a smaller change in probability, although preferences have not changed. The AMCEs of two studies with different price ranges are therefore not directly comparable. When tastes differ across people, the AMCE averages individual effects, and the strong preference of a few can outweigh the mild aversion of many, so a positive AMCE does not mean that a majority likes the attribute. Pricing a new product and computing its share require the part-worths and the demand model behind them; describing which attributes move choices more on average within this set of profiles is the job of the AMCE.

Comparing two groups of respondents has a trap of its own. Let $\mathrm{MM}_G(v) = \mathbb{E}[d_{ijt} \mid x_{ijtq} = v,\ i \in G]$ be the marginal mean of group $G$. By Theorem 1 (i), the difference between the AMCEs of the two groups is

$$\big[\mathrm{MM}_1(v_1) - \mathrm{MM}_2(v_1)\big] - \big[\mathrm{MM}_1(v_0) - \mathrm{MM}_2(v_0)\big].$$

The second bracket is the gap between the groups at the reference level $v_0$. A different reference level shifts the group differences at all levels by the same number, and their sign can flip. Let cuisine have three levels, Western, Asian, and Mexican, with marginal means of 0.5, 0.4, and 0.3 in group 1 and of 0.4 throughout in group 2. With Western as the reference, the AMCE of Asian is $-0.1$ in group 1 and 0 in group 2, and group 1 seems to dislike Asian food; with Mexican as the reference, it is $0.1$ in group 1 and still 0 in group 2, and group 1 seems to like Asian food more. The two groups in fact choose Asian profiles equally often. Comparisons between groups should therefore report marginal means, which do not depend on the reference level (Leeper, Hobolt and Tilley 2020), although they still change with the distribution of the levels of the other attributes. The effect of one attribute may also change with the level of another, and interactions of this kind have definitions and estimators of their own (Egami and Imai 2019); by Theorem 1 (ii), effects on the probability scale change with the other attributes even when utility has no interaction term.

Everything above assumes that respondents answer according to their true preferences, and a stated choice costs the respondent nothing. The gap between stated choices and the choices that the same people would make with real consequences is called hypothetical bias, and the gap can enter in three places. Answers may be more or less random than orders, which changes the scale; saying "I would buy" is easy in a questionnaire, which makes the constant $\delta$ too high; and the money spent is not the respondent's own, which makes $\alpha$ too low. The first leaves $\omega_q$ unaffected, the second affects only the level of demand, and the third raises $\omega_q$ directly. Incentive alignment gives answers real consequences. The simplest example is the mechanism of Becker, DeGroot and Marschak (1964), BDM below.

::: {.theorem}
**Theorem 2 (truthful reports are dominant under BDM)** A respondent values a good at $\omega$ dollars: trading at price $p$ gives a net gain of $\omega - p$, not trading gives 0, and a higher net gain is better. The respondent reports $\tilde\omega$, and the researcher then draws $p$ from a distribution that is fixed in advance and does not depend on the report; if $p \leq \tilde\omega$ the good is traded at price $p$, and otherwise there is no trade. Then for every $p$ that may be drawn, the truthful report $\tilde\omega = \omega$ is at least as good as any other report; if $p$ falls in every price interval with positive probability, any other report is strictly worse with positive probability.
:::

Proof: let $\tilde\omega > \omega$. The two reports give different outcomes only when $\omega < p \leq \tilde\omega$; the overstated report then trades at a net gain of $\omega - p < 0$, and the truthful one gets 0. Let $\tilde\omega < \omega$. The two reports give different outcomes only when $\tilde\omega < p \leq \omega$; the understated report then gets 0, and the truthful one gets $\omega - p \geq 0$, which is strictly positive when $p < \omega$.

In words: the report decides only whether there is a trade, not how much is paid, so there is no reason to shade it down or up. The drawn $p$ plays the part of the highest rival bid in a second-price auction (Section 3.6 of Chapter 3). The comparison holds for every $p$, so risk neutrality is not needed. The proof does use the following conditions: the draw does not depend on the report, and the respondent believes so; the trade is always carried out; the respondent knows the valuation and infers nothing about quality from $p$.

A choice experiment can be treated in the same way. After all tasks are answered, one task is drawn at random and carried out: the profile chosen in it is delivered and its price is taken from a budget handed out beforehand, and if the respondent chose neither there is no trade. The draw does not depend on the answers, so changing the answer to task $t$ matters only when task $t$ is drawn, and then it brings an option that the respondent considers worse. As long as the preferences of the respondent in one task are not affected by the other tasks, answering every task truthfully is optimal (on incentive-aligned conjoint analysis, see Ding, Grewal and Liechty 2005; Ding 2007). A product that cannot be made yet cannot be delivered. The fallback is to give the answers a chance of influencing a real decision that respondents care about, which is called consequentiality. What consequences are enough to obtain truthful answers is still a question under study (Cummings et al. 1997; Vossler, Doyon and Rondeau 2012). Whether stated valuations can be used at all is also a standing debate: for the skeptical side see Diamond and Hausman (1994) and Hausman (2012), and for the supportive side Carson (2012).

Whether to ask "how much would you pay at most" or "how much would you need at least" must also be settled first. For obtaining a good, the most a person would pay is the compensating variation (CV), and the least compensation required to give up obtaining the good is the equivalent variation (EV; both are defined in Section 2 of Chapter 1 and compared in Section 4.1 of Chapter 1). The difference between the two comes from the income effect; if respondents take ownership as their reference point, loss aversion raises the required compensation further (Section 4.5 of Chapter 1). Utility in the present chapter is linear in price, so the two questions have the same answer. The choice experiments in Section 5.3 of Chapter 1 ask about compensation: a free digital product has no price to pay, and users can only be asked how much money they would need to give it up (Brynjolfsson, Collis and Eggers 2019); there is similar research on the value of social media (Allcott et al. 2020). Other uses include online privacy (Hann et al. 2007) and comparisons of methods for measuring willingness-to-pay (Wertenbroch and Skiera 2002; Miller et al. 2011).

Market choices and stated choices can be used together: market choices have real consequences, and stated choices have attributes that the market lacks and an exogenous price (Ben-Akiva et al. 1994; Hensher, Louviere and Swait 1998). Suppose that the part-worths behind the two kinds of choices are the same and that the scales of $\varepsilon$ differ, so that the coefficients are $\mu_R\beta$ and $\mu_R\alpha$ in the market and $\mu_S\beta$ and $\mu_S\alpha$ in the survey, with $\mu_R$ and $\mu_S$ both positive. The data reveal only these four products. Multiply $(\beta, \alpha)$ by any positive number and divide $\mu_R$ and $\mu_S$ by the same number, and all four products stay the same, so the two scales are not identified separately. As long as one shared coefficient is not zero, for instance $\alpha \neq 0$, the relative scale

$$\kappa = \frac{\mu_S}{\mu_R} = \frac{\mu_S\,\alpha}{\mu_R\,\alpha}$$

is identified. With $\mu_R = 1$, $\kappa$ is the utility multiplier of Section 3.2; it equals the standard deviation of $\varepsilon$ in the market divided by the standard deviation of $\varepsilon$ in the survey, and $\kappa < 1$ means that answers in the survey are more random. Each source keeps constants of its own, because the $\delta$ of the survey may carry hypothetical bias.

The key points of this section can be summarized as follows: the logit's choice probability identifies only differences and ratios of utility, with the absolute level and scale supplied by normalizations; IIA locks substitution into proportional allocation and is a strong restriction that must be relaxed; price endogeneity is another threat, independent of IIA, arising because $\xi$ enters both utility and pricing, and is cured with an instrument; relaxing IIA has two roads, nested logit (build a structure for the correlation, identify the nest parameter) and mixed logit (let tastes vary across people, identify their distribution from rich choice-set variation, with a panel able to strengthen identification markedly). When the researcher designs the choices, randomization makes the price exogenous, and the data identify ratios of part-worths and average marginal component effects; whether stated and market choices have the same scale can be judged only with both kinds of data. None of this has yet touched "how to estimate," which is the business of the next section.

## 4 Estimation: from plain logit to mixed logit

This section advances along the logic of "where the previous method fails gives rise to the next." Plain logit hands off two ailments, endogeneity bias and IIA; the control function cures endogeneity, and nested logit and mixed logit cure IIA.

### 4.1 Maximum likelihood for plain logit

With the choice probability in closed form, estimating plain logit is standard maximum likelihood. Let $d_{ijt} = 1$ indicate that user $i$, on occasion $t$, picked $j$; the log-likelihood is then $\sum_i \sum_t \sum_j d_{ijt} \log s_{ijt}(\theta)$. Its properties were covered in Sections 3.2 and 3.9 of Chapter 14 (Theorems 2 and 11): the log-likelihood is globally concave; under separation a finite MLE may not exist (Chapter 14, Section 4.1); the first-order condition is that "the difference between observed choice and predicted probability is orthogonal to the characteristics"; and standard errors come from the information matrix equality of Section 3.3 of Chapter 8. Conditional logit merely replaces the regressors with option characteristics $x_{ij}$, so these results carry over unchanged.

Running this plain logit on Selva gives a price coefficient of $0.141$ (SE $0.007$) and a rating coefficient of $0.554$ (SE $0.089$). These convert into a willingness-to-pay for rating of $0.554 / 0.141 \approx \$3.93$ per star and an own-price elasticity of $-1.78$ for a one-dollar increase (the derivative formula of Section 3.3 gives $-1.87$; Section 4.5 explains how the elasticities are computed). They are the numbers that did not add up in Section 1, and they go wrong in two places: the price coefficient is biased by $\xi$, and substitution is locked by IIA. We treat these problems in turn below.

### 4.2 The control function cures endogeneity

The idea of the control function is plain: the root of endogeneity is the component of $\xi_j$ that is correlated with price, and if we can estimate this component, put it into the regression, and control it out, then the remaining price variation is clean. Two steps. First, regress price on the instrument and exogenous characteristics,

$$\mathrm{price}_{j} = f(\mathrm{rating}_j,\ w_j,\ \text{brand}) + e_{j}$$

$w_j$ is the local cost, the instrument, and take the residual $\hat e_j$. Second, put this residual as an extra control variable (that is, the control function) into utility,

$$V_{ij} = \delta_j + \beta_r\, \mathrm{rating}_j - \alpha\, \mathrm{price}_j + \rho\, \hat e_j$$

and run the logit again. The reasoning is that $w_j$, the rating, and the brand are unrelated to $\xi_j$, so whatever in price moves with $\xi_j$ is left in the residual; the component of $\xi_j$ correlated with price is thus absorbed by $\hat e_j$, so the price coefficient $\alpha$ is now identified on the "purified" variation and is free of the endogeneity bias. In Selva's first step the coefficient on the instrument $w$ is $1.605$, with a partial-F as high as $2{,}351$, a very strong instrument, so there is no need to worry about weak instruments. In the second step the price coefficient jumps from $0.141$ to $0.245$ (SE $0.008$), and the control function coefficient $\rho = 0.299$ is significantly positive, exactly as expected under "higher-quality products are priced higher." The own-price elasticity moves accordingly from $-1.78$ to $-3.00$. This layer of endogeneity is now cured. The estimate still falls short of the true mean of $0.30$ because plain logit leaves out taste heterogeneity, which Section 4.4 takes up. Section 3.5 of Chapter 14 (Theorem 5) treats the same two steps for a binary probit; the first-stage residual there is written $\hat v_i$ and corresponds to $\hat e_j$ here, and $e_i$ there is the part of the error that the residual does not absorb.

::: {.warning}
The control function removes the endogeneity bias, but it comes with two requirements. First, the first-step price equation must be essentially correctly specified. This is a stronger assumption than pure IV makes: IV only needs the instrument to be valid, whereas the control function also depends on how the relationship between $\xi$ and $e$ is specified. Second, the second-step standard error must account for the fact that the first step is estimated. $\hat e_j$ is not the true residual, so using the ordinary second-step SE directly will understate the standard error. The reliable practice is to bootstrap the two steps together (resampling at the market level), or to use the Murphy-Topel two-step correction. Section 3.6 of Chapter 7 gives the variance formula for this kind of two-step estimator.
:::

The control function removes the endogeneity bias in the price coefficient but does not touch IIA: this logit still assumes proportional substitution. Section 6 will show that the diversion pattern of the control-function logit is almost identical to that of the naive version, with the diversion of A toward B still only around $0.25$, whereas the truth is $0.35$. The true elasticity and diversion ratios in this chapter are computed by simulation, from choice probabilities averaged over $2 \times 10^6$ draws from the true taste distribution. With that many draws, a change of seed almost never moves a printed digit of the diversion ratios; it can still move the last printed digit of the true elasticity, because the value lies at a rounding boundary. The estimated mixed logit of Section 4.4 is evaluated with the same number of draws. To fix substitution, you have to change the model.

### 4.3 Nested logit cures within-nest substitution

Nested logit places A and B in the Western nest and C and D in the Asian nest, which lets products in the same nest substitute more strongly. Estimation is still maximum likelihood, with one extra parameter, the nest parameter $\lambda$ (here the two inside nests share a common $\lambda$, and the outside option's nest is fixed at $\lambda_0 = 1$). The likelihood uses the GEV choice probability of Section 3.5, and to handle price endogeneity at the same time, utility still includes the control function residual $\hat e_j$. One point to watch: the nested logit likelihood is no longer globally concave and may have multiple local solutions, so in practice one must try several starting values and constrain $\lambda$ to $(0, 1]$ (this chapter uses the reparameterization $\lambda = \mathrm{logistic}(\theta_\lambda)$ to guarantee this).

On Selva, $\hat\lambda = 0.875$ (SE $0.063$), two standard errors below 1, which suggests extra within-nest correlation. The nest parameter can be translated into the correlation of same-nest unobservable utilities, about $1 - \lambda^2 = 0.235$. The estimate $\hat\lambda$ has no true value to be compared with, because in the Selva data the correlation within the Western nest comes from the shared taste $b_i$ (Section 6.1) and not from a nest parameter. The price coefficient is $0.227$, and the rating coefficient is $0.644$. The most important change is in the substitution pattern: when A raises its price, the diversion to B climbs from the logit's $0.25$ to $0.32$, moving clearly toward the truth of $0.35$, because the model now recognizes that B is A's same-nest neighbor. The cost of nested logit is that the researcher imposes the nest structure rigidly, and drawing the nests wrong wastes the whole effort. Moreover, it assumes that price sensitivity is the same for everyone, ignoring taste heterogeneity.

### 4.4 Mixed logit and simulated maximum likelihood

Mixed logit does not use the GEV structure. Instead, it lets each person have their own price sensitivity $\alpha_i = \bar\alpha + \sigma_\alpha\nu_i$ and preference for the Western nest $b_i = \sigma_b\eta_i$, although the researcher still draws that nest. Its choice probability is an integral with no closed form, so it must be estimated by simulated maximum likelihood (SML): for each person, draw $R$ sets of tastes $(\nu_i^{(r)}, \eta_i^{(r)})$, use them to compute $R$ individual logit probabilities, and take their average as the simulated value of that person's choice probability.

The key in this example is that the likelihood preserves the panel structure. The same person $i$'s 8 choices share the same set of persistent tastes $\beta_i$, so one must first, given $\beta_i^{(r)}$, take the product of the probabilities of this person's 8 choices, and then average over $r$:

$$\hat P_i(\theta) = \frac{1}{R}\sum_{r=1}^{R} \prod_{t=1}^{T_i} \frac{e^{\,\beta_i^{(r)} x_{i c_{it} t}}}{\sum_k e^{\,\beta_i^{(r)} x_{i k t}}}, \qquad \ell(\theta) = \sum_i \log \hat P_i(\theta)$$

$c_{it}$ is the option chosen by person $i$ on the $t$-th occasion. The internal consistency of the 8 choices (whether this person always picks the cheap one, always picks Western) is the source of identification for $\sigma_\alpha, \sigma_b$. Price endogeneity is still handled with the control function residual.

With $R = 5{,}000$ sets of simulation draws on Selva, mixed logit recovers the taste heterogeneity: the mean price coefficient is $\bar\alpha = 0.29$ (SE $0.010$), the standard deviation is $\sigma_\alpha = 0.11$ (SE $0.004$), and the Western-preference standard deviation is $\sigma_b = 0.8$ (SE $0.043$). The mixed logit results in this chapter are printed only to digits that a change of the simulation seed leaves unchanged. Compared with the true values $\bar\alpha = 0.30$, $\sigma_\alpha = 0.12$, $\sigma_b = 0.90$, the first two are close, while $\sigma_b$ is about 10% too low. The substitution pattern is also the closest to the truth: when A raises its price, the diversion to B is $0.34$ and the diversion to the outside option is $0.25$, and both are the closest of the four models to the true values $0.349$ and $0.236$. A's own-price elasticity is $-2.8$, almost exactly the true $-2.78$.

::: {.warning}
SML has a property that one must know. The simulated probability $\hat P_i$ is unbiased, but the logarithm of the simulated probability is not, so a fixed number of simulation draws $R$ leaves a simulation bias that does not vanish as the sample grows, so the estimator is generally inconsistent, and the problem is especially severe when the choice probability is small. In practice, let $R$ grow together with the sample size, or switch to the method of simulated moments (there the simulation error enters the moment conditions linearly rather than through the $\log$, so it averages out across observations and the estimator is consistent even with $R$ fixed, at the cost of a larger variance). In addition, the mixed logit log likelihood is not concave, so one should supply an analytic gradient, use multiple starting values, and, when necessary, use quasi-Monte Carlo, which replaces the random draws by points that cover the unit interval more evenly (such as Halton sequences), to reduce the simulation variance. In this simulated sample, the chapter's $R = 5{,}000$ recovers the parameters stably: a change of the simulation seed moves each estimate by far less than its standard error.
:::

### 4.5 Elasticities and diversion: what demand estimation truly needs to deliver

Estimating the parameters is only half the product; what needs to be delivered are the elasticities and diversion ratios. All three models have computable forms for their elasticities. Logit and nested logit have closed-form elasticities (the former in Section 3.3, the latter obtained by differentiating the GEV probability, with the within-nest and cross-nest cross elasticities differing). The aggregate elasticity of mixed logit is a weighted average of the individual logit elasticities over the taste distribution,

$$\mathcal{E}_{jk} = \frac{p_k}{s_j}\int \frac{\partial s_{ij}}{\partial p_k}\, dF(\beta_i \mid \theta), \qquad \frac{\partial s_{ij}}{\partial p_k} = \begin{cases} -\alpha_i\, s_{ij}(1 - s_{ij}) & k = j \\ +\alpha_i\, s_{ij} s_{ik} & k \neq j\end{cases}$$

Here $s_{ij}$ is the logit probability of person $i$ given $\beta_i$, and $s_j = \int s_{ij}\, dF(\beta_i \mid \theta)$ is the aggregate share. It is precisely because different people are weighted differently (price-sensitive people carry more weight in the substitution among cheap products) that mixed logit breaks free of proportional substitution. The same holds for the diversion ratio: $D_{j\to k}$ is a weighted average of the individual diversions $s_{ik}/(1 - s_{ij})$, with weights that differ by situation (price rise, delisting, quality change). Only once these quantities are computed do we have what operations teams and regulators want to see: who has pricing power, whether a merger would raise prices, and where a delisting pushes demand. The reconciliation table in Section 6 places the four models' elasticities and diversions for a one-dollar price increase side by side and compares them with the truth. These elasticities and diversion ratios are evaluated at the mean rating and mean price of each brand (A's mean price is $\$16.20$), with $\xi_j$ and $\hat e_j$ set to zero, and each elasticity is the percentage change in A's share after a one-dollar increase divided by the percentage change in A's price. The derivative formulas, evaluated at the same point, give elasticities that are slightly larger in absolute value, $-1.87$ for naive logit and $-3.05$ for the truth, but the ranking of the four estimators is unchanged.

A word on inference. The standard errors of logit and nested logit come from the Hessian of the likelihood; the same holds for mixed logit, but with attention to simulation error; and with a control function, all of them must incorporate the estimation uncertainty of the first step. If the same user's multiple choices are correlated (as they naturally are in a panel), the standard errors should be clustered at the user level, or they will be understated. Orders in the same market also share $\xi_j$, so clustering at the market level should be considered as well. The panel likelihood of mixed logit already treats the user as the unit of observation. The logit and nested logit standard errors in this chapter are not clustered, and no standard error in this chapter accounts for the first step. This completes the route of this section: plain logit exposes the ailments, the control function cures endogeneity, nested logit and mixed logit cure IIA, and elasticities and diversion ratios are the final products. Section 4.6 covers estimation when the choices come from an experiment designed by the researcher.

### 4.6 Estimating a choice experiment, and practice

The part-worths are estimated by the maximum likelihood of Section 4.1, with each task as one choice and the utility of the opt-out set to zero. The standard error of $\hat\omega_q = \hat\beta_q/\hat\alpha$ comes from the Delta method (Section 3.2 of Chapter 10): $\partial\omega_q/\partial\beta_q = 1/\alpha$ and $\partial\omega_q/\partial\alpha = -\omega_q/\alpha$, so

$$\widehat{\mathrm{Var}}(\hat\omega_q) = \frac{1}{\hat\alpha^2}\Big(\hat V_{\beta\beta} - 2\,\hat\omega_q\,\hat V_{\beta\alpha} + \hat\omega_q^2\,\hat V_{\alpha\alpha}\Big),$$

where $\hat V_{\beta\beta}$, $\hat V_{\alpha\alpha}$, and $\hat V_{\beta\alpha}$ are the variances and the covariance of $\hat\beta_q$ and $\hat\alpha$. When $\hat\alpha$ is not far enough from zero, use the Fieller interval of the same section instead.

The AMCE is estimated by a difference in means: list the profiles shown one per row, and compare how often the profiles with attribute $q$ at $v_1$ and those with it at $v_0$ are chosen. An alternative is a single OLS regression of $d_{ijt}$ on dummies for the levels of all attributes. The attributes are drawn independently, so the dummies of different attributes are uncorrelated in the population, and the limit of each coefficient is the corresponding difference in means. If the design rules out some combinations, the attributes are no longer independent, and the difference in means must be computed separately within the allowed combinations and then averaged. Standard errors are clustered by respondent (Section 3.4 of Chapter 10), because the taste for attribute $q$ itself differs across respondents and runs through all the tasks of the same respondent.

When tastes differ across people, use the panel likelihood of Section 4.4 with a lognormal price coefficient, and report the ratio of the means, the mean of the individual ratios, and the median separately. Let $L_i(\beta_i)$ be the probability of all the choices of respondent $i$ under tastes $\beta_i$ (as in Section 3.5, $\beta_i$ stands for all tastes, including the price coefficient). The posterior mean of the tastes of respondent $i$ is

$$\mathbb{E}[\beta_i \mid \text{choices of } i] = \frac{\int \beta\, L_i(\beta)\, dF(\beta \mid \theta)}{\int L_i(\beta)\, dF(\beta \mid \theta)},$$

where $\theta$ can be replaced by the estimate of Section 4.4; hierarchical Bayes puts a prior on $\theta$ as well and so carries the uncertainty about $\theta$ along. Posterior means shrink toward the population mean, so differences between people look smaller than they are, and the posterior means must not be used as if they were the true tastes.

To pool market choices and stated choices, let $\theta_R$ be the constants on the market side (the $\delta_j$ of the brands), and add the two parts of the log-likelihood:

$$\begin{aligned}
\ell(\beta, \alpha, \theta_R, \delta_S, \kappa) &= \sum_{\text{market}} \ln s^R_{i c_{it} t} + \sum_{\text{survey}} \ln s^S_{i c_{it} t},\\
V^R_{ijt} &= \delta_j + x_{ijt}'\beta - \alpha\,\mathrm{price}_{ijt},\\
V^S_{ijt} &= \delta_S + \kappa\big(x_{ijt}'\beta - \alpha\,\mathrm{price}_{ijt}\big),
\end{aligned}$$

where $s^R$ and $s^S$ are the logit probabilities computed from $V^R$ and $V^S$, and $c_{it}$ is the option chosen. The part-worth of an attribute that appears only in the survey is identified by the survey and converted to the scale of the market by $\kappa$. Let the two sources share $K$ coefficients. Separate estimation has $2K$ free coefficients, and pooling has $K$ coefficients plus $\kappa$, so twice the difference between the two log-likelihoods is asymptotically $\chi^2_{K-1}$ under the null hypothesis that the shared coefficients are proportional. What the test examines is whether all ratios of coefficients are equal in the two sources. A rejection does not say that the survey is at fault: an endogenous price on the market side (Section 3.4) also breaks the proportionality. Nor does a failure to reject say that the two kinds of choices agree, since the scale and the constants were allowed to differ all along.

Several practical matters must be settled before the questionnaire goes live. The number of tasks: one more task brings more information and more fatigue, and how many tasks are appropriate is an empirical question (Bansak et al. 2018); under A2 the estimates from the first and the second half of the tasks differ only by sampling error and should be compared. Attention checks: include a dominated pair or repeat a task, and write down beforehand how the check will be used; dropping people by how they answered changes the study population (Section 3.8 of Chapter 18). The order of the attributes: randomize it across respondents and keep it fixed over the tasks of one respondent. The range of the levels: cover the prices that may occur in the market, and report the distribution of the levels together with the AMCE. Last, who is answering: the members of an online panel need not be users of the platform; randomization guarantees results for the respondents only, and Section 3.9 of Chapter 18 gives the conditions for carrying them over to the target population.

## 5 Anchoring papers

Methods prove themselves only in real research. This section anchors the chapter in three papers: one that is the methodological origin of random utility, one that gives the standard solution for handling endogeneity on individual data, and one that is a representative application of discrete choice in the context of information goods. Each is laid out along the five elements of paper, method, data, results, and limitations, with a focus on how the assumptions are defended.

### 5.1 McFadden (1974)

::: {.case}
Paper and place in methodological history: "Conditional Logit Analysis of Qualitative Choice Behavior," in the volume Frontiers in Econometrics edited by Zarembka. This paper connected random utility maximization from the choice theory of psychology to econometrics, gave the estimation framework of conditional logit, and is the origin of the whole of discrete choice demand analysis, for which McFadden shared the 2000 Nobel Prize in Economics with Heckman.

Method: starting from RUM, assume that the unobservable utility is independent and identically distributed Type-I extreme value, derive the closed-form choice probability of conditional logit, and estimate it by maximum likelihood. The MNL of Section 3.9 of Chapter 14 is its reduced-form reading, in which the regressors are only decision-maker characteristics. Conditional logit lets the probability depend on the option's own characteristics (such as travel time and cost), which turns the coefficients into utility parameters, and this is what makes demand analysis and counterfactual prediction possible.

Data: the empirical example in the 1974 chapter is shopping trips in Pittsburgh, from a 1967 household survey: the choice between public transit and car for 140 trips, the choice of destination for 63 car trips, and the decision of 80 households whether to make a trip on the survey day (pp. 130 to 133). The main characteristics are the time and cost of each alternative and, for destinations, an index of attractiveness. The better-known test of the method comes from a separate project: in 1972, before the BART rail system opened, McFadden's research group collected the travel choices of a sample of individuals in the San Francisco Bay Area, and used models estimated on these data to predict the choices of the same individuals in 1975, when BART was running (McFadden 2001).

Results: for the journey to work, the logit model estimated on the 1972 data predicts a BART share of 6.3% among 631 commuters surveyed after the opening, and their actual share is 6.2%. By contrast, the official forecast of 1973, based on aggregate gravity models, was 15% of commute trips, more than double the actual figure. McFadden (2001) adds that the close match was partly luck, because the standard error of the predicted share is 2.5 percentage points (for all these figures, see Table 1 and p. 6 in the author's copy of McFadden (2001)). This ability to "use a model to predict an option that does not yet exist" is exactly what a structural demand model offers over a reduced form: the utility parameters can be carried over to a new choice set.

Limitations: conditional logit carries IIA, and the independence assumption of Type-I EV locks substitution into proportional allocation, unable to characterize red-bus/blue-bus close-neighbor substitution. McFadden himself was clear about this, and the later nested logit (GEV) and mixed logit were both created to relax it. The historical significance of this paper lies half in its being a pioneer, and half in its clearly identifying the very restriction that later generations would spend decades loosening.
:::

### 5.2 Petrin and Train (2010)

::: {.case}
Paper: "A Control Function Approach to Endogeneity in Consumer Choice Models," Journal of Marketing Research. It gives a practical and general solution for handling price endogeneity on individual choice data, and is the direct source of this chapter's Section 4.2.

Method: the control function. In the first step, regress the endogenous price on the instrument and the exogenous characteristics and keep the residual; in the second step, add the residual to utility as an extra variable and estimate the discrete choice model. Compared with BLP-style share inversion plus IV-GMM (Chapter 30), the advantage of the control function is that it can be applied directly to data that retain complete individual choices, is simple to implement, and is naturally compatible with mixed logit.

Data: the application is households' choice among television options (antenna, cable, and satellite), where price is correlated with unobservable product quality, constituting a typical endogeneity.

Results: the price coefficient and substitution elasticities after the control-function correction agree closely with those from BLP-style instrumental methods, showing that on individual data this simpler road can reach the same destination. This contrast of "two roads converging" is the source of its persuasiveness.

Limitations: the control function requires the first-step price equation to be correctly specified, an assumption stronger than pure IV; the standard errors of the two-step estimation need a special correction and cannot use the ordinary second-step SE directly. The authors account for both points, and this practice of putting the method's boundary of applicability out in the open is worth learning.
:::

### 5.3 Gentzkow (2007)

::: {.case}
Paper: "Valuing New Goods in a Model with Complementarity: Online Newspapers," American Economic Review. The question is how readers in the Washington area choose among the print Washington Post, its online edition, the competing Washington Times, any combination of the three, and none of them. The paper is a representative work of discrete choice demand in the context of information goods, and it strikes directly at the core of this chapter: how unobservable taste heterogeneity distorts the substitution structure.

Method: an individual-level discrete choice demand model, whose specification allows the print and online editions to be either substitutes or complements (this is what complementarity in the title means, referring to what the model allows rather than what the conclusion asserts), with the key being to incorporate both observable and unobservable reader heterogeneity at once. Joint readership alone does not identify the substitution, because correlated tastes for the two editions produce the same pattern. Identification comes from two further sources: variables that shift only the utility of the online edition, such as Internet access at work, and repeated choices of the same reader, namely reading in the last 24 hours and in the last five weekdays (pp. 3 to 4 of the 2005 working-paper version).

Data: individual-level reading microdata for Washington-area readers, including reader characteristics and consumption of the two media, print and online.

Results: the most memorable point of this paper is precisely a lesson about heterogeneity. A naive model without heterogeneity makes the online and print editions look like complements, as if launching the online edition would not cannibalize print. Once both observable and unobservable reader heterogeneity are included, however, the two are in fact significant substitutes, and the apparent "complementarity" was an artifact of unobservable heterogeneity. By the substitution estimate, the online edition reduced daily print readership by about 27,000 readers, so the cannibalization is real. Ignoring heterogeneity does not merely understate substitution; it gets the sign of substitution backward. This is exactly the through-line of this chapter's treatment of mixed logit: flattening out heterogeneity systematically distorts the substitution pattern.

Limitations: identifying heterogeneity places high demands on model specification and data structure, and the individual-level preference correlation must be discernible from the data; the sample is newspaper readers of a specific period and region, and extrapolation to other information goods calls for caution. The value of this paper lies in demonstrating how the discrete choice framework can answer the core IS question of digital products, and why getting the heterogeneity right, and thereby getting the substitution structure right, is the key product.
:::

Putting the three together, the significance of anchoring is clear: McFadden set up RUM and logit and flagged IIA as the restriction to be loosened, Petrin-Train gave the standard solution for curing endogeneity on individual data, and Gentzkow showed how, on the home turf of information goods, getting reader heterogeneity right, and thereby getting even the sign of substitution right, changes the substantive conclusion. The advance of methods has always revolved around the two through-lines of "get heterogeneity right so as to loosen IIA, and get $\xi$ under control."

## 6 A full walkthrough on the Selva data

Now run all the tools of Section 4 on the full Selva panel. The code below is excerpted from the scripts, with variables renamed to match the text's notation. It uses R 4.6.1 with fixed seeds for reproducibility: 15 for the data, 16 for the simulation draws of the mixed logit, and 202 for the draws that evaluate the elasticities and diversion ratios. The simulation draws of the mixed logit have a seed of their own because they must be independent of the data. The choice experiment of Section 6.7 is a separate block of data, and its seeds are given there. Every number quoted in the text comes from the actual output of the scripts.

### 6.1 DGP

The design parameters are as follows: 300 city-week markets, four brands A, B, C, D belonging to the Western nest $\{A, B\}$ and the Asian nest $\{C, D\}$, plus an outside option; 1,200 users each placing 8 orders, for 9,600 order-level choices in total. The true model is a random-coefficients logit in which price sensitivity $\alpha_i$ and Western preference $b_i$ vary across people, and price is positively correlated with unobservable quality $\xi$. In each market, the ratings of A to D are `c(4.4, 4.0, 4.2, 3.8)` plus the noise `rnorm(.N, 0, 0.15)`, truncated to lie between 3 and 5; the local cost `w` is `rnorm(.N, 0, 1)`, the quality `xi` is `rnorm(.N, 0, sigma_xi)`, and the base prices `price_base` are `c(16, 13, 15, 12)` dollars.

```r
set.seed(15)
delta_true <- c(0.80, 0.50, 0.60, 0.30)   # brand fixed effects, outside = 0
beta_r     <- 0.90                          # rating taste (per star)
alpha_bar  <- 0.30; sigma_a <- 0.12         # price coefficient: mean and heterogeneity
sigma_b    <- 0.90                          # sd of Western-nest taste (within-nest correlation)
sigma_xi   <- 0.45                          # unobservable quality xi

# pricing rule: rising with local cost w, quality xi, rating => price positively correlated with xi (endogenous)
grid[, price := price_base[j] + 1.6*w + 2.2*xi + 0.8*(rating-4) + rnorm(.N, 0, 0.6)]
# user-level random coefficients, fixed within their 8 orders
usr[, alpha_i := alpha_bar + sigma_a*rnorm(Nusr)]
usr[, b_i     := sigma_b*rnorm(Nusr)]
```

Simulate each choice from the true model: given the user's random coefficients, compute the utilities of the five options, add a Type-I EV draw, and take the argmax.

```r
choose_one <- function(mk, ai, bi){
  g <- grid[.(mk), on = "m"]
  V <- delta_true[g$j] + beta_r*g$rating - ai*g$price + bi*(g$nestj==1L) + g$xi
  V <- c(0, V)                                 # outside option utility 0
  which.max(V - log(-log(runif(J+1)))) - 1L    # take max after Type-I EV draw
}
```

In the generated data the outside-option share is $0.252$, and the four brands' shares are $0.186$, $0.209$, $0.160$, $0.193$. The correlation of price with $\xi$ is $0.355$, and with rating $0.567$, and price ranges from $6.6$ to $22.4$ dollars. The design intent of this DGP is: the true substitution pattern is determined by the shared taste for the Western nest and by the heterogeneity in price sensitivity, the true mean price sensitivity is $0.30$, and let us see which estimator can recover them.

### 6.2 Plain logit: reproducing the opening numbers

```r
negll_logit <- function(par){
  V  <- Xmat %*% par                       # brand dummies + rating + price
  Vm <- matrix(V, ncol = J+1L, byrow = TRUE)
  P  <- exp(Vm - apply(Vm,1,max)); P <- P / rowSums(P)
  -sum(log(rowSums(P * chosen_matrix)))
}
fit <- optim(start, negll_logit, method = "BFGS", hessian = TRUE)
```

The price coefficient is $0.141$ (SE $0.007$), and the rating coefficient is $0.554$ (SE $0.089$). The willingness-to-pay for rating is $0.554 / 0.141 \approx \$3.93$ per star, and A's own-price elasticity for a one-dollar increase is $-1.78$. These are the numbers that did not add up in Section 1, and they go wrong because the price coefficient is biased by $\xi$ and substitution is locked by IIA.

### 6.3 Control function: removing the endogeneity bias {#control-function-setting-the-price-coefficient-right}

```r
fs <- lm(price ~ w + rating + factor(j), data = grid)   # first step
grid[, cf := residuals(fs)]                              # control function residual
# second step: put cf as an extra variable into the logit utility and re-estimate
```

In the first step the coefficient on the instrument $w$ is $1.605$, with a partial-F as high as $2{,}351$, a strong instrument. In the second step the price coefficient jumps from $0.141$ to $0.245$ (SE $0.008$), and the control function coefficient $\rho = 0.299$ is significantly positive, consistent with "higher-quality products are priced higher." The WTP for a rating becomes $\$2.82$, and A's own-price elasticity moves to $-3.00$. Endogeneity is cured, but Section 6.6 will show the substitution pattern has barely moved.

### 6.4 Nested logit: recovering within-nest substitution

```r
negll_nl <- function(par){
  lam <- plogis(par[8])                    # constrain lambda in (0,1)
  V  <- baseV(par) + par[6]*PRICE          # includes control-function residual
  Vs <- V; Vs[, inside] <- V[, inside]/lam
  eV <- exp(Vs)
  D1 <- rowSums(eV[, nest1]); D2 <- rowSums(eV[, nest2]); Dout <- eV[,1]
  den <- Dout + D1^lam + D2^lam
  # ... within-nest GEV probability, see the formula in Section 3.5
}
```

In the code, `baseV` is the sum of the brand fixed effects, the rating term, and the control-function residual term, and `par[6]` is the coefficient of price. The estimate is $\hat\lambda = 0.875$ (SE $0.063$), two standard errors below 1, and the implied correlation of same-nest unobservable utilities is about $1 - \lambda^2 = 0.235$. The price coefficient is $0.227$, and the rating coefficient is $0.644$. When A raises its price, the diversion to B climbs from the logit's $0.25$ to $0.32$, moving toward the truth of $0.35$.

### 6.5 Mixed logit: panel SML

```r
negll_mxl <- function(par){
  logLi_r <- matrix(0, Nuser, R)
  for (r in 1:R){                          # R = 5000 sets of simulation draws
    alpha_r <- par["alpha_bar"] + par["sigma_a"]*NU[,r]   # user-level price coefficient
    b_r     <- par["sigma_b"]*ETA[,r]
    V <- baseV(par) - alpha_r*PRICE + b_r*NEST1
    P <- exp(V - pmax(V[,1],V[,2],V[,3],V[,4],V[,5])); P <- P/rowSums(P)
    # sum the log probabilities of a user's 8 orders first (panel structure), then average over r
    logLi_r[,r] <- rowsum(log(rowSums(P*CHOSEN)), uid)
  }
  mx <- apply(logLi_r, 1, max)             # log-sum-exp stabilization
  -sum(mx + log(rowMeans(exp(logLi_r - mx))))
}
```

With $R = 5{,}000$ sets of draws, the mean price coefficient is $\bar\alpha = 0.29$ (SE $0.010$), the standard deviation is $\sigma_\alpha = 0.11$ (SE $0.004$), and the Western-preference standard deviation is $\sigma_b = 0.8$ (SE $0.043$). Against the true values $0.30$, $0.12$, $0.90$, the first two are close, while $\sigma_b$ is about 10% too low. A's own-price elasticity is $-2.8$, almost exactly the true $-2.78$.

![Where demand flows, by diversion ratio, after brand A raises its price by one dollar. The control-function logit (red) allocates the lost orders across the options in proportion to share, sending only about 0.25 to the same-nest sibling B and too much to the outside option; nested (blue) and mixed (olive) recover the high diversion to B, close to the truth (navy).](assets/fig/fig_29_substitution.svg)

### 6.6 The full reconciliation

Place the key products of the four estimators side by side with the truth. The first table reports price sensitivity and WTP. For the truth and for mixed logit, the price coefficient is the mean $\bar\alpha$, and the WTP is $\beta_r/\bar\alpha$, the WTP of a user with the mean price coefficient. In both tables the mixed logit row is printed with two significant digits, which a change of the simulation seed leaves unchanged:

| Estimator | Price coefficient $\alpha$ | Rating WTP (per star) | A own-price elasticity (+\$1) |
|---|---|---|---|
| Truth (DGP) | 0.300 | \$3.00 | -2.78 |
| plain logit (naive) | 0.141 | \$3.93 | -1.78 |
| logit + control function | 0.245 | \$2.82 | -3.00 |
| nested logit | 0.227 | \$2.84 | -3.04 |
| mixed logit (panel SML) | 0.29 | \$2.6 | -2.8 |

The diversion ratios (the proportion of lost orders flowing to each option) after A raises its price by one dollar:

| Estimator | $\to$ outside | $\to$ B (same nest) | $\to$ C | $\to$ D |
|---|---|---|---|---|
| Truth (DGP) | 0.236 | 0.349 | 0.186 | 0.229 |
| plain logit (naive) | 0.315 | 0.256 | 0.194 | 0.235 |
| logit + control function | 0.320 | 0.254 | 0.192 | 0.234 |
| nested logit | 0.291 | 0.321 | 0.175 | 0.213 |
| mixed logit (panel SML) | 0.25 | 0.34 | 0.19 | 0.23 |

The first table looks at price sensitivity: the naive $\alpha = 0.141$ is a severe underestimate, the control function raises it to $0.245$, and mixed logit raises it further to $0.29$, close to the truth of $0.30$. The coefficient and the elasticity need not move together across rows: when $\alpha_i$ varies, users with a high $\alpha_i$ order less often and carry less weight in the elasticity of A (Section 4.5), so a mean of $0.30$ goes with an elasticity of $-2.78$, while a coefficient of $0.245$ common to all gives $-3.00$. The second table looks at the substitution pattern, which is the deeper teaching point. The diversions of the naive and control-function versions of the logit are almost identical: both send only around $0.25$ to the same-nest B, and both send too much, up to $0.32$, to the outside option. This shows that curing endogeneity does not touch IIA at all, and that the two problems are independent of each other. What actually pulls the diversion to B from $0.25$ up to over $0.32$, close to the truth of $0.35$, is nested logit and mixed logit; of the two, mixed logit also comes closest on the outside option, with $0.25$ against the truth of $0.236$.

![Mixed logit recovers the price-sensitivity heterogeneity that plain logit flattened out. The true distribution (navy solid line) N(0.30, 0.12), where 0.12 is the standard deviation, and the mixed logit estimated distribution (olive dashed line) nearly coincide; plain logit gives only a single point, pushed down by endogeneity (gray), and the control function pushes this single point to the right (red), but it is still a single point, blind to the spread within the population.](assets/fig/fig_29_heterogeneity.svg)

The reconciliation of this section can be summarized as follows: on the same data, plain logit is off by more than half on the price coefficient and by more than a third on the own-price elasticity, and is locked by IIA on the substitution pattern; the control function removes the endogeneity bias in the price coefficient but does not touch substitution; nested logit and mixed logit fix substitution, and among them mixed logit additionally recovers price sensitivity together with its population heterogeneity, with elasticities and diversions all close to the truth. The large gaps of the plain logits come from the model specification. The smaller gaps that remain for mixed logit, such as $\sigma_b$ at $0.8$ against $0.90$ and a WTP of $\$2.6$ against $\$3.00$, are mostly sampling error.

### 6.7 Running a choice experiment

This subsection applies Sections 3.6 and 4.6 to a new block of data. The block stands apart from the reconciliation of Section 6.6, and every truth is again known. `05_choice_experiment.R` does all the computing; the seeds are 296701 to 296705 for the single samples and 296711 to 296717 for the simulations. Selva asks 500 respondents to answer 8 tasks each. Every task shows two profiles, and the respondent may also choose neither. A profile has four attributes, drawn independently and with equal probabilities: cuisine (Asian, Western), rating (3.8, 4.2, 4.6 stars), a 30-minute delivery guarantee (no, yes), and price. There are two sets of prices: 10, 13, 16, and 19 dollars in design I, and 16, 19, 22, and 25 dollars in design II. The representative utility is

$$V_{ijt} = 0.45 + 0.20\,\mathrm{western}_{ijt} + 0.90\,\mathrm{rating}_{ijt} + 0.60\,\mathrm{guarantee}_{ijt} - 0.30\,\mathrm{price}_{ijt}.$$

The coefficients of rating and price come from Section 6.1; 0.45 is the average fixed effect of the two Asian brands in Section 6.1, and 0.20 is the amount by which the average of the two Western brands is higher. The true willingness-to-pay is \$2.00 for the guarantee and \$3.00 per star for the rating. The difference in means for the AMCE and its standard error clustered by respondent take only a few lines of code, where `x` is a 0/1 attribute of the profile, `y` is whether the profile was chosen, and `id` is the respondent:

```r
n1 <- sum(x); n0 <- length(x) - n1
m1 <- sum(y * x) / n1; m0 <- sum(y * (1 - x)) / n0
psi <- x * (y - m1) / n1 - (1 - x) * (y - m0) / n0                 # contribution of each row to the estimate
s <- rowsum(psi, id); g <- length(s)
c(est = m1 - m0, se = sqrt(g / (g - 1) * sum(s^2)), se_iid = sqrt(sum(psi^2)))
```

First let tastes be the same for everyone, and draw one sample in each design, with standard errors in parentheses. The true AMCEs come from enumerating the $48 \times 48$ pairs of profiles and are exact.

| Quantity | Truth | Estimate, design I | Estimate, design II |
|---|---|---|---|
| Price coefficient $\alpha$ | 0.300 | 0.310 (0.009) | 0.303 (0.011) |
| Part-worth of the guarantee | 0.600 | 0.636 (0.055) | 0.545 (0.063) |
| WTP for the guarantee | \$2.00 | \$2.05 (0.18) | \$1.80 (0.22) |
| WTP for the rating (per star) | \$3.00 | \$3.05 (0.27) | \$3.12 (0.33) |
| AMCE of the guarantee, design I | 0.107 | 0.109 (0.010) | |
| AMCE of the guarantee, design II | 0.078 | | 0.077 (0.008) |

Over 100,000 replications of each design, the Delta interval for the WTP and the clustered interval for the AMCE both have a coverage of 0.95 at the nominal 95% level. Tastes are exactly the same in the two designs. When all prices are 6 dollars higher, the average probability that a profile is chosen falls from 0.373 to 0.190 and the AMCE of the guarantee is 27% lower with it, while the part-worth and the WTP being estimated are the same numbers in both designs. A reader who sees only the AMCE would conclude that the respondents of design II care less about the guarantee.

Next let tastes differ across people, with the prices of design I: the part-worth of Western is normal with mean 0.20 and standard deviation 0.90, and $\alpha_i$ is lognormal with mean 0.30 and standard deviation 0.12; both standard deviations come from Section 6.1. The coefficient of variation of $\alpha_i$ is 0.4, so by the formula of Section 3.6 the ratio of the means for the guarantee is \$2.00 and the mean of the individual ratios is $2.00 \times (1 + 0.4^2) = 2.32$ dollars. The two-dimensional integral of the mixed logit is computed by Gauss-Hermite quadrature and has no simulation error; the limit of the plain logit is a sum over all pairs of profiles and the distribution of tastes and is exact as well.

| WTP for the guarantee (dollars) | Truth | Limit | Estimate, one sample |
|---|---|---|---|
| plain logit, design I | 2.00 or 2.32 | 2.24 | 1.98 (0.23) |
| plain logit, design II | 2.00 or 2.32 | 2.52 | |
| mixed logit, ratio of the means | 2.00 | 2.00 | 1.74 (0.20) |
| mixed logit, mean of the ratios | 2.32 | 2.32 | 1.98 (0.23) |

The limit of the plain logit equals neither truth, and it changes with the design although tastes have not changed. The cause is the variation in price sensitivity: with only the variation in the taste for Western kept, the limit returns to 2.00 in both designs; with only the variation in $\alpha_i$ kept, the limits are 2.25 and 2.55. The ratio of part-worths is therefore free of the design provided that tastes are specified correctly. The two estimates of the mixed logit in this sample are both low but within 1.5 standard errors of the truth, and their averages over 1,000 samples are 2.0 and 2.3. The standard deviation of the posterior means of the individual $\alpha_i$ across respondents, averaged over the same 1,000 samples, is 0.10, against a true 0.12, which is the shrinkage of Section 4.6.

If $\alpha_i$ is normal, as in Section 6.1, the mean of the individual ratios does not exist. Let $f(0)$ be the density of $\alpha_i$ at zero. Far out, the density of the ratio decays as $\beta_q f(0)/t^2$, like that of a Cauchy distribution with scale $\pi\beta_q f(0)$. Averaging independent Cauchy variables does not reduce their scale, so the average of many ratios is in large samples still approximately Cauchy with this scale; for the guarantee ($\beta_q = 0.60$), the interquartile range is $2\pi\beta_q f(0) = 0.55$ dollars and does not shrink however many people are averaged.

Variation in tastes also changes the standard error of the AMCE. The true AMCE of Western is 0.035. Over 100,000 replications, the 95% interval without clustering covers only 0.91 of the time, and the interval clustered by respondent covers 0.95. When tastes are the same for everyone, the interval without clustering for the AMCE of Western also covers 0.95; when only the price coefficient differs across people, the coverage is still 0.95. The undercoverage therefore comes from the variation in the taste for Western itself: a respondent whose part-worth of Western is above the average is above the average in all eight tasks.

All respondents so far answer truthfully. The next table lets the choices in the survey depart from the market in three places in turn, with tastes the same for everyone, and its columns are exact values for an infinitely large sample; the order probability is the probability that a Western restaurant with 4.2 stars, a guarantee, and a price of 16 dollars is chosen over not ordering.

| Choices in the survey | WTP for the guarantee | Order probability |
|---|---|---|
| Same as the market (truth) | \$2.00 | 0.557 |
| Scale 0.7 times that of the market | \$2.00 | 0.540 |
| Constant higher by 1 | \$2.00 | 0.774 |
| Price coefficient only 0.18 | \$3.33 | 0.896 |

Departures in the scale and in the constant leave the WTP alone and affect only shares; a departure in the price coefficient ruins both, and nothing in the survey itself looks unusual.

Last, pool the survey with market choices. The market sample has 9,600 orders and uses the ratings and prices of the 300 markets of Section 6.1; the brand fixed effects also come from Section 6.1, tastes are the same for everyone (the coefficient of the rating is 0.90, and $\alpha = 0.30$), and $\xi_j$ is left out of utility, so the price is exogenous. The survey uses design I, with a scale 0.7 times that of the market and a constant higher by 1. The two sources share the two coefficients of rating and price, the test has 1 degree of freedom, and what the test examines is that the WTP for the rating is the same in the two sources. The gain in the share of brand A is the rise in its share when A, at the mean rating and mean price of Section 4.5, adds the guarantee without raising its price.

| Quantity | Truth | Market only | Survey only | Pooled |
|---|---|---|---|---|
| WTP for the rating (per star) | \$3.00 | \$2.78 (0.30) | \$3.06 (0.37) | \$2.89 (0.23) |
| WTP for the guarantee | \$2.00 | not identified | \$2.08 (0.24) | \$2.08 (0.24) |
| Relative scale $\kappa$ | 0.7 | | | 0.706 (0.031) |
| Gain in the share of A | 0.104 | not identified | not identified | 0.110 (0.015) |

Pooling makes the WTP for the rating more precise. The WTP for the guarantee does not become more precise, because all the information on the guarantee is in the survey. What pooling really buys is the share: the market gives the level of the shares, the survey gives the part-worth of the guarantee, and $\kappa$ converts the latter to the scale of the market. If the coefficient of the survey is put into the market model without conversion, the limit of the gain in share is 0.069, only two thirds of the truth.

The test does not reject in this sample (statistic 0.34, $p = 0.56$), and its rejection rate over 50,000 replications is 0.05. If the price coefficient of the survey is only 0.18 before the change of scale, the rejection rate rises to more than eight in ten; if the survey departs from the market only in the scale and the constant, as in the table above, but the utility in the market contains $\xi_j$, so that the price is endogenous (Section 6.1), the rejection rate is about three in ten. A rejection therefore does not say that the survey is at fault, and a failure to reject does not guarantee that the market side is sound: with an endogenous price, the pooled estimate of the gain in share is only 0.063 on average, and yet the test fails to reject seven times out of ten.

When the problem is known to lie in the price coefficient of the survey, the two sources can keep price coefficients of their own and share only the rating, which then identifies $\kappa$. The WTP for the guarantee becomes the ratio of the coefficients of guarantee and rating in the survey times the WTP for the rating in the market. In one sample with a distorted price coefficient, the survey alone gives \$3.10 (0.42), pooling with both coefficients shared gives \$3.00 (0.40) and the test rejects ($p = 0.003$), and sharing only the rating gives \$1.80 (0.37), against a truth of \$2.00. The cost is that blaming the price coefficient becomes an assumption: with a single shared coefficient left, the data have no spare information with which to test it.

## 7 Failure modes of identification and robustness

In the simulation the identification assumptions are constructed, but in real research they can fail at any moment.

Misspecifying IIA is the most expensive error in discrete choice, because it is silent. Plain logit always converges and always gives a pretty price coefficient, and you will not receive any error message. Yet the substitution pattern it returns is wrong, and decisions on delisting, mergers, and new-product introduction all depend on the substitution pattern. One diagnostic is the Hausman-McFadden test: re-estimate on a subset of the options, and if $\hat\beta$ differs significantly from the full-set estimate, IIA is rejected. The classical statistic rejects too often in finite samples, however; Section 7 of Chapter 14 gives a version with stacked scores whose rejection rates are close to nominal. A more practical attitude is to treat IIA as a restriction to be relaxed by default: unless there is strong reason to believe the options are genuinely independent of one another, move to nested or mixed logit and plot the substitution pattern for the reader, rather than reporting only the price coefficient.

The nest structure of nested logit is a specification choice by the researcher, and drawing the nests wrong will bias the substitution pattern. There is no uniform answer to the question of which dimension the nests should follow (cuisine, price tier, on- or off-platform); it depends on the dimension along which close-neighbor relationships are strongest. The robust practice is to try several reasonable nest structures and check whether the conclusion is stable. If different partitions give substantively different substitution patterns, the conclusion depends on the partition. Mixed logit does not escape this either, since it too must choose which nest dummies have random coefficients. Beware of one common error: when nested logit is estimated as a regression on market shares, the within-nest share term $\log(s_{j\mid g})$ is endogenous, and failing to instrument it pushes $\lambda$ toward 0 and overstates the within-nest correlation (Section 4.2 of Chapter 30).

The soft spots of mixed logit are at both the identification and computation ends. On identification, the variance parameters must be pinned by rich choice-set and characteristic variation; the repeated choices of a panel additionally provide the correlation of the same person across situations, which usually strengthens identification markedly. Only with single choices and choice sets lacking sufficient variation are the variance terms prone to weak identification and collapse toward zero. On specification, the shape of the taste distribution is chosen by the researcher, and setting the price coefficient $\alpha_i$ to normal will allow a fraction of people to have a negative $\alpha_i$ (the more expensive the more they love to buy), which is unreasonable, so one often switches to lognormal to constrain $\alpha_i$ to be positive, but the tail of the lognormal may in turn give absurd elasticities, and there is no free lunch. On computation, the usual SML retains a simulation bias under a fixed number of draws, so let the number of draws grow with the sample, or use quasi-Monte Carlo to reduce variance, and confirm from multiple starting values that it is not a local solution. An honest paper reports the robustness of the conclusion to changing the distributional assumption and the number of draws, rather than reporting only one good-looking set of estimates.

Handling price endogeneity has its own failure modes. The control function depends on the first-step price equation being correctly specified, an assumption that cannot be tested directly, and if it is misspecified the second step is biased all the same. The validity of the instrument is likewise an assertion at the level of identification, not something a statistical test can prove, and the local cost must truly enter pricing only and not the user's preference for a given order; if a peak season both raises price and boosts the platform's overall popularity, it enters both sides at once and the exclusion restriction breaks. A weak instrument makes the variance of the corrected coefficient explode and pulls the estimate back toward the uncorrected one; if the exclusion restriction is also slightly violated, the bias can be worse than without correction. A first-step partial-F that is too low is a danger signal. Selva's instrument is extremely strong (partial-F 2,351), and real data are often not so lucky, so report the first-step strength honestly.

There are two more easily overlooked checkpoints. One is the definition of the outside option, which determines the "market size," and hence the level of all shares and elasticities; define the market too large or too small, and the outside-option share is distorted accordingly, so the price elasticity is systematically biased. The other is the way income or budget enters, for if price enters utility through $\mathrm{price}/Y_i$ or $\log(Y_i - \mathrm{price})$, the implied substitution and welfare meaning are very different from linear entry, and choosing which requires a mechanistic reason.

Choice experiments (Section 3.6) keep price endogeneity out by design, but they bring failure modes of their own, and four are common. The first is to read the AMCE as a preference or as demand. The AMCE changes with the distribution of the levels of the other attributes, so different AMCEs in two studies, two groups, or two markets need not mean different preferences. The response is to publish the distribution of the levels, to compare groups by marginal means, and to estimate part-worths when the question is willingness-to-pay or shares. The second is to trust the price coefficient of stated choices. Hypothetical bias in the scale and in the constant can be corrected with market choices, whereas a bias in the price coefficient goes straight into the willingness-to-pay, and the standard error gives no warning. The response is to give the choices consequences, or to pool them with market choices and test proportionality. The third is to report a single willingness-to-pay when price sensitivity is dispersed without saying whether it is the ratio of the means, the mean of the ratios, or the median; when the distribution of the price coefficient has mass near zero, the mean of the ratios has no meaning. The fourth is to let the questionnaire stand in for the market. A questionnaire puts the product in front of every respondent, whereas users in the market may not know that the product exists or may never come across it. A share computed from part-worths is therefore the share when everyone knows the product and can always get it, and it needs a separate adjustment before it is used to predict sales.

Stringing these failure modes together, the credibility of discrete choice comes down, in the end, to two things: whether the substitution structure is specified right, and whether exogenous variation in price can be found. IIA tests, multiple nest structures, robustness of the taste distribution, and the strength and exclusion of the instrument are all evidence provided around these two, and none can be replaced by "the model converged and the coefficients are significant."

## 8 Further reading

::: {.readings}
Required reading, in suggested reading order:

- Train (2009, Discrete Choice Methods with Simulation, 2nd ed.). The standard textbook of discrete choice, covering logit, GEV, mixed logit, and simulation estimation in one volume, the authoritative source for all the methods in this chapter; read it first to establish the whole picture.
- McFadden (1974). The origin of conditional logit and RUM; read it to understand where IIA comes from and why it is the restriction to be loosened.
- McFadden and Train (2000, Journal of Applied Econometrics). The universality theorem that mixed logit can approximate any RUM; understand why random coefficients is the most general tool.
- Petrin and Train (2010, Journal of Marketing Research). The standard practice of handling endogeneity with a control function on individual data, the direct source of this chapter's Section 4.2.
- Gentzkow (2007, American Economic Review). An exemplar of discrete choice demand in the context of information goods, demonstrating why the substitution and complementarity structure is the key product.

Further reading:

- Berry (1994, RAND Journal of Economics). The origin of share inversion, connecting the individual choice model to data with only market-level shares, taken up in Chapter 30.
- Nevo (2001, Econometrica). A leading application of random-coefficients logit to market-level data, a mirror image of this chapter's individual version.
- Bhat (2001, Transportation Research Part B). Quasi-Monte Carlo (Halton sequence) simulation for mixed logit, a practical technique for reducing SML variance.
- Small and Rosen (1981, Econometrica). Welfare measurement for discrete choice models, the bridge from log-sum to changes in consumer surplus.
- Conlon and Mortimer (2021, RAND Journal of Economics). A modern treatment and aggregation of diversion ratios, a systematic exposition of the diversion ratio as a core product of demand.
- Green and Srinivasan (1978, Journal of Consumer Research; 1990, Journal of Marketing) and Louviere and Woodworth (1983, Journal of Marketing Research). Two reviews of conjoint analysis, and conjoint analysis based on choices.
- Hainmueller, Hopkins and Yamamoto (2014, Political Analysis). The definition and identification of the average marginal component effect, the source for Section 3.6; Leeper, Hobolt and Tilley (2020) on comparisons between groups and marginal means, Egami and Imai (2019) on interactions between attributes, Bansak et al. (2018) on the number of tasks.
- Huber and Zwerina (1996) and Lenk et al. (1996). The former on efficient designs, the latter on estimating individual part-worths by hierarchical Bayes.
- Becker, DeGroot and Marschak (1964), Ding, Grewal and Liechty (2005), and Ding (2007). From the BDM mechanism to incentive-aligned conjoint analysis; on consequentiality, see Cummings et al. (1997) and Vossler, Doyon and Rondeau (2012).
- Diamond and Hausman (1994), Hausman (2012), and Carson (2012). The debate on whether stated valuations can be used; read the two sides against each other.
- Ben-Akiva et al. (1994) and Hensher, Louviere and Swait (1998). Pooled estimation from market choices and stated choices.
:::

::: {.apa-refs}
- Allcott, H., Braghieri, L., Eichmeyer, S., & Gentzkow, M. (2020). The welfare effects of social media. *American Economic Review, 110*(3), 629-676. https://doi.org/10.1257/aer.20190658
- Bansak, K., Hainmueller, J., Hopkins, D. J., & Yamamoto, T. (2018). The number of choice tasks and survey satisficing in conjoint experiments. *Political Analysis, 26*(1), 112-119. https://doi.org/10.1017/pan.2017.40
- Becker, G. M., DeGroot, M. H., & Marschak, J. (1964). Measuring utility by a single-response sequential method. *Behavioral Science, 9*(3), 226-232. https://doi.org/10.1002/bs.3830090304
- Ben-Akiva, M., Bradley, M., Morikawa, T., Benjamin, J., Novak, T., Oppewal, H., & Rao, V. (1994). Combining revealed and stated preferences data. *Marketing Letters, 5*(4), 335-349. https://doi.org/10.1007/BF00999209
- Berry, S. T. (1994). Estimating discrete-choice models of product differentiation. *The RAND Journal of Economics, 25*(2), 242-262. https://doi.org/10.2307/2555829
- Bhat, C. R. (2001). Quasi-random maximum simulated likelihood estimation of the mixed multinomial logit model. *Transportation Research Part B: Methodological, 35*(7), 677-693. https://doi.org/10.1016/S0191-2615(00)00014-X
- Brynjolfsson, E., Collis, A., & Eggers, F. (2019). Using massive online choice experiments to measure changes in well-being. *Proceedings of the National Academy of Sciences, 116*(15), 7250-7255. https://doi.org/10.1073/pnas.1815663116
- Carson, R. T. (2012). Contingent valuation: A practical alternative when prices aren't available. *Journal of Economic Perspectives, 26*(4), 27-42. https://doi.org/10.1257/jep.26.4.27
- Conlon, C., & Mortimer, J. H. (2021). Empirical properties of diversion ratios. *The RAND Journal of Economics, 52*(4), 693-726. https://doi.org/10.1111/1756-2171.12388
- Cummings, R. G., Elliott, S., Harrison, G. W., & Murphy, J. (1997). Are hypothetical referenda incentive compatible? *Journal of Political Economy, 105*(3), 609-621. https://doi.org/10.1086/262084
- Diamond, P. A., & Hausman, J. A. (1994). Contingent valuation: Is some number better than no number? *Journal of Economic Perspectives, 8*(4), 45-64. https://doi.org/10.1257/jep.8.4.45
- Ding, M. (2007). An incentive-aligned mechanism for conjoint analysis. *Journal of Marketing Research, 44*(2), 214-223. https://doi.org/10.1509/jmkr.44.2.214
- Ding, M., Grewal, R., & Liechty, J. (2005). Incentive-aligned conjoint analysis. *Journal of Marketing Research, 42*(1), 67-82. https://doi.org/10.1509/jmkr.42.1.67.56890
- Egami, N., & Imai, K. (2019). Causal interaction in factorial experiments: Application to conjoint analysis. *Journal of the American Statistical Association, 114*(526), 529-540. https://doi.org/10.1080/01621459.2018.1476246
- Gentzkow, M. (2007). Valuing new goods in a model with complementarity: Online newspapers. *American Economic Review, 97*(3), 713-744. https://doi.org/10.1257/aer.97.3.713
- Green, P. E., & Srinivasan, V. (1978). Conjoint analysis in consumer research: Issues and outlook. *Journal of Consumer Research, 5*(2), 103-123. https://doi.org/10.1086/208721
- Green, P. E., & Srinivasan, V. (1990). Conjoint analysis in marketing: New developments with implications for research and practice. *Journal of Marketing, 54*(4), 3-19. https://doi.org/10.1177/002224299005400402
- Hainmueller, J., Hopkins, D. J., & Yamamoto, T. (2014). Causal inference in conjoint analysis: Understanding multidimensional choices via stated preference experiments. *Political Analysis, 22*(1), 1-30. https://doi.org/10.1093/pan/mpt024
- Hann, I.-H., Hui, K.-L., Lee, S.-Y. T., & Png, I. P. L. (2007). Overcoming online information privacy concerns: An information-processing theory approach. *Journal of Management Information Systems, 24*(2), 13-42. https://doi.org/10.2753/MIS0742-1222240202
- Hausman, J. (2012). Contingent valuation: From dubious to hopeless. *Journal of Economic Perspectives, 26*(4), 43-56. https://doi.org/10.1257/jep.26.4.43
- Hensher, D., Louviere, J., & Swait, J. (1998). Combining sources of preference data. *Journal of Econometrics, 89*(1-2), 197-221. https://doi.org/10.1016/S0304-4076(98)00061-X
- Huber, J., & Zwerina, K. (1996). The importance of utility balance in efficient choice designs. *Journal of Marketing Research, 33*(3), 307-317. https://doi.org/10.1177/002224379603300305
- Leeper, T. J., Hobolt, S. B., & Tilley, J. (2020). Measuring subgroup preferences in conjoint experiments. *Political Analysis, 28*(2), 207-221. https://doi.org/10.1017/pan.2019.30
- Lenk, P. J., DeSarbo, W. S., Green, P. E., & Young, M. R. (1996). Hierarchical Bayes conjoint analysis: Recovery of partworth heterogeneity from reduced experimental designs. *Marketing Science, 15*(2), 173-191. https://doi.org/10.1287/mksc.15.2.173
- Louviere, J. J., & Woodworth, G. (1983). Design and analysis of simulated consumer choice or allocation experiments: An approach based on aggregate data. *Journal of Marketing Research, 20*(4), 350-367. https://doi.org/10.1177/002224378302000403
- McFadden, D. (1974). Conditional logit analysis of qualitative choice behavior. In P. Zarembka (Ed.), *Frontiers in econometrics* (pp. 105-142). Academic Press.
- McFadden, D. (2001). Economic choices. *American Economic Review, 91*(3), 351-378. https://doi.org/10.1257/aer.91.3.351
- McFadden, D., & Train, K. (2000). Mixed MNL models for discrete response. *Journal of Applied Econometrics, 15*(5), 447-470. <https://doi.org/10.1002/1099-1255(200009/10)15:5%3C447::AID-JAE570%3E3.0.CO;2-1>
- Miller, K. M., Hofstetter, R., Krohmer, H., & Zhang, Z. J. (2011). How should consumers' willingness to pay be measured? An empirical comparison of state-of-the-art approaches. *Journal of Marketing Research, 48*(1), 172-184. https://doi.org/10.1509/jmkr.48.1.172
- Nevo, A. (2001). Measuring market power in the ready-to-eat cereal industry. *Econometrica, 69*(2), 307-342. https://doi.org/10.1111/1468-0262.00194
- Petrin, A., & Train, K. (2010). A control function approach to endogeneity in consumer choice models. *Journal of Marketing Research, 47*(1), 3-13. https://doi.org/10.1509/jmkr.47.1.3
- Small, K. A., & Rosen, H. S. (1981). Applied welfare economics with discrete choice models. *Econometrica, 49*(1), 105-130. https://doi.org/10.2307/1911129
- Train, K. E. (2009). *Discrete choice methods with simulation* (2nd ed.). Cambridge University Press. https://doi.org/10.1017/CBO9780511805271
- Vossler, C. A., Doyon, M., & Rondeau, D. (2012). Truth in consequentiality: Theory and field evidence on discrete choice experiments. *American Economic Journal: Microeconomics, 4*(4), 145-171. https://doi.org/10.1257/mic.4.4.145
- Wertenbroch, K., & Skiera, B. (2002). Measuring consumers' willingness to pay at the point of purchase. *Journal of Marketing Research, 39*(2), 228-241. https://doi.org/10.1509/jmkr.39.2.228.19086
:::
