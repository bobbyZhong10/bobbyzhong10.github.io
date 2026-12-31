---
title: "Quick Reference & Tools"
subtitle: "Formula Cards, a Method Decision Tree, and a Cross-Software Command Map"
seriesline: "Foundations of Information Systems Economics · Chapter 37"
series: "Foundations of Information Systems Economics: Empirical Methods for Information Systems Economics"
sidebartitle: "Foundations of Information Systems Economics"
sidebarsub: "Empirical Methods for Information Systems Economics"
chapterlabel: "Chapter 37 · Quick Reference & Tools"
---

## Introduction

The moment you actually need a reference sheet is usually not before an exam, but after the regression has already run. Should the standard errors be clustered by user, by store, or by market? Can an event study with staggered treatment still be run as plain TWFE? When the instrument is weak, which interval is still trustworthy? The results on the screen usually arrive faster than these questions, and they readily tempt you to write down a conclusion on the spot. This chapter sits on your desk for one reason: to make you pause once more at that moment.

Here you look up methods by research question first, not commands by software menu. The formula cards help you check the estimand and the notation; the decision tree starts from your goal, your data structure, and where the identifying variation comes from, and points you to the relevant chapter; the R, Python, and Stata command tables answer "how do I run this"; and the pitfalls checklist presses the harder question: "why might this implementation still be wrong?" Every card and every exit of the tree names its chapter and section, so that you can go straight back to the source. For a marketplace experiment, for instance, the path does not stop at a difference in means: it reminds you of interference, switchback designs, and the rollout estimand. For AI adoption, it will not let you treat access, use, and workflow redesign as one and the same treatment.

The danger of a reference sheet comes precisely from its convenience. A formula has no room for the full institutional background, a command will not check the exclusion restriction for you, and a decision tree cannot decide on your behalf whether parallel trends is credible. So what this chapter offers is an entry point and a set of signposts for the way back, not a verdict on which method to use: once you have a candidate, return to the corresponding chapter and check the economic model, the identifying assumptions, the estimation details, and the failure modes.

The prose of this chapter uses a uniform notation: individuals are $i$, products $j$, markets or time $t$, firms $f$, cohorts $g$; potential outcomes are written $Y_i(d)$, treatment is $D_i$, the instrument is $Z_i$, covariates are $X_i$, and the propensity score is $e(x)$. If this chapter does its job, it will not help you pick a fashionable method faster; it will help you discover faster that the question in front of you has not yet been clearly defined.

## 1 Formula Cards

Each card gives one core method: its name, the key formula, and a one-line gloss; the "Chapter N §x.y" at the end of the label is the source. Formulas are in English and LaTeX throughout, and the cards are grouped by the book's five Parts. A card only restates the theorems and results of the section it cites, and assumption labels (such as M.1 or A5) keep that chapter's own numbering; for the conditions and limits under which a formula holds, go back to the section named on the card. The card formulas keep the notation of the chapter they cite (the Robinson card's $z_i$ and $x_i$, for example) rather than being forced into the uniform notation above.

### Part I Microeconomic Foundations

Part I consists of theory chapters: the main text works through its hand calculations and simulation demonstrations in base R (Chapter 6 adds `igraph` for its network statistics), with no dedicated estimation package. The cards below give the primitives that the later chapters on identification and structural estimation borrow again and again.

::: {.theorem data-label="Consumer duality (Roy / Shephard / the four duality identities) · Chapter 1 §3.3 to §3.4"}
$$x_\ell(p, w) = -\frac{\partial v(p, w)/\partial p_\ell}{\partial v(p, w)/\partial w}, \qquad \frac{\partial e(p, \bar u)}{\partial p_\ell} = h_\ell(p, \bar u)$$

$$e(p, v(p, w)) = w, \qquad h_\ell(p, \bar u) = x_\ell(p, e(p, \bar u))$$

In words: when $u$ is continuous and C.3 holds (Theorem 4), $v$ and $e$ are inverses of each other at fixed prices; add C.4(b), and the price slope of $e$ is Hicksian demand $h$, while the price slope of $v$, divided by $-\partial v/\partial w$, is Walrasian demand $x$ (Theorem 5, a local result).
:::

::: {.theorem data-label="Slutsky equation · Chapter 1 §3.5"}
$$\underbrace{\frac{\partial x_\ell(p, w)}{\partial p_k}}_{\text{total}} = \underbrace{\frac{\partial h_\ell(p, \bar u)}{\partial p_k}}_{\text{substitution}}\; \underbrace{-\; x_k(p, w)\,\frac{\partial x_\ell(p, w)}{\partial w}}_{\text{income}}$$

In words: with $u$ continuous and C.3 and C.4(b) in force (Theorem 6), the price slope of demand splits into a substitution term and an income term; if $h$ is continuously differentiable, the observable Slutsky matrix $S(p, w)$ equals the Hessian of $e$, so it is symmetric and negative semidefinite, with $S(p, w)\,p = 0$.
:::

::: {.theorem data-label="Welfare measures CV / EV · Chapter 1 §4.1"}
$$\mathrm{CV} = e(p^1, u^0) - e(p^1, u^1) = e(p^1, u^0) - w, \qquad \mathrm{EV} = e(p^0, u^0) - e(p^0, u^1) = w - e(p^0, u^1)$$

In words: CV, EV, and $\Delta\mathrm{CS}$ (the loss in consumer surplus) are all signed as losses, positive for a price increase; Mas-Colell, Whinston and Green use the opposite convention, signing them as gains, negative for a price increase (see Mas-Colell, Whinston and Green 1995, Section 3.I, equations (3.I.1) and (3.I.2)); CV is priced at the new prices and EV at the old ones. With $u$ continuous, C.3 and C.4(b) holding, and only $p_1$ changing (Theorem 10), CV and EV are areas under Hicksian demand; for a normal good, $\mathrm{EV} \leq \Delta\mathrm{CS} \leq \mathrm{CV}$ for price increases and decreases alike, the ordering reverses for an inferior good, and with no income effect the three are equal.
:::

::: {.theorem data-label="Arrow-Pratt risk aversion · Chapter 1 §4.3"}
$$A(w) = -\frac{u''(w)}{u'(w)}, \qquad \pi(w) \approx \tfrac{1}{2}A(w)\operatorname{Var}(\widetilde\varepsilon)$$

In words: within expected utility (U.1, U.2, Theorem 15), requiring at every $x$ that $A(x; u_2) \geq A(x; u_1)$ is equivalent to requiring that, for any distribution of payoffs, the certainty equivalent under $u_2$ be no higher than under $u_1$ (Theorem 16); for a small zero-mean risk $\widetilde\varepsilon$, the premium is roughly half of $A(w)$ times the variance.
:::

::: {.theorem data-label="Rational inattention yields a logit · Chapter 1 §4.5"}
$$\mathcal{P}_j = \frac{\mathcal{P}^0_j \exp(v_j/\lambda_{\mathrm{info}})}{\sum_k \mathcal{P}^0_k \exp(v_k/\lambda_{\mathrm{info}})}$$

In words: when information is measured by mutual information (the expected fall in the entropy of the decision maker's beliefs about the state) at a unit cost $\lambda_{\mathrm{info}}$, the probability of choosing $j$ in each state is a logit weighted by the unconditional choice probabilities $\mathcal{P}^0_j$ (see Matějka and McKay 2015); $\mathcal{P}^0_j$ is set by the decision maker's own optimization, so the logit's constants are $\ln\mathcal{P}^0_j$ and cannot all be set to zero; with equal $\mathcal{P}^0_j$ the formula reduces to the ordinary multinomial logit, and as $\lambda_{\mathrm{info}} \to 0$ it returns to choice under full information. The same section has three more cards: present bias, limited attention, and reference dependence.
:::

::: {.theorem data-label="Nash equilibrium · Chapter 2 §3.2"}
$$u_i(s_i^*, s_{-i}^*) \geq u_i(s_i, s_{-i}^*) \quad \text{for all } s_i,\ \text{all } i$$

In words: every player's strategy is a best response to the others', so no one has an incentive to deviate unilaterally; in a finite game (G.1(a)), an equilibrium is guaranteed to exist once mixed strategies are allowed (Theorem 2), and a continuous game under G.2 has a pure-strategy equilibrium (Chapter 2 §3.3, Theorem 3).
:::

::: {.theorem data-label="Repeated-game cooperation threshold (grim trigger) · Chapter 2 §4.1"}
$$\frac{R}{1-\delta} \geq T + \frac{\delta P}{1-\delta} \quad\Longleftrightarrow\quad \delta \geq \frac{T - R}{T - P}$$

In words: when $T > R > P$, the punishment profile is a Nash equilibrium of the stage game, and play is repeated infinitely often (G.3), grim trigger is an SPE if and only if the discounted value of cooperating forever is at least that of defecting once and then being punished forever (Theorem 16), so the cooperation threshold is set by the ratio of the temptation to the severity of punishment; the folk theorem (G.1(a), G.3, Theorem 17) says that, in two-player games or in games with more players that satisfy a dimensionality condition, any feasible payoff profile strictly above the minmax is the average payoff of some SPE when $\delta$ is large enough.
:::

::: {.theorem data-label="VCG mechanism · Chapter 3 §3.6"}
$$t_i = \max_{a}\sum_{j \neq i} v_j'(a) \;-\; \sum_{j \neq i} v_j'(a^*)$$

In words: with quasilinear private values (Theorem 8), each agent pays the externality it imposes on everyone else, so private self-interest and total social welfare differ only by a constant that is independent of the agent's own report, and truthful reporting becomes a (weakly) dominant strategy, at the price of a budget that is in general not balanced (the revelation principle guarantees that we need only study direct mechanisms with truthful reporting, Chapter 3 §3.5, Theorem 6).
:::

::: {.theorem data-label="Statistical discrimination and error rates · Chapter 3 §3.9"}
$$w_A(\tilde\theta) = (1 - \gamma_A)\,\kappa_A + \gamma_A\,\tilde\theta, \quad \gamma_A = \frac{\sigma_\theta^2}{\sigma_\theta^2 + \sigma_{\nu,A}^2}; \qquad \mathrm{FPR} = \frac{\pi}{1 - \pi}\cdot\frac{1 - \mathrm{PPV}}{\mathrm{PPV}}\cdot(1 - \mathrm{FNR})$$

In words: when ability and test noise are normal and competing employers pay expected ability, group membership enters the wage through two channels: with equal reliability in the two groups, the group with the lower prior mean gets $1 - \gamma$ times the difference in means less at every score (the mean channel); the group whose test is less precise has a flatter wage line, shrunk toward its group mean (the precision channel) (see Phelps 1972; Aigner and Cain 1977). The formula on the right is an identity for $0 < \pi < 1$ and $\mathrm{PPV} > 0$: when two groups have the same PPV but different base rates $\pi$, FPR and FNR cannot both be equal unless $\mathrm{PPV} = 1$ (see Chouldechova 2017). Kleinberg, Mullainathan and Raghavan (2017) prove a related result about average scores: if the score is calibrated within both groups, base rates differ, and prediction is not perfect, the average score of the actual positives and the average score of the actual negatives cannot both be equal across the two groups.
:::

::: {.theorem data-label="Revenue equivalence and the Myerson reserve · Chapter 3 §4.1 to §4.3"}
$$b(v) = \frac{n-1}{n}\, v, \qquad \Psi(r^\ast) = r^\ast - \frac{1 - F(r^\ast)}{f(r^\ast)} = 0$$

In words: with risk-neutral bidders and independent private values (I.1, I.2), if the Bayesian Nash equilibria of two auctions give each bidder the same probability of winning at every profile of values and give the lowest type the same expected utility, the two earn the same expected revenue (Theorem 12); when the seller values the object at zero, the virtual value $\Psi$ is increasing, and bidders are symmetric (I.1'), a second-price or first-price auction with reserve price $r^\ast$ maximizes revenue, and $r^\ast$ does not depend on the number of bidders (Theorem 13). With values uniform on $[0, 1]$, the left formula is the symmetric equilibrium bid in a first-price auction without a reserve price (Theorem 11), and $r^\ast = 1/2$.
:::

::: {.theorem data-label="Lerner index / monopoly markup · Chapter 4 §2"}
$$\underbrace{p(q) + q\,\frac{dp}{dq}}_{MR} = \underbrace{c'(q)}_{MC}, \qquad \frac{p - c'}{p} = \frac{1}{\lvert\mathcal{E}\rvert}$$

In words: under D.1 (Theorem 1), the monopolist sets marginal revenue equal to marginal cost, and at the monopoly price the Lerner index equals the reciprocal of the absolute price elasticity of demand (not a causal relation); with positive marginal cost, demand is elastic there; this inverse-elasticity relation is the starting point for recovering markups from demand in Chapter 31.
:::

::: {.theorem data-label="The monopsony markdown · Chapter 4 §3.7"}
$$\mathrm{MRP} = w(L) + L\,w'(L), \qquad \frac{\mathrm{MRP} - w}{w} = \frac{1}{\mathcal{E}_{Lw}}$$

In words: an employer facing an upward-sloping labor supply $w(L)$ must raise the pay of everyone already employed to hire one more unit, so the markdown (with the wage in the denominator) equals the inverse of the labor supply elasticity that this employer faces, the mirror image of Theorem 1 of Chapter 4; the gap measured against the MRP is $1/(1 + \mathcal{E}_{Lw})$, and the two must not be mixed up. In an online labor market the supply elasticity that requesters face is about 0.1 (see Dube, Jacobs, Naidu and Suri 2020), so by the static rule the wage is only 9.1% of the MRP.
:::

::: {.theorem data-label="Cournot and Bertrand · Chapter 4 §4.1 to §4.2"}
$$\text{Cournot}:\ p'(Q^\ast)\,Q^\ast/n + p(Q^\ast) = c,\ \ p(Q^\ast) > c \qquad\qquad \text{Bertrand}:\ p_1 = p_2 = c$$

In words: the dimension of competition determines market power. With a common marginal cost $c$ (D.2), Cournot competition in quantities has a pure-strategy equilibrium under D.1 and O.1, and the symmetric equilibrium price is above $c$ and, as $n \to \infty$, tends to $c$ (Theorem 7); in Bertrand competition in prices with a homogeneous product and $c > 0$, the unique equilibrium is $p_1 = p_2 = c$ (Theorem 8, the Bertrand paradox). Capacity constraints, product differentiation, or repeated play can push price back up.
:::

::: {.theorem data-label="Output elasticities, revenue shares, and the markup ratio · Chapter 5 §3.1"}
$$\frac{r_j z_j}{c(r, y)} = \frac{\mathcal{E}_{yj}}{\sum_k \mathcal{E}_{yk}}, \qquad \mathcal{E}_{yj} = \mathcal{M}\, s_j$$

In words: with competitive input markets and flexible inputs (P.2(a) and P.3 of Chapter 1), cost shares are relative output elasticities (Theorem 1); the revenue share $s_j$ is the elasticity scaled down by the markup ratio $\mathcal{M} = p/mc$ (Theorem 2, which applies Theorem 14 of Chapter 1 to each flexible input); under constant returns the shares sum to $1/\mathcal{M}$, and the factor-share benchmark $\mathcal{E}_{yj} = s_j$ is only the special case $\mathcal{M} = 1$. The ratio of elasticity to share is the same $\mathcal{M}$ for every flexible input, so a test for an excess return to IT compares this ratio for IT with the one for labor and does not need to know $\mathcal{M}$.
:::

::: {.theorem data-label="The task model: automation and new tasks · Chapter 5 §3.3"}
$$s_{\mathrm{L}} = N - I, \qquad \frac{d\ln w}{dI} = \underbrace{\ln\frac{w}{\gamma(I)} - \ln\frac{r_{\mathrm{K}}}{\gamma_{\mathrm{K}}}}_{\text{productivity}} \;-\; \underbrace{\frac{1}{N - I}}_{\text{displacement}}$$

In words: with an elasticity of substitution of 1 across tasks, fixed factor supplies, and every automatable task given to machines (T.4, $I \le \tilde I$) (Theorem 4), the labor share is determined only by the fraction of tasks that labor still performs; automation (a higher $I$) does not reduce output, and the direction of the wage depends on whether the productivity effect or the displacement effect is larger, so with so-so machines (a low $\gamma_{\mathrm{K}}$) the wage can fall; new tasks (a higher $N$) raise output, the wage, and the labor share when $r_{\mathrm{K}}/\gamma_{\mathrm{K}} > w/\gamma(N)$ (see Acemoglu and Restrepo 2018).
:::

::: {.theorem data-label="Multitask incentives and delegation · Chapter 5 §4.3"}
$$\boldsymbol\beta^\ast = (\mathbf{I} + A\,\mathbf{C}\Sigma)^{-1}\nabla B, \qquad \text{delegate} \iff b \leq b_{\mathrm{del}} = \frac{1}{\sqrt{12}}$$

In words: in the multitask LEN setting (FM.3) (Theorem 7), the optimal incentive on each task depends at once on the measurement noise of all tasks, $\Sigma$, and on how the costs of effort interact, $\mathbf{C}$; with separable costs and uncorrelated measurement noise, each task reduces to Theorem 5 of Chapter 3, and when the tasks are substitutes in cost, noise in a hard-to-measure task can lower the incentive on an easy-to-measure one. With a state uniform on $[0, 1]$, a subordinate with bias $b$, and cheap-talk reports (FM.4) (Theorem 8, using Theorem 10 of Chapter 3), delegation is strictly better whenever reports can still carry information ($b < 1/4$); delegation is optimal if and only if the bias does not exceed the standard deviation of the state, $1/\sqrt{12} \approx 0.289$ (see Holmström and Milgrom 1991; Dessein 2002).
:::

::: {.theorem data-label="Network games and the key player · Chapter 6 §3.1 to §3.2"}
$$\mathbf{e}^\ast = \frac{a}{c}\,(\mathbf{I} - \zeta\mathbf{G})^{-1}\mathbf{1} = \frac{a}{c}\,\mathbf{b}(\zeta), \qquad \zeta = \frac{\eta}{c}, \quad \zeta\rho(\mathbf{G}) < 1$$

In words: the linear-quadratic network game with local complementarity between neighbors (NW.1) has a unique interior equilibrium when $\zeta\rho(\mathbf{G}) < 1$, and each player's equilibrium effort is proportional to her Bonacich centrality $\mathbf{b}(\zeta)$ (Theorem 1 (i)); removing user $i$ lowers total effort by $(a/c)\,b_i^2/m_{ii}$ ($m_{ii}$ is a diagonal element of $(\mathbf{I} - \zeta\mathbf{G})^{-1}$), and the user with the largest intercentrality is the key player, who need not be the one with the most ties (Theorem 1 (ii); see Ballester, Calvó-Armengol and Zenou 2006). Centrality is fragile to missing ties: on Linnet, the simulated network of Chapter 6, deleting 30% of the ties at random leaves an average Spearman correlation of only 0.365 between the Bonacich ranking and that of the full network (Chapter 6 §3.1).
:::

::: {.theorem data-label="Bass diffusion and threshold contagion · Chapter 6 §3.3"}
$$F(t) = \frac{1 - e^{-(p_{\mathrm{inn}} + q_{\mathrm{imi}})t}}{1 + (q_{\mathrm{imi}}/p_{\mathrm{inn}})\,e^{-(p_{\mathrm{inn}} + q_{\mathrm{imi}})t}}, \qquad t^\ast = \frac{\ln(q_{\mathrm{imi}}/p_{\mathrm{inn}})}{p_{\mathrm{inn}} + q_{\mathrm{imi}}}$$

In words: when every non-adopter's hazard is $p_{\mathrm{inn}} + q_{\mathrm{imi}}F(t)$ (NW.2), the adoption rate peaks in the interior if and only if $q_{\mathrm{imi}} > p_{\mathrm{inn}}$, and the peak comes before half the market has adopted (Theorem 2, see Bass 1969); $q_{\mathrm{imi}}$ lumps together every force that grows with the adopted share and is not an estimate of influence. Under a deterministic threshold rule (NW.3), behavior spreads through the whole network if and only if no nonempty set outside the seeds has cohesion greater than $1 - \bar s$ (Theorem 3, with the definition of cohesion from Morris 2000); complex contagion, which needs several neighbors to adopt at once, spreads through clustered local ties.
:::

::: {.theorem data-label="Public goods: the Samuelson condition, neutrality, and warm glow · Chapter 6 §4.3"}
$$\sum_i \mathrm{MRS}_i = 1 \ \ (\text{Samuelson}), \qquad z^\ast = \frac{w(\nu + n\psi)}{n(1 - \nu + \psi) + \nu}$$

In words: in the Nash equilibrium of voluntary contributions every contributor has $\mathrm{MRS}_i = 1$, so when someone contributes and $n \geq 2$, $\sum_i \mathrm{MRS}_i > 1$, the condition on the left fails, and the good is underprovided; transferring time among contributors, when no one loses more than her original contribution, leaves the public good and everyone's consumption unchanged (Theorem 8, CA.4; see Bergstrom, Blume and Varian 1986). The formula on the right is the symmetric equilibrium for $n$ identical users, each with $w$ hours and utility $(1 - \nu)\ln(w - z_i) + \nu\ln Z + \psi\ln z_i$, where $Z = \sum_j z_j$ is the public good, $\nu$ its weight, and $\psi\ln z_i$ the warm-glow term: as the group grows, the contribution per person tends to a positive floor $w\psi/(1 - \nu + \psi)$, while under pure altruism ($\psi = 0$) it goes to zero at the rate $1/n$ (see Andreoni 1990).
:::

### Part II Econometric Core

Part II is the machinery of estimation and inference: every downstream reduced-form and structural method draws on the M-estimation, sandwich variances, clustering, GMM, panel methods, and nonparametric smoothing collected here. Part II writes estimation as minimization: an objective to be maximized (such as a log-likelihood) enters with a minus sign. Where a chapter maximizes a log-likelihood directly, as Chapter 14 does, the objective and the score have the opposite sign.

::: {.theorem data-label="The M-estimation framework · Chapter 7 §3.1"}
$$\hat\theta = \arg\min_{\theta \in \Theta} Q_n(\theta), \qquad Q_n(\theta) = \frac{1}{n}\sum_{i=1}^n q(w_i,\theta), \qquad q_{MLE}(w,\theta) = -\ln f(w;\theta)$$

$$\hat\theta_{GMM} = \arg\min_\theta\ \bar g_n(\theta)'\, W\, \bar g_n(\theta), \qquad \bar g_n(\theta) = \frac{1}{n}\sum_{i=1}^n g(w_i, \theta)$$

In words: OLS, NLS, Poisson PML, and MLE differ only in the per-observation loss $q$, while GMM is a quadratic form in sample moments, and all of them are extremum estimators; MLE and GMM are developed in Chapters 8 and 9. Identification requires the population objective $Q_0(\theta) = \mathbb{E}[q(w,\theta)]$ to have a unique minimum (M.1, Chapter 7 §3.2); under misspecification $\hat\theta$ converges to the pseudo-true value picked by $q$ itself, $\theta_*$, not to a structural parameter.
:::

::: {.theorem data-label="Asymptotic normality and the sandwich · Chapter 7 §3.4"}
$$\sqrt{n}(\hat\theta - \theta_0) \xrightarrow{d} \mathcal{N}\big(0,\ A_0^{-1} B_0 A_0^{-1}\big), \qquad A_0 = \mathbb{E}[\nabla^2_\theta q(w,\theta_0)], \quad B_0 = \mathbb{E}[s(w,\theta_0)\,s(w,\theta_0)']$$

In words: under M.1 to M.3 (Theorem 3), with $s = \nabla_\theta q'$ the score, the bread is the curvature and the filling is the noise in the score. The variance collapses only when $B_0 = \sigma^2 A_0$, and the model's default standard errors are right only then, so report the sandwich by default.
:::

::: {.theorem data-label="NLS · Chapter 7 §3.5"}
$$\hat\theta = \arg\min_\theta \tfrac{1}{2}\sum_{i=1}^n \big(y_i - m(x_i,\theta)\big)^2, \qquad A_0 = \mathbb{E}[\nabla_\theta m'\nabla_\theta m], \quad B_0 = \mathbb{E}[\varepsilon^2\,\nabla_\theta m'\nabla_\theta m]$$

In words: following the convention of Theorem 4, take $q = (y - m(x,\theta))^2/2$; only then do the $A_0$ and $B_0$ above hold. Under NLS.1 and NLS.2 the estimator is consistent and asymptotically normal, and only when homoskedasticity (NLS.3) is added does $B_0 = \sigma^2 A_0$ hold (Theorem 4); with a misspecified mean it converges to the value that minimizes $\mathbb{E}[(\mathbb{E}[y \mid x] - m(x,\theta))^2]$, namely $\theta_*$, and inference needs the sandwich with the sample Hessian as bread (Theorem 5).
:::

::: {.theorem data-label="Poisson PML · Chapter 7 §3.7"}
$$q(w,\theta) = \exp(x'\theta) - y\,x'\theta, \qquad A_0 = \mathbb{E}[\exp(x'\theta_0)\,xx'], \quad B_0 = \mathbb{E}[\mathrm{Var}(y \mid x)\,xx']$$

In words: as long as $\mathbb{E}[y \mid x] = \exp(x'\theta_0)$ (PML.1, PML.2), the estimator is consistent with no assumption on the variance at all, and $y$ need not be a count (Theorem 7). Use it for non-negative outcomes with many zeros; the coefficients of a log(1+y) regression change with the units of measurement (Chapter 7 §3.8).
:::

::: {.theorem data-label="Two-step M-estimation · Chapter 7 §3.6"}
$$\mathrm{Avar}\big(\sqrt n(\hat\theta - \theta_0)\big) = A_0^{-1}\,\mathrm{Var}\big(s_i(\theta_0,\gamma_*) + \Gamma_0\,\psi_i(\gamma_*)\big)\,A_0^{-1}, \qquad \Gamma_0 = \mathbb{E}[\nabla_\gamma s(w,\theta_0,\gamma_*)]$$

In words: under TS.1 to TS.3, the first step's estimation error $\psi_i$ enters the second step's filling through $\Gamma_0$ (Theorem 6); when $\Gamma_0 = 0$ you may treat $\hat\gamma$ as known; otherwise, use this correction or bootstrap the whole two-step procedure.
:::

::: {.theorem data-label="Count models: the negative binomial and two processes · Chapter 7 §3.9"}
$$s(w,\theta,\eta^2) = \frac{\mu - y}{1 + \eta^2\mu}\,x, \qquad \mathbb{E}_{\mathrm{ZI}}[y \mid x] = \Lambda(x'\kappa)\,\mu$$

In words: the left formula is the score of the negative binomial regression (NB2, with variance $\mu + \eta^2\mu^2$ and $\mu = \exp(x'\theta)$), which differs from the Poisson score only by a weight that depends on $x$; under PML.1 and PML.2, whatever the value of $\eta^2$ and the shape of the variance, the negative binomial regression estimates the same $\theta_0$ as PPML, and only the precision changes (Theorem 9). NB1, whose variance is proportional to the mean, does not have this property and needs the whole distribution to be correctly specified. The right formula is the conditional mean of the zero-inflated model (see Lambert 1992), where $\Lambda(x'\kappa)$ is the probability that the unit enters the count process and $\mu = \exp(x'\beta)$; the zero-inflated model, too, needs the whole count distribution to be correctly specified, and for a variable that enters both parts, the effect on the mean equals neither coefficient. When a binary treatment $D$ is randomly assigned and independent of the other covariates, the coefficient of $D$ in PPML converges to the log ratio of the average outcomes of the two groups even if the mean is not exponential (Theorem 10 (i)).
:::

::: {.theorem data-label="MLE and the information matrix equality · Chapter 8 §3.3"}
$$A_0 = B_0 \equiv I(\theta_0), \qquad \sqrt{n}(\hat\theta_{MLE} - \theta_0) \xrightarrow{d} \mathcal{N}\big(0,\ I(\theta_0)^{-1}\big)$$

In words: taking $q = -\ln f$, under ML.1 to ML.3 the conditional information matrix equality collapses the sandwich to $I(\theta_0)^{-1}$ (Theorem 3); this is the variance bound for a class of moment estimators, and the CMLE attains it (Chapter 8 §3.4). That efficiency requires the whole conditional distribution to be correctly specified.
:::

::: {.theorem data-label="QMLE · Chapter 8 §3.6"}
$$\theta_* = \arg\min_\theta\ \mathbb{E}\big[\mathrm{KL}\big(f_0(\cdot \mid x) \,\Vert\, f(\cdot \mid x;\theta)\big)\big], \qquad \sqrt n(\hat\theta - \theta_*) \xrightarrow{d} \mathcal{N}(0, A_*^{-1}B_*A_*^{-1})$$

In words: with a misspecified likelihood, the MLE estimates the pseudo-true value closest in the KL sense, and in general $A_* \neq B_*$; the only valid variance is the sandwich with the sample Hessian as bread, the LM test must take its robust form, and LR is no longer asymptotically $\chi^2$ (Chapter 8 Theorem 6). Poisson is the happy case: with a correctly specified conditional mean it remains consistent (Chapter 7 §3.7).
:::

::: {.theorem data-label="The testing trinity Wald / LR / LM · Chapter 8 §3.5"}
$$\mathrm{W} = \frac{(\hat\theta - \theta^{\circ})^2}{\widehat{\mathrm{Var}}(\hat\theta)}, \qquad \mathrm{LR} = 2(\ell_u - \ell_r), \qquad \mathrm{W},\ \mathrm{LR},\ \mathrm{LM} \xrightarrow{d} \chi^2_\nu$$

In words: the W above is the single-restriction form ($\nu = 1$, with null value $\theta^{\circ}$); under ML.1 to ML.3, TR.1, and $H_0$, the three statistics share the same asymptotic distribution and local power (Theorem 5 (i)); with a misspecified likelihood only the sandwich Wald and the robust LM remain valid, and LR fails (Theorem 5 (ii)). Wald is not invariant to reparameterization, so when the parameterization is in doubt use LR (Chapter 10 §4.1).
:::

::: {.theorem data-label="Sample selection and the inverse Mills ratio · Chapter 8 §3.10"}
$$\mathbb{E}[y_i \mid z_i, r_i = 1] = x_i'\beta + \rho\,\lambda(z_i'\gamma), \qquad \lambda(a) = \frac{\phi(a)}{\Phi(a)}$$

In words: when the outcome is recorded only for units with $r_i = 1$, and the unit's own choice is correlated with the error of the outcome, under SEL.1 the conditional mean in the recorded sample contains an extra term $\rho\,\lambda(z_i'\gamma)$, where $\lambda$ is the inverse Mills ratio; when $\rho \neq 0$, OLS without this term has omitted-variable bias (Theorem 11, see Heckman 1979). The two-step method first runs a probit on all units and then OLS of $y_i$ on $x_i$ and $\lambda(z_i'\hat\gamma)$ on the recorded units, with standard errors that account for the first step (Theorem 12). Without an excluded variable that enters only the selection equation, $\rho$ and $\beta$ are told apart only by the curvature of $\lambda$.
:::

::: {.theorem data-label="GMM and efficient weighting · Chapter 9 §3.3"}
$$\mathrm{Avar}\big(\sqrt n(\hat\theta - \theta_0)\big) = (D_0'WD_0)^{-1}D_0'WS_0WD_0(D_0'WD_0)^{-1}, \qquad W = S_0^{-1}:\ (D_0'S_0^{-1}D_0)^{-1}$$

In words: the sandwich under GMM.1 to GMM.3 (Theorem 2) minus $(D_0'S_0^{-1}D_0)^{-1}$ is positive semidefinite, with equality at $W = S_0^{-1}$; two-step GMM computes $\hat S$ from a first-step estimate and attains this bound (Theorem 3). $D_0$ is the Jacobian of the moment conditions and $S_0$ their covariance.
:::

::: {.theorem data-label="Hansen J test · Chapter 9 §3.4"}
$$J = n\,\bar g_n(\hat\theta^{(2)})'\,\hat S^{-1}\,\bar g_n(\hat\theta^{(2)}) \xrightarrow{d} \chi^2_{r-k}$$

In words: with more moments than parameters ($r > k$), it tests whether the moment conditions are mutually compatible (Theorem 4); it can only detect contradictions and has no power when the moments are all wrong yet still agree on one value of $\theta$. Use the Windmeijer correction for two-step standard errors (Chapter 9 §3.5), and switch to the S confidence set under weak moments (Chapter 9 §3.6).
:::

::: {.theorem data-label="Classical minimum distance · Chapter 9 §3.7"}
$$\hat\theta_{MD} = \arg\min_\theta\ \big(\hat\pi - h(\theta)\big)'\hat\Sigma_\pi^{-1}\big(\hat\pi - h(\theta)\big), \qquad \sqrt n(\hat\theta_{MD} - \theta_0) \xrightarrow{d} \mathcal{N}\big(0, (D_0'\Sigma_\pi^{-1}D_0)^{-1}\big)$$

In words: first estimate the reduced form $\hat\pi$, then find the structural parameters whose $h(\theta)$ comes closest to it; under MD.1 and MD.2 the optimal weight gives the smallest variance, the residual quadratic form is a $\chi^2_{r-k}$ overidentification test (Theorem 7); when the moment conditions that give $\hat\pi$ and the same moment conditions with $h(\theta)$ substituted in both satisfy the conditions of Theorem 3, the estimator is asymptotically equivalent to the corresponding two-step GMM (Theorem 8, Chapter 9 §3.8). $\hat\Sigma_\pi$ must be the full variance of $\hat\pi$.
:::

::: {.theorem data-label="Delta method · Chapter 10 §3.2"}
$$\sqrt{n}\big(g(\hat\theta) - g(\theta_0)\big) \xrightarrow{d} \mathcal{N}\big(0,\ \nabla g(\theta_0)'\, \Sigma\, \nabla g(\theta_0)\big)$$

In words: when $g$ is continuously differentiable at the truth with a nonzero gradient, a first-order Taylor expansion gives standard errors for derived quantities such as ratios, elasticities, and WTP; when the denominator is near zero (the Fieller problem), the approximation breaks down and you should switch to a Fieller interval.
:::

::: {.theorem data-label="Cluster-robust variance and the Moulton factor · Chapter 10 §3.4"}
$$\hat V^{CR} = (X'X)^{-1} \left( \sum_{g=1}^{G} X_g'\, \hat u_g\, \hat u_g'\, X_g \right) (X'X)^{-1}, \qquad \sqrt{1 + (\bar n - 1)\,\rho}$$

In words: adding the within-cluster cross-covariances back into the filling of the sandwich corrects the understatement that the iid assumption causes when the regressors and the errors are both positively correlated within clusters; when the regressor varies only at the cluster level, the Moulton factor is the multiple by which within-cluster correlation inflates the standard error. The asymptotics are in the number of clusters $G$, not the number of observations; with few clusters, use $t(G-1)$, CR2, or the wild cluster bootstrap (Chapter 10 §4.2).
:::

::: {.theorem data-label="HAC (Newey-West) · Chapter 10 §3.5"}
$$\hat\Omega^{HAC} = \sum_{t} \hat u_t^2\, x_t x_t' + \sum_{\ell=1}^{L} \omega_\ell \sum_{t=\ell+1}^{T} \hat u_t \hat u_{t-\ell}\big(x_t x_{t-\ell}' + x_{t-\ell} x_t'\big),\quad \omega_\ell = 1 - \frac{\ell}{L+1}$$

In words: the time-series counterpart of clustering, which uses Bartlett triangular weights to add several lagged autocovariances to the variance estimate and so handles serial correlation and heteroskedasticity.
:::

::: {.theorem data-label="2SLS and its robust variance · Chapter 11 §3.3"}
$$\hat\beta_{2SLS} = (\hat{\mathbf{X}}'\hat{\mathbf{X}})^{-1}\hat{\mathbf{X}}'\mathbf{y}, \qquad \widehat{\mathrm{Avar}} = (\hat{\mathbf{X}}'\hat{\mathbf{X}})^{-1}\Big(\sum_i\hat\varepsilon_i^2\hat{\mathbf{x}}_i\hat{\mathbf{x}}_i'\Big)(\hat{\mathbf{X}}'\hat{\mathbf{X}})^{-1}$$

In words: under 2SLS.1 and 2SLS.2 it is consistent and asymptotically normal, and the residual $\hat\varepsilon_i = y_i - \mathbf{x}_i'\hat\beta_{2SLS}$ uses the original regressors, not the fitted values (Theorem 3); under homoskedasticity (2SLS.3), it is the most efficient among estimators that use linear combinations of $\mathbf{z}_i$ as instruments. With weak instruments, 2SLS is pulled toward OLS, so switch to the Anderson-Rubin set (Chapter 11 §3.5).
:::

::: {.theorem data-label="SUR and FGLS · Chapter 11 §3.6"}
$$\hat\beta_{FGLS} = \Big(\sum_{i=1}^n\mathbf{X}_i'\hat\Omega^{-1}\mathbf{X}_i\Big)^{-1}\sum_{i=1}^n\mathbf{X}_i'\hat\Omega^{-1}\mathbf{y}_i$$

In words: under SGLS.1 and SGLS.2 FGLS is consistent and asymptotically equivalent to GLS with known $\Omega$, and its variance takes the fully robust form; under the homoskedasticity-type conditions of Theorem 6 (iv), it is more efficient than equation-by-equation OLS. When $\hat\Omega$ is diagonal or every equation has the same regressors, FGLS is equation-by-equation OLS (Theorem 7).
:::

::: {.theorem data-label="System 2SLS, 3SLS, and system GMM · Chapter 11 §3.7"}
$$\hat\beta = \arg\min_\beta\ \Big(\sum_i \mathbf{Z}_i'(\mathbf{y}_i - \mathbf{X}_i\beta)\Big)'\,W\,\Big(\sum_i \mathbf{Z}_i'(\mathbf{y}_i - \mathbf{X}_i\beta)\Big), \qquad W = S_0^{-1}$$

In words: under SIV.1 to SIV.3 system GMM is consistent, the variance is smallest at $W = S_0^{-1}$, and under SIV.5, 3SLS is exactly that efficient GMM (Theorem 8). The price is contagion: when one equation is misspecified, 3SLS is generally inconsistent for all parameters, while 2SLS on a correctly specified equation stays consistent (Chapter 11 §3.8).
:::

::: {.theorem data-label="FE, RE, and FD · Chapter 12 §3.3"}
$$\hat\beta_{FE}:\ \ddot Y_{it}\ \text{on}\ \ddot X_{it}, \qquad \hat\beta_{RE}:\ Y_{it} - \hat\varphi\bar Y_i\ \text{on}\ (1 - \hat\varphi,\ X_{it} - \hat\varphi\bar X_i), \qquad \hat\beta_{FD}:\ \Delta Y_{it}\ \text{on}\ \Delta X_{it}$$

In words: FE is consistent under FE.1 (strict exogeneity) and FE.2 without restricting the correlation between $\alpha_i$ and the regressors, and its standard errors are clustered by unit (Theorem 3); RE additionally requires $\mathbb{E}[\alpha_i \mid \mathbf{X}_i] = \mathbb{E}[\alpha_i]$ (RE.1, Chapter 12 §3.2). When only contemporaneous exogeneity holds and the series, net of the time-constant component of the regressors, are stationary and weakly dependent (no unit root in the idiosyncratic error), the inconsistency of FE is $O(1/T)$, while that of FD does not vanish as $T$ grows (Theorem 4, Chapter 12 §3.4).
:::

::: {.theorem data-label="Mundlak (CRE) and the robust Hausman test · Chapter 12 §3.6"}
$$Y_{it}\ \text{on}\ (1, X_{it}, \bar X_i):\ \text{coefficient on } X_{it} = \hat\beta_{FE}, \qquad H_0:\ \xi = 0$$

In words: in pooled OLS or RE on $(1, X_{it}, \bar X_i)$, the coefficient on $X_{it}$ numerically equals the FE estimate (Theorem 5, Chapter 12 §3.5); the cluster-robust Wald test that the coefficient on $\bar X_i$ satisfies $\xi = 0$ is $\chi^2_k$ under RE.1 and FE.2 whether or not RE.3 holds; this is the robust Hausman test (Theorem 7 (ii)). The classical version needs all of RE.1 to RE.3 and FE.2.
:::

::: {.theorem data-label="Nickell bias · Chapter 13 §3.2"}
$$T \cdot \mathrm{plim}_{N \to \infty}(\hat\rho_{FE} - \rho) \to -(1+\rho) \qquad (T \to \infty)$$

In words: under NK.1, within-demeaning mixes the error into the lagged term, so the FE estimate of persistence has a downward bias of order $1/T$ that does not vanish as $N$ grows (Theorem 2); through correlation, the coefficients on the other covariates in the model are biased as well. For bias-corrected FE see Chapter 13 §3.8.
:::

::: {.theorem data-label="Arellano-Bond and Blundell-Bond · Chapter 13 §3.5"}
$$\text{difference GMM}:\ \mathbb{E}[Y_{i,t-s}\,\Delta\varepsilon_{it}] = 0,\ s \geq 2 \qquad \text{system GMM}:\ \mathbb{E}[\Delta Y_{i,t-1}(\alpha_i + \varepsilon_{it})] = 0$$

In words: first-difference to remove $\alpha_i$, then use deep lagged levels as instruments (DC.1, AB.1, Chapter 13 §3.3); when $\rho$ is close to 1, the instruments are weak, and system GMM adds moment conditions in levels, which rest on BB.1 (the initial deviation from the long-run level is uncorrelated with $\alpha_i$); when BB.1 fails and $\rho \neq 0$, system GMM is generally inconsistent, while difference GMM is unaffected (Theorem 5).
:::

::: {.theorem data-label="The Windmeijer correction and instrument proliferation · Chapter 13 §3.4"}
$$\hat V_c = \hat V_2 + \hat D_W\hat V_2 + \hat V_2\hat D_W' + \hat D_W\hat V_1\hat D_W', \qquad J = N\,\bar g_N(\hat\rho^{(2)}_{AB})'\,\hat S^{-1}\,\bar g_N(\hat\rho^{(2)}_{AB})$$

In words: the usual two-step variance treats $\hat S$ as known and is too small in finite samples, and the Windmeijer correction adds the term that arises because $\hat S$ depends on the one-step estimate (Theorem 4; the general formula is in Chapter 9 §3.5); $m_2$ should be insignificant and $m_1$ significantly negative. With $r \geq N$ instruments, a one-step fit gives $J = N$ regardless of the data, and the two-step $J$ is at most $N$ (Chapter 13 §3.6), so collapse the instruments and report their number.
:::

::: {.theorem data-label="Panel VAR, Granger causality, and impulse responses · Chapter 13 §3.9"}
$$\mathbf{V}_{it} = \mathbf{A}_1\mathbf{V}_{i,t-1} + \cdots + \mathbf{A}_p\mathbf{V}_{i,t-p} + \boldsymbol\alpha_i + \boldsymbol\lambda_t + \boldsymbol\varepsilon_{it}$$

$$\mathbf{V}_{it} = \boldsymbol\mu_{it} + \sum_{h=0}^{\infty}\boldsymbol\Psi_h\,\boldsymbol\varepsilon_{i,t-h}, \qquad \boldsymbol\varepsilon_{it} = \mathbf{B}\mathbf{e}_{it}, \qquad \mathbf{B}\mathbf{B}' = \boldsymbol\Sigma$$

In words: each variable has its own equation, with the lags of all variables on the right-hand side (see Holtz-Eakin, Newey and Rosen 1988). Under VAR.1 and a rank condition, GMM equation by equation on the differenced system, with levels two or more periods back as instruments, is consistent; FE has a bias of order $1/T$, which also enters the cross coefficients (Theorem 9). When the lags of one variable improve the prediction of another beyond what the past of the second already gives, the first is said to Granger-cause the second (see Granger 1969); Granger causality and causal effects do not imply each other (Theorem 10). The matrices $\boldsymbol\Psi_h$ follow from $\mathbf{A}_1, \ldots, \mathbf{A}_p$ (when $p = 1$, $\boldsymbol\Psi_h = \mathbf{A}_1^h$), and the impulse responses to the structural shocks $\mathbf{e}_{it}$ are $\boldsymbol\Psi_h\mathbf{B}$; SV.1 makes $\mathbf{B}$ lower triangular, that is, the shock of a later variable does not affect an earlier variable in the same period. When the errors of the equations are correlated, another ordering gives other responses, and the second moments of the errors cannot test the ordering (Theorem 11), so the case for an ordering has to rest on institutions.
:::

::: {.theorem data-label="APE and interaction terms · Chapter 14 §3.3"}
$$\widehat{\mathrm{APE}}_j = \frac{1}{n}\sum_{i=1}^n F'(X_i'\hat\beta)\,\hat\beta_j, \qquad \frac{\partial^2 P(x)}{\partial x_j\,\partial x_{j'}} = \beta_{jj'}F'(x'\beta) + (\beta_j + \beta_{jj'}x_{j'})(\beta_{j'} + \beta_{jj'}x_j)\,F''(x'\beta)$$

In words: probit and logit coefficients are meaningful only up to a scale normalization; what is comparable is the APE (consistent under BR.1 and BR.2, Theorem 3); the cross-partial effect is generally nonzero even when $\beta_{jj'} = 0$, its sign can change with $x$, and its significance cannot be read off the $\beta_{jj'}$ coefficient's $z$ statistic.
:::

::: {.theorem data-label="Control function and IV probit · Chapter 14 §3.5"}
$$\Pr(Y_i = 1 \mid X_i, Z_i, v_i) = \Phi\big((X_i'\beta + \beta_D D_i + \rho v_i)/\sigma_e\big), \qquad \mathrm{ASF}(x, d) = \Phi(x'\beta + \beta_D d)$$

In words: under CF.1 and CF.2, first run the first-stage OLS of a continuous $D_i$ and keep the residual $\hat v_i$, then add it to the probit: this consistently estimates the scaled coefficients, and the $\hat v_i$ term's $t$ statistic tests exogeneity; the APE comes from averaging the ASF over $\hat v_i$ and differentiating (Theorem 5).
:::

::: {.theorem data-label="FE logit and incidental parameters · Chapter 14 §3.8"}
$$\Pr(Y_{i2} = 1 \mid Y_{i1} + Y_{i2} = 1, X_{i1}, X_{i2}, \alpha_i) = \Lambda\big((X_{i2} - X_{i1})'\beta\big)$$

In words: conditioning on $\sum_t Y_{it}$ removes $\alpha_i$, and the conditional MLE is consistent for fixed $T$, but the APE is not identified (Theorem 8); the dummy-variable MLE that treats $\alpha_i$ as parameters is inconsistent for fixed $T$, and when $N$ and $T$ grow at the same rate it has a bias of order $1/T$ that can be corrected analytically (Theorem 9). When only the APE is needed, CRE probit works (Chapter 14 §3.7).
:::

::: {.theorem data-label="The check function and QR asymptotics · Chapter 15 §3.3"}
$$\rho_\tau(u) = \big(\tau - \mathbf{1}\{u < 0\}\big)\,u, \qquad \sqrt{n}\big(\hat\beta(\tau) - \beta(\tau)\big) \xrightarrow{d} \mathcal{N}\big(0,\ A_0(\tau)^{-1}B_0(\tau)A_0(\tau)^{-1}\big)$$

$$A_0(\tau) = \mathbb{E}\big[f_{Y \mid X}(X_i'\beta(\tau) \mid X_i)\,X_iX_i'\big], \qquad B_0(\tau) = \tau(1 - \tau)\,\mathbb{E}[X_iX_i']$$

In words: QR is M-estimation with the check function as loss and is asymptotically normal under QR.1 to QR.4; the bread $A_0(\tau)$ is the density-weighted Jacobian of the expected score, not $\mathbb{E}[\nabla^2 q]$ (the check function's second derivative is zero almost everywhere), and the density is low in the tails, so tail quantiles are estimated imprecisely (Theorem 3); under misspecification the QR coefficient is the density-weighted best linear approximation (Chapter 15 §3.4).
:::

::: {.theorem data-label="QTE and rank invariance · Chapter 15 §3.5"}
$$\mathrm{QTE}(\tau) = F_{Y(1)}^{-1}(\tau) - F_{Y(0)}^{-1}(\tau)$$

In words: under random assignment (QTE.1) it is identified by the difference of the two groups' marginal quantiles, and under selection on observables (QTE.2) by propensity-score weighting; it is a shift of the distribution, and reading it as the individual effect for the units ranked at $\tau$ also requires rank invariance (QTE.3), without which only sign results (Theorem 5) and bounds on the distribution of individual effects remain.
:::

::: {.theorem data-label="RIF regression and unconditional quantile effects · Chapter 15 §3.6"}
$$\mathrm{RIF}(Y;\tau) = F_Y^{-1}(\tau) + \frac{\tau - \mathbf{1}\{Y \leq F_Y^{-1}(\tau)\}}{f_Y(F_Y^{-1}(\tau))}$$

In words: the expectation of the RIF is exactly the quantile; under RIF.1 and RIF.2 the UQPE is the difference in mean RIF between the two groups of the binary policy variable $W_i$ (in Chapter 15, whether a merchant uses FBM), and when $W_i$ is independent of $X_i$, the OLS coefficient of the RIF on $(1, W_i, X_i)$ is the UQPE (Theorem 6). The conditional QR coefficient answers a different question.
:::

::: {.theorem data-label="Kernel regression (Nadaraya-Watson / local linear) · Chapter 16 §3.1 to §3.3"}
$$\hat m(x_0) = \frac{\sum_{i} y_i\, K\!\big(\frac{x_0 - x_i}{h}\big)}{\sum_{i} K\!\big(\frac{x_0 - x_i}{h}\big)}, \qquad \min_{a, b}\ \sum_{i} K\!\Big(\frac{x_0 - x_i}{h}\Big)\,\big(y_i - a - b\,(x_i - x_0)\big)^2$$

In words: a distance-decaying weighted local average, or local weighted least squares, estimates the whole curve $m(x) = \mathbb{E}[y \mid x]$, with the bandwidth $h$ as the smoothing knob; local linear corrects the boundary bias of Nadaraya-Watson.
:::

::: {.theorem data-label="Bias-variance and the optimal bandwidth · Chapter 16 §3.2"}
$$\text{Bias} \approx \frac{h^2}{2}\, m''(x_0)\!\int\! u^2 K(u)\, du, \quad \text{Var} \approx \frac{1}{nh}\, \frac{\sigma^2}{f(x_0)}\!\int\! K(u)^2 du, \quad h^\ast \propto n^{-1/5}$$

In words: the two formulas hold at an interior point for the local linear fit (for Nadaraya-Watson the bias formula holds only where the density of $x$ is flat), with $\sigma^2 = \mathrm{Var}(y \mid x)$ constant and $f$ the density of $x$; the bias grows with $h^2$ and the variance is of order $1/(nh)$, so the MSE is U-shaped, and the optimal one-dimensional rate $n^{-4/5}$ is slower than the parametric $n^{-1}$; at the optimal bandwidth, the bias and the standard deviation are of the same order, so you must undersmooth or correct the bias explicitly for the confidence interval to cover correctly (Chapter 16 §4.1 to §4.2).
:::

::: {.theorem data-label="Robinson partially linear (double residual) · Chapter 16 §4.3"}
$$y_i - \mathbb{E}[y_i \mid x_i] = \beta\,\big(z_i - \mathbb{E}[z_i \mid x_i]\big) + \varepsilon_i, \qquad \sqrt{n}\,(\hat\beta - \beta) \xrightarrow{d} \mathcal{N}(0, V)$$

In words: partial out the nuisance function $g(x)$ nonparametrically, then regress one set of residuals on the other to estimate the $\beta$ of interest, so that the slow convergence of $g$ does not drag down $\beta$'s $\sqrt{n}$ rate. Here $V = \mathbb{E}[\varepsilon^2 e_z^2]/(\mathbb{E}[e_z^2])^2$ and $e_z = z - \mathbb{E}[z \mid x]$; the result assumes $\mathbb{E}[\varepsilon \mid x, z] = 0$, $\mathbb{E}[e_z^2] > 0$, and first-step estimates of $\mathbb{E}[y \mid x]$ and $\mathbb{E}[z \mid x]$ whose errors vanish faster than $n^{-1/4}$. This double-residual regression is precisely the forerunner of DML in Chapter 26.
:::

### Part III Causal Identification Toolbox

Part III gives one family of estimands per module and is the workhorse of reduced-form causal research. The identifying assumptions all concern counterfactuals and are mostly untestable, so the cards give only the expressions that state the results.

::: {.theorem data-label="Selection-bias decomposition · Chapter 17 §3.1"}
$$\underbrace{\mathbb{E}[Y_i(1) \mid D_i = 1] - \mathbb{E}[Y_i(0) \mid D_i = 0]}_{\text{observed difference}} = \underbrace{\mathbb{E}[Y_i(1) \mid D_i = 1] - \mathbb{E}[Y_i(0) \mid D_i = 1]}_{\text{ATT}} + \underbrace{\mathbb{E}[Y_i(0) \mid D_i = 1] - \mathbb{E}[Y_i(0) \mid D_i = 0]}_{\text{selection bias}}$$

In words: the naive difference in group means equals the ATT plus a selection-bias term. The latter is the difference the two groups would show in the untreated state anyway; it can be nonzero even when treatment effects are homogeneous, and randomization exists precisely to set it to zero.
:::

::: {.theorem data-label="Strong ignorability (unconfoundedness + overlap) · Chapter 17 §3.4 to §3.5"}
$$\{Y_i(1), Y_i(0)\} \perp D_i \mid X_i, \qquad 0 < e(X_i) < 1, \quad e(X) \equiv \Pr(D = 1 \mid X)$$

In words: after controlling for $X$, treatment is independent of the potential outcomes (everything that affects both adoption and outcome is in $X$), and every type of unit has a positive probability of being in either treatment state; the former is untestable, the latter can be checked.
:::

::: {.theorem data-label="IPW and AIPW (doubly robust) · Chapter 17 §4.4 to §4.5"}
$$\hat\tau_{HT} = \frac{1}{N} \sum_i \frac{D_i Y_i}{\hat e(X_i)} - \frac{1}{N} \sum_i \frac{(1 - D_i) Y_i}{1 - \hat e(X_i)}$$

$$\hat\tau_{AIPW} = \frac{1}{N} \sum_{i} \left\{ \hat\mu_1(X_i) - \hat\mu_0(X_i) + \frac{D_i\,(Y_i - \hat\mu_1(X_i))}{\hat e(X_i)} - \frac{(1 - D_i)\,(Y_i - \hat\mu_0(X_i))}{1 - \hat e(X_i)} \right\}$$

In words: IPW reconstructs the two counterfactual means by weighting with the inverse of the probability of being observed; AIPW adds an outcome model $\hat\mu_d$ on top and is consistent as long as either the propensity-score model or the outcome model is correctly specified (doubly robust).
:::

::: {.theorem data-label="Entropy balancing · Chapter 17 §4.7"}
$$\min_{\{w_i\}} \sum_{i:\,D_i = 0} w_i \ln w_i \quad \text{s.t.} \quad \sum_{i:\,D_i = 0} w_i X_{ik} = \bar X_{D=1,k}\ \ (k = 1, \ldots, \dim(X_i)), \qquad \sum_{i:\,D_i = 0} w_i = 1$$

In words: solve directly for weights $w_i$ on the control units so that each weighted control mean equals the adopters' mean, and among the weights that satisfy the constraints pick the most even set (see Hainmueller 2012); the dual solution $w_i \propto \exp(\boldsymbol\lambda' X_i)$ belongs to the same family as the ATT IPW weights under a logit propensity score, and the two differ only in how the parameter is set. Under the conditions of Theorem 2, its weights differ from those of just-identified CBPS only by a constant factor; balance comes from the construction of the weights and does not rely on the CIA, so when the CIA fails the effect estimate can still be biased.
:::

::: {.theorem data-label="Research-design checklist · Chapter 18 §2.1, §3.3, §4.3"}
$$\mathcal D=\{\text{unit},\text{treatment},\text{version},\text{timing},\text{exposure},\text{outcome},\text{population},\text{assignment}\}$$

In words: before running a regression, fix the eight design objects, and in particular distinguish assignment, actual adoption, and algorithmic exposure; when adding a control, recheck whether the estimand has changed and whether the variable is realized after treatment.
:::

::: {.theorem data-label="The marginal effect in the linear interaction model · Chapter 18 §3.10, §4.9"}
$$Y_i = \beta_0 + \beta_1 D_i + \beta_2 X_i + \beta_3 D_iX_i + \varepsilon_i$$

$$\widehat{\mathrm{Var}}(\hat\beta_1 + \hat\beta_3 x) = \hat V_{11} + x^2\,\hat V_{33} + 2x\,\hat V_{13}$$

In words: the effect of the treatment at $x$ (the marginal effect) is $\beta_1 + \beta_3 x$, and $\beta_1$ is only the effect at $x = 0$; the separate terms $D_i$ and $X_i$ must both stay in the model (see Brambor, Clark and Golder 2006), and the variance must not leave out the covariance $\hat V_{13}$. When $X_i$ is a pre-treatment characteristic and the treatment is randomly assigned with a probability that does not vary with $X_i$, the line is the best linear approximation to the conditional effect $\tau(x)$; when the distribution of $X_i$ differs between the two groups and $\mu_0(x) = \mathbb{E}[Y_i(0) \mid X_i = x]$ is not linear, then even if the effect is the same at every $x$, $\beta_3$ is generally not zero (Theorem 5). Randomizing the treatment identifies how the effect differs across types of units, not what changing $X_i$ would do (Theorem 4).
:::

::: {.theorem data-label="Missing data: the combining rules of multiple imputation · Chapter 18 §3.11, §4.10"}
$$\bar\beta_1 = \frac{1}{L}\sum_{l=1}^{L}\hat\beta_1^{(l)}, \qquad V_{\mathrm{tot}} = \bar V_{\mathrm{w}} + (1 + 1/L)\,V_{\mathrm{b}}$$

In words: complete the missing covariate $L$ times, analyze each completed dataset as usual, and average the estimates; the total variance is the average of the variance estimates, $\bar V_{\mathrm{w}}$, plus the sample variance of the estimates across the completed datasets, $V_{\mathrm{b}}$, multiplied by $1 + 1/L$ (Theorem 8, see Rubin 1987). Multiple imputation rests on A6 (given the recorded variables, whether a value is recorded is unrelated to the missing value, and the recording probability is positive) and on a correctly specified imputation model that includes the outcome; A6 cannot be tested. The condition for complete-case regression is different: with a correctly specified conditional mean, complete-case regression is consistent when, given the regressors, whether a value is recorded is unrelated to the outcome, even if missingness depends on the values that were not recorded (Theorem 6 (i)).
:::

::: {.theorem data-label="Prediction-powered rectification · Chapter 19 §3.3"}
$$\widehat\theta_{PPI}=\widehat\theta_{pred,all}+\big(\widehat\theta_{gold,labeled}-\widehat\theta_{pred,labeled}\big)$$

In words: a large volume of machine predictions supplies precision when they are informative (with nearly uninformative predictions, basic PPI is even wider than gold-only, and PPI++ is needed), and a random gold sample estimates the bias between prediction and truth in the target estimating equation; the expression above is the estimator for linear regression, and in general the rectifier is built inside the estimating equation. Validity comes from the validation design, not from treating model accuracy as a guarantee of unbiasedness.
:::

::: {.theorem data-label="IV assumptions and Wald / LATE · Chapter 20 §3.4"}
$$\beta_{IV} = \frac{\mathbb{E}[Y_i \mid Z_i = 1] - \mathbb{E}[Y_i \mid Z_i = 0]}{\mathbb{E}[D_i \mid Z_i = 1] - \mathbb{E}[D_i \mid Z_i = 0]} = \mathbb{E}\big[Y_i(1) - Y_i(0) \mid \text{complier}\big]$$

In words: under the four conditions of relevance, random assignment, exclusion, and monotonicity, the Wald ratio (reduced form divided by first stage) identifies the LATE for the complier subpopulation, and only relevance is directly testable.
:::

::: {.theorem data-label="MTE (marginal treatment effect) · Chapter 20 §3.6"}
$$D_i = \mathbf{1}\{U_{D,i} \leq P(Z_i)\}, \qquad \Delta^{MTE}(u) = \mathbb{E}\big[Y_i(1) - Y_i(0) \mid U_{D,i} = u\big]$$

$$\text{ATE} = \int_0^1 \Delta^{MTE}(u)\, du, \qquad \text{ATT} = \int_0^1 \Delta^{MTE}(u)\, \omega_{ATT}(u)\, du$$

In words: the MTE is the effect for the marginal population whose "resistance" $U_D = u$ sits exactly at the threshold; ATE, ATT, LATE, and OLS are all integrals of it with different weights, and $P(Z)$ needs enough support to trace out the whole curve.
:::

::: {.theorem data-label="IV with covariates: saturated 2SLS and κ weighting · Chapter 20 §3.8"}
$$\begin{aligned}
&\beta_{\mathrm{sat}} = \sum_x \omega_{\mathrm{sat}}(x)\, \text{LATE}(x), \\
&\omega_{\mathrm{sat}}(x) = \\
&\quad \frac{\Pr(X_i = x)\, q(x)\big(1 - q(x)\big)\, \text{FS}(x)^2}{\sum_{x'} \Pr(X_i = x')\, q(x')\big(1 - q(x')\big)\, \text{FS}(x')^2}
\end{aligned}$$

In words: when the instrument is as good as random only given covariates $X_i$ (A3, A5) and $X_i$ takes finitely many values, 2SLS saturated in $X_i$ is a convex average of the cell-level complier effects $\text{LATE}(x)$, with weights tilted toward cells where the encouragement share $q(x)$ is close to one half and the first stage is large (Theorem 1, first shown by Angrist and Imbens 1995). It generally differs from the LATE of all compliers, which κ weighting identifies (Theorem 2, first in Abadie 2003). When $X_i$ enters only linearly, unless $\mathbb{E}[Z_i \mid X_i]$ happens to be a linear function of $X_i$, the estimate can fall outside every $\text{LATE}(x)$ (see Blandhol et al. 2026).
:::

::: {.theorem data-label="Testable implications of the LATE assumptions · Chapter 20 §3.9"}
$$f_{11}(y) - f_{10}(y) \geq 0, \qquad f_{00}(y) - f_{01}(y) \geq 0$$

In words: $f_{dz}(y)$ is the sub-density of $Y_i$ in the cell $D_i = d$, $Z_i = z$; random assignment, exclusion, and monotonicity (A2 to A4) together imply that both differences are nonnegative, since they are the sub-densities of the compliers' $Y_i(1)$ and $Y_i(0)$ (Theorem 3, Kitagawa 2015). A negative complier density anywhere rejects the conjunction of the three assumptions; the assumptions can fail even when every inequality holds, so a non-rejection is not evidence that they hold.
:::

::: {.theorem data-label="2×2 DiD · Chapter 21 §3.1"}
$$\Delta_{DD} = \big(\mathbb{E}[Y_{i2} \mid D_i = 1] - \mathbb{E}[Y_{i1} \mid D_i = 1]\big) - \big(\mathbb{E}[Y_{i2} \mid D_i = 0] - \mathbb{E}[Y_{i1} \mid D_i = 0]\big) = ATT$$

In words: the before-after change in the treated group minus the contemporaneous change in the control group identifies the ATT under parallel trends (A1), no anticipation (A2), and SUTVA (A3) (Theorem 1), and each of the three assumptions blocks one source of bias.
:::

::: {.theorem data-label="Goodman-Bacon decomposition · Chapter 21 §4.3"}
$$\mathrm{plim}\; \hat\beta_{TWFE} = VWATT + VWCT - \Delta ATT$$

In words: in a staggered design, the static TWFE estimate is exactly a weighted average of all the 2×2 comparisons, with non-negative weights summing to one (Theorem 5); the $\Delta ATT$ term comes from the forbidden comparison that uses already-treated units as controls, and when effects grow over time it systematically pulls the estimate down or even flips its sign.
:::

::: {.theorem data-label="Group-time ATT and CS / SA / BJS · Chapter 21 §3.6"}
$$ATT(g,t) = \mathbb{E}\big[Y_t - Y_{g-\kappa-1} \mid G = g\big] - \mathbb{E}\big[Y_t - Y_{g-\kappa-1} \mid C = 1\big]$$

In words: under A2', A3, A4, and the never-treated version of parallel trends (A5), the group-time effect is identified, and under A5' the control group becomes the not-yet-treated units (Theorem 2); $\kappa$ is the number of anticipation periods allowed. CS estimates cell by cell and then aggregates with transparent weights, Sun-Abraham uses a saturated interaction regression, and BJS fits the fixed effects on untreated observations only and then imputes the counterfactual, with an implicit parallel trends assumption that covers the whole pre-period (Chapter 21 §4.5).
:::

::: {.theorem data-label="HonestDiD (Rambachan-Roth) · Chapter 21 §6.9"}
$$\big|(b_{e+1} - b_e) - (b_e - b_{e-1})\big| \leq M, \qquad \big|b_{e+1} - b_e\big| \leq \bar M \max_{s \leq -2} \big|b_{s+1} - b_s\big|$$

In words: instead of assuming that parallel trends holds exactly, it restricts the counterfactual trend difference $b_e$ to a smoothness (SD) or relative-magnitudes (RM) set and gives robust intervals that are uniformly valid over that set; the $M$ or $\bar M$ at which the interval first includes zero is the breakdown value. Report both, and state the yardstick each uses (Chapter 21 §7).
:::

::: {.theorem data-label="Fuzzy DiD and Wald-DID · Chapter 22 §3.1"}
$$W_{DID} = \frac{DID_Y}{DID_D}, \qquad DID_R = \mathbb{E}(R_{11}) - \mathbb{E}(R_{10}) - \big[\mathbb{E}(R_{01}) - \mathbb{E}(R_{00})\big]$$

In words: under A1 to A4, $W_{DID}$ is a weighted combination of the switchers' effects in the treatment and control groups, and it equals $\mathrm{LATE}_{sw}$ only when A5 (equal switcher effects in the two groups) or A6 (a stable control-group treatment rate) is added (Theorem 1). A4 requires the effect for the incumbent treated to be stable over time and is often violated.
:::

::: {.theorem data-label="Wald-TC and Wald-CIC · Chapter 22 §3.3 to §3.4"}
$$W_{TC} = \frac{\mathbb{E}(Y_{11}) - \mathbb{E}\big(Y_{10} + \delta_{D_{10}}\big)}{\mathbb{E}(D_{11}) - \mathbb{E}(D_{10})}, \qquad W_{CIC} = \frac{\mathbb{E}(Y_{11}) - \mathbb{E}\big[Q_{D_i}(Y_i) \mid S_i = 1, T_i = 0\big]}{\mathbb{E}(D_{11}) - \mathbb{E}(D_{10})}$$

In words: the yardstick is taken within groups defined by baseline treatment status, so A4 is no longer needed. Under A1, A2, A3', and A6, $W_{TC} = \mathrm{LATE}_{sw}$ (Theorem 2); under A1, A2, A6, A7, and A8, $W_{CIC} = \mathrm{LATE}_{sw}$ and the LQTE is identified too (Theorem 3). When A6 fails, only the TC or CIC bounds remain (Theorem 4).
:::

::: {.theorem data-label="Dose DiD: ATT(d|d) and ACRT · Chapter 22 §3.5"}
$$\mathrm{ATT}(d \mid d) = \mathbb{E}[\Delta Y \mid D = d] - \mathbb{E}[\Delta Y \mid D = 0], \qquad \frac{\partial\, \mathbb{E}[\Delta Y \mid D = d]}{\partial d} = \mathrm{ACRT}(d \mid d) + \frac{\partial\, \mathrm{ATT}(d \mid d')}{\partial d'}\Big|_{d' = d}$$

In words: A9 (each dose group's $Y(0)$ moves in parallel with the zero-dose group's) identifies the height of the dose-response curve; the slope of the curve still contains a selection bias, and identifying $\mathrm{ACRT}(d)$ requires strong parallel trends (A10) (Theorem 5). In a two-period dose design, TWFE puts negative weights on treated units with below-average doses (Chapter 22 §4.3).
:::

::: {.theorem data-label="Stayers and the heterogeneous adoption design · Chapter 22 §3.6"}
$$\mathrm{WAS} = \frac{\mathbb{E}[\Delta Y] - \lim_{d \downarrow 0} \mathbb{E}[\Delta Y \mid D_2 \leq d]}{\mathbb{E}[D_2]}$$

In words: when every unit receives a positive dose, quasi-untreated units with doses near zero serve as the yardstick, and under A12 and a bounded per-unit effect, the WAS, the average effect per unit of dose with units weighted by their dose, is identified (Theorem 6 (ii)); with stayers, use stayers with the same baseline dose instead (A11, Theorem 6 (i)).
:::

::: {.theorem data-label="Switching treatments and DID_ℓ · Chapter 22 §3.7"}
$$\mathrm{AVSQ}_{i,\ell} = \mathbb{E}\big[Y_{i,G_i - 1 + \ell} - Y_{i,G_i - 1 + \ell}(D_{i1}, \ldots, D_{i1})\big]$$

In words: when treatment can switch on and off and take several values, compare each unit with its own path of "staying at its period 1 level"; under A13 (no anticipation) and A14 (parallel status-quo outcomes for units with the same initial level), $DID_\ell$ is conditionally unbiased for $\mathrm{AVSQ}_\ell$ and asymptotically normal as the number of units grows (Theorem 7). In a binary absorbing design, it is numerically identical to the CS event study with not-yet-treated controls (Chapter 21 §4.5).
:::

::: {.theorem data-label="Sharp RD · Chapter 23 §3.1, §4.2 to §4.3"}
$$\tau_{\mathrm{RD}} = \lim_{x\downarrow c}\mathbb{E}[Y_i \mid X_i = x] - \lim_{x\uparrow c}\mathbb{E}[Y_i \mid X_i = x] = \mathbb{E}[\tau_i \mid X_i = c]$$

In words: with positive density on both sides of the cutoff and continuous conditional expectations of the potential outcomes (A1), the jump in the outcome is the average effect at the cutoff (Theorem 1). Estimate with local linear regression and the MSE-optimal bandwidth $h \propto n^{-1/5}$, base inference on bias-corrected robust intervals (Chapter 23 §4.2), and do not use high-order global polynomials.
:::

::: {.theorem data-label="Fuzzy RD · Chapter 23 §3.5"}
$$\tau_{\mathrm{FRD}}(c) = \frac{\lim_{x\downarrow c}\mathbb{E}[Y_i \mid X_i = x] - \lim_{x\uparrow c}\mathbb{E}[Y_i \mid X_i = x]}{\lim_{x\downarrow c}\Pr(D_i = 1 \mid X_i = x) - \lim_{x\uparrow c}\Pr(D_i = 1 \mid X_i = x)}$$

In words: when the threshold only makes the probability of treatment jump, the effect is the outcome jump divided by the treatment jump; under A1, A6, and independent gains (A6′), it is the average effect of everyone at the cutoff, and under A6 and monotonicity at the cutoff (A7) it is the LATE of compliers (Theorem 4).
:::

::: {.theorem data-label="Regression kink · Chapter 23 §3.6"}
$$\tau_{\mathrm{RK}} = \frac{\displaystyle\lim_{x\downarrow c}\frac{d}{dx}\mathbb{E}[Y_i \mid X_i = x] - \lim_{x\uparrow c}\frac{d}{dx}\mathbb{E}[Y_i \mid X_i = x]}{\displaystyle\lim_{x\downarrow c} b'(x) - \lim_{x\uparrow c} b'(x)}$$

In words: when a policy only bends its slope at the threshold, the ratio of the two kinks identifies, under A8, the average of the marginal effects of the unit types at the cutoff weighted by their relative density (Theorem 5); the boundary bias of a slope is one order larger than that of a level, so kink designs default to local quadratic fits.
:::

::: {.theorem data-label="Local randomization · Chapter 23 §3.3, §7"}
$$p_{\mathrm{F}} = \Pr\big(|T(\mathbf{Z})| \geq |T(\mathbf{z}^{\mathrm{obs}})|\big)$$

In words: treat a window around the cutoff as a small experiment in which the number of treated units in the window is fixed and every combination of which units are treated is equally likely (fixed-margins randomization); under this premise, A3, and the sharp null, the Fisher p-value is exact for any sample size in the window; adding A4 (a locally constant effect) lets you invert the test into an exact confidence set (Proposition 1). The price is that $Y(0)$ must be flat within the window, and you should report a range of windows.
:::

::: {.theorem data-label="Discrete running variables and honest intervals · Chapter 23 §3.4"}
$$\Big[\hat\tau \pm \mathrm{cv}_{1-\alpha}(r_{\sup})\,\hat\sigma_{\mathrm{NN}}/\sqrt{N_h}\Big]$$

In words: when the score takes finitely many values, the variance clustered by score value does not converge to a constant, so clustering is no remedy (Theorem 3 (i)); over the whole function class of A5 (second derivative bounded by $M$), this interval's coverage is asymptotically at least $1 - \alpha$ (Theorem 3 (ii)). $M$ cannot be estimated from the data, so run a sensitivity analysis over it.
:::

::: {.theorem data-label="Multiple cutoffs and geographic RD · Chapter 23 §3.7"}
$$\tau_{\mathrm{pool}} = \sum_{c \in \mathrm{Supp}(c_i)} \varpi(c)\,\tau_{\mathrm{RD}}(c), \qquad \varpi(c) = \frac{f_{X \mid c_i = c}(c)\Pr(c_i = c)}{\sum_{c'} f_{X \mid c_i = c'}(c')\Pr(c_i = c')}$$

In words: normalizing and pooling several cutoffs estimates an average weighted by the density at each cutoff and its share (Theorem 6, A9); a geographic RD identifies the effect at every point on the boundary, so the estimand is a curve (Theorem 7, A10), and administrative boundaries often switch several treatments at once.
:::

::: {.theorem data-label="Extrapolation away from the cutoff · Chapter 23 §3.8"}
$$\tau_{\mathrm{RD}}(\bar x, \underline{c}) = m_{\underline{c}}(\bar x) - \Big[m_{\bar{c}}(\bar x) + \lim_{x\uparrow \underline{c}} m_{\underline{c}}(x) - m_{\bar{c}}(\underline{c})\Big]$$

In words: RD estimates a local quantity at the cutoff; with a low and a high cutoff, if the difference between the two groups' $Y(0)$ does not vary with the score (A11), the effect for the low-cutoff group can be extrapolated to the region between the two cutoffs (Theorem 8). This constant bias is untestable; it can only be falsified by checking parallelism below the cutoff.
:::

::: {.theorem data-label="Difference-in-discontinuities · Chapter 23 §3.9"}
$$\mathrm{RD}_1 - \mathrm{RD}_0 = \mathbb{E}\big[Y_{i1}(1, 1) - Y_{i1}(1, 0) \mid X_{i1} = c\big]$$

In words: when the same cutoff first triggers only an old treatment (period 0) and later a new one as well (period 1), the difference between the two periods' jumps at the cutoff identifies the effect of the new treatment at the cutoff for units that also receive the old one (in $Y_{it}(a, d)$, $a$ is the old treatment and $d$ the new one; Theorem 9, Grembi, Nannicini and Troiano 2016). It requires the conditional means of the four potential outcomes to be continuous at $c$ and the effect of the old treatment at the cutoff to be the same in both periods (A12); the latter is a parallel-trends assumption that holds only at the cutoff, and it is just as untestable.
:::

::: {.theorem data-label="Synthetic control weights and the bias bound · Chapter 24 §3.1"}
$$\hat{\mathbf{w}} = \arg\min_{\mathbf{w}}\ \Big(\mathbf{X}_1 - \textstyle\sum_j w_j \mathbf{X}_j\Big)' \boldsymbol\Omega \Big(\mathbf{X}_1 - \textstyle\sum_j w_j \mathbf{X}_j\Big) \quad\text{s.t. } \sum_{j} w_j = 1,\ w_j \geq 0$$

In words: for a single treated unit, find a set of non-negative weights in the donor pool that sum to one, so that the synthetic unit's pre-period path tracks the treated unit; the post-period gap $Y_{1t} - \sum_j \hat w_j Y_{jt}$ is the effect. Under the factor model and a perfect pre-period fit (A1 to A4, where A4 counts the unit fixed effect as the loading on a constant factor), the bias has an upper bound, and the bound shrinks to zero as the pre-period lengthens but grows with the number of donors (Theorem 1); the simplex constraint keeps the synthetic unit inside the convex hull, with no extrapolation.
:::

::: {.theorem data-label="Synthetic DiD · Chapter 24 §3.3"}
$$\hat\tau(\omega, \nu) = \Big(\bar Y_{1,\mathrm{post}} - \sum_{t \leq T_0}\nu_t Y_{1t}\Big) - \sum_{j}\omega_j\Big(\bar Y_{j,\mathrm{post}} - \sum_{t \leq T_0}\nu_t Y_{jt}\Big)$$

In words: a double difference that weights units and periods at once; $\omega_j = 1/J$ and $\nu_t = 1/T_0$ give DiD, and dropping the unit fixed effect $\alpha_i$ and the time weights while using SC weights without an intercept gives SC (Proposition 2). Under A5, it is asymptotically normal (Theorem 2); with a single treated unit, the intervals of `synthdid` can only come from the placebo variance (Chapter 24 §4.3).
:::

::: {.theorem data-label="Augmented SC and penalized SC · Chapter 24 §3.4"}
$$\hat Y_{1t}^{\text{aug}}(0) = \sum_j \hat w_j Y_{jt} + \Big(\hat m_t(\mathbf{X}_1) - \sum_j \hat w_j \hat m_t(\mathbf{X}_j)\Big), \qquad \zeta_{\mathrm{pen}}\sum_j w_j\big\|\mathbf{X}_1 - \mathbf{X}_j\big\|^2$$

In words: when the pre-period fit is imperfect or the treated unit lies outside the convex hull, ASC uses a ridge outcome model to subtract the remaining imbalance; its weights can be negative, and its error bound is given in Theorem 3 (A6). Penalized SC adds the right-hand term to the objective to penalize donors far from the treated unit, which eases interpolation bias; under A7 the solution is unique, with at most $\dim(\mathbf{X}_1) + 1$ nonzero weights (Theorem 4).
:::

::: {.theorem data-label="IFE and matrix completion · Chapter 24 §3.5, §7"}
$$\hat{\mathbf{L}} = \arg\min_{\mathbf{L}}\ \frac{1}{|\mathcal{O}|}\sum_{(i,t) \in \mathcal{O}}\big(Y_{it} - L_{it}\big)^2 + \zeta_{\mathrm{nn}}\|\mathbf{L}\|_*$$

In words: with many treated units, estimate the factor structure on untreated cells only and fill in $\hat Y_{it}(0)$: IFE is consistent under A8 as $N$ and $\mathcal{T}$ grow (Theorem 5); MC replaces the choice of the number of factors with a nuclear-norm penalty, and its error bound, stated for the problem with the added constraint $\|\mathbf{L}\|_{\max} \leq L_{\max}$, requires that each unit's probability of still being untreated in the last period not be too small (Theorem 6, A9). For IFE, report the selected $r$ and re-estimate at neighboring values of $r$.
:::

::: {.theorem data-label="Synthetic control under staggered adoption · Chapter 24 §3.6, §7"}
$$\big\|\bar{\mathbf{f}}_e\big\|_2\, q^{\mathrm{pool}} + S_e\, q^{\mathrm{sep}}$$

In words: with staggered adoption, the error bound for the average effect at event time $e$ depends both on the pre-period fit of the treated units' average path, $q^{\mathrm{pool}}$, and on each unit's own fit, $q^{\mathrm{sep}}$ (Theorem 7, A10), where $\bar{\mathbf{f}}_e$ is the average of the factors across adoption dates and $S_e$ their dispersion, which is zero when all units adopt together; multisynth trades the two fits off, so report its tuning parameter and run a sensitivity analysis on it.
:::

::: {.theorem data-label="Conformal inference and prediction intervals · Chapter 24 §3.7"}
$$\hat p_{\mathrm{cf}} = \frac{1}{|\Pi|}\sum_{\pi \in \Pi}\mathbf{1}\{\mathrm{TS}(\hat{\mathbf{u}}_\pi) \geq \mathrm{TS}(\hat{\mathbf{u}})\}$$

In words: inference with a single treated unit is not limited to permutations across donors. The conformal test puts the randomness in the time dimension and is exact in finite samples when the data are exchangeable under the null (Theorem 8 (i)), and approximately valid under A11 (Theorem 8 (ii)); the prediction intervals of `scpi` add up the in-sample and out-of-sample uncertainty (Lemma 2). Neither is limited by the permutation resolution set by the number of donors.
:::

::: {.theorem data-label="Synthetic control for experimental design · Chapter 24 §3.8"}
$$\hat\tau_t = \sum_i w^{\mathrm{tr}}_i Y_{it} - \sum_i w^{\mathrm{co}}_i Y_{it}$$

In words: before launch, use historical data to choose weights for a treatment group and a control group at once, so that both track the population; under A12, the bound on the estimator's bias grows slowly with the number of candidate units $N$ and shrinks as the fitting period $T_E$ lengthens (Theorem 9). With a short fitting period and many candidates, the chosen combination may track history only by chance.
:::

::: {.theorem data-label="Abnormal and cumulative abnormal returns under the market model · Chapter 24 §3.9"}
$$Y_{it}(0) = \alpha_i + \mu_i f_t + u_{it}, \qquad \hat\tau_{it} = Y_{it} - \hat Y_{it}(0), \qquad \mathrm{CAR}_i = \sum_{e \in \mathcal{E}}\hat\tau_{i,G_i+e}$$

In words: an event study with stock returns uses no donors; the counterfactual comes from the firm's own loading and the observed market return $f_t$. The market model is estimated by OLS on the estimation window before the event, the realized return in the event window $\mathcal{E}$ minus its prediction is the abnormal return, and summing over the days gives the CAR. Under A13, A14, and A16, the average of the CARs across firms identifies the average of the firms' window effects; this average contains only the part that investors had not expected, and it is not a realized cash flow (Proposition 3). When many firms announce on the same day, tests must account for the correlation across firms (Chapter 24 §4.4).
:::

::: {.theorem data-label="OVB sensitivity and the robustness value · Chapter 25 §2.2 to §2.4"}
$$R^2_{D\sim U\mid X},\qquad R^2_{Y\sim U\mid D,X},\qquad \widehat\Theta(B)=[\widehat\tau-B,\widehat\tau+B]$$

In words: two partial $R^2$s express the strength of an unobserved confounder's association with the treatment and with the outcome; the robustness value gives the minimum equal-strength confounding needed to overturn the conclusion, and allowing a bias bound $B$ expands the point estimate into an identified set.
:::

::: {.theorem data-label="Identification without an instrument: heteroskedasticity and the Gaussian copula · Chapter 25 §3.10"}
$$\tau = \frac{\mathrm{Cov}(H_i, v_i\tilde Y_i)}{\mathrm{Cov}(H_i, v_i^2)}, \qquad \mathbb{E}[Y_i \mid D_i, X_i] = \tau D_i + X_i'\beta + \rho\sigma_\varepsilon D_i^{\mathrm{ns}}$$

In words: both methods replace the exclusion restriction by an assumption on distributions. The left formula uses $(H_i - \mu_H)v_i$ as the instrument, where $v_i$ is the error of the treatment equation and $\tilde Y_i$ the residual of $Y_i$ after $X_i$ is partialled out; identification rests on A8: the variance of $v_i$ changes with one of the variables in $X_i$, written $H_i$, while $\mathrm{Cov}(H_i, v_i\varepsilon_i) = 0$, and the second condition cannot be checked (Theorem 8, see Lewbel 2012). The right formula uses the normal score of the treatment, $D_i^{\mathrm{ns}} = \Phi^{-1}(F_D(D_i))$, as a control function; identification rests on A9 (the score and the error $\varepsilon_i$ are jointly normal, and $X_i$ is independent of the treatment and the error) and on the treatment being continuous and not normally distributed (Theorem 9, see Park and Gupta 2012).
:::

::: {.theorem data-label="DML: Neyman orthogonality and cross-fitting · Chapter 26 §3.2"}
$$\psi(W; \theta, \ell, m) = \big(Y - \ell(X) - \theta (D - m(X))\big)\big(D - m(X)\big), \qquad \hat\theta = \frac{\sum_i \tilde D_i\, \tilde Y_i}{\sum_i \tilde D_i^2}$$

In words: residualize both $Y$ and $D$ on $X$ ($\tilde Y, \tilde D$) and then regress one residual on the other. The orthogonal score is first-order insensitive to the nuisance, and with cross-fitting, as long as $\|\hat m - m_0\|(\|\hat m - m_0\| + \|\hat\ell - \ell_0\|) = o_p(n^{-1/2})$, the estimator is $\sqrt{n}$ asymptotically normal, so the nuisance can be estimated by any ML method.
:::

::: {.theorem data-label="Causal forest / CATE · Chapter 26 §3.4"}
$$\hat\tau(x) = \frac{\sum_i \alpha_i(x)\, (D_i - \bar D_x)(Y_i - \bar Y_x)}{\sum_i \alpha_i(x)\, (D_i - \bar D_x)^2}$$

In words: the random forest splits on treatment-effect heterogeneity, the forest weights $\alpha_i(x)$ are a data-adaptive similarity, and a local residual-on-residual regression with these weights yields $\tau(x)$; honesty (separating the splitting sample from the estimation sample) delivers pointwise asymptotic normality and confidence intervals.
:::

::: {.theorem data-label="DML-DiD: an orthogonal score under conditional parallel trends · Chapter 26 §3.7"}
$$\psi(W; \theta, e^{\dagger}, \mu^{\dagger}) = \frac{D - e^{\dagger}(X)}{p_D\,\big(1 - e^{\dagger}(X)\big)}\,\big(\Delta Y - \mu^{\dagger}(X)\big) - \frac{D}{p_D}\,\theta$$

In words: in a two-period panel under A1', A2, and A3 of Chapter 21 and overlap, the expectation of this score is the ATT minus $\theta$ plus a bias term that comes from the product of the error in the propensity score $e$ and the error in the control group's conditional trend $\mu_0^{\Delta}$ (Theorem 1): it is zero when only one of them is wrong (double robustness) and second order when both errors are small (Neyman orthogonality), so both nuisances can be left to machine learning with cross-fitting, provided the product of the two errors is $o_p(n^{-1/2})$. With Chapter 21's normalization, a logit and a linear regression for the two nuisances, and no sample splitting, the same moment gives doubly robust DiD for a two-period panel (see Sant'Anna and Zhao 2020). Whether A1' holds still depends on the rule by which units enter treatment (Chapter 21 §3.9).
:::

::: {.theorem data-label="Power / MDE / sample size · Chapter 27 §3.1"}
$$\text{power} \approx \Phi\!\left(\frac{\tau}{\text{SE}} - z_{1-\alpha/2}\right), \quad \text{MDE} = (z_{1-\alpha/2} + z_{1-\beta})\, \sigma\sqrt{\tfrac{2}{n}}, \quad n = \frac{2\sigma^2 (z_{1-\alpha/2} + z_{1-\beta})^2}{\tau^2}$$

In words: $n$ is the sample size per arm (two equal arms) and $\sigma$ the outcome standard deviation; whether an experiment can detect an effect is jointly determined by sample size, variance, and the true effect; the MDE is the smallest effect reliably detectable at a given power, and the required sample size grows in inverse proportion to the square of the target effect. An observed power computed after the fact (power backed out from the observed effect) cannot vindicate a null result (Chapter 27 §7).
:::

::: {.theorem data-label="CUPED (variance reduction) · Chapter 27 §3.2"}
$$Y_i^{cv} = Y_i - \theta (X_i - \bar X), \quad \theta = \frac{\text{Cov}(Y, X)}{\text{Var}(X)}, \quad \text{Var}(Y^{cv}) = \text{Var}(Y)\,(1 - \rho^2)$$

In words: residualizing the outcome on a pre-experiment covariate reduces the variance by the factor $1 - \rho^2$ (equivalent to ANCOVA), and the stronger the correlation, the more the effective sample size multiplies; the covariate must be measured before the experiment, or it can become a bad control.
:::

::: {.theorem data-label="Rerandomization · Chapter 27 §3.7"}
$$\operatorname{Var}(\hat\tau \mid \mathrm{MD} \leq a) = \big[1 - (1 - v_a)R^2\big]\operatorname{Var}(\hat\tau), \qquad v_a = \Pr(\chi^2_{K+2} \leq a)/\Pr(\chi^2_K \leq a)$$

In words: draw a complete randomization, and draw again whenever the Mahalanobis distance MD between the two groups' means of $K$ pre-treatment covariates exceeds a threshold $a$ fixed in advance. With equal group sizes, $\hat\tau$ stays unbiased; with additive effects and approximately normal mean differences as well, the variance shrinks as above, where $R^2$ is the coefficient of determination of the within-group linear projection of the outcome on the covariates, and the part the covariates cannot explain is untouched (Theorem 1, Morgan and Rubin 2012). The usual Neyman standard error is therefore conservative, and randomization inference must redraw only among assignments with $\mathrm{MD} \leq a$.
:::

::: {.theorem data-label="The Lin estimator (regression adjustment with interactions) · Chapter 27 §3.8"}
$$\begin{aligned}
\hat\tau_{\mathrm{Lin}} &= \Big[\bar Y_{D=1} - \hat\theta_{D=1}\big(\bar X_{D=1} - \bar X\big)\Big] \\
&\quad - \Big[\bar Y_{D=0} - \hat\theta_{D=0}\big(\bar X_{D=0} - \bar X\big)\Big]
\end{aligned}$$

In words: $\hat\theta_{D=d}$ is the OLS slope of the outcome on the covariates within group $d$, and $\hat\tau_{\mathrm{Lin}}$ is what an OLS regression of $Y_i$ on $D_i$, $X_i - \bar X$, and their interaction gives as the coefficient on $D_i$. When only the assignment is treated as random, its asymptotic variance is no larger than that of the difference in means or of regression adjustment without interactions, and the sandwich standard error is consistent or asymptotically conservative (Theorem 2, Lin 2013). With equal group sizes, or when individual effects are uncorrelated with the covariates, CUPED is asymptotically as precise; designs with unequal groups, such as a holdout, call for the interactions.
:::

::: {.theorem data-label="Off-policy evaluation: inverse probability and doubly robust · Chapter 27 §3.10"}
$$\hat V_{\mathrm{IPW}} = \frac{1}{N}\sum_{i} w_i Y_i, \qquad \hat V_{\mathrm{DR}} = \frac{1}{N}\sum_i \hat\Gamma_i(\pi), \qquad w_i = \frac{\mathbf{1}\{D_i = \pi(X_i)\}}{e(D_i \mid X_i)}$$

$$\hat\Gamma_i(\pi) = \hat\mu_{\pi(X_i)}(X_i) + w_i\big(Y_i - \hat\mu_{D_i}(X_i)\big)$$

In words: the data left by a logging policy are used to estimate the value of a target policy $\pi$, $V(\pi) = \mathbb{E}\big[Y_i(\pi(X_i))\big]$, where $e(d \mid x)$ is the probability with which the logging policy assigns arm $d$. Under A3, when the logging policy does not depend on the history, the arm that the target policy wants always has positive probability, and the probabilities are recorded correctly, both estimators are unbiased (with $\hat\mu_d$ fitted on a separate sample); when the outcome model roughly follows the level of the outcome, the doubly robust estimator has the smaller variance. The doubly robust estimator is consistent when either the probabilities or the outcome model is right (Theorem 4, see Dudík et al. 2014). In an adaptive experiment, the assignment probabilities change with the data, the sample means of the arms are biased, and the usual $t$ statistic need not be asymptotically normal (Theorem 3).
:::

::: {.theorem data-label="Direct and indirect effects under interference · Chapter 28 §2.2, §3.2 to §3.5, §4.3"}
$$\tau_D(g)=\mathbb E[Y_i(1,g)-Y_i(0,g)],\qquad \tau_I(d)=\mathbb E[Y_i(d,g_1)-Y_i(d,g_0)]$$

In words: $\tau_D(g)$ holds exposure fixed and changes a unit's own treatment, and individual randomization identifies it at a given saturation; $\tau_I(d)$ holds own treatment fixed and changes the neighbors' exposure, and two-stage randomization identifies it by comparing units whose own treatment is $d$ across saturations (Chapter 28 §3.3, §4.3; untreated units give $\tau_I(0)$). The total effect changes own treatment and exposure together, and cluster randomization identifies it by comparing treated and control markets (Chapter 28 §3.2); the overall effect is a different object: the difference in population means between two assignment policies. When a whole market must share one policy, use a switchback design (Chapter 28 §3.5).
:::

::: {.theorem data-label="The surrogate index · Chapter 28 §3.10, §4.9"}
$$\tau^{\mathrm{LR}}=\mathbb E[\nu(W_i)\mid D_i=1]-\mathbb E[\nu(W_i)\mid D_i=0]$$

$$\nu(w)=\mathbb E_{\mathrm{his}}[Y_i\mid W_i=w]$$

In words: $\mathbb E$ is taken over the experimental population and $\mathbb E_{\mathrm{his}}$ over the historical population. $W_i$ collects the short-run outcomes (surrogates) and the pre-treatment covariates; the historical sample converts $W_i$ into the long-run outcome $Y_i$, and the experiment compares the converted means of the two groups. When assignment is random, surrogacy holds (given $W_i$, the mean of $Y_i$ does not depend on the treatment), and the two samples are comparable, the formula identifies the long-run effect $\tau^{\mathrm{LR}}$ (A7 to A9, Theorem 5). Surrogacy cannot be tested inside the short experiment; a direct effect that bypasses $W_i$, or an unrecorded common cause of $W_i$ and $Y_i$, can bias the estimate and even reverse its sign. The standard error must include the error of the historical sample (Chapter 28 §4.9). When a random part of the users is followed until the long-run outcome is seen, the corrected estimate of Theorem 6 is unbiased without surrogacy and comparability, but is available only once $Y_i$ is seen.
:::

### Part IV Structural Methods

Part IV draws on the theory of Part I, the estimation methods of Part II, and the identification of Part III and builds structural models to study substitution, counterfactuals, and welfare. Here "identification" often rests on demand instruments, conduct assumptions, or equilibrium selection, none of which can be tested from the first-order conditions themselves.

::: {.theorem data-label="Logit choice probability and IIA · Chapter 29 §3.1 to §3.3"}
$$s_{ij} = \frac{e^{V_{ij}}}{1 + \sum_{k=1}^{J} e^{V_{ik}}}, \qquad \frac{s_{ij}}{s_{ik}} = e^{V_{ij} - V_{ik}}$$

In words: a Type-I extreme value shock gives closed-form shares, and the choice probabilities are the normalized exponentials of utility; the price is IIA: the ratio of any two probabilities does not depend on a third option, which forces proportional substitution (red-bus/blue-bus). Coefficients are identified only up to a scale normalization; what is comparable are ratios such as WTP.
:::

::: {.theorem data-label="Nested logit (GEV) · Chapter 29 §3.5"}
$$s_{ij} = \frac{e^{V_{ij}/\lambda_g}\Big(\sum_{k \in g} e^{V_{ik}/\lambda_g}\Big)^{\lambda_g - 1}}{\sum_{h}\Big(\sum_{k \in h} e^{V_{ik}/\lambda_h}\Big)^{\lambda_h}}$$

In words: it allows the shocks of products in the same nest to be correlated, with the nest parameter $\lambda_g \in (0,1]$: $\lambda_g = 1$ reduces to logit, and $\lambda_g \to 0$ makes products within a nest nearly perfect substitutes; the nesting structure must be specified in advance, and getting the nests wrong biases the substitution pattern.
:::

::: {.theorem data-label="Mixed / random-coefficients logit · Chapter 29 §3.5"}
$$s_{ij}(\theta) = \int \frac{e^{\,\beta\, x_{ij}}}{\sum_k e^{\,\beta\, x_{ik}}}\, dF(\beta \mid \theta)$$

In words: letting the coefficients $\beta_i$ vary across the population according to a distribution $F$ and integrating over this taste distribution can approximate any RUM and break IIA; the random-coefficient distribution is identified by rich variation in choice sets and characteristics, and the repeated choices in a panel can substantially strengthen identification through correlation across choice situations, though panel data are not necessary in principle.
:::

::: {.theorem data-label="Average marginal component effect (AMCE) · Chapter 29 §3.6, §4.6"}
$$\mathrm{AMCE}_q(v_1, v_0) = \mathbb{E}\big[d_{ijt} \mid x_{ijtq} = v_1\big] - \mathbb{E}\big[d_{ijt} \mid x_{ijtq} = v_0\big]$$

In words: in a choice experiment, $d_{ijt} = 1$ if respondent $i$ in task $t$ chooses profile $j$, and $x_{ijtq}$ is the level of attribute $q$ of the profile. The AMCE is the average change in the probability that a profile is chosen when attribute $q$ moves from $v_0$ to $v_1$, over respondents and over the levels of the other attributes in the design. When the levels are drawn independently at random and the tasks do not influence one another (A1, A2), the difference in means identifies the AMCE without a utility model (Theorem 1); standard errors are clustered by respondent. The AMCE is not the part-worth: the AMCE also changes with the distribution of the levels of the other attributes, so the AMCEs of two experiments with different price ranges are not directly comparable.
:::

::: {.theorem data-label="Willingness-to-pay for an attribute · Chapter 29 §3.6, §4.6"}
$$\omega_q = \frac{\beta_q}{\alpha}, \qquad \mathbb{E}\Big[\frac{\beta_q}{\alpha_i}\Big] = e^{s^2}\,\frac{\beta_q}{\mathbb{E}[\alpha_i]}$$

In words: $\omega_q$, the part-worth $\beta_q$ divided by the price coefficient $\alpha$, is the number of dollars by which the price must rise to offset one more unit of attribute $q$, and the ratio does not depend on the scale of utility. When price sensitivity $\alpha_i > 0$ varies across people and $\beta_q > 0$ is common to all, the mean of the individual ratios exceeds the ratio of the means; the second formula gives the factor when $\ln\alpha_i$ is normal with variance $s^2$. A paper should therefore report the ratio of the means, the mean of the individual ratios, and the median separately. When the density of $\alpha_i$ stays above a positive number near zero, as with a normal distribution, the mean of the ratios does not exist. The standard error of $\hat\omega_q$ comes from the Delta method, and the Fieller interval replaces it when $\hat\alpha$ is not far enough from zero.
:::

::: {.theorem data-label="Pooling market and stated choices · Chapter 29 §3.6, §4.6"}
$$\begin{aligned}
V^R_{ijt} &= \delta_j + x_{ijt}'\beta - \alpha\,\mathrm{price}_{ijt},\\
V^S_{ijt} &= \delta_S + \kappa\big(x_{ijt}'\beta - \alpha\,\mathrm{price}_{ijt}\big)
\end{aligned}$$

In words: $R$ is the market and $S$ the survey. The two sources share the part-worths and the price coefficient, and the scales of their errors differ; only the relative scale $\kappa$ is identified, so the scale of the market is set to 1. Each source keeps constants of its own, because $\delta_S$ may carry hypothetical bias. With $K$ shared coefficients, twice the difference between the log-likelihoods of separate and pooled estimation is asymptotically $\chi^2_{K-1}$ under the null hypothesis that the shared coefficients are proportional. A rejection does not say that the survey is at fault, because an endogenous market price also breaks the proportionality.
:::

::: {.theorem data-label="Berry (1994) inversion · Chapter 30 §3.1"}
$$\ln s_{jt} - \ln s_{0t} = \delta_{jt} = x_{jt}\beta - \alpha p_{jt} + \xi_{jt}$$

In words: invert the observed market shares into the mean utility $\delta_{jt}$, which under logit is just the difference in log shares; this turns the problem into a linear IV problem with an endogenous price, and an instrument is needed wherever shares appear.
:::

::: {.theorem data-label="BLP contraction and GMM · Chapter 30 §3.4"}
$$\delta_t^{(h+1)} = \delta_t^{(h)} + \ln S_t^{\text{obs}} - \ln s_t\big(\delta_t^{(h)}, \theta_2\big), \qquad \hat\theta_2 = \arg\min_{\theta_2}\ \big(Z' \xi(\theta_2)\big)' W \big(Z' \xi(\theta_2)\big)$$

In words: under random coefficients the shares cannot be inverted analytically, so for a fixed $\theta_2$ a contraction mapping is iterated to solve for $\delta_t$ (each iteration brings $\delta_t$ closer to the solution, so it converges from any starting value), and GMM is then run on the orthogonality between the instruments and $\xi$ (Chapter 30 §4.3); the inner tolerance must be set extremely tight so that its error does not seep into the outer loop.
:::

::: {.theorem data-label="Multiproduct Bertrand FOC and markup (ℋ∘Δ)⁻¹ · Chapter 31 §3.1, §3.3, §3.5"}
$$mc = \mathbf{p} - \big(\mathcal{H} \odot \Delta(\mathbf{p})\big)^{-1} s(\mathbf{p})$$

In words: given demand, the multiproduct Bertrand first-order condition backs out marginal cost exactly, where $\mathcal{H}$ is the ownership matrix, $\Delta$ the negative of the matrix of demand price derivatives, and $\odot$ the Hadamard product. Cost is inverted rather than estimated: some set of costs can be backed out under any conduct assumption, so conduct itself cannot be identified from the first-order conditions (Chapter 31 §3.3), while a misspecified demand passes systematically through $\Delta$ into costs, merger simulations, and welfare (Chapter 31 §3.5).
:::

::: {.theorem data-label="Diversion ratio and GUPPI / UPP · Chapter 31 §3.2"}
$$D_{j \to k} = \frac{\partial s_k / \partial p_j}{-\,\partial s_j / \partial p_j}, \qquad GUPPI_j = \frac{1}{p_j} \sum_{k \in \mathcal{J}_{f'}} (p_k - mc_k)\, D_{j \to k}$$

In words: the diversion ratio measures how much of the volume lost by $j$ after a price increase goes to $k$ (the second-choice share among the marginal customers whom the increase drives away) and is the core demand output for merger analysis; GUPPI combines it with the markups of the merger partner's products ($\mathcal{J}_{f'}$) into a dimensionless first-pass merger screen, while UPP is the same sum in price units, not divided by $p_j$, minus an efficiency offset (Chapter 31 §4.3).
:::

::: {.theorem data-label="Merger simulation and log-sum welfare · Chapter 31 §4.2, §4.4"}
$$\Delta CS = \int \frac{1}{\alpha_i}\Big[\log\big(1 + \textstyle\sum_j e^{V_{ij}^{\text{post}}}\big) - \log\big(1 + \textstyle\sum_j e^{V_{ij}^{\text{pre}}}\big)\Big]\, dF_i$$

In words: a merger flips the corresponding cross-terms of the ownership matrix from 0 to 1, and re-solving the FOC with $mc$ and demand held fixed gives the post-merger prices; $\Delta CS$ is the change in the log-sum from before to after the merger, divided by $\alpha_i$ (the marginal utility of income, that is, the price coefficient, which must not vary with income), and is signed as a gain, the opposite of Chapter 1's $\Delta\mathrm{CS}$.
:::

::: {.theorem data-label="Entry games and Bresnahan-Reiss · Chapter 32 §2, §4.1"}
$$\Pi_{fm} = X_m \beta + Z_{fm} \alpha - \delta\, N_{-f,m} + \xi_m + \varepsilon_{fm}, \qquad a_{fm} = \mathbf{1}\{\Pi_{fm} \geq 0\}$$

In words: a firm enters when its profit from entering is non-negative, with $\delta > 0$ the intensity of competition; Bresnahan-Reiss sidesteps the game's multiple equilibria by running an ordered probit on the number of entrants alone, and uses the ratio of adjacent per-firm entry thresholds $s_{N+1}/s_N$ to gauge how competition intensifies with the number of incumbents.
:::

::: {.theorem data-label="Partial identification (Ciliberto-Tamer) · Chapter 32 §3.4, §4.4"}
$$H_1(\theta, X) \leq P(y \mid X) \leq H_2(\theta, X), \qquad Q(\theta) = \sum_y \Big[ \big(P(y) - H_1\big)_-^2 + \big(P(y) - H_2\big)_+^2 \Big]$$

In words: when the entry game has multiple equilibria, the model gives only an interval for the outcome probability ($H_1$ the lower bound from the unique-equilibrium probability, $H_2$ the upper bound from some equilibrium), and no assumption needs to be imposed on the unknown equilibrium-selection mechanism. In the criterion function, $P(y)$, $H_1$, and $H_2$ are averages over the market and firm characteristics, so the set of parameters with $Q(\theta) = 0$ contains the identified set and can be larger.
:::

::: {.theorem data-label="Bellman and the Rust contraction · Chapter 33 §2, §3.1 to §3.2"}
$$V(x) = \mathbb{E}_\varepsilon \max_{i}\Big\{ u(x, i) + \varepsilon_i + \beta\, \mathbb{E}\big[V(x') \mid x, i\big] \Big\}$$

$$(T_\theta V)(x) = \log\Big[ \exp\big(u(x,0) + \beta\, \mathbb{E}[V(x') \mid x, 0]\big) + \exp\big(u(x,1) + \beta\, \mathbb{E}[V(x') \mid x, 1]\big) \Big]$$

In words: the value function is its own fixed point, and under conditional independence plus Type-I EV, the expected maximum has a closed log-sum form (up to Euler's constant), so the Bellman equation becomes the operator $T_\theta$, a contraction with modulus $\beta < 1$ that iterates to a unique solution; NFXP maximizes the likelihood in the outer loop and solves the fixed point in the inner loop.
:::

::: {.theorem data-label="Hotz-Miller CCP inversion · Chapter 33 §4.3"}
$$v(x, 1) - v(x, 0) = \log P(1 \mid x) - \log P(0 \mid x)$$

In words: under Type-I EV the value difference between two actions is in one-to-one correspondence with the ratio of choice probabilities, so the dynamic value difference can be recovered from observed conditional choice probabilities without solving the fixed point; this is the key to two-step estimation; the discount factor $\beta$ is generally not identified and must be fixed or pinned down by a separate exclusion restriction (Chapter 33 §3.3).
:::

### Part V Topics in the Digital Economy

Part V brings the theory and methods of the first four parts to bear on the phenomena of the digital economy: two-sided platforms, consumer search, algorithms, and data. The methods are mostly combinations and applications of the earlier chapters.

::: {.theorem data-label="Two-sided pricing (Armstrong / Rochet-Tirole) · Chapter 34 §2.1"}
$$p_i = f_i - \alpha_j\, n_j + \frac{n_i}{\partial n_i / \partial u_i}$$

In words: the platform's optimal price for one group of members equals the cost of connecting it, minus the cross-side external benefit $\alpha_j n_j$ that this group brings to the other, plus the usual monopoly markup; the middle term can push one side's price below cost or even turn it into a subsidy, and what matters is the price structure (how the total price is split across the two sides), not the price level.
:::

::: {.theorem data-label="Network effects (Katz-Shapiro) and tipping · Chapter 34 §2.2"}
$$P(q) = r(q) + v(q), \qquad P'(q^\ast) = r'(q^\ast) + v'(q^\ast) < 0$$

In words: the marginal user's willingness to pay equals a decreasing stand-alone value plus an increasing network value; fulfilled-expectations demand can therefore be non-monotone, and where it crosses the price line at several points there are multiple equilibria. A stable equilibrium requires the demand curve to cross the price line from above; otherwise tipping and a critical mass appear.
:::

::: {.theorem data-label="Switching costs / state dependence · Chapter 34 §2.6"}
$$u_{ijt} = x_{jt}'\beta + \alpha_{ij} + \delta\, \mathbf{1}\{y_{i,t-1} = j\} + \varepsilon_{ijt}$$

In words: $\delta$ is genuine structural state dependence (a switching cost, monetized as $\delta / |\beta|$, with $\beta$ the utility response to the fee), which must be separated from the spurious state dependence created by persistent preferences $\alpha_{ij}$; failing to control for heterogeneity systematically overstates $\delta$, and the initial-conditions problem must also be handled.
:::

::: {.theorem data-label="Sequential search (Weitzman reservation value) · Chapter 35 §2.2"}
$$c_j = \mathbb{E}\big[\max(u_j - z_j, 0)\big]$$

In words: each option is assigned a reservation value $z_j$ by its own search-cost equation, and the optimal rule reduces to a set of static indices: inspect in decreasing order of $z_j$, and stop once the realized utility exceeds every unopened index. The higher the search cost, the lower the $z$ and the shallower the search.
:::

::: {.theorem data-label="Limited consideration sets and identifying search costs · Chapter 35 §3.2 to §3.4, §4.2"}
$$\Pr(\text{buy } j \mid \text{choice set} = \mathcal{S}_i) = \frac{\exp(-\alpha p_j)}{\sum_{k \in \mathcal{S}_i} \exp(-\alpha p_k)}, \qquad j \in \mathcal{S}_i$$

In words: a full-information logit mistakes a "cheap item never inspected" for one "seen and rejected", which attenuates the price coefficient $\alpha$ toward zero. Replacing the choice set with the set actually inspected, $\mathcal{S}_i$ (the formula above), points in the right direction but overstates, because stopping is endogenous. The correct fix is to model the search process explicitly: randomized ordering (position affects purchase only through "whether it was inspected") makes the order of inspection exogenous, so that once the stopping rule is modeled, search costs and preferences are identified jointly.
:::

::: {.theorem data-label="Algorithmic pricing and Q-learning (collusion) · Chapter 36 §2.1"}
$$Q(s_t, a_t) \leftarrow (1 - \alpha)\, Q(s_t, a_t) + \alpha\Big[ r_t + \delta\, \max_{a'} Q(s_{t+1}, a') \Big], \qquad \Delta = \frac{\bar{p} - p^N}{p^M - p^N}$$

In words: with all firms' previous-period prices as the state and the current profit as the reward, Q-learning updates the action value by bootstrapping; the collusion index $\Delta$ normalizes the average price between the competitive price $p^N$ and the monopoly price $p^M$, and in simulations the algorithms can learn supra-competitive pricing on their own, but "colluding in simulation" is not the same as "colluding in reality".
:::

::: {.theorem data-label="AI adoption and organizational complementarity · Chapter 36 §2.3, §3.5, §4.6"}
$$Y=F(K,L,A,O),\qquad F_{AO}>0,\qquad \tau_{AO}=(\bar Y_{11}-\bar Y_{01})-(\bar Y_{10}-\bar Y_{00})$$

In words: the cross-marginal product of AI capital $A$ with organizational capital $O$ (workflow, skills, data readiness, and the like) is positive; the cleanest empirical design is a factorial experiment that randomizes AI access and the organizational intervention separately, and the factorial contrast $\tau_{AO}$ identifies the policy-relevant complementarity.
:::

::: {.theorem data-label="Machine-generated regressors: attenuation and correction / PPI · Chapter 36 §3.1, §4.3 to §4.4"}
$$\mathrm{plim}\; \hat\beta_{\text{OLS}} = \beta \cdot \frac{\sigma_{x^\ast}^2}{\sigma_{x^\ast}^2 + \sigma_u^2} = \beta \cdot \lambda, \qquad \hat\beta_{\text{corrected}} = \frac{\hat\beta_{\text{OLS}}}{\hat\lambda}$$

In words: when a machine-predicted variable (a noisy measure, unlike the first-step fitted value of Chapter 7 §3.6) is put on the right-hand side as if it were the truth, classical measurement error attenuates the coefficient toward zero by the factor $\lambda$ (the reliability), and the attenuation does not vanish as the sample grows; a small, randomly drawn set of gold labels makes $\lambda$ or the systematic bias estimable and hence correctable (PPI uses a rectifier to subtract the bias), and the standard errors of the corrected estimate must incorporate the sampling error of the correction, which is estimated on the gold sample.
:::

## 2 A Method Decision Tree

The first step in choosing a method is not to ask "which model is the most advanced" but "what do I want to answer, what do the data look like, and where does the variation come from". The tree below starts from the research goal, follows the data structure to the family of methods you should use, and labels each exit with the corresponding chapter and section. It is only an introductory guide: the real choice always turns on a substantive judgment about the treatment-assignment mechanism and the data-generating process, and with the same data, a different credible assumption can lead to a different family of methods.

First decide whether the goal is description and prediction, a causal effect, or counterfactuals and welfare; whichever it is, estimation and inference first require the right machinery from Part II:

- **First settle the estimation machinery** (Part II, used by every design)
    - The mean is a nonlinear function of the parameters → NLS (Chapter 7 §3.5); non-negative outcomes with many zeros → Poisson PML rather than log(1+y) (Chapter 7 §3.7 to §3.8)
    - The outcome is a count, with a variance above the mean or many zeros → when the average outcome is of interest, still PPML with robust standard errors, with a negative binomial regression beside it; when the question itself is about the two margins, whether there is any and how much → a zero-inflated or hurdle model, reported together with the combined effect on the mean (Chapter 7 §3.9, §4.4)
    - Censored, truncated, or duration data → MLE that writes the observation mechanism into the likelihood, with QMLE and the sandwich when the specification is in doubt (Chapter 8 §3.2, §3.6)
    - The outcome is recorded only for some units, and the unit's own choice determines whether it is recorded → with an excluded variable, the selection model, reporting the two-step method and MLE side by side (Chapter 8 §3.10, §4.3); treatment randomly assigned but some outcomes missing → Lee bounds (Chapter 25 §3.5)
    - A covariate or the outcome has missing values → first argue what determines whether a value is recorded: unrelated to the outcome given the regressors → the complete cases; for a covariate, related to the outcome but unrelated to the missing value given the recorded variables → weighting by the recording probability or multiple imputation (Chapter 18 §3.11, §4.10)
    - Several moment conditions restricting a few parameters → GMM and the J test (Chapter 9 §3.3 to §3.4); reduced-form estimates already in hand → minimum distance (Chapter 9 §3.7)
    - Simultaneous equations, or several equations with correlated errors → 2SLS, SUR, 3SLS, and system GMM (Chapter 11 §3.3, §3.6 to §3.7)
    - Panel data with time-invariant individual heterogeneity → FE, RE, FD, or Mundlak (CRE) with a robust Hausman test (Chapter 12 §3.2 to §3.6); a lagged dependent variable on the right-hand side → Arellano-Bond or Blundell-Bond (Chapter 13 §3.3, §3.5)
    - Several variables in a panel affect one another, or the question is whether one variable leads another → a panel VAR, with GMM equation by equation rather than FE in a short panel (Chapter 13 §3.9, §4.4)
    - A binary, ordered, or multinomial outcome → probit and logit with APEs, a control function for an endogenous regressor, FE logit or CRE probit for panels (Chapter 14 §3.3, §3.5, §3.7 to §3.9)
    - You care about the whole distribution rather than the mean → conditional QR, QTE, RIF regression (Chapter 15 §3.3, §3.5, §3.6); IV-QR for an endogenous treatment (Chapter 15 §3.7), and, with a control group, CIC to compare the treated group's distributions before and after a policy (Chapter 15 §3.9)
    - Standard errors: clustering, HAC, the bootstrap, and fixes for few clusters (Chapter 10 §3.3 to §3.5, §4.2)
- **You only want to describe, predict, or characterize a relationship curve** (no causal claim)
    - You want the data to decide the functional form and to avoid specification error → kernel estimation / local linear / splines / partially linear (Chapter 16 §3.1 to §3.4, §4.3)
    - You want to make or evaluate decisions with machine predictions or labels → first check for selective labels (Chapter 19 §2.5), and do not use the same gold labels both to train the model and to estimate the correction (Chapter 19 §3.4); guard against attenuation when a machine-generated variable enters a regression (Chapter 36 §3.1)
- **You want the causal effect of some treatment** (treatment effect). First look at how treatment is assigned:
    - First use Chapter 18 §2.1 to fix the unit, treatment, version, timing, exposure, outcome, population, and assignment; when a variable comes from platform logs or machine labels, first run the measurement audit of Chapter 19 §3.2 to §3.3 (checking the machine variable's errors against a random gold sample)
    - The variable is a proxy from an archival database on firms (ROA, Tobin's q, patent counts, and so on) → first check the source, the definition, and the coverage, then redo the analysis with another proxy for the same construct (Chapter 19 §2.6)
    - Treatment is randomly assigned (RCT / online A/B test) → difference in means and randomization inference (Chapter 17 §4.1); power, MDE, CUPED, sequential testing (Chapter 27 §3.1 to §3.3)
        - Random assignment but incomplete take-up → the difference in means estimates the ITT; for the effect of take-up itself, use assignment as the instrument to estimate the LATE of compliers (Chapter 20 §3.4)
        - You want to rule out unbalanced assignments before launch → stratification or rerandomization, with inference that follows the assignment (Chapter 27 §3.7); covariates for precision → the Lin estimator (Chapter 27 §3.8)
        - You want to lose less while the experiment is running, and the outcome is visible before the next assignment → adaptive assignment (a multi-armed bandit), with a probability floor fixed in advance, every assignment probability recorded, and inference weighted by the recorded probabilities (Chapter 27 §3.10, §4.5)
        - The decision depends on an outcome that comes months later → a long-run holdout or continued follow-up of both groups first; when waiting is not possible, the surrogate index, with an argument for surrogacy and for the comparability of the two samples, and a standard error that includes the error of the historical sample (Chapter 28 §3.10, §4.9)
    - Observational data with non-random treatment; next, look for the source of identification:
        - You believe the confounders are all observed (selection on observables) → matching / IPW / AIPW (Chapter 17 §4.3 to §4.5); high-dimensional covariates or complex nuisance → DML (Chapter 26 §3.2)
            - You want the weighted covariate means to balance exactly → entropy balancing or just-identified CBPS (Chapter 17 §4.7)
        - Treatment is endogenous but there is an instrument that is relevant, exogenous, and satisfies exclusion and monotonicity → IV / LATE (Chapter 20 §3.4); you want the marginal population and extrapolation weights → MTE and control functions (Chapter 20 §3.6 to §3.7)
            - The instrument is as good as random only given covariates → 2SLS saturated in the covariates, or κ weighting (Chapter 20 §3.8); testing the testable implications of the IV assumptions → the sub-density inequalities (Chapter 20 §3.9)
        - The regressor is endogenous and there is no credible instrument → first a sensitivity analysis that reports how much confounding the conclusion can withstand (Chapter 25 §2.2 to §2.5); to keep a point estimate → the instrument built from heteroskedasticity or the Gaussian copula correction, at the price of replacing the exclusion restriction by an assumption on distributions (Chapter 25 §3.10, §4.9)
        - A running variable that triggers treatment only once it crosses a cutoff → sharp RD (Chapter 23 §3.1); a threshold that only changes the probability of treatment → fuzzy RD (Chapter 23 §3.5); a threshold that only changes the slope of a policy → regression kink (Chapter 23 §3.6)
            - The running variable takes only a few values → honest intervals (Chapter 23 §3.4) or local randomization between the nearest support points on either side of the cutoff (Chapter 23 §3.3)
            - Several cutoffs or a geographic boundary → the weights of normalized pooling and geographic RD (Chapter 23 §3.7); you want the effect away from the cutoff → multi-cutoff extrapolation (Chapter 23 §3.8)
            - The same cutoff also triggers an old treatment, and there is a period with the old treatment alone → difference-in-discontinuities (Chapter 23 §3.9)
        - Panel data with pre- and post-periods and a control group → 2×2 DiD and event studies (Chapter 21 §3.1, §4.2)
            - Staggered timing → CS, Sun-Abraham, BJS, or $DID_\ell$ (Chapter 21 §4.5): static TWFE is biased when effects vary over time (Chapter 21 §4.3), and when effects differ across cohorts, the event-study coefficients of dynamic TWFE contaminate one another, so even pre-period coefficients can be nonzero (Chapter 21 §4.4); parallel trends holds only approximately → HonestDiD (Chapter 21 §6.9)
            - Only some units in the treated group take up treatment (fuzzy, partial take-up) → Wald-DID; when the effect for the incumbent treated may change, Wald-TC or Wald-CIC (Chapter 22 §3.1, §3.3 to §3.4)
            - Dose or continuous treatment → with zero-dose units, estimate $\mathrm{ATT}(d \mid d)$, and the slope also requires strong parallel trends (Chapter 22 §3.5); with no zero-dose units → HAD (Chapter 22 §3.6)
            - Treatment can switch on and off or take several values (non-absorbing) → $DID_\ell$ (Chapter 22 §3.7)
            - Parallel trends holds only given pre-treatment covariates, and there are many covariates with complex relations → DML-DiD (Chapter 26 §3.7)
        - Only one (or very few) treated units, plus a set of untreated donors and a long enough pre-period → synthetic control (Chapter 24 §3.1)
            - Poor pre-period fit, or the treated unit outside the convex hull → augmented SC; donors very different from the treated unit → penalized SC (Chapter 24 §3.4)
            - Inference → in-space and in-time placebos (Chapter 24 §4.2), or the conformal test and `scpi` prediction intervals (Chapter 24 §3.7)
            - Not yet launched and choosing pilot units → synthetic design (Chapter 24 §3.8)
        - Several treated units or staggered adoption, with the counterfactual built from donor weights or a factor structure → multisynth (Chapter 24 §3.6) or synthetic DiD (Chapter 24 §3.3); trends driven by a factor structure → IFE or matrix completion (Chapter 24 §3.5)
        - The outcome is the reaction of a stock price to news with a known date → the event study with stock returns, whose counterfactual comes from the market model and needs no untreated comparison units (Chapter 24 §3.9); many firms announce on the same day → the portfolio test or a test adjusted for the correlation (Chapter 24 §4.4)
    - You want to know whether the effect varies with a pre-treatment characteristic named in advance → the linear interaction model, reporting the whole marginal-effect curve and checking linearity and common support with bins (Chapter 18 §3.10, §4.9)
    - You care about heterogeneous effects (who benefits most) or the optimal assignment policy (whom to treat) → causal forest / GATES / policy tree (Chapter 26 §3.4 to §3.6)
    - A policy has never been deployed, and only the log left by another policy is at hand → off-policy evaluation: check the mean of the weights and overlap first, then report the inverse probability and the doubly robust estimates side by side (Chapter 27 §3.10, §4.5)
    - The core identifying assumption holds only approximately and you want to quantify how large a departure would overturn the conclusion → sensitivity, negative controls, bounds, and the breakdown frontier (Chapter 25 §2.2 to §2.5, §3.1 to §3.2)
    - One unit's treatment changes the outcomes of other units, or the goal is a market-wide rollout → cluster / two-stage / switchback marketplace experiments (Chapter 28 §3.2 to §3.5)
- **You want counterfactuals, substitution patterns, market power, or welfare** (structural modeling). First look at what data you have:
    - Individual-level choice data (who chose what among several options) → discrete choice, moving from logit to nested logit to mixed logit as the substitution pattern grows richer (Chapter 29 §3.1, §3.5)
    - Market data cannot help because the product does not exist yet, the price has never varied, or the product is free → a choice experiment (conjoint analysis) with randomized attribute levels: part-worths for willingness-to-pay and shares, the AMCE to describe which attributes move choices, and pooling with market choices where there are any (Chapter 29 §3.6, §4.6)
    - Only market-level shares and prices, with endogenous prices → BLP demand: the Berry inversion plus the contraction plus demand instruments (Chapter 30 §3.1, §3.4)
    - Demand already estimated, and you want to recover markups and marginal costs, simulate a merger, or test conduct → supply-side first-order conditions and merger simulation (Chapter 31 §3.1, §3.3 to §3.4, §4.2, §4.5)
    - You want to explain how many firms a market has and their entry and exit decisions → if only the total intensity of competition matters, model the number of entrants with the Bresnahan-Reiss threshold model or Berry's model of heterogeneous firms (Chapter 32 §4.1, §4.2); to model each firm's entry decision rather than the number of entrants, use Seim if you accept incomplete information (Chapter 32 §4.3); if competitive effects differ across firms and you make no assumption on equilibrium selection, use Ciliberto-Tamer partial identification (Chapter 32 §3.4, §4.4)
    - The decision is dynamic: today's choice changes tomorrow's state (replacing equipment, adopting technology, optimal stopping) → single-agent Rust NFXP or Hotz-Miller CCP (Chapter 33 §4.1, §4.3)
- **Specific phenomena of the digital economy** (combining the tools above)
    - Output elasticities of IT or AI, returns and TFP, the factor-share benchmark, growth accounting and the task model → Chapter 5 §3.1 to §3.3, §6.2 to §6.4; first split the coefficient into the target quantity plus transmission bias, measurement error, and omitted organizational capital (Chapter 5 §7)
    - How IT changes firm boundaries, incentives and decision rights, and knowledge hierarchies → Chapter 5 §4.1 to §4.4
    - Peer effects, diffusion and seeding, social learning from reviews and cascades, voluntary contributions to UGC, and contests → Chapter 6 §3.1 to §3.5, §4.3 to §4.4; a naive regression on neighbors counts homophily as influence, and Chapter 6 §1, §3.3, §6.5 show by how much; identification through reference groups that do not fully overlap is in Chapter 34 §3.5, and experiments under network interference are in Chapter 28
    - Two-sided platform pricing, network effects and tipping, switching costs and lock-in → Chapter 34 §2.1, §2.2, §2.6
    - Consumer search frictions, limited consideration sets, advertising and experience goods → Chapter 35 §2.2, §2.4 to §2.5, §3.1, §3.3, §3.6
    - Algorithmic pricing, AI adoption, organizational complements, inference with machine-generated variables, and the economics of data → Chapter 36 §2.1 to §2.3, §3.1 to §3.5

The language of counterfactuals and welfare comes from Part I: consumer surplus, CV/EV, and market power (Chapter 1 §4.1, Chapter 4 §2).

For a quick lookup by data shape, use the table below:

| Data / situation | First-choice method | Chapter |
|---|---|---|
| Non-negative outcomes with many zeros; censoring or durations | PPML; MLE, QMLE | Chapters 7, 8 |
| Count outcome, variance above the mean or many zeros | PPML with robust standard errors, negative binomial beside it; zero-inflated, hurdle for the two margins | Chapter 7 |
| Outcome recorded only for a self-selected part of the units | selection model (needs an excluded variable); Lee bounds | Chapters 8, 25 |
| Missing values in a covariate or the outcome | complete cases, weighting, or multiple imputation, depending on what determines missingness | Chapter 18 |
| Several moment conditions; simultaneous equations | GMM, MD; 2SLS, 3SLS | Chapters 9, 11 |
| Panel + individual effects; lagged dependent variable | FE, RE, FD, CRE; AB, BB | Chapters 12, 13 |
| Several variables in a panel that affect one another, which one leads | panel VAR, Granger test, impulse responses | Chapter 13 |
| Binary or multinomial outcomes; distributional effects | APE, control function; QR, QTE, RIF | Chapters 14, 15 |
| Randomized experiment, online A/B test | difference in means + randomization inference; power, CUPED, sequential testing | Chapters 17, 27 |
| Experiment whose assignment probabilities adapt; a new policy evaluated on logs | probability floor, weighting by the recorded probabilities; inverse probability and doubly robust | Chapter 27 |
| Experiment whose long-run outcome is not in yet | long-run holdout; surrogate index, corrected by random follow-up | Chapter 28 |
| Platform logs / machine labels | measurement audit, random validation sample, PPI | Chapter 19 |
| Proxies from archival databases on firms | check source and definition, redo with another proxy | Chapter 19 |
| Observational data, confounders observed | matching / IPW / AIPW; DML in high dimensions | Chapters 17, 26 |
| Endogenous treatment + valid instrument | IV / LATE / MTE / control function | Chapter 20 |
| Endogenous regressor, no credible instrument | sensitivity; heteroskedasticity-based instrument, copula correction | Chapter 25 |
| Running variable + cutoff | sharp, fuzzy, kink; honest or local randomization for a discrete score; multiple cutoffs and extrapolation | Chapter 23 |
| Panel + staggered treatment timing | DiD / event study; CS / SA / BJS / $DID_\ell$ when staggered; HonestDiD | Chapter 21 |
| Partial take-up, dose, or switching treatment | Wald-DID / TC / CIC; $\mathrm{ATT}(d \mid d)$, HAD; $DID_\ell$ | Chapter 22 |
| Few treated units + donor pool | SC, ASC, penalized SC, SDID; conformal, `scpi` | Chapter 24 |
| Many treated units + factor structure | multisynth, IFE, matrix completion | Chapter 24 |
| Stock-price reaction to news | event study with stock returns: market model, CAR | Chapter 24 |
| Assumptions hold only approximately / hidden bias | sensitivity, negative controls, partial ID | Chapter 25 |
| Does the effect vary with a characteristic named in advance | linear interaction model: marginal-effect curve, bins | Chapter 18 |
| Want heterogeneous effects / policy | causal forest / policy learning | Chapter 26 |
| Spillover / marketplace rollout | cluster, two-stage, switchback | Chapter 28 |
| Individual choice data, want substitution elasticities | logit / nested / mixed logit | Chapter 29 |
| Product not on the market yet, price that never varied, or free product | choice experiment, conjoint analysis; part-worth ratios, AMCE | Chapter 29 |
| Market shares + endogenous prices | BLP demand | Chapter 30 |
| Demand in hand, want markups / mergers | supply-side FOC / merger simulation | Chapter 31 |
| Entry / market structure | Bresnahan-Reiss / partial identification | Chapter 32 |
| Dynamic single-agent decisions | Rust NFXP / Hotz-Miller CCP | Chapter 33 |

## 3 Cross-Software Command Map

Each row of the table below is one method, giving the main commands in R, Python, and Stata, with R as the primary language. Every R function was confirmed to exist, one by one, in R 4.6.1, and every Python and Stata command was checked against its official documentation or package page. A blank cell means we could not verify a widely used standard implementation; the corresponding chapter mostly implements the formula by hand (base R's `optim`, `glm`, and matrix algebra suffice), and we leave the cell blank rather than invent an API. Package and function names may change across versions, so check the respective documentation before use.

| Method (chapter) | R | Python | Stata |
|---|---|---|---|
| Network centrality, the key player, and small-world graphs (6) | `igraph::alpha_centrality`, `igraph::eigen_centrality`, `igraph::sample_smallworld`, `igraph::mean_distance`, `igraph::transitivity` | `networkx` katz_centrality, eigenvector_centrality, watts_strogatz_graph, average_shortest_path_length, transitivity |  |
| OLS and high-dimensional fixed effects (12) | `fixest::feols`, `plm::plm` | `linearmodels` PanelOLS, `pyfixest` | `reghdfe`, `xtreg` |
| NLS and the sandwich (7) | `nls`, `sandwich::sandwich` | `scipy.optimize.least_squares` | `nl` |
| Poisson PML (7) | `fixest::fepois`, `glm` | `pyfixest`, `statsmodels` Poisson | `ppmlhdfe`, `poisson` |
| Negative binomial, zero-inflated, and hurdle models (7) | `MASS::glm.nb`, `pscl::zeroinfl`, `pscl::hurdle` | `statsmodels` NegativeBinomial, ZeroInflatedPoisson, ZeroInflatedNegativeBinomialP | `nbreg`, `zip`, `zinb` |
| Two-step M-estimation, bootstrap both steps together (7) | `boot::boot` | `scipy.stats.bootstrap` | `bootstrap` |
| MLE, Tobit, and durations (8) | `maxLik::maxLik`, `censReg::censReg`, `survival::survreg` | `statsmodels` GenericLikelihoodModel, `lifelines` | `ml`, `tobit`, `streg` |
| Sample selection model (8) | `sampleSelection::selection`, `sampleSelection::heckit` |  | `heckman` |
| LR and Wald tests (8, 10) | `lmtest::lrtest`, `lmtest::waldtest` |  | `lrtest`, `test` |
| GMM and the J test (9) | `gmm::gmm`, `momentfit::gmmFit` | `linearmodels` IVGMM | `gmm` |
| Classical minimum distance (9) |  |  |  |
| Robust and cluster standard errors (10) | `sandwich::vcovHC`, `sandwich::vcovCL`, `clubSandwich::vcovCR` | `statsmodels` `cov_type="cluster"` | `vce(robust)`, `vce(cluster)` |
| HAC (10) | `sandwich::NeweyWest` | `statsmodels` `cov_type="HAC"` | `newey` |
| Bootstrap and wild cluster bootstrap (10) | `boot::boot`, `fwildclusterboot::boottest` | `scipy.stats.bootstrap`, `wildboottest` | `bootstrap`, `boottest` |
| Delta method (10) | `car::deltaMethod` |  | `nlcom` |
| 2SLS and weak instruments (11) | `ivreg::ivreg`, `fixest::feols`, `ivmodel::AR.test` | `linearmodels` IV2SLS | `ivregress 2sls`, `ivreg2`, `weakiv` |
| SUR, 3SLS (11) | `systemfit::systemfit` | `linearmodels` SUR, IV3SLS | `sureg`, `reg3` |
| FE, RE, FD, CRE, and Hausman (12) | `plm::plm`, `plm::phtest` | `linearmodels` PanelOLS, RandomEffects, FirstDifferenceOLS | `xtreg`, `hausman`, `xthtaylor` |
| Dynamic panel GMM (13) | `plm::pgmm`, `plm::mtest` (difference GMM; system GMM: Chapter 13 §4.3) | `pydynpd` | `xtabond2`, `xtabond`, `xtdpdsys` |
| Panel VAR and Granger tests (13) | `plm::pgmm` (equation by equation), `plm::pgrangertest` (Dumitrescu-Hurlin test, unit by unit, needs a long $T$; not the Wald test on GMM estimates of Chapter 13 §3.9) |  | `xtvar` (Stata 19), `pvar`, `pvargranger`, `pvarirf` |
| Binary response and APEs (14) | `glm`, `marginaleffects::avg_slopes` | `statsmodels` Probit, get_margeff | `probit`, `logit`, `margins` |
| Control function and IV probit (14) |  |  | `ivprobit` |
| FE logit, bias correction, and CRE (14) | `survival::clogit`, `alpaca::feglm`, `alpaca::biasCorr`, `bife::bife` | `statsmodels` ConditionalLogit | `clogit`, `xtlogit, fe`, `xtprobit, re` |
| Ordered and multinomial response (14) | `ordinal::clm`, `MASS::polr`, `nnet::multinom`, `mlogit::hmftest` | `statsmodels` OrderedModel, MNLogit | `oprobit`, `mlogit`, `suest` |
| Quantile regression (15) | `quantreg::rq` | `statsmodels` QuantReg | `qreg`, `sqreg` |
| RIF, QTE, and CIC (15) | `rifreg::rifreg`, `qte::unc_qte`, `qte::cic` |  | `rifhdreg`, `cic` |
| Nonparametric and kernel regression (16) | `np::npreg`, `KernSmooth::locpoly`, `mgcv::gam` | `statsmodels` KernelReg | `npregress`, `lpoly` |
| Matching (17) | `MatchIt::matchit`, `Matching::Match` |  | `teffects psmatch`, `teffects nnmatch` |
| IPW / AIPW (17) | `WeightIt::weightit`, `AIPW::AIPW` | `doubleml` | `teffects ipw`, `teffects aipw` |
| Entropy balancing (17) | `ebal::ebalance`, `WeightIt::weightit` |  | `ebalance` |
| Marginal effects and checks of an interaction (18) | `marginaleffects::slopes`, `marginaleffects::plot_slopes` |  | `margins`, `marginsplot`, `interflex` |
| Multiple imputation and combining (18) | `Hmisc::aregImpute`, `Hmisc::fit.mult.impute` | `statsmodels` MICE | `mi impute`, `mi estimate` |
| Validation / PPI (19, 36) |  | `ppi_py` |  |
| IV / LATE and MTE (20) | `ivreg::ivreg`, `fixest::feols` | `linearmodels` IV2SLS | `ivregress 2sls`, `mtefe` |
| IV with covariates, κ weighting, and LATE inequality tests (20) |  |  |  |
| 2×2 DiD and event studies (21) | `fixest::feols`, with `sunab()` in its formula | `pyfixest` | `reghdfe`, `eventstudyinteract` |
| Staggered DiD: CS, BJS, two-stage, ETWFE, $DID_\ell$ (21) | `did::att_gt`, `did::aggte`, `didimputation::did_imputation`, `did2s::did2s`, `etwfe::etwfe`, `DIDmultiplegtDYN::did_multiplegt_dyn` | `csdid`, `differences`, `pyfixest` | `csdid`, `did_imputation`, `did2s`, `jwdid`, `did_multiplegt_dyn` |
| Goodman-Bacon decomposition (21) | `bacondecomp::bacon` |  | `bacondecomp` |
| HonestDiD (21) | `HonestDiD::createSensitivityResults`, `HonestDiD::createSensitivityResults_relativeMagnitudes` |  | `honestdid` |
| Fuzzy DiD (22) | `Rfuzzydid::fuzzydid` |  | `fuzzydid` |
| Doses, stayers, and HAD (22) | `contdid::cont_did`, `DIDmultiplegtSTAT::did_multiplegt_stat`, `DIDHAD::did_had` |  | `did_multiplegt_stat`, `did_had` |
| TWFE weight diagnostics (22) | `TwoWayFEWeights::twowayfeweights` |  | `twowayfeweights` |
| Sharp and fuzzy RD, kink (23) | `rdrobust::rdrobust`, `rdrobust::rdplot`, `rddensity::rddensity` | `rdrobust`, `rddensity` | `rdrobust`, `rddensity` |
| Local randomization, honest intervals, multiple cutoffs (23) | `rdlocrand::rdrandinf`, `rdlocrand::rdwinselect`, `RDHonest::RDHonest`, `rdmulti::rdmc`, `rdmulti::rdms` | `rdlocrand`, `rdmulti` | `rdrandinf`, `rdmc` |
| Difference-in-discontinuities (23) |  |  |  |
| Synthetic control and SDID (24) | `tidysynth::synthetic_control`, `Synth::synth`, `synthdid::synthdid_estimate` | `pysyncon` | `synth`, `sdid` |
| ASC, multisynth, IFE, and MC (24) | `augsynth::augsynth`, `augsynth::multisynth`, `fect::fect`, `gsynth::gsynth` |  |  |
| SC prediction intervals and inference (24) | `scpi::scest`, `scpi::scpi` | `scpi_pkg` | `scpi` |
| Synthetic control for experimental design (24) |  |  |  |
| Event study with stock returns (24) |  |  | `estudy`, `eventstudy2` |
| OVB sensitivity (25) | `sensemakr::sensemakr` | `PySensemakr` | `sensemakr` |
| Corrections without an instrument (25) |  |  | `ivreg2h` (instrument built from heteroskedasticity) |
| DML (26) | `DoubleML::DoubleMLPLR`, `DoubleML::DoubleMLIRM` | `doubleml`, `econml` | `ddml` |
| DML-DiD and doubly robust DiD (26) | `DRDID::drdid_panel` | `doubleml` DoubleMLDID | `drdid` |
| Causal forest and policy learning (26) | `grf::causal_forest`, `policytree::policy_tree` | `econml` CausalForestDML, DRPolicyTree |  |
| Power / MDE (27) | `power.t.test` | `statsmodels` TTestIndPower | `power twomeans` |
| Sequential testing boundaries (27) | `gsDesign::gsDesign` |  | `gsdesign` |
| Rerandomization and the Lin estimator (27) | `estimatr::lm_lin` |  |  |
| Adaptive assignment and off-policy evaluation (27) | `grf::multi_arm_causal_forest`, `policytree::double_robust_scores` | `obp`, `vowpalwabbit` |  |
| Marketplace / switchback (28) | `DeclareDesign::declare_model`, `DeclareDesign::diagnose_design` |  |  |
| Logit / conditional logit (29) | `mlogit::mlogit`, `survival::clogit` | `xlogit`, `biogeme` | `clogit`, `cmclogit` |
| Nested logit (29) | `mlogit::mlogit` | `biogeme` | `nlogit` |
| Mixed / RC logit (29) | `mlogit::mlogit` | `xlogit` | `cmmixlogit`, `mixlogit` |
| BLP demand (30) | `BLPestimatoR::estimateBLP` | `pyblp` |  |
| Markups and merger simulation (31) | `antitrust::logit`, `antitrust::upp.bertrand` | `pyblp` |  |
| Entry and structural partial identification (32) |  |  |  |
| Dynamic structural Rust / CCP (33) |  | `ruspy` |  |
| RE and CRE logit (34) | `lme4::glmer` |  | `xtlogit, re` |
| Consumer search (35) | `survival::clogit` |  |  |
| Measurement error and machine-generated regressors (36) | `simex::simex` | `ppi_py` |  |

The R cell for corrections without an instrument is blank: the R package REndo (Gui et al. 2023) implements the methods of Chapter 25 §3.10, but its functions were not checked in R 4.6.1, and the table lists only functions that were. The functions of three more R packages were not checked in R 4.6.1 either and are therefore not in the table: panelvar (panel VAR), interflex (binning and kernel estimates of the marginal effect; Hainmueller, Mummolo and Xu 2019), and mice (multiple imputation by chained equations; van Buuren and Groothuis-Oudshoorn 2011).

## 4 Common Pitfalls Checklist

Below we gather the most common errors from each chapter's "failure modes" section, grouped by method, for an item-by-item self-check before and after you run the analysis. Each item names only the problem and the direction of the fix; the full argument is in the corresponding chapter.

### Part I Microeconomic Foundations

- Production functions and the IT coefficient (Chapter 5): firms choose IT with the productivity they know, and this transmission bias pushes the coefficient up (by 0.048 in the levels regression on Heron, the simulated firm panel of Chapter 5); measurement error in the IT stock attenuates the coefficient toward zero, more so in short differences, so a coefficient that rises with the length of the difference can arise without any organizational capital; omitted organizational capital that complements IT lets IT take its credit (the levels coefficient is too high by 0.132). Before reporting the coefficient, say which target quantity it is meant to estimate.
- Reading an elasticity as a rate of return (Chapter 5): when the ratio of elasticity to share equals the markup ratio $\mathcal{M}$ there is no excess return, and only the part above $\mathcal{M}$ is one; with adjustment costs, a ratio away from $\mathcal{M}$ may only mean that the stock has not yet reached its target; the user cost must include the fall in IT prices; the long-run elasticity contains the contribution of organizational capital, so putting only IT capital in the denominator overstates the return.
- Reading homophily as contagion (Chapter 6): linked users have similar interests, and a naive regression of adoption on neighbors' adoption reads homophily as influence; on Linnet, the simulated network of Chapter 6, the influence is set at 0.05 and the naive regression averages 0.0916. The effects of peers' outcomes and of peers' characteristics also face the reflection problem, which needs a network whose reference groups do not fully overlap (Chapter 34 §3.5); in the end, identifying influence takes randomized exposure (Chapters 27 and 28).
- Network sampling and missing ties (Chapter 6): crawlers and surveys capture only part of the ties, so the share of adopted neighbors and centrality both carry measurement error, coefficients are attenuated toward zero, and rankings are scrambled, worst of all in networks where degrees are nearly equal: deleting 30% of Linnet's ties at random leaves on average only 13.6% of the top 20 in the top 20.
- Ratings and cascades (Chapter 6): when only people whose experience clears a threshold write, the average rating is both inflated and compressed, more inflated the lower the quality (for the case in which both extremes write more, see Chapter 35 §2.6), and cannot be read as quality directly; once a cascade starts, later people follow the majority of earlier actions and ignore their own signals, so many identical choices may aggregate only the information of the first few people, and a wrong cascade does not correct itself.

### Part II Econometric Core

- A misspecified mean (Chapter 7): the point estimate does not "blow up"; it targets the best approximation picked by the loss. Make the mean more flexible, run a RESET-type test, and put NLS and PPML side by side (a large gap between them is an alarm); base inference on the fully robust variance with the sample Hessian as bread. Report the units behind any log(1+y) coefficient, and do not read it as a percentage. With count outcomes, neither overdispersion nor a large share of zeros is a reason to give up PPML: the former only calls for robust standard errors, and the latter calls for a second process only when the question itself is about the two margins; the coefficients of a zero-inflated or hurdle model each describe one part, so report the coefficients together with the combined effect on the mean; reading the coefficient of the count part as a causal effect of the treatment also needs an argument that the two processes are independent given the covariates (Chapter 7 §3.9); the Vuong test cannot be used to decide whether there is zero inflation.
- Wrong standard errors (Chapters 7 and 8): the model's default standard errors are right only when $B_0 = \sigma^2 A_0$ or the whole likelihood is correctly specified, so report the sandwich by default; OPG often performs badly in finite samples; LR relies on the information matrix equality, so when the specification is in doubt use the robust Wald or LM test instead. A suspiciously narrow standard error often signals a wrong formula.
- Two-step estimation and the observation mechanism (Chapters 7 and 8): treating the first step as known generally makes the naive standard errors wrong, in a direction that depends on the case, so correct them with Chapter 7 Theorem 6 or bootstrap the two steps together; censoring must be independent of duration given the covariates (CENS.1), and sampling only the people still subscribed on a given date creates length-biased sampling. When the outcome is recorded only for some units, a selection correction without an excluded variable is identified only by the curvature of the inverse Mills ratio $\lambda$; name the excluded variable, argue why it affects only who is recorded, and report the two-step method and MLE side by side.
- Moment conditions (Chapter 9): randomization does not guarantee the exclusion restrictions; J only detects contradictions among moments, so when it rejects, first ask whether the cause is misspecification or effect heterogeneity (under the latter, the estimate targets a precision-weighted average); with many moments and a small sample, report Windmeijer standard errors under linear moment conditions with CUE as a cross-check, use the S confidence set for weak moments, and look first to the design for a remedy.
- The level of the standard errors (Chapter 10): heteroskedasticity-robust standard errors do nothing about within-cluster correlation, so cluster at the level of treatment assignment; the asymptotics are in the number of clusters $G$, and with few clusters (as a rule of thumb, fewer than thirty or forty) tests over-reject, so upgrade to $t(G-1)$, CR2, or the wild cluster bootstrap.
- Delta method and bootstrap (Chapter 10): when the denominator is near zero, the symmetric interval breaks down, so switch to a Fieller interval (percentile-t is unreliable there too); on correlated data, a naive bootstrap amounts to assuming iid, so use the block or wild cluster bootstrap; correct for multiple testing.
- IV and system estimation (Chapter 11): with exact identification, the exclusion restriction is completely untestable; with weak instruments, 2SLS is pulled toward OLS, so report the effective F and the AR set, and do not pick specifications by whether F clears 10; use the robust J for overidentification; a misspecified equation contaminates 3SLS, so report each equation's $J$ alongside equation-by-equation 2SLS; with heterogeneous effects, 2SLS estimates a weighted average under the two conditions of Chapter 11 §3.2; with several instruments, the condition that they push in the same direction must hold over their joint values.
- Panels (Chapter 12): default to FE, and use the robust Mundlak regression instead of the classical Hausman test; when covariates respond to past shocks, strict exogeneity fails, so run a lead test and compare FE with FD; when slopes are correlated with the regressor's within-unit variation, FE weights units by their within variance and quietly changes the estimand; attrition correlated with idiosyncratic shocks, and measurement error amplified by demeaning, both hurt FE.
- Dynamic panels (Chapter 13): in a short panel, a lagged dependent variable plus fixed effects produces the Nickell bias, and the regression runs without any warning; the power of $m_2$ is limited; on platforms where new merchants or new cities are still ramping up, BB.1 fails and system GMM can be worse, so report it alongside difference GMM; the number of instruments grows with the square of $T$, and with more instruments than units, the $J$ of a one-step fit equals the number of units and the two-step $J$ cannot exceed it, so a $p$-value near 1 is an alarm: collapse, limit the lag depth, and report the instrument count. In a panel VAR, a Granger test based on FE in a short panel carries the bias into the cross coefficients, so even a variable that does nothing appears to help prediction; Granger causality is a statement about prediction, not about a causal effect; results that do not change with the ordering do not prove that a response is causal, and the ordering has to be argued from institutional detail.
- Binary and multinomial response (Chapter 14): complete separation makes the MLE diverge, and the software may not warn you; the scale of the coefficients is set by the latent variance, so comparing coefficients across groups compares scales, and the sign of an interaction coefficient is not the sign of the cross-partial effect, so report APEs; a control function requires a continuous $D_i$, and plugging fitted probabilities of a binary endogenous regressor into a probit is inconsistent; FE logit gives no APE; the classical Hausman-McFadden test is distorted in finite samples, so use the version with stacked scores or estimate a nested logit directly.
- Quantiles (Chapter 15): a QTE is a shift of the distribution, not any person's gain or loss, and the latter requires rank invariance; a conditional QR coefficient is not a shift of the platform-wide distribution, for which you need RIF or distribution regression; intervals at tail quantiles are wide, and pointwise intervals do not license "the whole curve is significant"; QR curves fitted at different levels can cross, so rearrange them back into monotone order.
- Nonparametric smoothing and inference (Chapter 16): too large a bandwidth smooths away real bends, and too small a bandwidth chases noise; the boundary and sparse regions are the least trustworthy (kernel regression has boundary bias, so use local linear); at the optimal bandwidth, the bias and the standard deviation are of the same order, so you must undersmooth or correct the bias explicitly for the confidence interval to cover; beyond three or four continuous regressors the curse of dimensionality bites, so move to semiparametric methods.

### Part III Causal Identification Toolbox

- Selection on observables / matching (Chapter 17): the CIA is untestable, and balance and placebo checks are only indirect evidence; when overlap is poor, the IPW weights explode, and trimming changes the estimand; the bootstrap is invalid for NN matching with a fixed number of matches, so use the Abadie-Imbens variance; do not control for downstream variables that respond to treatment (bad controls).
- Research design (Chapter 18): first fix the unit, treatment, version, timing, exposure, outcome, population, and assignment; post-treatment controls can both change the estimand and open a collider path; the arrows in a DAG come from institutional assumptions, not from facts that a correlation matrix verifies automatically. The coefficient on a product term is not the whole answer about effect modification: when the effect first rises and then falls, or when a stretch has no treated units, the line still delivers coefficients and a confidence band; when only the treatment was randomized, the conclusion cannot be that the moderator changes the effect. Every way of handling missing values corresponds to an assumption about the missing-data mechanism, and the assumption has to be written down and argued; when the covariate is a confounder, mean imputation and the missing-data indicator are biased even if values are missing completely at random (Chapter 18 §3.11).
- Measurement (Chapter 19): high predictive accuracy does not guarantee downstream inference; the gold sample must represent the target population and carry reliable labels; the bias of a machine variable differs depending on whether it is on the left-hand or the right-hand side; PPI fixes measurement, not treatment endogeneity. The main trap with archival data is to treat a proxy as the construct and a database as the population: check the conclusion with another proxy for the same construct, and remember that a sample that contains only surviving firms, includes backfilled years, or uses numbers not yet published at the time changes the estimand before any regression is run.
- IV / LATE (Chapter 20): of the four assumptions only relevance is testable, and exclusion is the one most in need of argument and the hardest to see; weak instruments are the number-one threat, so report the first-stage F (the effective F under heteroskedasticity or clustering) and base the main inference on Anderson-Rubin; using the fitted values of a nonlinear first stage such as a probit directly as a regressor is consistent only if that first stage is correctly specified, and plugging in a nonlinear transform of them is the forbidden regression, which is in general inconsistent; the LATE is only the effect for compliers, so do not extrapolate it as the ATE.
- DiD (Chapter 21): under staggered timing, the weights of static TWFE are contaminated by forbidden comparisons, which bias the estimate downward or even flip its sign when effects grow, and what the Goodman-Bacon decomposition offers is an explanation: it shows which comparisons the bias comes from and how much weight each carries, and it is not a robustness check in itself; the action to take is to fix the target parameter first and then choose an estimator that can estimate this parameter (Section 6.3 of Chapter 21); flat pre-trends are low-power supporting evidence rather than proof, and proceeding only after a pre-test passes distorts the subsequent estimates, so use HonestDiD to report the departure needed to overturn the result; throwing in a lagged dependent variable to "absorb the trend" brings the Nickell bias; cluster at the level of treatment assignment; few treated clusters are the most dangerous case.
- Non-binary DiD (Chapter 22): a changing treatment rate in the control group is the main threat to fuzzy DiD, so first report the treatment rate in every cell and test A6, and when it fails, report only the TC or CIC bounds; when Wald-DID diverges systematically from Wald-TC and Wald-CIC, the most likely cause is a changing effect for the incumbent treated. In a dose design, do not read the slope as a causal response: that reading needs strong parallel trends (A10), and pre-trends have no power against violations of A10 that leave ordinary parallel trends (A9) intact; with no zero-dose units, run the quasi-untreated test first. A long-horizon $DID_\ell$ needs parallel trends over a longer window, and an insignificant placebo may only mean low power.
- RDD (Chapter 23): the number-one threat is manipulation and sorting, so use `rddensity` to look for bunching in the density and check that predetermined covariates pass smoothly through the threshold; when there is heaping at the cutoff, use a donut and report a range of radii; report how the estimate moves with the bandwidth, do not use global polynomials of order three or higher, and use local quadratic fits by default for kink designs; when the score takes only a few values, clustering by score value makes things worse, so report honest intervals with a sensitivity analysis over $M$, or use local randomization, and remember that $M$ cannot be estimated from the data; when the threshold triggers several treatments at once (compound treatment), the jump is their combined effect, and only institutional detail can rule this out; pooling several cutoffs requires stating the weights, and extrapolation rests on an untestable constant bias.
- Synthetic control (Chapter 24): when the pre-period fit is poor, do not force an interpretation of the gap; switch to augmented SC and report it alongside SDID and SC. A convex-hull violation is an extrapolation problem: when the treated unit lies outside the donors' convex hull, no convex combination can reproduce it. Interpolation bias is a different matter: even when the treated unit is inside the hull, donors far from it interpolate a possibly nonlinear response surface over a wide range and create bias, and the remedy is to keep only similar donors or to use penalized SC (Chapter 24 §3.4). "Non-unique weights" covers different cases: when the predictors lie outside the hull, the solution sits on a face of the hull's boundary and the weights are sparse, while inside the hull the weights that fit exactly form a whole set and the optimizer returns just one point of it (Chapter 24 §4.1); the dense weights of `tidysynth` come from the solver not reaching the exact optimum, not from non-uniqueness (Chapter 24 §4.3); either way, the weights need not recover the donors that generated the data and must not be read as "the true control group". Keep the donor pool clean and remove donors touched by spillover. With a single treated unit, the resolution of permutation inference is capped by the number of donors, but the conformal test and the `scpi` prediction intervals are also available (Chapter 24 §3.7); the conformal p-value depends on what you assume about the time structure of the shocks, so report several versions. In an event study with stock returns, when many firms announce on the same day, tests that assume independence declare effects significant that do not exist, so report the distribution of event days and use the portfolio test or a test adjusted for the correlation; when the market expects the news or the news leaks, the effect falls outside the window and the estimate is biased toward zero.
- Sensitivity / partial ID (Chapter 25): coefficient stability puts no constraint on unobserved confounding; the robustness value has no universal size threshold and must be compared against observed benchmarks; a negative-control failure must not be buried in the appendix; the identified set and the confidence interval express assumption uncertainty and sampling uncertainty respectively. For corrections without an instrument, if the feature that identifies (the heteroskedasticity, the skewness, or the groups of the treatment) comes entirely from the confounder, the bias is larger than that of OLS while every diagnostic that looks only at the treatment passes, so argue where the feature comes from before using such a method.
- DML / causal forest (Chapter 26): DML is not a master key: all its guarantees rest on the product-rate condition, and when the sample is too small or the nuisance too complex, the point estimate is biased and the interval undercovers; when unconfoundedness and overlap fail, ML cannot save you either; ML will fit heterogeneity that does not exist, so validate through calibration, GATES, and RATE; the regret guarantee of policy learning is only relative to a restricted policy class.
- Digital experiments (Chapter 27): peeking (monitoring continuously and stopping the moment the result is significant) poisons everything downstream, so use always-valid or group-sequential boundaries; interference is subtle (it does not violate randomization and the p-value looks fine, yet the experiment precisely estimates a quantity you did not want), and the fix is to change the design (cluster, switchback) rather than to test; use an SRM chi-square test as the first guardrail; handle multiple comparisons with Bonferroni or FDR and pre-register; ex-post observed power carries no information. An adaptive experiment must not be analyzed as if it had a fixed split: the sample means of the arms are too low and the intervals cover too little, so fix the probability floor, the batch size, and the held-out users before the experiment starts, and weight by the recorded probabilities in the analysis; when the probabilities in the log are wrong, the doubly robust estimator is consistent only if the outcome model is right, so an off-policy evaluation starts by checking the mean of the weights.
- Interference / marketplace experiments (Chapter 28): an individual A/B test may correctly estimate the direct effect yet cannot recover the rollout effect; cluster leakage, carryover, and the wrong level of inference are the three big threats; the short-run experimental effect does not automatically equal the long-run equilibrium effect. A strong correlation between a short-run measure and the long-run outcome does not establish surrogacy, and a treatment can raise the surrogate index and lower the long-run outcome; the interval of the index is just as narrow when surrogacy is wrong, so fix the list of surrogates in advance, count the errors of both samples in the standard error, and follow a random part of the users for the correction.

### Part IV Structural Methods

- Discrete choice (Chapter 29): logit coefficients are identified only up to a scale normalization and cannot be compared in magnitude across models or samples; what is comparable are ratios and elasticities; wrongly imposing IIA does not raise an error automatically, and under separation a finite MLE may not even exist; getting the nests wrong in nested logit sends the substitution pattern in the wrong direction, and forgetting to instrument the endogenous within-nest share pushes $\lambda$ toward 0, faking a strong within-nest correlation that does not exist (Chapter 30 §4.2); the variance terms of mixed logit are identified by rich choice-set variation; a panel can strengthen this identification substantially but is not necessary; the second-step standard errors of a control function must account for the first step; standard SML retains simulation bias at a fixed number of draws $R$. In a choice experiment, the AMCE is neither a preference nor demand, so compare groups by marginal means and estimate part-worths when the question is willingness-to-pay or shares; a bias in the price coefficient of stated choices goes straight into the willingness-to-pay, and the standard error gives no warning, so give the choices consequences, or pool them with market choices and test proportionality.
- BLP demand (Chapter 30): the validity of the price instrument is the foundation (a cost shifter must enter only through cost, and BLP instruments degenerate into weak instruments in large markets); random coefficients that collapse toward zero quietly pull the model back to IIA, so report the standard errors of $\sigma$ and the instrument strength; too loose a contraction tolerance lets error seep into the outer GMM (MPEC sidesteps this problem); zero shares leave the log share undefined, and discarding them casually introduces selection bias.
- Supply side / mergers (Chapter 31): conduct cannot be identified from the first-order conditions themselves: two conduct assumptions that both yield positive costs cannot be told apart from costs alone, so report cost plausibility together with a Rivers-Vuong test, and do not default to Bertrand; a misspecified demand (logit IIA understating near-neighbor diversion) propagates through the FOC and is systematically amplified in markups and merger price increases; an efficiency defense passes through to price only if marginal cost falls; merger simulation is static and short-run, and its extrapolation is limited by the Lucas critique.
- Entry / partial identification (Chapter 32): multiple equilibria break point identification, and forcing in an equilibrium-selection mechanism makes the estimate drift with the assumption, so be open about this dependence or switch to partial identification; the information structure (complete versus incomplete information) must be argued from institutional detail and is not a technical option to switch at will; the identified set can be so wide that it carries no information, yet its width is itself informative.
- Dynamic structural models (Chapter 33): the discount factor $\beta$ is generally not identified, and assuming that fixing it is harmless is a common form of overconfidence, so report how the conclusion changes at several values of $\beta$ or identify it formally with an exclusion restriction; conditional independence rules out persistent unobserved heterogeneity, and a violation biases the estimates, so model types explicitly (finite mixtures); the validity of counterfactuals is exactly what the Lucas critique questions; the CCP first step is noisy on rarely visited states, so smooth the estimates or gather more data.

### Part V Topics in the Digital Economy

- Platforms / switching costs (Chapter 34): the bias in estimated switching costs is unambiguously upward: as long as persistent heterogeneity is left uncontrolled, they are almost never understated, so when you see a large switching cost, first ask "how much preference has been mistaken for lock-in?"; the initial-conditions problem is especially severe in a short panel, so when the panel is not long, default to Wooldridge's CRE approach; peer and network effects face the reflection problem: reference groups that do not fully overlap make it possible to separate the effect of peers' outcomes from that of peers' characteristics, and exogenous group assignment rules out self-selection into groups (Chapter 34 §3.5, §7).
- Search / advertising (Chapter 35): in a search market, a full-information model's price coefficient is attenuated systematically toward zero, and a large sample cannot save it; when the search logs show shallow search, it is time to change the model; getting the sequential versus fixed-sample protocol wrong misspecifies the simulated search process, so estimate both and, when the options look alike before search, test between them with the prevalence of return visits; the exogeneity of the ranking cannot be taken for granted and needs a ranking experiment or the quasi-random perturbation from an algorithm change; advertising effects are the most easily exaggerated by selection, and an ROI based on observational correlations should be discounted heavily.
- AI / technology adoption / algorithms / data (Chapter 36): machine-prediction error is often non-classical, and the gold subsample must represent the target population; AI access, actual use, and workflow redesign are different treatment margins; an interaction with observed use usually suffers from post-treatment selection, and organizational complementarity is best studied with factorial assignment; short-run productivity does not equal the long-run payoff in skills and along the J-curve; algorithmic collusion appearing in simulation is not collusion in reality, and establishing the latter requires field evidence.

Taken together, these pitfalls point to a single lesson that runs through the whole book: the credibility of a method lies not in the sophistication of the regression specification or the algorithm, but in whether the identifying assumptions are laid on the table and in how the conclusion moves when those assumptions are loosened. A reference sheet can help you recall the formulas, the commands, and the common traps, but stating the assumptions clearly and reporting sensitivity honestly always sends you back to the main text and to your own judgment about the institutional background.

## 5 Design Checklists and Reporting Standards

The first four sections are organized by method; this section is organized by design: once you have chosen a design, and before you report results, go through the checklist that matches it item by item. Before you start, write the one-page design plan of Section 4.8 of Chapter 18, and do not look at outcomes during the design stage (Section 4.7 of Chapter 18). Each item restates only the conclusion of the section in parentheses; for the conditions and the argument, go back to the source. The diagnostics on these lists can catch obvious errors, but they cannot prove the identifying assumptions (Section 7 of Chapter 18).

### 5.1 Selection on Observables

- Ask Cochran's question first: how would you run this study as an experiment? Subclassify on the propensity score and analyze the data as a stratified randomized experiment (Section 3.10 of Chapter 17).
- Run the balance diagnostics before looking at outcomes: report standardized differences and variance ratios, draw a Love plot, and do not use the t statistic as the yardstick of balance (Section 4.6 of Chapter 17).
- Plot the propensity score by group to check overlap; trimming changes the estimand, so report the estimates before and after trimming and the units dropped (Section 7 of Chapter 17).
- When balance is not good enough, switch to methods that target balance directly; do not use CEM alone, but report it next to a method that keeps all adopters, together with the share of adopters it drops (Section 4.7 of Chapter 17).
- For NN matching with a fixed number of matches, use the Abadie-Imbens variance for the standard error, not the bootstrap (Section 4.3 of Chapter 17).
- Use only pre-treatment values of covariates, and do not control for downstream variables that respond to treatment (Section 7 of Chapter 17).
- A placebo outcome and a second control group are supporting evidence; passing them does not prove the CIA (Section 7 of Chapter 17).
- With many covariates and complex relations, use DML; repeat the cross-fitting, report the median, and let the standard error include the dispersion across splits (Section 4.1 of Chapter 26).

### 5.2 Instrumental Variables

- State which kind of design the instrument comes from; inference belongs at the level where the identifying variation lies (Section 4.7 of Chapter 20).
- Before estimating, run three diagnostics: a balance regression, the first stage and reduced form plotted by group, and visual IV (Section 4.6 of Chapter 20).
- Report the first-stage F of the excluded instruments, the effective F under heteroskedasticity or clustering; when the instrument may be weak, base the main inference on Anderson-Rubin (Section 4.4 of Chapter 20).
- When the instrument is as good as random only given covariates, 2SLS is a convex average of cell-level LATEs only if it is saturated in the covariates (or the rich-covariates condition holds), and κ weighting gives the LATE of all compliers (Section 3.8 of Chapter 20).
- Test the sub-density inequalities; a non-rejection is not evidence that the assumptions hold (Section 3.9 of Chapter 20).
- Exclusion can only be argued: devote a full paragraph to why the instrument works only through the treatment; when OLS is near zero and IV is an order of magnitude larger, suspect the instrument first; an exogenous shock used as an instrument also needs pretreatment balance (Section 7 of Chapter 20).
- The LATE is the effect for compliers only, and different instruments move different compliers (Section 3.5 of Chapter 20); before using it, ask whether the population your policy targets is this group (Section 7 of Chapter 20).
- When there is no credible instrument and you use a heteroskedasticity-based instrument or the copula correction instead, state which feature of the data identifies and give evidence for it, report the estimate next to OLS, and say what a credible violation would do (Section 4.9 of Chapter 25).

### 5.3 Difference-in-Differences

- State the rule by which units enter treatment: selection on persistent levels is compatible with parallel trends, while selection on transitory shocks that mean-revert generally biases DiD (Section 3.9 of Chapter 21).
- In a staggered design, do not use static TWFE as the main estimator: fix the target parameter first, then choose among CS, Sun-Abraham, BJS, and $DID_\ell$ and state the aggregation weights; weighting by units or by population is itself a choice of estimand (Section 4.5 of Chapter 21).
- Run the five design diagnostics: a placebo outcome, another control group, long differences for the pre-treatment coefficients, an equivalence test in place of "not rejected", and a carryover test when treatment can end (Section 4.9 of Chapter 21).
- Flat pre-trends are only low-power supporting evidence; use Rambachan-Roth to report the departure needed to overturn the conclusion, under both SD and RM (Section 7 of Chapter 21).
- Cluster at the level of treatment assignment; with few clusters, use CR2 or the wild cluster bootstrap, and when the treated clusters number in the single digits, use randomization inference (Section 4.7 of Chapter 21).
- Use only pre-treatment values of covariates (Section 4.6 of Chapter 21); do not control for variables that respond to treatment, and do not add a lagged dependent variable to "absorb the trend" (Section 7 of Chapter 21).
- When parallel trends holds only given covariates and there are many of them, use the orthogonal score of DML-DiD (Section 3.7 of Chapter 26).
- Report several reasonable estimators side by side, state which parallel trends each relies on, and say which specifications you tried (Section 7 of Chapter 21).

### 5.4 Regression Discontinuity

- Check for manipulation and sorting: use `rddensity` to look for bunching in the density, and check that predetermined covariates pass smoothly through the threshold (Section 3.2 of Chapter 23).
- Establish which treatments the cutoff triggers; when the same line also carries an old treatment and there is a period with the old treatment alone, net it out with a difference in discontinuities (Section 3.9 of Chapter 23).
- Estimate with local linear regression and robust bias-corrected intervals, not with high-order global polynomials (Sections 4.2 and 4.3 of Chapter 23); report how the estimate moves with the bandwidth (Section 7 of Chapter 23).
- Fix the placebo cutoffs in advance, fit each on one side only, and adjust for multiple testing; test continuity with the outcome predicted from covariates; draw RD plots with small bins and no fitted lines (Section 4.8 of Chapter 23).
- When the score takes only a few values, do not cluster by score value; report honest intervals with a sensitivity analysis over $M$ (Section 3.4 of Chapter 23), or use local randomization between the nearest support points on either side of the cutoff (Section 3.3 of Chapter 23).
- With heaping at the cutoff, use a donut and report a range of radii (Section 4.6 of Chapter 23).
- Covariates serve precision only, provided they do not jump at the cutoff (Section 4.5 of Chapter 23).
- Compute the power and the MDE in advance with `rdpower` (Section 4.7 of Chapter 23).

### 5.5 Synthetic Control

- Look at the pre-period RMSPE first; when the fit is poor or the treated unit lies outside the donors' convex hull, report augmented SC, SDID, and SC side by side (Section 7 of Chapter 24).
- Keep the donor pool clean: remove donors that were also treated, were touched by spillovers, or suffered large shocks of their own (Section 7 of Chapter 24).
- Rank in-space placebos by the post/pre MSPE ratio, and use in-time placebos to check the timing (Section 4.2 of Chapter 24).
- With a single treated unit, the conformal test and the `scpi` prediction intervals are also available (Section 3.7 of Chapter 24); the conformal p-value depends on what you assume about the time structure of the shocks, so report several versions (Section 7 of Chapter 24).
- Software defaults change the numbers: report solver tolerances and cross-validated tuning parameters with the results (Section 4.3 of Chapter 24).
- With many treated units, report the selected number of factors $r$ and re-estimate at neighboring values of $r$; for multisynth, report $\pi_{\mathrm{pool}}$ and run a sensitivity analysis over it (Section 7 of Chapter 24).
- When you choose pilot units in advance with a synthetic design, the bias bound grows with the number of candidate units and shrinks as the fitting period lengthens (Section 3.8 of Chapter 24).

### 5.6 Experiments

- Before launch, set the MDE and the sample size by a power calculation (Section 3.1 of Chapter 27); report the confidence interval even when the result is not significant, and do not defend it with ex-post observed power (Section 7 of Chapter 27).
- Put every experiment through an SRM chi-square test first; if it fails, check the assignment and logging pipeline before looking at results (Section 7 of Chapter 27).
- Write the stratification variables, the acceptance threshold $a$, and the random seed into the pre-analysis plan; run inference under the same assignment, and in a stratified design permute only within strata (Sections 3.7 and 3.9 of Chapter 27).
- Adjust for covariates with the Lin estimator, with interactions above all when the groups are unequal, as in a holdout (Section 3.8 of Chapter 27); report the difference in means first and flag any adjustment outside the plan (Section 7 of Chapter 27).
- Under incomplete compliance, randomization identifies the ITT; the CACE also needs exclusion and monotonicity, and neither per-protocol nor as-treated comparisons give the CACE (Section 3.9 of Chapter 27).
- No peeking: continuous monitoring needs a sequential test such as an always-valid one (Section 3.3 of Chapter 27); correct for multiple testing across metrics and subgroups (Section 3.4 of Chapter 27).
- With adaptive assignment, fix in advance the primary outcome, the probability floor, the batch size, and the share of users held out with a fixed split; write the assignment probabilities of every batch into the log, and weight by the recorded probabilities in the analysis (Sections 3.10 and 4.5 of Chapter 27).
- Before a choice experiment goes live, fix the attributes, their levels, and the number of tasks, include an opt-out when the level of demand matters, and write down how the attention check will be used. Report the distribution of the levels together with the AMCE, cluster by respondent, and report the ratio of the means, the mean of the individual ratios, and the median of the willingness-to-pay separately (Sections 3.6 and 4.6 of Chapter 29). Give the choices consequences, or pool them with market choices and test proportionality (Section 7 of Chapter 29).
- Run the experiment over at least one full weekly cycle and watch for novelty and primacy effects (Section 7 of Chapter 27).
- When you suspect interference through shared capacity or inventory, switch to a cluster or switchback design; see Section 5.7 (Sections 3.5 and 3.6 of Chapter 27).

### 5.7 Interference and Marketplace Experiments

- State the level of analysis and the target quantity first: the firm level, the market level, or the gain relative to a world without the program; the three answer three different counterfactuals (Section 2.4 of Chapter 28).
- Choose the design by the target quantity and the channel of interference; draw clusters from pre-treatment transaction data and measure the share of cross-boundary transactions (Section 3.9 of Chapter 28).
- Write down the exposure mapping, count the units with zero exposure probability, and state which units the target quantity averages over; compare several plausible mappings (Section 7 of Chapter 28).
- Estimate the ICC and serial correlation from pre-treatment data, and compute the effective sample size and power from the design effect (Section 3.8 of Chapter 28).
- For a switchback, fix the number of carryover periods $\kappa$ and the washout rule in advance, and vary the block length and washout as a sensitivity check (Sections 3.6, 3.7, and 7 of Chapter 28).
- Standard errors must respect the level of randomization, and the market-level comparison of a two-stage design gets its precision from the number of markets; report the cross-boundary share and run a boundary sensitivity check (Section 7 of Chapter 28).
- An estimate at one saturation is not the effect of a full rollout, and a short-run experiment is not the long-run equilibrium (Section 2.5 of Chapter 28).
- When the decision depends on an outcome that comes months later, first ask whether a long-run holdout or continued follow-up of both groups is feasible; when waiting is not possible, fix the surrogates, the historical sample, and the definition of the long-run outcome before looking at results, and explain why surrogacy and the comparability of the two samples are credible (Sections 3.10 and 4.9 of Chapter 28). Include the error of the historical sample in the standard error, and check the surrogate index against past long experiments or a randomly drawn part of the users followed to the long-run outcome (Section 4.9 of Chapter 28).

### 5.8 Reporting Standards

A regression under selection on observables should come with at least a minimal sensitivity report (Section 4.7 of Chapter 25):

- the estimate and its standard error;
- $R^2_{Y\sim D\mid X}$, which is also the answer to the extreme scenario;
- $\mathrm{RV}$ and $\mathrm{RV}_\alpha$;
- bounds benchmarked at 1, 2, and 3 times the strongest observed covariate, with the adjusted estimate and interval;
- a contour plot and an extreme-scenario plot.

When the design offers other supporting evidence, add the placebo estimate and interval, the estimates from the two control groups and their difference, and the breakdown values that match the design (Section 4.7 of Chapter 25). A benchmark is a comparison, not an upper bound (Section 4.2 of Chapter 25); fix the sensitivity parameters, benchmarks, and ranges before looking at results (Section 7 of Chapter 25). The strength of the benchmark covariate is itself an estimate, so the intervals at 1, 2, and 3 times should count the sampling error in that strength, for example with a bootstrap (Section 6.3 of Chapter 25).

When variables come from platform logs, machine labels, archival databases, or a measure you built yourself, also report on the measurement itself:

- whether an outcome metric that the platform defines measures the construct: on-platform repeat purchases are contaminated by off-platform transactions, so either restrict the estimand to on-platform transactions or look for traces of off-platform trade (Section 2.1 of Chapter 19);
- for a self-built IT or AI measure, reconciliation with official statistics and a firm-by-firm match that shows its coverage, where agreement in the totals is only a necessary condition (Section 2.4 of Chapter 19);
- for a proxy from archival data, the database and file name, the item codes, the extraction date, the version of the link table, and the order of the filters, with the number of observations left after each step (Section 2.6 of Chapter 19);
- when the same construct has a measure from an independent source, its use as an instrument to undo the attenuation from classical error, which requires the two measures to err independently (Section 2.3 of Chapter 19).

An interaction and missing values can come up in any design. For an interaction, report the whole marginal-effect curve with its confidence band over the range where the moderator has data, the distribution of the moderator in the two groups, the scale on which the effect is measured, and the estimates by bin (Sections 3.10 and 4.9 of Chapter 18). For missing values, report how many values of each variable are missing in the treated and the control group, which missing-data mechanism is claimed and why, the complete-case estimate side by side with the estimate of the chosen approach, and the imputation model and the number of imputations (Section 4.10 of Chapter 18).

## 6 References

::: {.apa-refs}
- Abadie, A. (2003). Semiparametric instrumental variable estimation of treatment response models. *Journal of Econometrics, 113*(2), 231-263. https://doi.org/10.1016/S0304-4076(02)00201-4
- Acemoglu, D., & Restrepo, P. (2018). The race between man and machine: Implications of technology for growth, factor shares, and employment. *American Economic Review, 108*(6), 1488-1542. https://doi.org/10.1257/aer.20160696
- Aigner, D. J., & Cain, G. G. (1977). Statistical theories of discrimination in labor markets. *ILR Review, 30*(2), 175-187. https://doi.org/10.1177/001979397703000204
- Andreoni, J. (1990). Impure altruism and donations to public goods: A theory of warm-glow giving. *The Economic Journal, 100*(401), 464-477. https://doi.org/10.2307/2234133
- Angrist, J. D., & Imbens, G. W. (1995). Two-stage least squares estimation of average causal effects in models with variable treatment intensity. *Journal of the American Statistical Association, 90*(430), 431-442. https://doi.org/10.1080/01621459.1995.10476535
- Ballester, C., Calvó-Armengol, A., & Zenou, Y. (2006). Who's who in networks. Wanted: The key player. *Econometrica, 74*(5), 1403-1417. https://doi.org/10.1111/j.1468-0262.2006.00709.x
- Bass, F. M. (1969). A new product growth for model consumer durables. *Management Science, 15*(5), 215-227. https://doi.org/10.1287/mnsc.15.5.215 (Reprinted in *Management Science, 50*(12 Supplement), 1825-1832, 2004)
- Bergstrom, T., Blume, L., & Varian, H. (1986). On the private provision of public goods. *Journal of Public Economics, 29*(1), 25-49. https://doi.org/10.1016/0047-2727(86)90024-1
- Berry, S. T. (1994). Estimating discrete-choice models of product differentiation. *The RAND Journal of Economics, 25*(2), 242-262. https://doi.org/10.2307/2555829
- Blandhol, C., Bonney, J., Mogstad, M., & Torgovitsky, A. (2026). When is TSLS actually LATE? *The Review of Economic Studies*. Advance online publication. https://doi.org/10.1093/restud/rdag029
- Brambor, T., Clark, W. R., & Golder, M. (2006). Understanding interaction models: Improving empirical analyses. *Political Analysis, 14*(1), 63-82. https://doi.org/10.1093/pan/mpi014
- Chouldechova, A. (2017). Fair prediction with disparate impact: A study of bias in recidivism prediction instruments. *Big Data, 5*(2), 153-163. https://doi.org/10.1089/big.2016.0047
- Dessein, W. (2002). Authority and communication in organizations. *The Review of Economic Studies, 69*(4), 811-838. https://doi.org/10.1111/1467-937x.00227
- Dube, A., Jacobs, J., Naidu, S., & Suri, S. (2020). Monopsony in online labor markets. *American Economic Review: Insights, 2*(1), 33-46. https://doi.org/10.1257/aeri.20180150
- Dudík, M., Erhan, D., Langford, J., & Li, L. (2014). Doubly robust policy evaluation and optimization. *Statistical Science, 29*(4), 485-511. https://doi.org/10.1214/14-STS500
- Granger, C. W. J. (1969). Investigating causal relations by econometric models and cross-spectral methods. *Econometrica, 37*(3), 424-438. https://doi.org/10.2307/1912791
- Grembi, V., Nannicini, T., & Troiano, U. (2016). Do fiscal rules matter? *American Economic Journal: Applied Economics, 8*(3), 1-30. https://doi.org/10.1257/app.20150076
- Gui, R., Meierer, M., Schilter, P., & Algesheimer, R. (2023). REndo: Internal instrumental variables to address endogeneity. *Journal of Statistical Software, 107*(3), 1-43. https://doi.org/10.18637/jss.v107.i03
- Hainmueller, J. (2012). Entropy balancing for causal effects: A multivariate reweighting method to produce balanced samples in observational studies. *Political Analysis, 20*(1), 25-46. https://doi.org/10.1093/pan/mpr025
- Hainmueller, J., Mummolo, J., & Xu, Y. (2019). How much should we trust estimates from multiplicative interaction models? Simple tools to improve empirical practice. *Political Analysis, 27*(2), 163-192. https://doi.org/10.1017/pan.2018.46
- Heckman, J. J. (1979). Sample selection bias as a specification error. *Econometrica, 47*(1), 153-161. https://doi.org/10.2307/1912352
- Holmström, B., & Milgrom, P. (1991). Multitask principal-agent analyses: Incentive contracts, asset ownership, and job design. *The Journal of Law, Economics, and Organization, 7*(special issue), 24-52. https://doi.org/10.1093/jleo/7.special_issue.24
- Holtz-Eakin, D., Newey, W., & Rosen, H. S. (1988). Estimating vector autoregressions with panel data. *Econometrica, 56*(6), 1371-1395. https://doi.org/10.2307/1913103
- Kitagawa, T. (2015). A test for instrument validity. *Econometrica, 83*(5), 2043-2063. https://doi.org/10.3982/ECTA11974
- Kleinberg, J., Mullainathan, S., & Raghavan, M. (2017). Inherent trade-offs in the fair determination of risk scores. In C. H. Papadimitriou (Ed.), *8th Innovations in Theoretical Computer Science Conference (ITCS 2017)* (LIPIcs, Vol. 67, Article 43, pp. 43:1-43:23). Schloss Dagstuhl - Leibniz-Zentrum für Informatik. https://doi.org/10.4230/lipics.itcs.2017.43
- Lambert, D. (1992). Zero-inflated Poisson regression, with an application to defects in manufacturing. *Technometrics, 34*(1), 1-14. https://doi.org/10.2307/1269547
- Lewbel, A. (2012). Using heteroscedasticity to identify and estimate mismeasured and endogenous regressor models. *Journal of Business & Economic Statistics, 30*(1), 67-80. https://doi.org/10.1080/07350015.2012.643126
- Lin, W. (2013). Agnostic notes on regression adjustments to experimental data: Reexamining Freedman's critique. *The Annals of Applied Statistics, 7*(1), 295-318. https://doi.org/10.1214/12-aoas583
- Mas-Colell, A., Whinston, M. D., & Green, J. R. (1995). *Microeconomic theory*. Oxford University Press.
- Matějka, F., & McKay, A. (2015). Rational inattention to discrete choices: A new foundation for the multinomial logit model. *American Economic Review, 105*(1), 272-298. https://doi.org/10.1257/aer.20130047
- Morgan, K. L., & Rubin, D. B. (2012). Rerandomization to improve covariate balance in experiments. *The Annals of Statistics, 40*(2), 1263-1282. https://doi.org/10.1214/12-aos1008
- Morris, S. (2000). Contagion. *Review of Economic Studies, 67*(1), 57-78. https://doi.org/10.1111/1467-937x.00121
- Park, S., & Gupta, S. (2012). Handling endogenous regressors by joint estimation using copulas. *Marketing Science, 31*(4), 567-586. https://doi.org/10.1287/mksc.1120.0718
- Phelps, E. S. (1972). The statistical theory of racism and sexism. *American Economic Review, 62*(4), 659-661.
- Rubin, D. B. (1987). *Multiple imputation for nonresponse in surveys*. Wiley. https://doi.org/10.1002/9780470316696
- Sant'Anna, P. H. C., & Zhao, J. (2020). Doubly robust difference-in-differences estimators. *Journal of Econometrics, 219*(1), 101-122. https://doi.org/10.1016/j.jeconom.2020.06.003
- van Buuren, S., & Groothuis-Oudshoorn, K. (2011). mice: Multivariate imputation by chained equations in R. *Journal of Statistical Software, 45*(3), 1-67. https://doi.org/10.18637/jss.v045.i03
:::
